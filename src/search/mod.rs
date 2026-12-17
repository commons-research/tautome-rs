//! Canonical tautomer normalisation, after RDKit's `TautomerEnumerator`.
//!
//! A tautomer is the molecule with its mobile hydrogens and the bond orders
//! around them moved; heavy atoms never change, so atom ids are stable. The
//! search enumerates tautomers with the rules of [`rules`], scores them with
//! [`score`], and keeps the highest score, breaking ties by canonical SMILES.
//!
//! RDKit enumerates the tautomers of the whole molecule, which explodes for a
//! peptide with `k` imidic-acid groups (`2^k` tautomers) and then makes the
//! capped result depend on the input form. Here the molecule is split into
//! independent *regions*: sets of atoms whose rule matches overlap, directly
//! or through tautomers. Each region is enumerated and scored on its own, with
//! the caps applied per region. Where RDKit's enumeration completes the result
//! is the same.

mod graph;
mod pattern;
mod rules;
mod score;

use std::cmp::Reverse;
use std::collections::{HashMap, HashSet};

use elements_rs::Element;
use smiles_rs::Smiles;
use smiles_rs::prelude::AromaticityPolicy;

use self::graph::{Graph, Order};
use self::rules::{RULES, Rule};
use crate::HydrogenShifts;
use crate::rewrite::Rewrite;

/// RDKit's `maxTautomers` default, per region.
const MAX_TAUTOMERS: usize = 1000;
/// RDKit's `maxTransforms` default, per region.
const MAX_TRANSFORMS: usize = 1000;
/// Atoms of the longest rule or scoring pattern.
const MAX_PATTERN_ATOMS: usize = 11;
/// Bonds around a region that a tie-break between tautomers looks at.
const TIE_BREAK_RADIUS: usize = 3;
/// Tautomers a capped enumeration keeps while it improves on its best.
const BEAM_WIDTH: usize = 64;
/// Shifts the beam search of a capped region tries, per region, as the caps
/// bound the enumeration it continues: about a second of work. It stops sooner
/// when no state enters the beam, which took 800 shifts for half of the
/// capped regions of a sample of 127,000 LOTUS structures and 16,260 for the
/// longest; a chain of 24 beta-diketone enols, far from any natural product,
/// takes 89,772.
const MAX_BEAM_SHIFTS: usize = 100_000;

/// The canonical tautomer of `smiles`, or `None` when `smiles` has no mobile
/// hydrogen or is already canonical.
///
/// Ties are broken by canonical text and capped regions depend on the order of
/// bonds, so `smiles` must be written without stereochemistry by [`Rewrite`].
///
/// Two stages, each a search over the regions of the molecule it is given. The
/// first applies the heteroatom 1,3 shift only (amide and imidic acid, thioamide,
/// lactam and lactim): its regions are small and its result does not depend on
/// which of these tautomers `smiles` writes. The second applies every rule,
/// starting from that result. A search finds its regions from the tautomer it
/// starts from and, where a cap ends an enumeration, returns what that start
/// reaches, so one common start gives one result for the forms of a molecule that
/// differ by this shift only (the imidic acids of a peptide).
pub(crate) fn canonical(smiles: &Smiles, shifts: HydrogenShifts) -> Option<Smiles> {
    let scope = |stage| Scope { stage, shifts };
    match normalise(smiles, scope(Stage::First)) {
        Some(first) => normalise(&first, scope(Stage::Second)).or(Some(first)),
        None => normalise(smiles, scope(Stage::Second)),
    }
}

/// Which rules a search applies, see [`canonical`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Stage {
    /// The heteroatom 1,3 shift only.
    First,
    /// Every rule.
    Second,
}

impl Stage {
    fn applies(self, rule: &Rule) -> bool {
        rule.first_stage || self == Self::Second
    }
}

/// The rules and the hydrogen shifts a search applies.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Scope {
    stage: Stage,
    shifts: HydrogenShifts,
}

impl Scope {
    /// Whether a match of a rule, from the hydrogen's donor to its acceptor, moves a hydrogen `shifts` allows.
    fn allows(self, graph: &Graph, mapping: &[usize]) -> bool {
        match self.shifts {
            HydrogenShifts::All => true,
            HydrogenShifts::BetweenHeteroatoms => [mapping[0], mapping[mapping.len() - 1]]
                .into_iter()
                .all(|atom| graph.atoms[atom].element != Some(Element::C)),
        }
    }
}

/// One search over the regions of `smiles` within `scope`; `None` when it keeps `smiles`.
fn normalise(smiles: &Smiles, scope: Scope) -> Option<Smiles> {
    // Matching before perceiving aromaticity is a cheap filter: perception
    // only turns bonds aromatic, which can remove matches but never add them.
    let mut graph = Graph::new(smiles);
    let all: Vec<usize> = (0..graph.atom_count()).collect();
    if find_matches(&graph, scope, |_| &all).is_empty() {
        return None;
    }
    // Without a Kekulé structure there is nothing to match the rules against.
    graph.perceive(smiles).ok()?;
    let sites = find_matches(&graph, scope, |_| &all);
    if sites.is_empty() {
        return None;
    }
    let mut search = Search::new(smiles, graph, scope);
    let regions = search.regions(&sites);
    search.resolve(regions);
    search
        .rewrite(Notation::AsInput)
        .map(|rewrite| rewrite.apply(smiles))
}

/// Which atoms are in a match of `sites`.
fn in_site(graph: &Graph, sites: &[RuleMatches]) -> Vec<bool> {
    let mut in_site = vec![false; graph.atom_count()];
    for &atom in sites.iter().flat_map(|site| &site.matches).flatten() {
        in_site[atom] = true;
    }
    in_site
}

/// Matches of one rule, as graph atoms in pattern order.
struct RuleMatches {
    rule: &'static Rule,
    matches: Vec<Vec<usize>>,
}

/// Matches within `scope` of every rule whose first atom is one of `seeds(n)`, `n`
/// being the atoms of the rule's pattern, leaving out shifts that give an
/// identical molecule (a carboxylic acid's two oxygens).
fn find_matches<'a>(
    graph: &Graph,
    scope: Scope,
    seeds: impl Fn(usize) -> &'a [usize],
) -> Vec<RuleMatches> {
    RULES
        .iter()
        .filter(|rule| scope.stage.applies(rule))
        .filter_map(|rule| {
            let mut matches = Vec::new();
            rule.pattern.for_each_match(
                graph,
                seeds(rule.pattern.atoms.len()).iter().copied(),
                &mut |mapping| {
                    if !is_symmetric(graph, mapping) && scope.allows(graph, mapping) {
                        matches.push(mapping.to_vec());
                    }
                },
            );
            (!matches.is_empty()).then_some(RuleMatches { rule, matches })
        })
        .collect()
}

/// Whether the shift swaps the hydrogen between two interchangeable terminal
/// atoms, as the oxygens of a carboxylic acid or the nitrogens of an amidine,
/// which RDKit drops as a duplicate tautomer.
fn is_symmetric(graph: &Graph, mapping: &[usize]) -> bool {
    let (first, last) = (mapping[0], mapping[mapping.len() - 1]);
    let (donor, acceptor) = (&graph.atoms[first], &graph.atoms[last]);
    graph.degree(first) == 1
        && graph.degree(last) == 1
        && graph.neighbours(first)[0].0 == graph.neighbours(last)[0].0
        && donor.element == acceptor.element
        && donor.charge == acceptor.charge
        && donor.hydrogens == acceptor.hydrogens + 1
}

/// The part of a tautomer that differs between tautomers of one region.
#[derive(Debug, Clone)]
struct State {
    /// What tells tautomers apart.
    key: Key,
    /// Orders of the region's `order_bonds`, aromatic ones as one Kekulé structure of many.
    orders: Vec<Order>,
}

/// A tautomer up to the Kekulé structure of its aromatic systems.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
struct Key {
    /// Total hydrogens of the region's atoms.
    hydrogens: Vec<u8>,
    /// Orders of the region's `order_bonds`; aromatic bonds count as single.
    orders: Vec<Order>,
    /// Aromatic flags of the atoms, then the bonds, of the region's ring systems.
    aromatic: Vec<bool>,
}

/// Atoms that move hydrogens together.
struct Region {
    /// Sorted atom ids.
    atoms: Vec<usize>,
    /// Sorted bonds between region atoms and bonds of their ring systems: the
    /// bonds whose orders a shift or a new Kekulé structure can change.
    order_bonds: Vec<usize>,
    /// `reach[d]`: the atoms within `d` bonds of the region. A match that
    /// touches the region and spans `n` atoms starts in `reach[n - 1]`.
    reach: Vec<Vec<usize>>,
    /// The ring systems the region's atoms are in. A shift can change the
    /// aromaticity of their rings only.
    ring_systems: RingSystem,
}

impl Region {
    fn new(graph: &Graph, systems: &RingSystems, mut atoms: Vec<usize>) -> Self {
        atoms.sort_unstable();
        atoms.dedup();
        let mut bonds = Vec::new();
        for &atom in &atoms {
            for &(other, bond) in graph.neighbours(atom) {
                if other > atom && atoms.binary_search(&other).is_ok() {
                    bonds.push(bond);
                }
            }
        }
        bonds.sort_unstable();

        let mut reached: HashSet<usize> = atoms.iter().copied().collect();
        let mut within = atoms.clone();
        let mut frontier = atoms.clone();
        let mut reach = vec![within.clone()];
        for _ in 1..MAX_PATTERN_ATOMS {
            let mut next = Vec::new();
            for &atom in &frontier {
                for &(other, _) in graph.neighbours(atom) {
                    if reached.insert(other) {
                        next.push(other);
                        within.push(other);
                    }
                }
            }
            frontier = next;
            reach.push(within.clone());
        }
        let mut chosen: Vec<usize> = atoms
            .iter()
            .filter_map(|&atom| systems.of_atom[atom])
            .collect();
        chosen.sort_unstable();
        chosen.dedup();
        let ring_systems = RingSystem::union(chosen.iter().map(|&system| &systems.all[system]));
        let mut order_bonds = bonds;
        order_bonds.extend(&ring_systems.bonds);
        order_bonds.sort_unstable();
        order_bonds.dedup();
        Self {
            atoms,
            order_bonds,
            reach,
            ring_systems,
        }
    }

    fn contains(&self, atom: usize) -> bool {
        self.atoms.binary_search(&atom).is_ok()
    }
}

/// Disjoint sets of atoms.
struct AtomSets {
    parent: Vec<usize>,
}

impl AtomSets {
    /// One set per atom.
    fn new(atom_count: usize) -> Self {
        Self {
            parent: (0..atom_count).collect(),
        }
    }

    /// The representative of the set of `atom`.
    fn root(&mut self, mut atom: usize) -> usize {
        while self.parent[atom] != atom {
            self.parent[atom] = self.parent[self.parent[atom]];
            atom = self.parent[atom];
        }
        atom
    }

    /// Joins the set of `other` to the set of `atom`, whose representative stays.
    fn join(&mut self, atom: usize, other: usize) {
        let (atom, other) = (self.root(atom), self.root(other));
        self.parent[other] = atom;
    }
}

/// Atoms, bonds and rings of a ring system, or of several.
#[derive(Default)]
struct RingSystem {
    /// Sorted atoms and bonds.
    atoms: Vec<usize>,
    bonds: Vec<usize>,
    /// Indices into `Graph::rings`.
    rings: Vec<usize>,
}

impl RingSystem {
    /// The union of disjoint `systems`.
    fn union<'a>(systems: impl Iterator<Item = &'a Self>) -> Self {
        let mut union = Self::default();
        for system in systems {
            union.atoms.extend(&system.atoms);
            union.bonds.extend(&system.bonds);
            union.rings.extend(&system.rings);
        }
        union.atoms.sort_unstable();
        union.bonds.sort_unstable();
        union
    }
}

/// Most sp3 carbons a ring can have and still become aromatic by tautomerism:
/// each gives its hydrogen away through a shift. Larger rings, as the
/// macrocycles of peptides, are left out of the ring systems.
const MAX_SATURATED_RING_CARBONS: usize = 3;

/// The rings whose aromaticity a shift can change, grouped into ring systems:
/// rings that share an atom. Atoms of one system belong to one region, so
/// that regions never share an aromatic flag or a Kekulé structure.
struct RingSystems {
    all: Vec<RingSystem>,
    /// The system of each atom.
    of_atom: Vec<Option<usize>>,
}

impl RingSystems {
    fn new(graph: &Graph) -> Self {
        let mut sets = AtomSets::new(graph.atom_count());
        let capable: Vec<usize> = (0..graph.rings.len())
            .filter(|&ring| {
                graph.rings[ring]
                    .atoms
                    .iter()
                    .filter(|&&atom| graph.is_saturated_carbon(atom))
                    .count()
                    <= MAX_SATURATED_RING_CARBONS
            })
            .collect();
        for &ring in &capable {
            let first = graph.rings[ring].atoms[0];
            for &atom in &graph.rings[ring].atoms {
                sets.join(first, atom);
            }
        }
        let mut system_of_root = vec![usize::MAX; graph.atom_count()];
        let mut systems = Self {
            all: Vec::new(),
            of_atom: vec![None; graph.atom_count()],
        };
        for &ring in &capable {
            let root = sets.root(graph.rings[ring].atoms[0]);
            if system_of_root[root] == usize::MAX {
                system_of_root[root] = systems.all.len();
                systems.all.push(RingSystem::default());
            }
            let system = system_of_root[root];
            let data = &mut systems.all[system];
            data.atoms.extend(&graph.rings[ring].atoms);
            data.bonds.extend(&graph.rings[ring].bonds);
            data.rings.push(ring);
            for &atom in &graph.rings[ring].atoms {
                systems.of_atom[atom] = Some(system);
            }
        }
        for system in &mut systems.all {
            for list in [&mut system.atoms, &mut system.bonds] {
                list.sort_unstable();
                list.dedup();
            }
        }
        systems
    }
}

/// What enumerating one region found.
enum Enumeration {
    /// All tautomers (or those found before a cap), the input first.
    Tautomers(Vec<State>),
    /// A rule matches the region and atoms outside it: the region must include them.
    Grow(Vec<usize>),
}

/// What the perception of a region's ring systems depends on: the hydrogens
/// of their atoms and the orders of the bonds around them.
#[derive(Debug, PartialEq, Eq, Hash)]
struct PerceptionKey {
    /// The first atom of the ring systems, which tells regions apart.
    first_atom: usize,
    /// Per ring-system atom: its hydrogens, then the order of each of its bonds.
    shape: Vec<u8>,
}

/// How a tautomer is written as SMILES.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Notation {
    /// Aromatic systems as the input has them, unless a shift changed one.
    AsInput,
    /// Aromatic systems as Kekulé structures.
    Kekule,
}

struct Search<'a> {
    base: &'a Smiles,
    /// The input tautomer.
    original: Graph,
    /// The tautomer under evaluation.
    graph: Graph,
    systems: RingSystems,
    /// The rules and shifts the search applies.
    scope: Scope,
    /// Aromatic flags of ring systems already perceived, by `perception_key`.
    perceived: HashMap<PerceptionKey, Vec<bool>>,
}

impl<'a> Search<'a> {
    /// A search that starts from `graph`, the tautomer `base` writes.
    fn new(base: &'a Smiles, graph: Graph, scope: Scope) -> Self {
        Self {
            base,
            original: graph.clone(),
            systems: RingSystems::new(&graph),
            graph,
            scope,
            perceived: HashMap::new(),
        }
    }

    /// Groups the atoms of overlapping matches into regions.
    fn regions(&self, sites: &[RuleMatches]) -> Vec<Region> {
        let atom_count = self.graph.atom_count();
        let mut sets = AtomSets::new(atom_count);
        let in_site = in_site(&self.graph, sites);
        for mapping in sites.iter().flat_map(|site| &site.matches) {
            for &atom in mapping {
                sets.join(mapping[0], atom);
            }
        }
        // Shifts in one ring system can change each other's aromaticity.
        let mut anchor = vec![usize::MAX; self.systems.all.len()];
        for atom in (0..atom_count).filter(|&atom| in_site[atom]) {
            if let Some(system) = self.systems.of_atom[atom] {
                if anchor[system] == usize::MAX {
                    anchor[system] = atom;
                } else {
                    sets.join(anchor[system], atom);
                }
            }
        }
        let mut grouped: Vec<Vec<usize>> = vec![Vec::new(); atom_count];
        for atom in (0..atom_count).filter(|&atom| in_site[atom]) {
            grouped[sets.root(atom)].push(atom);
        }
        grouped
            .into_iter()
            .filter(|atoms| !atoms.is_empty())
            .map(|atoms| Region::new(&self.graph, &self.systems, atoms))
            .collect()
    }

    /// Enumerates every region, scores its tautomers with the other regions
    /// as already resolved, and leaves the best one in `self.graph`.
    fn resolve(&mut self, mut regions: Vec<Region>) {
        let mut pools: Vec<Option<Vec<State>>> = regions.iter().map(|_| None).collect();
        let mut index = 0;
        while index < regions.len() {
            if pools[index].is_some() {
                index += 1;
                continue;
            }
            match self.enumerate(&regions[index]) {
                Enumeration::Tautomers(states) => {
                    pools[index] = Some(states);
                    index += 1;
                }
                Enumeration::Grow(extra) => {
                    let mut atoms = regions[index].atoms.clone();
                    atoms.extend(extra);
                    // Absorb the regions the grown one touches, directly or
                    // through a ring system, until none more does.
                    let mut taken = vec![false; regions.len()];
                    taken[index] = true;
                    loop {
                        let mut absorbed = vec![false; self.graph.atom_count()];
                        let mut systems = vec![false; self.systems.all.len()];
                        for &atom in &atoms {
                            absorbed[atom] = true;
                            if let Some(system) = self.systems.of_atom[atom] {
                                systems[system] = true;
                            }
                        }
                        let mut grew = false;
                        for (other, region) in regions.iter().enumerate() {
                            if !taken[other]
                                && region.atoms.iter().any(|&atom| {
                                    absorbed[atom]
                                        || self.systems.of_atom[atom].is_some_and(|s| systems[s])
                                })
                            {
                                taken[other] = true;
                                atoms.extend(&region.atoms);
                                grew = true;
                            }
                        }
                        if !grew {
                            break;
                        }
                    }
                    let (mut kept_regions, mut kept_pools) = (Vec::new(), Vec::new());
                    for ((region, pool), taken) in regions.into_iter().zip(pools).zip(taken) {
                        if !taken {
                            kept_regions.push(region);
                            kept_pools.push(pool);
                        }
                    }
                    kept_regions.push(Region::new(&self.graph, &self.systems, atoms));
                    kept_pools.push(None);
                    regions = kept_regions;
                    pools = kept_pools;
                    index = 0;
                }
            }
        }

        let mut resolved: Vec<_> = regions.into_iter().zip(pools).collect();
        resolved.sort_by_key(|(region, _)| region.atoms[0]);
        for (region, pool) in resolved {
            let states = pool.expect("every region was enumerated");
            self.pick(&region, &states);
        }
    }

    /// RDKit's `enumerate` restricted to one region: breadth-first over
    /// tautomers, applying every match of every rule, until nothing new
    /// appears or a cap is hit. Leaves `self.graph` as it found it.
    fn enumerate(&mut self, region: &Region) -> Enumeration {
        let input = self.capture(region);
        let mut states = vec![input.clone()];
        let mut seen: HashSet<Key> = HashSet::from([input.key.clone()]);
        let mut transforms = 0;
        let mut next = 0;
        let mut capped = false;
        'search: while next < states.len() {
            let current = states[next].clone();
            self.load(region, &current);
            let aromatic = self.has_aromatic_ring(region);
            next += 1;
            for site in find_matches(&self.graph, self.scope, |atoms| &region.reach[atoms - 1]) {
                // A match with no atom in the region belongs to another region.
                let rule = site.rule;
                let (inside, touching): (Vec<_>, Vec<_>) = site
                    .matches
                    .into_iter()
                    .filter(|mapping| mapping.iter().any(|&atom| region.contains(atom)))
                    .partition(|mapping| mapping.iter().all(|&atom| region.contains(atom)));
                if !touching.is_empty() {
                    self.load(region, &input);
                    return Enumeration::Grow(touching.concat());
                }
                if inside.is_empty() {
                    continue;
                }
                transforms += 1;
                for mapping in inside {
                    if transforms >= MAX_TRANSFORMS || states.len() >= MAX_TAUTOMERS {
                        capped = true;
                        break 'search;
                    }
                    let product = self.shifted(region, rule, &mapping, &current, aromatic);
                    if seen.insert(product.key.clone()) {
                        states.push(product);
                    }
                }
            }
        }
        if capped {
            let (best, _) = self.beam(region, &states, MAX_BEAM_SHIFTS);
            if seen.insert(best.key.clone()) {
                states.push(best);
            }
        }
        self.load(region, &input);
        Enumeration::Tautomers(states)
    }

    /// Where a capped enumeration stops, the best state found so far depends on
    /// the input form. Continue with a beam search over single shifts: keep the
    /// `BEAM_WIDTH` highest-scoring states, expand those not expanded yet, and
    /// repeat until no new state enters the beam or `budget` shifts have been
    /// tried. Every form of a molecule then ends in the same tautomer unless the
    /// forms are far apart; the work is bounded by the budget, not by `2^k`, and
    /// the shifts are tried in a fixed order, so the same states give the same result.
    /// Returns the highest-scoring state reached, the first found among equals,
    /// and the number of shifts tried.
    fn beam(&mut self, region: &Region, states: &[State], budget: usize) -> (State, usize) {
        let mut seen: HashSet<Key> = states.iter().map(|state| state.key.clone()).collect();
        let mut beam: Vec<(i32, State)> = states
            .iter()
            .map(|state| (self.score_of(region, state), state.clone()))
            .collect();
        let mut expanded: HashSet<Key> = HashSet::new();
        let mut shifts = 0;
        loop {
            // Stable, so that equal scores keep the order they were found in.
            beam.sort_by_key(|&(score, _)| Reverse(score));
            beam.truncate(BEAM_WIDTH);
            let fresh: Vec<State> = beam
                .iter()
                .filter(|(_, state)| expanded.insert(state.key.clone()))
                .map(|(_, state)| state.clone())
                .collect();
            if fresh.is_empty() {
                return (beam.swap_remove(0).1, shifts);
            }
            for current in &fresh {
                self.load(region, current);
                let aromatic = self.has_aromatic_ring(region);
                for site in find_matches(&self.graph, self.scope, |atoms| &region.reach[atoms - 1])
                {
                    for mapping in site
                        .matches
                        .iter()
                        .filter(|mapping| mapping.iter().all(|&atom| region.contains(atom)))
                    {
                        if shifts == budget {
                            beam.sort_by_key(|&(score, _)| Reverse(score));
                            return (beam.swap_remove(0).1, shifts);
                        }
                        shifts += 1;
                        let product = self.shifted(region, site.rule, mapping, current, aromatic);
                        if seen.insert(product.key.clone()) {
                            beam.push((self.score_of(region, &product), product));
                            self.load(region, current);
                        }
                    }
                }
            }
        }
    }

    /// The tautomer that `mapping` of `rule` makes of `from`, which is loaded
    /// and has an aromatic ring when `aromatic`. Leaves `from` loaded.
    fn shifted(
        &mut self,
        region: &Region,
        rule: &Rule,
        mapping: &[usize],
        from: &State,
        aromatic: bool,
    ) -> State {
        self.apply(rule, mapping);
        self.reperceive(region, aromatic);
        let product = self.capture(region);
        self.load(region, from);
        product
    }

    /// The score of `state`, which it leaves loaded.
    fn score_of(&mut self, region: &Region, state: &State) -> i32 {
        self.load(region, state);
        score::score(&self.graph, region)
    }

    /// Moves the hydrogen from the first to the last atom of `mapping` and
    /// toggles the bonds of the rule's pattern.
    fn apply(&mut self, rule: &Rule, mapping: &[usize]) {
        // The aromatic bonds of the match take the orders the rule needs.
        let constraints = rule.pattern.kekule_constraints(&self.graph, mapping);
        for (bond, order) in self
            .graph
            .kekule_changes(&constraints)
            .expect("a match has a Kekulé structure")
        {
            self.graph.bonds[bond].order = order;
        }
        self.graph.atoms[mapping[0]].hydrogens -= 1;
        self.graph.atoms[mapping[mapping.len() - 1]].hydrogens += 1;
        for &(earlier, later, _) in rule.pattern.bonds {
            let bond = self
                .graph
                .bond_between(mapping[earlier], mapping[later])
                .expect("matched atoms are bonded");
            self.graph.bonds[bond].order = self.graph.bonds[bond].order.toggled();
        }
    }

    /// Whether any atom of the region's ring systems is aromatic.
    fn has_aromatic_ring(&self, region: &Region) -> bool {
        region
            .ring_systems
            .atoms
            .iter()
            .any(|&atom| self.graph.atoms[atom].aromatic)
    }

    /// Sets the aromatic flags of the region's ring systems to what RDKit's
    /// model perceives after a shift; `was_aromatic` when they held an aromatic
    /// ring before it. Rings that have a saturated carbon never are aromatic, so
    /// most shifts, which do not touch rings, skip the perception.
    fn reperceive(&mut self, region: &Region, was_aromatic: bool) {
        if !(was_aromatic || self.may_be_aromatic(region)) {
            return;
        }
        let key = self.perception_key(region);
        if let Some(flags) = self.perceived.get(&key) {
            let flags = flags.clone();
            self.set_aromatic_flags(region, &flags);
            return;
        }
        // The ring systems and their neighbours are enough to perceive them.
        let mut kept: Vec<usize> = region
            .ring_systems
            .atoms
            .iter()
            .flat_map(|&atom| {
                std::iter::once(atom).chain(self.graph.neighbours(atom).iter().map(|&(a, _)| a))
            })
            .collect();
        kept.sort_unstable();
        kept.dedup();
        let assignment = self
            .fragment(&kept, Notation::Kekule)
            .aromaticity_assignment_for(AromaticityPolicy::RdkitDefault);
        self.graph.set_aromaticity(
            &region.ring_systems.atoms,
            &region.ring_systems.bonds,
            &kept,
            &assignment,
        );
        let flags = self.aromatic_flags(region);
        self.perceived.insert(key, flags);
    }

    fn perception_key(&self, region: &Region) -> PerceptionKey {
        let atoms = &region.ring_systems.atoms;
        let mut shape = Vec::with_capacity(atoms.len() * 4);
        for &atom in atoms {
            shape.push(self.graph.atoms[atom].hydrogens);
            for &(_, bond) in self.graph.neighbours(atom) {
                // `Order` has three variants: its discriminant fits a byte.
                shape.push(self.graph.bonds[bond].order as u8);
            }
        }
        PerceptionKey {
            first_atom: atoms[0],
            shape,
        }
    }

    /// Aromatic flags of the region's ring-system atoms, then bonds.
    fn aromatic_flags(&self, region: &Region) -> Vec<bool> {
        let systems = &region.ring_systems;
        systems
            .atoms
            .iter()
            .map(|&atom| self.graph.atoms[atom].aromatic)
            .chain(
                systems
                    .bonds
                    .iter()
                    .map(|&bond| self.graph.bonds[bond].aromatic),
            )
            .collect()
    }

    fn set_aromatic_flags(&mut self, region: &Region, flags: &[bool]) {
        let systems = &region.ring_systems;
        let (atoms, bonds) = flags.split_at(systems.atoms.len());
        for (&atom, &aromatic) in systems.atoms.iter().zip(atoms) {
            self.graph.atoms[atom].aromatic = aromatic;
        }
        for (&bond, &aromatic) in systems.bonds.iter().zip(bonds) {
            self.graph.bonds[bond].aromatic = aromatic;
        }
    }

    /// Whether a ring through the region could be aromatic: rings with a
    /// saturated carbon never are.
    fn may_be_aromatic(&self, region: &Region) -> bool {
        region.ring_systems.rings.iter().any(|&ring| {
            !self.graph.rings[ring]
                .atoms
                .iter()
                .any(|&atom| self.graph.is_saturated_carbon(atom))
        })
    }

    fn capture(&self, region: &Region) -> State {
        let orders: Vec<Order> = region
            .order_bonds
            .iter()
            .map(|&bond| self.graph.bonds[bond].order)
            .collect();
        let key = Key {
            aromatic: self.aromatic_flags(region),
            hydrogens: region
                .atoms
                .iter()
                .map(|&atom| self.graph.atoms[atom].hydrogens)
                .collect(),
            orders: region
                .order_bonds
                .iter()
                .zip(&orders)
                .map(|(&bond, &order)| {
                    if self.graph.bonds[bond].aromatic {
                        Order::Single
                    } else {
                        order
                    }
                })
                .collect(),
        };
        State { key, orders }
    }

    fn load(&mut self, region: &Region, state: &State) {
        for (&atom, &hydrogens) in region.atoms.iter().zip(&state.key.hydrogens) {
            self.graph.atoms[atom].hydrogens = hydrogens;
        }
        for (&bond, &order) in region.order_bonds.iter().zip(&state.orders) {
            self.graph.bonds[bond].order = order;
        }
        self.set_aromatic_flags(region, &state.key.aromatic);
    }

    /// Loads the best of `states` into `self.graph`: highest score, then the
    /// smallest canonical text of the region's surroundings, then of the whole
    /// molecule, then first found (the input first).
    fn pick(&mut self, region: &Region, states: &[State]) {
        if states.len() == 1 {
            return;
        }
        let scores: Vec<i32> = states
            .iter()
            .map(|state| self.score_of(region, state))
            .collect();
        let best = scores
            .iter()
            .copied()
            .max()
            .expect("a region has a tautomer");
        let mut tied: Vec<usize> = (0..states.len()).filter(|&i| scores[i] == best).collect();
        if tied.len() > 1 {
            tied = self.smallest_by(&tied, region, states, |search, region| {
                search.neighbourhood_text(region)
            });
        }
        if tied.len() > 1 {
            // Locally indistinguishable: decide on the whole molecule.
            tied = self.smallest_by(&tied, region, states, |search, _| search.canonical_text());
        }
        self.load(region, &states[tied[0]]);
    }

    /// The members of `candidates` with the smallest `key`, in order.
    fn smallest_by(
        &mut self,
        candidates: &[usize],
        region: &Region,
        states: &[State],
        key: impl Fn(&Self, &Region) -> String,
    ) -> Vec<usize> {
        let keys: Vec<String> = candidates
            .iter()
            .map(|&index| {
                self.load(region, &states[index]);
                key(self, region)
            })
            .collect();
        let smallest = keys.iter().min().expect("candidates are not empty");
        candidates
            .iter()
            .zip(&keys)
            .filter_map(|(&index, key)| (key == smallest).then_some(index))
            .collect()
    }

    /// The edits that turn the input into the current tautomer; `None` when it
    /// is the input. A shift through an aromatic bond, or `notation` of
    /// [`Notation::Kekule`], writes the molecule's aromatic systems as Kekulé
    /// structures, whose bonds the shift has changed.
    fn rewrite(&self, notation: Notation) -> Option<Rewrite> {
        let mut rewrite = Rewrite::new(self.graph.atom_count());
        let mut changed = false;
        let mut kekule = notation == Notation::Kekule;
        for (atom, (now, was)) in self
            .graph
            .atoms
            .iter()
            .zip(&self.original.atoms)
            .enumerate()
        {
            if now.hydrogens != was.hydrogens {
                rewrite.add_hydrogens(
                    atom,
                    i8::try_from(i16::from(now.hydrogens) - i16::from(was.hydrogens))
                        .expect("a shift moves one hydrogen"),
                );
                changed = true;
            }
        }
        let written_aromatic = |bond: usize| {
            let (a, b) = self.graph.ends(bond);
            self.original.bonds[bond].aromatic
                || self.base.nodes()[a].aromatic()
                || self.base.nodes()[b].aromatic()
        };
        for (bond, (now, was)) in self
            .graph
            .bonds
            .iter()
            .zip(&self.original.bonds)
            .enumerate()
        {
            if now.order != was.order {
                rewrite.set_bond(self.graph.ends(bond), now.order.bond());
                changed = true;
                kekule |= now.aromatic || written_aromatic(bond);
            }
        }
        if kekule {
            rewrite.write_kekule();
            for bond in (0..self.graph.bonds.len())
                .filter(|&bond| written_aromatic(bond) || self.graph.bonds[bond].aromatic)
            {
                rewrite.set_bond(self.graph.ends(bond), self.graph.bonds[bond].order.bond());
            }
        }
        (changed || kekule).then_some(rewrite)
    }

    /// The current tautomer.
    fn tautomer(&self) -> Smiles {
        match self.rewrite(Notation::AsInput) {
            Some(rewrite) => rewrite.apply(self.base),
            None => self.base.clone(),
        }
    }

    /// The atoms `keep` of the current tautomer, bonded as in it.
    fn fragment(&self, keep: &[usize], notation: Notation) -> Smiles {
        let mut rewrite = self
            .rewrite(notation)
            .unwrap_or_else(|| Rewrite::new(self.graph.atom_count()));
        rewrite.keep_only(keep);
        rewrite.apply(self.base)
    }

    /// Canonical text of the region and its surroundings (`TIE_BREAK_RADIUS`
    /// bonds out) in the current tautomer.
    ///
    /// Breaks ties between tautomers of a region before the whole molecule's
    /// canonical text does, so that the choice for one region does not depend
    /// on the other regions: regions resolve one after another, and while a
    /// region is chosen the regions not yet resolved are still in the form the
    /// input writes them, so the whole molecule's text would differ with the
    /// input's form of those regions and, on a tie, tip the choice. The
    /// surroundings of the region are the same in every form of the input
    /// unless another region sits within the radius, which the whole-molecule
    /// text then settles.
    fn neighbourhood_text(&self, region: &Region) -> String {
        self.fragment(&region.reach[TIE_BREAK_RADIUS], Notation::AsInput)
            .canonicalize()
            .render()
    }

    /// Canonical text of the whole current tautomer.
    fn canonical_text(&self) -> String {
        self.tautomer().canonicalize().render()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Runs `check` on the search, the only region and the enumerated tautomers of `smiles`.
    fn in_only_region<T>(
        smiles: &str,
        check: impl FnOnce(&mut Search, &Region, Vec<State>) -> T,
    ) -> T {
        let smiles: Smiles = smiles.parse().unwrap();
        let mut graph = Graph::new(&smiles);
        graph.perceive(&smiles).unwrap();
        let all: Vec<usize> = (0..graph.atom_count()).collect();
        let scope = Scope {
            stage: Stage::Second,
            shifts: HydrogenShifts::All,
        };
        let sites = find_matches(&graph, scope, |_| &all);
        let mut search = Search::new(&smiles, graph, scope);
        let regions = search.regions(&sites);
        assert_eq!(regions.len(), 1);
        match search.enumerate(&regions[0]) {
            Enumeration::Tautomers(states) => check(&mut search, &regions[0], states),
            Enumeration::Grow(_) => panic!("region cannot grow"),
        }
    }

    /// Tautomers enumerated for the only region of `smiles`.
    fn tautomers(smiles: &str) -> usize {
        in_only_region(smiles, |_, _, states| states.len())
    }

    #[test]
    fn enumeration_lists_each_tautomer_once() {
        // Amide, imidic acid and the enol of the methyl.
        assert_eq!(tautomers("CC(=O)NC"), 3);
        // Urea: the amide and one imidic acid per nitrogen.
        assert_eq!(tautomers("NC(=O)N"), 3);
    }

    #[test]
    fn enumeration_stops_at_the_tautomer_cap() {
        let chain = format!("N{}", "C(=O)N".repeat(16));
        assert_eq!(tautomers(&chain), 1000);
    }

    #[test]
    fn the_beam_search_of_a_capped_region_stops_at_its_budget_with_a_fixed_result() {
        // A chain of 16 acylureas hits the caps: the beam search has work to do.
        let chain = format!("N{}", "C(=O)N".repeat(16));
        in_only_region(&chain, |search, region, states| {
            let (_, unbounded) = search.beam(region, &states, usize::MAX);
            assert!(unbounded > 200, "{unbounded}");
            let (best, shifts) = search.beam(region, &states, 200);
            assert_eq!(shifts, 200);
            let (again, _) = search.beam(region, &states, 200);
            assert_eq!(again.key, best.key);
        });
    }
}
