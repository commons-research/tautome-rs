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

use std::collections::HashSet;

use elements_rs::Element;
use smiles_rs::Smiles;
use smiles_rs::prelude::AromaticityPolicy;

use self::graph::{Graph, Order};
use self::rules::{RULES, Rule};
use crate::rewrite::Rewrite;

/// RDKit's `maxTautomers` default, per region.
const MAX_TAUTOMERS: usize = 1000;
/// RDKit's `maxTransforms` default, per region.
const MAX_TRANSFORMS: usize = 1000;
/// Atoms of the longest rule or scoring pattern.
const MAX_PATTERN_ATOMS: usize = 11;
/// Bonds around a region that a tie-break between tautomers looks at.
const TIE_BREAK_RADIUS: usize = 3;

/// The canonical tautomer of `smiles`, or `smiles` itself when it has no
/// mobile hydrogen or is already canonical.
pub(crate) fn canonical(smiles: Smiles) -> Smiles {
    // Matching before perceiving aromaticity is a cheap filter: perception
    // only turns bonds aromatic, which can remove matches but never add them.
    let mut graph = Graph::new(&smiles);
    if find_matches(&graph, 0..graph.atom_count()).is_empty() {
        return smiles;
    }
    if graph.perceive(&smiles).is_err() {
        // No Kekulé structure to match the rules against.
        return smiles;
    }
    let sites = find_matches(&graph, 0..graph.atom_count());
    if sites.is_empty() {
        return smiles;
    }
    let mut search = Search {
        base: &smiles,
        original: graph.clone(),
        graph,
    };
    let regions = search.regions(&sites);
    search.resolve(regions);
    match search.rewrite(false) {
        Some(rewrite) => rewrite.apply(&smiles),
        None => smiles,
    }
}

/// Matches of one rule, as graph atoms in pattern order.
struct RuleMatches {
    rule: &'static Rule,
    matches: Vec<Vec<usize>>,
}

/// Matches of every rule whose first atom is one of `seeds`, leaving out
/// shifts that give an identical molecule (a carboxylic acid's two oxygens).
fn find_matches(graph: &Graph, seeds: impl Iterator<Item = usize> + Clone) -> Vec<RuleMatches> {
    RULES
        .iter()
        .filter_map(|rule| {
            let mut matches = Vec::new();
            rule.pattern
                .for_each_match(graph, seeds.clone(), &mut |mapping| {
                    if !is_symmetric(graph, mapping) {
                        matches.push(mapping.to_vec());
                    }
                });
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
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
struct State {
    /// Total hydrogens of the region's atoms.
    hydrogens: Vec<u8>,
    /// Orders of the bonds between the region's atoms.
    orders: Vec<Order>,
    /// Aromatic flags of the atoms, then the bonds, of the region's ring systems.
    aromatic: Vec<bool>,
}

/// Atoms that move hydrogens together.
struct Region {
    /// Sorted atom ids.
    atoms: Vec<usize>,
    /// Bonds between two region atoms.
    bonds: Vec<usize>,
    /// `reach[d]`: the atoms within `d` bonds of the region. A match that
    /// touches the region and spans `n` atoms starts in `reach[n - 1]`.
    reach: Vec<Vec<usize>>,
    /// Rings of the ring systems (rings joined by shared bonds) the region's atoms are in,
    /// as indices into `Graph::rings`. A shift can change the aromaticity of these rings only.
    rings: Vec<usize>,
    /// Sorted atoms and bonds of those rings.
    ring_atoms: Vec<usize>,
    ring_bonds: Vec<usize>,
}

impl Region {
    fn new(graph: &Graph, mut atoms: Vec<usize>) -> Self {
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
        let rings = ring_systems(graph, &atoms);
        let mut ring_atoms: Vec<usize> = rings
            .iter()
            .flat_map(|&ring| graph.rings[ring].atoms.iter().copied())
            .collect();
        ring_atoms.sort_unstable();
        ring_atoms.dedup();
        let mut ring_bonds: Vec<usize> = rings
            .iter()
            .flat_map(|&ring| graph.rings[ring].bonds.iter().copied())
            .collect();
        ring_bonds.sort_unstable();
        ring_bonds.dedup();
        Self {
            atoms,
            bonds,
            reach,
            rings,
            ring_atoms,
            ring_bonds,
        }
    }

    fn contains(&self, atom: usize) -> bool {
        self.atoms.binary_search(&atom).is_ok()
    }
}

/// Rings of the ring systems that contain one of the sorted `atoms`: the rings
/// through those atoms and every ring fused to one of them, through shared bonds.
fn ring_systems(graph: &Graph, atoms: &[usize]) -> Vec<usize> {
    let mut taken: Vec<bool> = graph
        .rings
        .iter()
        .map(|ring| ring.atoms.iter().any(|a| atoms.binary_search(a).is_ok()))
        .collect();
    loop {
        let mut grew = false;
        for ring in 0..taken.len() {
            if !taken[ring]
                && (0..taken.len()).any(|other| {
                    taken[other]
                        && graph.rings[ring]
                            .bonds
                            .iter()
                            .any(|bond| graph.rings[other].bonds.binary_search(bond).is_ok())
                })
            {
                taken[ring] = true;
                grew = true;
            }
        }
        if !grew {
            break;
        }
    }
    (0..taken.len()).filter(|&ring| taken[ring]).collect()
}

/// What enumerating one region found.
enum Enumeration {
    /// All tautomers (or those found before a cap), the input first.
    Tautomers(Vec<State>),
    /// A rule matches the region and atoms outside it: the region must include them.
    Grow(Vec<usize>),
}

struct Search<'a> {
    base: &'a Smiles,
    /// The input tautomer.
    original: Graph,
    /// The tautomer under evaluation.
    graph: Graph,
}

impl Search<'_> {
    /// Groups the atoms of overlapping matches into regions.
    fn regions(&self, sites: &[RuleMatches]) -> Vec<Region> {
        let mut parent: Vec<usize> = (0..self.graph.atom_count()).collect();
        fn root(parent: &mut [usize], mut atom: usize) -> usize {
            while parent[atom] != atom {
                parent[atom] = parent[parent[atom]];
                atom = parent[atom];
            }
            atom
        }
        let mut in_site = vec![false; parent.len()];
        for mapping in sites.iter().flat_map(|site| &site.matches) {
            let first = root(&mut parent, mapping[0]);
            for &atom in mapping {
                in_site[atom] = true;
                let other = root(&mut parent, atom);
                parent[other] = first;
            }
        }
        let mut grouped: Vec<Vec<usize>> = vec![Vec::new(); parent.len()];
        for atom in (0..parent.len()).filter(|&atom| in_site[atom]) {
            let root = root(&mut parent, atom);
            grouped[root].push(atom);
        }
        grouped
            .into_iter()
            .filter(|atoms| !atoms.is_empty())
            .map(|atoms| Region::new(&self.graph, atoms))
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
                    let mut absorbed = vec![false; self.graph.atom_count()];
                    for &atom in &atoms {
                        absorbed[atom] = true;
                    }
                    let (mut kept_regions, mut kept_pools) = (Vec::new(), Vec::new());
                    for (region, pool) in regions.into_iter().zip(pools) {
                        if region.atoms.iter().any(|&atom| absorbed[atom]) {
                            atoms.extend(region.atoms);
                        } else {
                            kept_regions.push(region);
                            kept_pools.push(pool);
                        }
                    }
                    kept_regions.push(Region::new(&self.graph, atoms));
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
        let mut seen: HashSet<State> = HashSet::from([input.clone()]);
        let mut transforms = 0;
        let mut next = 0;
        let mut capped = false;
        'search: while next < states.len() {
            let current = states[next].clone();
            self.load(region, &current);
            let aromatic = self.has_aromatic_ring(region);
            next += 1;
            for site in find_matches(
                &self.graph,
                region.reach[rules::longest_pattern() - 1].iter().copied(),
            ) {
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
                    self.apply(rule, &mapping);
                    self.reperceive(region, aromatic);
                    let product = self.capture(region);
                    self.load(region, &current);
                    if seen.insert(product.clone()) {
                        states.push(product);
                    }
                }
            }
        }
        if capped {
            let climbed = self.climb(region, &states);
            if seen.insert(climbed.clone()) {
                states.push(climbed);
            }
        }
        self.load(region, &input);
        Enumeration::Tautomers(states)
    }

    /// Where a capped enumeration stops, the best state found so far depends on
    /// the input form. Continue from it by single shifts that raise the score
    /// until none does, so that every form of a molecule ends in the same
    /// tautomer; the work is bounded by the number of shifts, not by `2^k`.
    fn climb(&mut self, region: &Region, states: &[State]) -> State {
        let mut best = (i32::MIN, 0);
        for (index, state) in states.iter().enumerate() {
            self.load(region, state);
            let score = score::score(&self.graph, region);
            if score > best.0 {
                best = (score, index);
            }
        }
        let (mut score, index) = best;
        let mut current = states[index].clone();
        loop {
            self.load(region, &current);
            let aromatic = self.has_aromatic_ring(region);
            let mut improved: Option<(i32, State)> = None;
            for site in find_matches(
                &self.graph,
                region.reach[rules::longest_pattern() - 1].iter().copied(),
            ) {
                for mapping in site
                    .matches
                    .iter()
                    .filter(|mapping| mapping.iter().all(|&atom| region.contains(atom)))
                {
                    self.apply(site.rule, mapping);
                    self.reperceive(region, aromatic);
                    let product_score = score::score(&self.graph, region);
                    if product_score > improved.as_ref().map_or(score, |&(best, _)| best) {
                        improved = Some((product_score, self.capture(region)));
                    }
                    self.load(region, &current);
                }
            }
            match improved {
                Some((better, state)) => {
                    score = better;
                    current = state;
                }
                None => return current,
            }
        }
    }

    /// Moves the hydrogen from the first to the last atom of `mapping` and
    /// toggles the bonds of the rule's pattern.
    fn apply(&mut self, rule: &Rule, mapping: &[usize]) {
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
            .ring_atoms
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
        // The ring systems and their neighbours are enough to perceive them.
        let mut kept: Vec<usize> = region
            .ring_atoms
            .iter()
            .flat_map(|&atom| {
                std::iter::once(atom).chain(self.graph.neighbours(atom).iter().map(|&(a, _)| a))
            })
            .collect();
        kept.sort_unstable();
        kept.dedup();
        let assignment = self
            .tautomer_smiles(Some(&kept), true)
            .aromaticity_assignment_for(AromaticityPolicy::RdkitDefault);
        self.graph
            .set_aromaticity(&region.ring_atoms, &region.ring_bonds, &kept, &assignment);
    }

    /// Whether a ring through the region could be aromatic: rings with a
    /// saturated carbon never are.
    fn may_be_aromatic(&self, region: &Region) -> bool {
        region.rings.iter().any(|&ring| {
            !self.graph.rings[ring].atoms.iter().any(|&atom| {
                self.graph.atoms[atom].element == Some(Element::C)
                    && self.graph.atoms[atom].charge == 0
                    && self.graph.only_single_bonds(atom)
            })
        })
    }

    fn capture(&self, region: &Region) -> State {
        State {
            aromatic: region
                .ring_atoms
                .iter()
                .map(|&atom| self.graph.atoms[atom].aromatic)
                .chain(
                    region
                        .ring_bonds
                        .iter()
                        .map(|&bond| self.graph.bonds[bond].aromatic),
                )
                .collect(),
            hydrogens: region
                .atoms
                .iter()
                .map(|&atom| self.graph.atoms[atom].hydrogens)
                .collect(),
            orders: region
                .bonds
                .iter()
                .map(|&bond| self.graph.bonds[bond].order)
                .collect(),
        }
    }

    fn load(&mut self, region: &Region, state: &State) {
        for (&atom, &hydrogens) in region.atoms.iter().zip(&state.hydrogens) {
            self.graph.atoms[atom].hydrogens = hydrogens;
        }
        for (&bond, &order) in region.bonds.iter().zip(&state.orders) {
            self.graph.bonds[bond].order = order;
        }
        let (atoms, bonds) = state.aromatic.split_at(region.ring_atoms.len());
        for (&atom, &aromatic) in region.ring_atoms.iter().zip(atoms) {
            self.graph.atoms[atom].aromatic = aromatic;
        }
        for (&bond, &aromatic) in region.ring_bonds.iter().zip(bonds) {
            self.graph.bonds[bond].aromatic = aromatic;
        }
    }

    /// Loads the best of `states` into `self.graph`: highest score, then
    /// smallest canonical SMILES, then first found (the input first).
    fn pick(&mut self, region: &Region, states: &[State]) {
        if states.len() == 1 {
            return;
        }
        let scores: Vec<i32> = states
            .iter()
            .map(|state| {
                self.load(region, state);
                score::score(&self.graph, region)
            })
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
    /// is the input. A shift through an aromatic bond, or `kekule`, writes the
    /// molecule's aromatic systems as Kekulé structures, whose bonds the shift
    /// has changed.
    fn rewrite(&self, kekule: bool) -> Option<Rewrite> {
        let mut rewrite = Rewrite::new(self.graph.atom_count());
        let mut changed = false;
        let mut kekule = kekule;
        for (atom, (now, was)) in self
            .graph
            .atoms
            .iter()
            .zip(&self.original.atoms)
            .enumerate()
        {
            if now.hydrogens != was.hydrogens {
                rewrite.hydrogen_delta[atom] =
                    i8::try_from(i16::from(now.hydrogens) - i16::from(was.hydrogens))
                        .expect("a shift moves one hydrogen");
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
                rewrite
                    .bond_orders
                    .insert(self.graph.ends(bond), now.order.bond());
                changed = true;
                kekule |= now.aromatic || written_aromatic(bond);
            }
        }
        if kekule {
            rewrite.dearomatise = true;
            for bond in (0..self.graph.bonds.len()).filter(|&bond| written_aromatic(bond)) {
                rewrite
                    .bond_orders
                    .insert(self.graph.ends(bond), self.graph.bonds[bond].order.bond());
            }
        }
        (changed || kekule).then_some(rewrite)
    }

    /// The current tautomer, or with `keep` only the given atoms. `kekule` writes
    /// aromatic systems as Kekulé structures.
    fn tautomer_smiles(&self, keep: Option<&[usize]>, kekule: bool) -> Smiles {
        let rewrite = match (self.rewrite(kekule), keep) {
            (None, None) => return self.base.clone(),
            (rewrite, _) => rewrite.unwrap_or_else(|| Rewrite::new(self.graph.atom_count())),
        };
        let rewrite = match keep {
            Some(keep) => {
                let mut rewrite = rewrite;
                rewrite.removed.fill(true);
                for &atom in keep {
                    rewrite.removed[atom] = false;
                }
                rewrite
            }
            None => rewrite,
        };
        rewrite.apply(self.base)
    }

    /// Canonical text of the region and its surroundings in the current tautomer.
    fn neighbourhood_text(&self, region: &Region) -> String {
        self.tautomer_smiles(Some(&region.reach[TIE_BREAK_RADIUS]), false)
            .canonicalize()
            .render()
    }

    /// Canonical text of the whole current tautomer.
    fn canonical_text(&self) -> String {
        self.tautomer_smiles(None, false).canonicalize().render()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Tautomers enumerated for the only region of `smiles`.
    fn tautomers(smiles: &str) -> usize {
        let smiles: Smiles = smiles.parse().unwrap();
        let mut graph = Graph::new(&smiles);
        graph.perceive(&smiles).unwrap();
        let sites = find_matches(&graph, 0..graph.atom_count());
        let mut search = Search {
            base: &smiles,
            original: graph.clone(),
            graph,
        };
        let regions = search.regions(&sites);
        assert_eq!(regions.len(), 1);
        match search.enumerate(&regions[0]) {
            Enumeration::Tautomers(states) => states.len(),
            Enumeration::Grow(_) => panic!("region cannot grow"),
        }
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
        assert_eq!(tautomers(&chain), MAX_TAUTOMERS);
    }
}
