//! A small SMARTS-like subgraph matcher over [`Graph`].
//!
//! smarts-rs only matches on a [`PreparedTarget`](smarts_rs::PreparedTarget),
//! which costs far too much to rebuild for every tautomer, so the transform
//! rules and the scoring terms are written as [`Pattern`]s over the search's
//! own graph. Each atom test mirrors a SMARTS primitive; add a variant to
//! [`Test`] or [`BondTest`] when a rule needs one that is missing.

use elements_rs::Element;

use super::graph::{BondData, Graph, Order};

/// An atom primitive or a combination of them.
#[derive(Debug)]
pub(super) enum Test {
    /// `#n`: the element.
    Element(Element),
    /// `+n` / `-n`: the formal charge.
    Charge(i8),
    /// `Hn`: the total hydrogen count.
    Hydrogens(u8),
    /// `Xn`: the total connection count, hydrogens included.
    Connections(u8),
    /// `a`: aromatic.
    Aromatic,
    /// `R`: in at least one ring.
    Ring,
    /// `rn`: the smallest SSSR ring through the atom has `n` atoms.
    RingSize(u8),
    /// `R{min-max}`: the number of rings of the symmetrised SSSR through the atom.
    RingCount(u8, u8),
    /// `z{min-max}`: the number of heteroatom neighbours (not carbon, not hydrogen).
    Heteroatoms(u8, u8),
    /// `$(...)`: the atom has a distinct neighbour for each `(bond, atom)` entry.
    Neighbours(&'static [(BondTest, &'static Self)]),
    Not(&'static Self),
    /// `&` / `;`.
    And(&'static [Self]),
    /// `,`.
    Or(&'static [Self]),
}

impl Test {
    /// Whether the test reads what [`Graph::perceive`] sets.
    fn perceived(&self) -> bool {
        match self {
            Self::Aromatic | Self::Ring | Self::RingSize(_) | Self::RingCount(..) => true,
            Self::Neighbours(wanted) => wanted.iter().any(|(_, test)| test.perceived()),
            Self::Not(test) => test.perceived(),
            Self::And(tests) | Self::Or(tests) => tests.iter().any(Self::perceived),
            _ => false,
        }
    }

    fn holds(&self, graph: &Graph, atom: usize) -> bool {
        let data = &graph.atoms[atom];
        // In a coarse graph a test on perceived properties cannot rule an atom out.
        if graph.coarse && self.perceived() && !matches!(self, Self::And(_) | Self::Or(_)) {
            return true;
        }
        match self {
            Self::Element(element) => data.element == Some(*element),
            Self::Charge(charge) => data.charge == *charge,
            Self::Hydrogens(hydrogens) => data.hydrogens == *hydrogens,
            Self::Connections(connections) => {
                graph.degree(atom) + usize::from(data.hydrogens) == usize::from(*connections)
            }
            Self::Aromatic => data.aromatic,
            Self::Ring => data.in_ring,
            Self::RingSize(size) => data.ring_size == *size,
            Self::RingCount(min, max) => {
                let count = graph
                    .rings
                    .iter()
                    .filter(|ring| ring.atoms.contains(&atom))
                    .count();
                (usize::from(*min)..=usize::from(*max)).contains(&count)
            }
            Self::Heteroatoms(min, max) => {
                let count = graph
                    .neighbours(atom)
                    .iter()
                    .filter(|&&(other, _)| {
                        !matches!(graph.atoms[other].element, Some(Element::C | Element::H))
                    })
                    .count();
                (usize::from(*min)..=usize::from(*max)).contains(&count)
            }
            Self::Neighbours(wanted) => has_neighbours(graph, atom, wanted, &mut Vec::new()),
            Self::Not(test) => !test.holds(graph, atom),
            Self::And(tests) => tests.iter().all(|test| test.holds(graph, atom)),
            Self::Or(tests) => tests.iter().any(|test| test.holds(graph, atom)),
        }
    }
}

/// Whether `atom` has a distinct neighbour for each wanted `(bond, atom)` test.
fn has_neighbours(
    graph: &Graph,
    atom: usize,
    wanted: &[(BondTest, &Test)],
    used: &mut Vec<usize>,
) -> bool {
    let Some(((bond_test, atom_test), rest)) = wanted.split_first() else {
        return true;
    };
    graph.neighbours(atom).iter().any(|&(other, bond)| {
        if used.contains(&other)
            || !bond_test.holds(&graph.bonds[bond])
            || !atom_test.holds(graph, other)
        {
            return false;
        }
        used.push(other);
        let found = has_neighbours(graph, atom, rest, used);
        used.pop();
        found
    })
}

/// A bond primitive. Explicit `-` and `=` do not match aromatic bonds, as in
/// SMARTS on a molecule that keeps its aromatic bonds.
#[derive(Debug, Clone, Copy)]
pub(super) enum BondTest {
    /// `=`
    Double,
    /// No bond symbol: single or aromatic.
    SingleOrAromatic,
    /// `=,:`
    DoubleOrAromatic,
    /// `=!@`
    DoubleAcyclic,
    /// `-` as RDKit's transforms read it, on a Kekulé structure of the molecule
    /// that keeps its aromatic flags: the order decides, aromatic or not. Any
    /// Kekulé structure of an aromatic system counts, so an aromatic bond
    /// matches when some structure gives it the order (see [`Graph::kekule_changes`]).
    SingleKekule,
    /// `=` on a Kekulé structure, as [`Self::SingleKekule`].
    DoubleKekule,
}

impl BondTest {
    pub(super) const fn requires_double(self) -> bool {
        matches!(self, Self::DoubleKekule)
    }

    /// The order a bond has to take in the Kekulé structure.
    const fn kekule_order(self) -> Option<Order> {
        match self {
            Self::SingleKekule => Some(Order::Single),
            Self::DoubleKekule => Some(Order::Double),
            _ => None,
        }
    }
}

impl BondTest {
    const fn holds(self, bond: &BondData) -> bool {
        let single = matches!(bond.order, Order::Single) && !bond.aromatic;
        let double = matches!(bond.order, Order::Double) && !bond.aromatic;
        match self {
            Self::Double => double,
            Self::SingleOrAromatic => single || bond.aromatic,
            Self::DoubleOrAromatic => double || bond.aromatic,
            Self::DoubleAcyclic => double && !bond.in_ring,
            Self::SingleKekule => {
                matches!(bond.order, Order::Single) || bond.aromatic || bond.loose
            }
            Self::DoubleKekule => {
                matches!(bond.order, Order::Double) || bond.aromatic || bond.loose
            }
        }
    }
}

/// Atom tests joined by bond tests. Pattern atoms are numbered in order and
/// every atom after the first has a bond to an earlier one; bonds are
/// `(earlier, later, test)`.
#[derive(Debug)]
pub(super) struct Pattern {
    pub(super) atoms: &'static [Test],
    pub(super) bonds: &'static [(usize, usize, BondTest)],
}

impl Pattern {
    /// Calls `found` with the graph atom matched to each pattern atom, in
    /// pattern order, for every match whose first atom is one of `seeds`.
    pub(super) fn for_each_match(
        &self,
        graph: &Graph,
        seeds: impl IntoIterator<Item = usize>,
        found: &mut impl FnMut(&[usize]),
    ) {
        let mut mapping = Vec::with_capacity(self.atoms.len());
        for seed in seeds {
            if self.atoms[0].holds(graph, seed) {
                mapping.push(seed);
                self.extend(graph, &mut mapping, found);
                mapping.pop();
            }
        }
    }

    /// Number of distinct atom sets the pattern matches in `graph`, among
    /// matches starting at `seeds` and containing an atom `touches`; as RDKit's
    /// `SubstructMatchCount` with uniquification.
    pub(super) fn count_touching(
        &self,
        graph: &Graph,
        seeds: impl IntoIterator<Item = usize>,
        touches: impl Fn(usize) -> bool,
    ) -> usize {
        const WIDTH: usize = super::MAX_PATTERN_ATOMS;
        debug_assert!(self.atoms.len() <= WIDTH);
        let mut sets: Vec<[usize; WIDTH]> = Vec::new();
        self.for_each_match(graph, seeds, &mut |mapping| {
            if mapping.iter().any(|&atom| touches(atom)) {
                let mut set = [usize::MAX; WIDTH];
                set[..mapping.len()].copy_from_slice(mapping);
                set[..mapping.len()].sort_unstable();
                sets.push(set);
            }
        });
        sets.sort_unstable();
        sets.dedup();
        sets.len()
    }

    /// The orders the aromatic bonds of `mapping` must have in the Kekulé
    /// structure for the pattern to hold.
    pub(super) fn kekule_constraints(
        &self,
        graph: &Graph,
        mapping: &[usize],
    ) -> Vec<(usize, Order)> {
        let mut constraints = Vec::new();
        for &(earlier, later, test) in self.bonds {
            if let Some(order) = test.kekule_order() {
                let bond = graph
                    .bond_between(mapping[earlier], mapping[later])
                    .expect("matched atoms are bonded");
                if graph.bonds[bond].aromatic {
                    constraints.push((bond, order));
                }
            }
        }
        constraints
    }

    fn extend(&self, graph: &Graph, mapping: &mut Vec<usize>, found: &mut impl FnMut(&[usize])) {
        let next = mapping.len();
        if next == self.atoms.len() {
            if graph.coarse
                || graph
                    .kekule_changes(&self.kekule_constraints(graph, mapping))
                    .is_some()
            {
                found(mapping);
            }
            return;
        }
        let &(anchor, _, anchor_test) = self
            .bonds
            .iter()
            .find(|&&(_, later, _)| later == next)
            .expect("every pattern atom after the first has a bond to an earlier one");
        for &(candidate, bond) in graph.neighbours(mapping[anchor]) {
            if mapping.contains(&candidate)
                || !anchor_test.holds(&graph.bonds[bond])
                || !graph.can_take_double(bond, anchor_test)
                || !self.atoms[next].holds(graph, candidate)
            {
                continue;
            }
            let closes_rings = self
                .bonds
                .iter()
                .filter(|&&(_, later, _)| later == next)
                .skip(1)
                .all(|&(earlier, _, test)| {
                    graph
                        .bond_between(mapping[earlier], candidate)
                        .is_some_and(|bond| test.holds(&graph.bonds[bond]))
                });
            if closes_rings {
                mapping.push(candidate);
                self.extend(graph, mapping, found);
                mapping.pop();
            }
        }
    }
}
