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
    /// `z{min-max}`: the number of neighbours that are neither carbon nor hydrogen.
    HeteroNeighbours(u8, u8),
    /// `R{min-max}`: the number of rings of the symmetrised SSSR through the atom.
    RingCount(u8, u8),
    /// `$(*-a)`: has an aromatic neighbour across a single, non-aromatic bond.
    AromaticSubstituent,
    Not(&'static Self),
    /// `&` / `;`.
    And(&'static [Self]),
    /// `,`.
    Or(&'static [Self]),
}

impl Test {
    fn holds(&self, graph: &Graph, atom: usize) -> bool {
        let data = &graph.atoms[atom];
        match self {
            Self::Element(element) => data.element == Some(*element),
            Self::Charge(charge) => data.charge == *charge,
            Self::Hydrogens(hydrogens) => data.hydrogens == *hydrogens,
            Self::Connections(connections) => {
                graph.degree(atom) + usize::from(data.hydrogens) == usize::from(*connections)
            }
            Self::Aromatic => data.aromatic,
            Self::Ring => data.in_ring,
            Self::HeteroNeighbours(min, max) => {
                let count = graph
                    .neighbours(atom)
                    .iter()
                    .filter(|&&(other, _)| graph.atoms[other].element != Some(Element::C))
                    .count();
                (usize::from(*min)..=usize::from(*max)).contains(&count)
            }
            Self::RingCount(min, max) => {
                let count = graph
                    .rings
                    .iter()
                    .filter(|ring| ring.atoms.contains(&atom))
                    .count();
                (usize::from(*min)..=usize::from(*max)).contains(&count)
            }
            Self::AromaticSubstituent => graph.neighbours(atom).iter().any(|&(other, bond)| {
                let bond = &graph.bonds[bond];
                graph.atoms[other].aromatic && bond.order == Order::Single && !bond.aromatic
            }),
            Self::Not(test) => !test.holds(graph, atom),
            Self::And(tests) => tests.iter().all(|test| test.holds(graph, atom)),
            Self::Or(tests) => tests.iter().any(|test| test.holds(graph, atom)),
        }
    }
}

/// A bond primitive. Explicit `-` and `=` do not match aromatic bonds, as in
/// SMARTS on a molecule that keeps its aromatic bonds.
#[derive(Debug, Clone, Copy)]
pub(super) enum BondTest {
    /// `-`
    Single,
    /// `=`
    Double,
    /// No bond symbol: single or aromatic.
    SingleOrAromatic,
    /// `=,:`
    DoubleOrAromatic,
    /// `=!@`
    DoubleAcyclic,
}

impl BondTest {
    const fn holds(self, bond: &BondData) -> bool {
        let single = matches!(bond.order, Order::Single) && !bond.aromatic;
        let double = matches!(bond.order, Order::Double) && !bond.aromatic;
        match self {
            Self::Single => single,
            Self::Double => double,
            Self::SingleOrAromatic => single || bond.aromatic,
            Self::DoubleOrAromatic => double || bond.aromatic,
            Self::DoubleAcyclic => double && !bond.in_ring,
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

    fn extend(&self, graph: &Graph, mapping: &mut Vec<usize>, found: &mut impl FnMut(&[usize])) {
        let next = mapping.len();
        if next == self.atoms.len() {
            found(mapping);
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
