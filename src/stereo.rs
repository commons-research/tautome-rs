//! Stereochemistry carried from a molecule into a rewritten form of it.

use std::collections::HashMap;

use elements_rs::Element;
use smiles_rs::Smiles;
use smiles_rs::atom::bracketed::chirality::Chirality;
use smiles_rs::bond::Bond;
use smiles_rs::prelude::DoubleBondStereoConfig;

use crate::rewrite::{hydrogens, other_end};

/// A double bond with `E`/`Z` in the source.
#[derive(Debug, Clone, Copy)]
struct DoubleBond {
    ends: (usize, usize),
    /// Reference neighbour of each end, in the order of `ends`.
    references: (usize, usize),
    /// Whether the references lie on opposite sides (`E`).
    opposite: bool,
}

/// The stereochemistry of a source molecule to write into a rewrite of it,
/// whose atoms have the source's ids.
#[derive(Debug)]
pub(crate) struct Stereo<'a> {
    source: &'a Smiles,
    /// Atoms whose tetrahedral label is written.
    centres: Vec<bool>,
    double_bonds: Vec<DoubleBond>,
}

impl<'a> Stereo<'a> {
    /// Every tetrahedral and `E`/`Z` label of `source`.
    pub(crate) fn of(source: &'a Smiles) -> Self {
        let centres = source
            .nodes()
            .iter()
            .map(|atom| {
                matches!(
                    atom.chirality(),
                    Some(Chirality::At | Chirality::AtAt | Chirality::TH(1 | 2))
                )
            })
            .collect();
        let double_bonds = (0..source.nodes().len())
            .flat_map(|atom| source.edges_for_node(atom).map(move |edge| (atom, edge)))
            .filter(|&(atom, edge)| edge.bond() == Bond::Double && atom < other_end(edge, atom))
            .filter_map(|(atom, edge)| {
                let ends = (atom, other_end(edge, atom));
                let config = source.double_bond_stereo_config(ends.0, ends.1)?;
                Some(DoubleBond {
                    ends,
                    references: source.double_bond_stereo_atoms(ends.0, ends.1)?,
                    opposite: config == DoubleBondStereoConfig::E,
                })
            })
            .collect();
        Self {
            source,
            centres,
            double_bonds,
        }
    }

    /// The labels of `source` that survive in `result`, a tautomer with the same atom ids.
    ///
    /// A centre loses its label when it gains a multiple bond, changes aromaticity or changes its
    /// hydrogen count. A double bond loses it when it, its ends or its reference bonds change, or
    /// when one of its atoms is in a new double bond between atoms with other neighbours.
    pub(crate) fn kept_in(source: &'a Smiles, result: &Smiles) -> Self {
        let mut stereo = Self::of(source);
        let atoms = 0..source.nodes().len();
        let rehydrogenated: Vec<bool> = atoms
            .clone()
            .map(|atom| {
                hydrogens(source, atom) != hydrogens(result, atom)
                    || source.nodes()[atom].aromatic() != result.nodes()[atom].aromatic()
            })
            .collect();
        for (atom, centre) in stereo.centres.iter_mut().enumerate() {
            *centre &= !rehydrogenated[atom] && (multiple(source, atom) || !multiple(result, atom));
        }
        // A new double bond next to a kept one would read its directions as E/Z of its own.
        let mut in_new_double_bond = vec![false; source.nodes().len()];
        for atom in atoms {
            for edge in result.edges_for_node(atom) {
                let other = other_end(edge, atom);
                let was = source
                    .edge_for_node_pair((atom, other))
                    .map(smiles_rs::bond::bond_edge::BondEdge::bond);
                if edge.bond() == Bond::Double
                    && !edge.descriptor().is_aromatic()
                    && was != Some(Bond::Double)
                    && result.edge_count_for_node(atom) > 1
                    && result.edge_count_for_node(other) > 1
                {
                    in_new_double_bond[atom] = true;
                }
            }
        }
        let single = |a: usize, b: usize| {
            result.edge_for_node_pair((a, b)).is_some_and(|edge| {
                !edge.descriptor().is_aromatic()
                    && matches!(edge.bond(), Bond::Single | Bond::Up | Bond::Down)
            })
        };
        stereo.double_bonds.retain(|double| {
            let (a, b) = double.ends;
            let (reference_a, reference_b) = double.references;
            !rehydrogenated[a]
                && !rehydrogenated[b]
                && result.edge_for_node_pair((a, b)).is_some_and(|edge| {
                    edge.bond() == Bond::Double && !edge.descriptor().is_aromatic()
                })
                && single(a, reference_a)
                && single(b, reference_b)
                && [a, b, reference_a, reference_b]
                    .into_iter()
                    .all(|atom| !in_new_double_bond[atom])
        });
        stereo
    }

    /// The source atom written as the hydrogen of `atom`: a removed hydrogen
    /// neighbour, or `None` for a bracket hydrogen.
    pub(crate) fn removed_hydrogen(&self, atom: usize, removed: &[bool]) -> Option<usize> {
        self.source
            .edges_for_node(atom)
            .map(|edge| other_end(edge, atom))
            .find(|&other| {
                removed[other] && self.source.nodes()[other].element() == Some(Element::H)
            })
    }

    /// The label that keeps the source orientation of `atom` with its neighbours written in `order`.
    pub(crate) fn chirality(&self, atom: usize, order: &[Option<usize>]) -> Option<Chirality> {
        if !self.centres[atom] {
            return None;
        }
        let order: [Option<usize>; 4] = order.try_into().ok()?;
        self.source
            .tetrahedral_neighbors_anticlockwise(atom, order)
            .map(|anticlockwise| {
                if anticlockwise {
                    Chirality::At
                } else {
                    Chirality::AtAt
                }
            })
    }

    /// Directions of the single bonds that carry the kept `E`/`Z` labels, keyed by `(lower, higher)` atom id.
    ///
    /// Every bond must be written from its lower atom id, where `x / y` puts `y` above `x`.
    pub(crate) fn directions(&self, removed: &[bool]) -> HashMap<(usize, usize), Bond> {
        let mut sets = ParitySets::default();
        for double in &self.double_bonds {
            let (a, b) = double.ends;
            let (Some((reference_a, flip_a)), Some((reference_b, flip_b))) = (
                self.reference(a, b, double.references.0, removed),
                self.reference(b, a, double.references.1, removed),
            ) else {
                continue;
            };
            // Neighbour p lies above end a when the bond reads `a / p` or `p \ a`,
            // so its side is the bond's direction flipped when p is written first.
            let parity = double.opposite ^ flip_a ^ flip_b ^ (reference_a < a) ^ (reference_b < b);
            sets.join(key(a, reference_a), key(b, reference_b), parity);
        }
        sets.solve()
            .into_iter()
            .map(|(bond, up)| (bond, if up { Bond::Up } else { Bond::Down }))
            .collect()
    }

    /// The written reference of `end`, and whether it lies opposite the source reference it replaces.
    fn reference(
        &self,
        end: usize,
        other: usize,
        reference: usize,
        removed: &[bool],
    ) -> Option<(usize, bool)> {
        if !removed[reference] {
            return Some((reference, false));
        }
        self.source
            .edges_for_node(end)
            .map(|edge| other_end(edge, end))
            .find(|&neighbour| neighbour != other && neighbour != reference && !removed[neighbour])
            .map(|neighbour| (neighbour, true))
    }
}

fn key(a: usize, b: usize) -> (usize, usize) {
    (a.min(b), a.max(b))
}

/// Whether `atom` is aromatic or has a double or triple bond.
fn multiple(smiles: &Smiles, atom: usize) -> bool {
    smiles.nodes()[atom].aromatic()
        || smiles
            .edges_for_node(atom)
            .any(|edge| matches!(edge.bond(), Bond::Double | Bond::Triple))
}

/// Union-find over bonds, each holding its direction relative to its set's root.
#[derive(Default)]
struct ParitySets {
    index: HashMap<(usize, usize), usize>,
    bonds: Vec<(usize, usize)>,
    parent: Vec<usize>,
    /// Whether a bond's direction differs from its parent's.
    parity: Vec<bool>,
}

impl ParitySets {
    fn node(&mut self, bond: (usize, usize)) -> usize {
        *self.index.entry(bond).or_insert_with(|| {
            self.bonds.push(bond);
            self.parent.push(self.parent.len());
            self.parity.push(false);
            self.parent.len() - 1
        })
    }

    /// Root of `node` and whether `node` differs from it.
    fn root(&mut self, node: usize) -> (usize, bool) {
        let parent = self.parent[node];
        if parent == node {
            return (node, false);
        }
        let (root, parent_parity) = self.root(parent);
        self.parent[node] = root;
        self.parity[node] ^= parent_parity;
        (root, self.parity[node])
    }

    /// Records that the directions of `first` and `second` differ exactly when
    /// `differ`.
    fn join(&mut self, first: (usize, usize), second: (usize, usize), differ: bool) {
        let first = self.node(first);
        let second = self.node(second);
        let (first_root, first_parity) = self.root(first);
        let (second_root, second_parity) = self.root(second);
        if first_root == second_root {
            assert_eq!(
                first_parity ^ second_parity,
                differ,
                "the E/Z labels of a parsed molecule are consistent"
            );
            return;
        }
        self.parent[second_root] = first_root;
        self.parity[second_root] = first_parity ^ second_parity ^ differ;
    }

    /// The direction of every bond, `true` for `/`, with each set's root `/`.
    fn solve(mut self) -> Vec<((usize, usize), bool)> {
        (0..self.bonds.len())
            .map(|node| {
                let (_, parity) = self.root(node);
                (self.bonds[node], !parity)
            })
            .collect()
    }
}
