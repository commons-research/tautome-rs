//! The editable molecule the tautomer search works on.
//!
//! smiles-rs graphs are immutable, so the search keeps its own copy of the
//! parts a tautomer shift changes (hydrogen counts, bond orders) next to the
//! parts it only reads (elements, charges, aromaticity, rings).

use elements_rs::Element;
use smiles_rs::Smiles;
use smiles_rs::bond::Bond;
use smiles_rs::prelude::{AromaticityAssignment, AromaticityPolicy};

use crate::rewrite::other_end;

/// Bond order as parsed; aromatic bonds keep the order written in the input.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub(super) enum Order {
    Single,
    Double,
    Triple,
}

impl Order {
    pub(super) const fn bond(self) -> Bond {
        match self {
            Self::Single => Bond::Single,
            Self::Double => Bond::Double,
            Self::Triple => Bond::Triple,
        }
    }

    /// The order a shift toggles to; orders other than single and double stay.
    pub(super) const fn toggled(self) -> Self {
        match self {
            Self::Single => Self::Double,
            Self::Double => Self::Single,
            Self::Triple => Self::Triple,
        }
    }
}

#[derive(Debug, Clone)]
pub(super) struct AtomData {
    pub(super) element: Option<Element>,
    pub(super) charge: i8,
    /// Total hydrogens, implicit and explicit.
    pub(super) hydrogens: u8,
    pub(super) aromatic: bool,
    pub(super) in_ring: bool,
}

#[derive(Debug, Clone)]
pub(super) struct BondData {
    pub(super) order: Order,
    pub(super) aromatic: bool,
    pub(super) in_ring: bool,
}

/// One ring of the symmetrised SSSR.
#[derive(Debug, Clone)]
pub(super) struct Ring {
    pub(super) atoms: Vec<usize>,
    pub(super) bonds: Vec<usize>,
}

#[derive(Debug, Clone)]
pub(super) struct Graph {
    pub(super) atoms: Vec<AtomData>,
    pub(super) bonds: Vec<BondData>,
    /// Bond endpoints, `(lower, higher)`.
    ends: Vec<(usize, usize)>,
    /// CSR adjacency: `(neighbour, bond)` pairs of atom `a` are
    /// `adjacent[offsets[a]..offsets[a + 1]]`.
    offsets: Vec<usize>,
    adjacent: Vec<(usize, usize)>,
    pub(super) rings: Vec<Ring>,
}

impl Graph {
    /// Reads `smiles`. Aromaticity is taken as written until [`Self::perceive`]
    /// replaces it; ring information is empty until then.
    pub(super) fn new(smiles: &Smiles) -> Self {
        let atom_count = smiles.nodes().len();
        let atoms = smiles
            .nodes()
            .iter()
            .enumerate()
            .map(|(id, atom)| AtomData {
                element: atom.element(),
                charge: atom.charge_value(),
                hydrogens: if atom.is_bracket_atom() {
                    atom.hydrogen_count()
                } else {
                    smiles.implicit_hydrogen_count(id)
                },
                aromatic: atom.aromatic(),
                in_ring: false,
            })
            .collect();
        let mut bonds = Vec::new();
        let mut ends = Vec::new();
        let mut offsets = Vec::with_capacity(atom_count + 1);
        let mut adjacent = Vec::new();
        for atom in 0..atom_count {
            offsets.push(adjacent.len());
            for edge in smiles.edges_for_node(atom) {
                let other = other_end(edge, atom);
                let bond = if other > atom {
                    bonds.push(BondData {
                        order: match edge.bond() {
                            Bond::Double => Order::Double,
                            Bond::Triple | Bond::Quadruple => Order::Triple,
                            Bond::Single | Bond::Up | Bond::Down => Order::Single,
                        },
                        aromatic: edge.descriptor().is_aromatic(),
                        in_ring: false,
                    });
                    ends.push((atom, other));
                    bonds.len() - 1
                } else {
                    adjacent[offsets[other]..offsets[other + 1]]
                        .iter()
                        .find_map(|&(neighbour, bond)| (neighbour == atom).then_some(bond))
                        .expect("bonds are symmetric")
                };
                adjacent.push((other, bond));
            }
        }
        offsets.push(adjacent.len());
        Self {
            atoms,
            bonds,
            ends,
            offsets,
            adjacent,
            rings: Vec::new(),
        }
    }

    /// Replaces aromaticity by RDKit's default model, as smarts-rs does when
    /// it prepares a target, and records rings.
    pub(super) fn perceive(&mut self, smiles: &Smiles) {
        for atom in &mut self.atoms {
            atom.aromatic = false;
            atom.in_ring = false;
        }
        for bond in &mut self.bonds {
            bond.aromatic = false;
            bond.in_ring = false;
        }
        self.mark_aromatic(&smiles.aromaticity_assignment_for(AromaticityPolicy::RdkitDefault));

        let membership = smiles.ring_membership();
        for &atom in membership.atom_ids() {
            self.atoms[atom].in_ring = true;
        }
        for &[a, b] in membership.bond_edges() {
            let bond = self.bond_between(a, b).expect("ring bonds are bonds");
            self.bonds[bond].in_ring = true;
        }
        self.rings = smiles
            .symm_sssr_result()
            .cycles()
            .iter()
            .map(|atoms| {
                let mut bonds = Vec::new();
                for &atom in atoms {
                    for &(other, bond) in self.neighbours(atom) {
                        if other > atom && atoms.contains(&other) {
                            bonds.push(bond);
                        }
                    }
                }
                bonds.sort_unstable();
                Ring {
                    atoms: atoms.clone(),
                    bonds,
                }
            })
            .collect();
    }

    /// Flags the atoms and bonds of `assignment` aromatic, keeping flags already set.
    pub(super) fn mark_aromatic(&mut self, assignment: &AromaticityAssignment) {
        for &atom in assignment.atom_ids() {
            self.atoms[atom].aromatic = true;
        }
        for &[a, b] in assignment.bond_edges() {
            let bond = self.bond_between(a, b).expect("aromatic bonds are bonds");
            self.bonds[bond].aromatic = true;
        }
    }

    /// Aromatic flags of all atoms and bonds, to restore with [`Self::restore_aromaticity`].
    pub(super) fn aromaticity(&self) -> (Vec<bool>, Vec<bool>) {
        (
            self.atoms.iter().map(|atom| atom.aromatic).collect(),
            self.bonds.iter().map(|bond| bond.aromatic).collect(),
        )
    }

    pub(super) fn restore_aromaticity(&mut self, (atoms, bonds): (Vec<bool>, Vec<bool>)) {
        for (atom, aromatic) in self.atoms.iter_mut().zip(atoms) {
            atom.aromatic = aromatic;
        }
        for (bond, aromatic) in self.bonds.iter_mut().zip(bonds) {
            bond.aromatic = aromatic;
        }
    }

    pub(super) fn atom_count(&self) -> usize {
        self.atoms.len()
    }

    /// `(neighbour, bond)` pairs of `atom`.
    pub(super) fn neighbours(&self, atom: usize) -> &[(usize, usize)] {
        &self.adjacent[self.offsets[atom]..self.offsets[atom + 1]]
    }

    pub(super) fn degree(&self, atom: usize) -> usize {
        self.offsets[atom + 1] - self.offsets[atom]
    }

    pub(super) fn bond_between(&self, a: usize, b: usize) -> Option<usize> {
        self.neighbours(a)
            .iter()
            .find_map(|&(neighbour, bond)| (neighbour == b).then_some(bond))
    }

    /// Endpoints of `bond`, `(lower, higher)`.
    pub(super) fn ends(&self, bond: usize) -> (usize, usize) {
        self.ends[bond]
    }

    /// Whether `atom` has only single bonds, none of them aromatic.
    pub(super) fn only_single_bonds(&self, atom: usize) -> bool {
        self.neighbours(atom)
            .iter()
            .all(|&(_, bond)| self.bonds[bond].order == Order::Single && !self.bonds[bond].aromatic)
    }
}
