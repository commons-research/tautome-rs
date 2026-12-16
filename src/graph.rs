//! The editable molecule the tautomer search works on.
//!
//! smiles-rs graphs are immutable, so the search keeps its own copy of the
//! parts a tautomer shift changes (hydrogen counts, bond orders) next to the
//! parts it only reads (elements, charges, aromaticity, rings).

use elements_rs::Element;
use smiles_rs::Smiles;
use smiles_rs::bond::Bond;
use smiles_rs::prelude::{AromaticityPolicy, KekulizationMode};

use crate::rewrite::other_end;

/// Bond order; aromatic bonds hold the order of a Kekulé structure.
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

const fn order_of(bond: Bond) -> Order {
    match bond {
        Bond::Double => Order::Double,
        Bond::Triple | Bond::Quadruple => Order::Triple,
        Bond::Single | Bond::Up | Bond::Down => Order::Single,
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
    /// Size of the smallest ring of the symmetrised SSSR through the atom; 0 outside rings.
    pub(super) ring_size: u8,
}

#[derive(Debug, Clone)]
pub(super) struct BondData {
    /// Kekulé order once [`Graph::perceive`] has run; as parsed before.
    pub(super) order: Order,
    pub(super) aromatic: bool,
    pub(super) in_ring: bool,
    /// Before perception only: a conjugated bond that some Kekulé structure
    /// of the molecule may give either order.
    pub(super) loose: bool,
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
    /// Aromaticity, rings and Kekulé orders are not perceived yet, so tests that
    /// depend on them hold, to find every site that perception could leave.
    pub(super) coarse: bool,
}

impl Graph {
    /// Reads `smiles`. The graph is [coarse](Self::coarse) until [`Self::perceive`].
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
                ring_size: 0,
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
                        order: order_of(edge.bond()),
                        aromatic: edge.descriptor().is_aromatic(),
                        in_ring: false,
                        loose: false,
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
        let mut graph = Self {
            atoms,
            bonds,
            ends,
            offsets,
            adjacent,
            rings: Vec::new(),
            coarse: true,
        };
        graph.mark_loose_bonds();
        graph
    }

    /// A bond between two atoms that each have a double or aromatic bond can be
    /// single in one Kekulé structure and double in another.
    fn mark_loose_bonds(&mut self) {
        let pi: Vec<bool> = (0..self.atom_count())
            .map(|atom| {
                self.neighbours(atom).iter().any(|&(_, bond)| {
                    self.bonds[bond].aromatic || self.bonds[bond].order != Order::Single
                })
            })
            .collect();
        for bond in 0..self.bonds.len() {
            let (a, b) = self.ends[bond];
            self.bonds[bond].loose = self.bonds[bond].aromatic || (pi[a] && pi[b]);
        }
    }

    /// Replaces aromaticity by RDKit's default model, as smarts-rs does when it
    /// prepares a target, gives aromatic bonds the orders of a Kekulé structure
    /// that depends only on the molecule, and records rings. Fails when the
    /// aromatic system has no Kekulé structure.
    pub(super) fn perceive(&mut self, smiles: &Smiles) -> Result<(), ()> {
        let perception = smiles
            .perceive_aromaticity_for(AromaticityPolicy::RdkitDefault)
            .map_err(|_| ())?;
        let kekule = perception
            .aromaticized()
            .kekulize_with(KekulizationMode::Standalone)
            .map_err(|_| ())?;
        let assignment = perception.assignment();
        self.coarse = false;
        for atom in 0..self.atom_count() {
            self.atoms[atom].aromatic = assignment.atom_ids().binary_search(&atom).is_ok();
        }
        for bond in 0..self.bonds.len() {
            let (a, b) = self.ends[bond];
            let aromatic = assignment.bond_edges().binary_search(&[a, b]).is_ok();
            self.bonds[bond].aromatic = aromatic;
            self.bonds[bond].loose = false;
            let edge = kekule
                .edge_for_node_pair((a, b))
                .expect("kekulisation keeps bonds");
            self.bonds[bond].order = order_of(edge.bond());
        }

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
        for ring in &self.rings {
            let size = u8::try_from(ring.atoms.len()).unwrap_or(u8::MAX);
            for &atom in &ring.atoms {
                let data = &mut self.atoms[atom];
                data.ring_size = if data.ring_size == 0 {
                    size
                } else {
                    data.ring_size.min(size)
                };
            }
        }
        Ok(())
    }

    /// The bond orders to change so that the aromatic bonds of `constraints`,
    /// `(bond, order)` pairs, get their orders in a Kekulé structure of their
    /// aromatic system; `None` when no structure does. Empty when the current
    /// one already does.
    pub(super) fn kekule_changes(
        &self,
        constraints: &[(usize, Order)],
    ) -> Option<Vec<(usize, Order)>> {
        /// Steps of the search for a structure before it gives up.
        const BUDGET: usize = 20_000;
        if constraints
            .iter()
            .all(|&(bond, order)| self.bonds[bond].order == order)
        {
            return Some(Vec::new());
        }
        // The aromatic systems the constraints touch.
        let mut system = vec![false; self.atom_count()];
        let mut stack: Vec<usize> = Vec::new();
        for &(bond, _) in constraints {
            let (a, b) = self.ends[bond];
            for atom in [a, b] {
                if !system[atom] {
                    system[atom] = true;
                    stack.push(atom);
                }
            }
        }
        let mut atoms = Vec::new();
        while let Some(atom) = stack.pop() {
            atoms.push(atom);
            for &(other, bond) in self.neighbours(atom) {
                if self.bonds[bond].aromatic && !system[other] {
                    system[other] = true;
                    stack.push(other);
                }
            }
        }
        atoms.sort_unstable();
        // Atoms that take a double bond to another atom of the system.
        let mut open: Vec<bool> = vec![false; self.atom_count()];
        for &atom in &atoms {
            open[atom] = self.has_aromatic_double(atom);
        }
        let mut doubles: Vec<usize> = Vec::new();
        let mut single: Vec<usize> = Vec::new();
        for &(bond, order) in constraints {
            let (a, b) = self.ends[bond];
            if order == Order::Single {
                single.push(bond);
            } else if open[a] && open[b] {
                open[a] = false;
                open[b] = false;
                doubles.push(bond);
            } else {
                return None;
            }
        }
        let mut budget = BUDGET;
        if !self.pair_up(&atoms, &mut open, &single, &mut doubles, &mut budget) {
            return None;
        }
        let mut changes = Vec::new();
        for &atom in &atoms {
            for &(other, bond) in self.neighbours(atom) {
                if other > atom && self.bonds[bond].aromatic && system[other] {
                    let order = if doubles.contains(&bond) {
                        Order::Double
                    } else {
                        Order::Single
                    };
                    if order != self.bonds[bond].order {
                        changes.push((bond, order));
                    }
                }
            }
        }
        Some(changes)
    }

    /// Gives every `open` atom a double bond to another one, over aromatic
    /// bonds other than `single`; the bonds chosen are added to `doubles`.
    fn pair_up(
        &self,
        atoms: &[usize],
        open: &mut [bool],
        single: &[usize],
        doubles: &mut Vec<usize>,
        budget: &mut usize,
    ) -> bool {
        let Some(&atom) = atoms.iter().find(|&&atom| open[atom]) else {
            return true;
        };
        if *budget == 0 {
            return false;
        }
        *budget -= 1;
        open[atom] = false;
        for &(other, bond) in self.neighbours(atom) {
            if open[other] && self.bonds[bond].aromatic && !single.contains(&bond) {
                open[other] = false;
                doubles.push(bond);
                if self.pair_up(atoms, open, single, doubles, budget) {
                    return true;
                }
                doubles.pop();
                open[other] = true;
            }
        }
        open[atom] = true;
        false
    }

    /// Whether `bond` can satisfy `test`: an aromatic bond that has to be double
    /// joins atoms that take a double bond in some Kekulé structure. A cheap
    /// necessary condition that prunes matches before [`Self::kekule_changes`].
    pub(super) fn can_take_double(&self, bond: usize, test: super::pattern::BondTest) -> bool {
        if self.coarse || !self.bonds[bond].aromatic || !test.requires_double() {
            return true;
        }
        let (a, b) = self.ends[bond];
        self.has_aromatic_double(a) && self.has_aromatic_double(b)
    }

    /// Whether `atom` has an aromatic bond of order double in the current Kekulé structure.
    fn has_aromatic_double(&self, atom: usize) -> bool {
        self.neighbours(atom)
            .iter()
            .any(|&(_, bond)| self.bonds[bond].aromatic && self.bonds[bond].order == Order::Double)
    }

    /// Sets the aromatic flags of `atoms` and `bonds` from `assignment`, whose
    /// atom ids are positions in `kept`, the sorted atoms of the graph that
    /// were perceived.
    pub(super) fn set_aromaticity(
        &mut self,
        atoms: &[usize],
        bonds: &[usize],
        kept: &[usize],
        assignment: &smiles_rs::prelude::AromaticityAssignment,
    ) {
        let position = |atom: usize| kept.binary_search(&atom).expect("perceived atoms are kept");
        for &atom in atoms {
            self.atoms[atom].aromatic =
                assignment.atom_ids().binary_search(&position(atom)).is_ok();
        }
        for &bond in bonds {
            let (a, b) = self.ends[bond];
            self.bonds[bond].aromatic = assignment
                .bond_edges()
                .binary_search(&[position(a), position(b)])
                .is_ok();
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

    /// Whether `atom` is an uncharged carbon with only single bonds, none of
    /// them aromatic: no ring through it is aromatic.
    pub(super) fn is_saturated_carbon(&self, atom: usize) -> bool {
        self.atoms[atom].element == Some(Element::C)
            && self.atoms[atom].charge == 0
            && self.neighbours(atom).iter().all(|&(_, bond)| {
                self.bonds[bond].order == Order::Single && !self.bonds[bond].aromatic
            })
    }
}
