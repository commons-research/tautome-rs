//! Writes a parsed molecule back to SMILES text with edits, keeping atom order.
//!
//! smiles-rs graphs are immutable, so every preparation step that edits one
//! (folding hydrogens, moving a tautomeric hydrogen) writes the edited graph as
//! text and parses it again. Heavy atoms keep their positions, so atom ids
//! stay stable across steps.

use core::fmt::Write;
use std::collections::HashMap;

use elements_rs::Element;
use smiles_rs::Smiles;
use smiles_rs::atom::Atom;
use smiles_rs::bond::bond_edge::BondEdge;
use smiles_rs::bond::{Bond, BondDescriptor};

/// Edits applied while writing a molecule.
#[derive(Debug, Clone)]
pub(crate) struct Rewrite {
    /// Atoms left out of the output.
    removed: Vec<bool>,
    /// Change of each atom's total hydrogen count. Unbracketed organic-subset
    /// atoms need no count: every edit conserves valence, so the parser
    /// derives the new implicit hydrogens from the bond orders.
    hydrogen_delta: Vec<i8>,
    /// Bond orders that replace the parsed ones, keyed by `(lower, higher)` atom id.
    bond_orders: HashMap<(usize, usize), Bond>,
    /// Write aromatic atoms as non-aromatic ones; `bond_orders` must then give
    /// the order of every aromatic bond (a Kekulé structure).
    dearomatise: bool,
}

impl Rewrite {
    pub(crate) fn new(atom_count: usize) -> Self {
        Self {
            removed: vec![false; atom_count],
            hydrogen_delta: vec![0; atom_count],
            bond_orders: HashMap::new(),
            dearomatise: false,
        }
    }

    /// Leaves `atom` out of the output.
    pub(crate) fn remove_atom(&mut self, atom: usize) {
        self.removed[atom] = true;
    }

    /// Whether any atom is left out of the output.
    pub(crate) fn removes_atoms(&self) -> bool {
        self.removed.contains(&true)
    }

    /// Leaves out every atom except those of `keep`.
    pub(crate) fn keep_only(&mut self, keep: &[usize]) {
        self.removed.fill(true);
        for &atom in keep {
            self.removed[atom] = false;
        }
    }

    /// Changes the total hydrogen count of `atom` by `delta`.
    pub(crate) fn add_hydrogens(&mut self, atom: usize, delta: i8) {
        self.hydrogen_delta[atom] += delta;
    }

    /// Writes the bond between the atoms `ends`, `(lower, higher)`, with order `bond`.
    pub(crate) fn set_bond(&mut self, ends: (usize, usize), bond: Bond) {
        self.bond_orders.insert(ends, bond);
    }

    /// Writes aromatic atoms as non-aromatic ones; [`Self::set_bond`] must give
    /// the order of every aromatic bond.
    pub(crate) fn write_kekule(&mut self) {
        self.dearomatise = true;
    }

    /// The edited molecule: written as text, then parsed.
    pub(crate) fn apply(&self, smiles: &Smiles) -> Smiles {
        self.write(smiles)
            .parse()
            .expect("SMILES written from a valid graph parses")
    }

    /// Writes `smiles` in the original atom order. Bonds between consecutive
    /// kept atoms are chained; all others become ring closures, which SMILES
    /// permits across `.`.
    fn write(&self, smiles: &Smiles) -> String {
        let atom_count = smiles.nodes().len();
        let kept: Vec<usize> = (0..atom_count)
            .filter(|&atom| !self.removed[atom])
            .collect();
        let mut new_id = vec![usize::MAX; atom_count];
        for (id, &atom) in kept.iter().enumerate() {
            new_id[atom] = id;
        }

        let mut out = String::new();
        let mut ring_of_bond = HashMap::new();
        let mut free_rings: Vec<u32> = Vec::new();
        let mut next_ring = 1;
        let mut freed = Vec::new();
        for (index, &atom) in kept.iter().enumerate() {
            let previous = index.checked_sub(1).map(|i| kept[i]);
            match previous.and_then(|p| smiles.edge_for_node_pair((p, atom))) {
                Some(edge) => write!(out, "{}", self.descriptor(edge)).unwrap(),
                None if index > 0 => out.push('.'),
                None => {}
            }
            write_atom(
                &mut out,
                smiles,
                atom,
                self.hydrogen_delta[atom],
                self.dearomatise,
            );

            for edge in smiles.edges_for_node(atom) {
                let other = other_end(edge, atom);
                if self.removed[other]
                    || Some(other) == previous
                    || kept.get(index + 1) == Some(&other)
                {
                    continue;
                }
                let key = (atom.min(other), atom.max(other));
                if new_id[other] < index {
                    let ring = ring_of_bond
                        .remove(&key)
                        .expect("ring closure opened earlier");
                    write!(out, "%({ring})").unwrap();
                    freed.push(ring);
                } else {
                    let ring = free_rings.pop().unwrap_or_else(|| {
                        next_ring += 1;
                        next_ring - 1
                    });
                    ring_of_bond.insert(key, ring);
                    write!(out, "{}%({ring})", self.descriptor(edge)).unwrap();
                }
            }
            free_rings.append(&mut freed);
        }
        out
    }

    fn descriptor(&self, edge: BondEdge) -> BondDescriptor {
        let [a, b] = edge.endpoints();
        if let Some(&bond) = self.bond_orders.get(&(a.min(b), a.max(b))) {
            return BondDescriptor::new(bond);
        }
        match edge.bond() {
            Bond::Up | Bond::Down => BondDescriptor::new(Bond::Single),
            _ => edge.descriptor(),
        }
    }
}

/// The atom at the other end of `edge`.
pub(crate) fn other_end(edge: BondEdge, atom: usize) -> usize {
    let [a, b] = edge.endpoints();
    if a == atom { b } else { a }
}

/// Writes one atom with its hydrogen count shifted by `delta`, mirroring
/// RDKit's `RemoveHs`: organic-subset atoms stay unbracketed so the shifted
/// hydrogens become implicit, except aromatic heteroatoms, whose hydrogens must
/// be explicit (`[nH]`). Bracket atoms add `delta` to their count; chirality is
/// dropped because neighbour order changes. `dearomatise` writes aromatic atoms
/// as non-aromatic ones.
fn write_atom(out: &mut String, smiles: &Smiles, atom_id: usize, delta: i8, dearomatise: bool) {
    let atom = &smiles.nodes()[atom_id];
    let aromatic = atom.aromatic() && !dearomatise;
    let aromatic_heteroatom = aromatic && atom.element() != Some(Element::C);
    if atom.is_organic_subset_atom() && (delta == 0 || !aromatic_heteroatom) {
        if aromatic == atom.aromatic() {
            write!(out, "{atom}").unwrap();
        } else {
            write!(out, "{}", Atom::new_organic_subset(atom.symbol(), false)).unwrap();
        }
        return;
    }
    let hydrogens = if atom.is_bracket_atom() {
        atom.hydrogen_count()
    } else {
        smiles.implicit_hydrogen_count(atom_id)
    };
    let hydrogens = u8::try_from(i16::from(hydrogens) + i16::from(delta))
        .expect("an edit never leaves an atom with negative hydrogens");
    let mut builder = Atom::builder()
        .with_symbol(atom.symbol())
        .with_aromatic(aromatic)
        .with_hydrogens(hydrogens)
        .with_charge(atom.charge())
        .with_class(atom.class());
    if let Some(isotope) = atom.isotope_mass_number() {
        builder = builder.with_isotope(isotope);
    }
    write!(out, "{}", builder.build()).unwrap();
}
