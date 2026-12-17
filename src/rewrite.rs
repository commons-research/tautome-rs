//! Writes a parsed molecule back to SMILES text with edits, keeping atom order.
//!
//! smiles-rs graphs are immutable, so every step that edits one (folding
//! hydrogens, moving a tautomeric hydrogen) writes the edited graph as text and
//! parses it again. Kept atoms keep their order, so atom ids stay stable across
//! steps apart from the removed atoms.

use core::fmt::Write;
use std::collections::HashMap;

use elements_rs::Element;
use smiles_rs::Smiles;
use smiles_rs::atom::Atom;
use smiles_rs::atom::bracketed::chirality::Chirality;
use smiles_rs::bond::bond_edge::BondEdge;
use smiles_rs::bond::{Bond, BondDescriptor};

use crate::stereo::Stereo;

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

/// Stereochemistry to write: the tetrahedral label of each atom and the
/// direction of each single bond that carries `E`/`Z`.
struct Labels<'a> {
    stereo: &'a Stereo<'a>,
    directions: HashMap<(usize, usize), Bond>,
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

    /// The edited molecule without stereochemistry: written as text, then parsed.
    pub(crate) fn apply(&self, smiles: &Smiles) -> Smiles {
        parse(&self.write(smiles, None))
    }

    /// The edited molecule with the stereochemistry of `stereo`, whose source
    /// has the atom ids of `smiles`.
    pub(crate) fn apply_with_stereo(&self, smiles: &Smiles, stereo: &Stereo) -> Smiles {
        let labels = Labels {
            stereo,
            directions: stereo.directions(&self.removed),
        };
        parse(&self.write(smiles, Some(&labels)))
    }

    /// Writes `smiles` in the original atom order. Bonds between consecutive
    /// kept atoms are chained; all others become ring closures, which SMILES
    /// permits across `.`. A bond is always written from its lower atom id, as
    /// [`Stereo::directions`] expects.
    fn write(&self, smiles: &Smiles, labels: Option<&Labels>) -> String {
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
        let mut closures = Vec::new();
        for (index, &atom) in kept.iter().enumerate() {
            let previous = index
                .checked_sub(1)
                .map(|i| kept[i])
                .filter(|&previous| smiles.edge_for_node_pair((previous, atom)).is_some());
            let next = kept
                .get(index + 1)
                .copied()
                .filter(|&next| smiles.edge_for_node_pair((atom, next)).is_some());
            match previous.and_then(|p| smiles.edge_for_node_pair((p, atom))) {
                Some(edge) => write!(out, "{}", self.descriptor(edge, labels)).unwrap(),
                None if index > 0 => out.push('.'),
                None => {}
            }
            closures.clear();
            closures.extend(smiles.edges_for_node(atom).filter(|&edge| {
                let other = other_end(edge, atom);
                !self.removed[other] && Some(other) != previous && Some(other) != next
            }));
            let chirality = labels.and_then(|labels| {
                let hydrogens = written_hydrogens(smiles, atom, self.hydrogen_delta[atom]);
                let mut order = Vec::with_capacity(4);
                order.extend(previous.map(Some));
                if hydrogens == 1 {
                    order.push(labels.stereo.removed_hydrogen(atom, &self.removed));
                }
                order.extend(closures.iter().map(|&edge| Some(other_end(edge, atom))));
                order.extend(next.map(Some));
                labels.stereo.chirality(atom, &order)
            });
            write_atom(
                &mut out,
                smiles,
                atom,
                self.hydrogen_delta[atom],
                self.dearomatise,
                chirality,
            );

            for &edge in &closures {
                let other = other_end(edge, atom);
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
                    write!(out, "{}%({ring})", self.descriptor(edge, labels)).unwrap();
                }
            }
            free_rings.append(&mut freed);
        }
        out
    }

    fn descriptor(&self, edge: BondEdge, labels: Option<&Labels>) -> BondDescriptor {
        let [a, b] = edge.endpoints();
        let key = (a.min(b), a.max(b));
        if let Some(&bond) = self.bond_orders.get(&key) {
            return BondDescriptor::new(bond);
        }
        if let Some(&direction) = labels.and_then(|labels| labels.directions.get(&key)) {
            return BondDescriptor::new(direction);
        }
        match edge.bond() {
            Bond::Up | Bond::Down => BondDescriptor::new(Bond::Single),
            // A perceived aromatic bond keeps the order of a Kekulé structure.
            _ if edge.descriptor().is_aromatic() => BondDescriptor::aromatic(Bond::Single),
            _ => edge.descriptor(),
        }
    }
}

fn parse(text: &str) -> Smiles {
    text.parse()
        .expect("SMILES written from a valid graph parses")
}

/// The atom at the other end of `edge`.
pub(crate) fn other_end(edge: BondEdge, atom: usize) -> usize {
    let [a, b] = edge.endpoints();
    if a == atom { b } else { a }
}

/// Hydrogens on `atom`, implicit and bracket.
pub(crate) fn hydrogens(smiles: &Smiles, atom: usize) -> u8 {
    if smiles.nodes()[atom].is_bracket_atom() {
        smiles.nodes()[atom].hydrogen_count()
    } else {
        smiles.implicit_hydrogen_count(atom)
    }
}

/// Hydrogens `atom` is written with after a change of `delta`.
fn written_hydrogens(smiles: &Smiles, atom: usize, delta: i8) -> u8 {
    u8::try_from(i16::from(hydrogens(smiles, atom)) + i16::from(delta))
        .expect("an edit never leaves an atom with negative hydrogens")
}

/// Writes one atom with its hydrogen count shifted by `delta`, mirroring
/// RDKit's `RemoveHs`: organic-subset atoms stay unbracketed so the shifted
/// hydrogens become implicit, except aromatic heteroatoms, whose hydrogens must
/// be explicit (`[nH]`), and atoms with a `chirality` label. Bracket atoms add
/// `delta` to their count. `dearomatise` writes aromatic atoms as non-aromatic
/// ones.
fn write_atom(
    out: &mut String,
    smiles: &Smiles,
    atom_id: usize,
    delta: i8,
    dearomatise: bool,
    chirality: Option<Chirality>,
) {
    let atom = &smiles.nodes()[atom_id];
    let aromatic = atom.aromatic() && !dearomatise;
    let aromatic_heteroatom = aromatic && atom.element() != Some(Element::C);
    if chirality.is_none() && atom.is_organic_subset_atom() && (delta == 0 || !aromatic_heteroatom)
    {
        if aromatic == atom.aromatic() {
            write!(out, "{atom}").unwrap();
        } else {
            write!(out, "{}", Atom::new_organic_subset(atom.symbol(), false)).unwrap();
        }
        return;
    }
    let mut builder = Atom::builder()
        .with_symbol(atom.symbol())
        .with_aromatic(aromatic)
        .with_hydrogens(written_hydrogens(smiles, atom_id, delta))
        .with_charge(atom.charge())
        .with_class(atom.class());
    if let Some(isotope) = atom.isotope_mass_number() {
        builder = builder.with_isotope(isotope);
    }
    if let Some(chirality) = chirality {
        builder = builder.with_chirality(chirality);
    }
    write!(out, "{}", builder.build()).unwrap();
}
