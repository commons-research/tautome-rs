//! Folding explicit hydrogen atoms into the hydrogen counts of their neighbours.

use elements_rs::Element;
use smiles_rs::Smiles;

use crate::rewrite::{Rewrite, other_end};
use crate::stereo::Stereo;

/// `smiles` with the hydrogen atoms RDKit's `RemoveHs` removes folded into
/// their neighbours, keeping stereochemistry.
pub(crate) fn fold(smiles: Smiles) -> Smiles {
    let atom_count = smiles.nodes().len();
    let mut rewrite = Rewrite::new(atom_count);
    for atom in (0..atom_count).filter(|&atom| is_removable(&smiles, atom)) {
        let edge = smiles
            .edges_for_node(atom)
            .next()
            .expect("removable H has one bond");
        rewrite.remove_atom(atom);
        rewrite.add_hydrogens(other_end(edge, atom), 1);
    }
    if rewrite.removes_atoms() {
        rewrite.apply_with_stereo(&smiles, &Stereo::of(&smiles))
    } else {
        smiles
    }
}

fn is_removable(smiles: &Smiles, atom_id: usize) -> bool {
    let atom = &smiles.nodes()[atom_id];
    atom.element() == Some(Element::H)
        && atom.isotope_mass_number().is_none()
        && atom.charge_value() == 0
        && smiles.edge_count_for_node(atom_id) == 1
        && smiles
            .edges_for_node(atom_id)
            .all(|edge| smiles.nodes()[other_end(edge, atom_id)].element() != Some(Element::H))
}
