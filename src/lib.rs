#![doc = include_str!("../README.md")]

mod hydrogens;
mod rewrite;
mod search;
mod stereo;

use smiles_rs::Smiles;

use crate::rewrite::Rewrite;
use crate::stereo::Stereo;

/// Which hydrogens a tautomer shift may move.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Hash)]
pub enum HydrogenShifts {
    /// Every RDKit transform, hydrogens on carbon included: keto and enol, imine and enamine.
    #[default]
    All,
    /// Only hydrogens that move from one N, O, S, Se or Te atom to another, so carbon keeps its hydrogens and stereocentres.
    BetweenHeteroatoms,
}

/// The canonical tautomer of `smiles`, written in its perceived aromatic form.
///
/// Explicit hydrogen atoms are folded into their neighbours first. Every other
/// atom keeps its order, so atom ids of the result index the input's atoms with
/// the folded hydrogens left out. Stereochemistry is kept except on the atoms
/// and double bonds the chosen tautomer changes. `shifts` limits which
/// hydrogens may move.
///
/// ```
/// use smiles_rs::Smiles;
/// use tautome_rs::HydrogenShifts;
///
/// let imidic_acid: Smiles = "C[C@H](N)C(O)=NC".parse()?;
/// let amide: Smiles = "C[C@H](N)C(=O)NC".parse()?;
/// assert_eq!(
///     tautome_rs::canonical(imidic_acid, HydrogenShifts::BetweenHeteroatoms).canonicalize().render(),
///     amide.canonicalize().render(),
/// );
/// # Ok::<(), smiles_rs::SmilesErrorWithSpan>(())
/// ```
#[must_use]
pub fn canonical(smiles: Smiles, shifts: HydrogenShifts) -> Smiles {
    let folded = hydrogens::fold(smiles);
    let flat = Rewrite::new(folded.nodes().len()).apply(&folded);
    let Some(tautomer) = search::canonical(&flat, shifts) else {
        return aromatic(folded);
    };
    let tautomer = aromatic(fixed_point(tautomer, shifts));
    let source = aromatic(folded);
    Rewrite::new(tautomer.nodes().len())
        .apply_with_stereo(&tautomer, &Stereo::kept_in(&source, &tautomer))
}

/// `smiles` with the explicit hydrogen atoms RDKit's `RemoveHs` removes folded into their neighbours.
///
/// This is the first step of [`canonical`], for callers that keep the tautomer as written.
/// Atom ids index the input's atoms with the folded hydrogens left out, and stereochemistry is kept.
///
/// ```
/// use smiles_rs::Smiles;
///
/// let explicit: Smiles = "[H][C@@](C)(O)CC".parse()?;
/// let folded: Smiles = "C[C@H](O)CC".parse()?;
/// assert_eq!(
///     tautome_rs::fold_hydrogens(explicit).canonicalize().render(),
///     folded.canonicalize().render(),
/// );
/// # Ok::<(), smiles_rs::SmilesErrorWithSpan>(())
/// ```
#[must_use]
pub fn fold_hydrogens(smiles: Smiles) -> Smiles {
    hydrogens::fold(smiles)
}

/// The tautomer repeated searches from `tautomer` keep, as a capped search can move what it returned.
///
/// A cycle of tautomers resolves to its member with the smallest canonical text.
fn fixed_point(tautomer: Smiles, shifts: HydrogenShifts) -> Smiles {
    let mut visited = vec![(tautomer.canonicalize().render(), tautomer)];
    loop {
        let (_, last) = visited
            .last()
            .expect("visited starts with the first tautomer");
        let Some(next) = search::canonical(last, shifts) else {
            break;
        };
        let text = next.canonicalize().render();
        if let Some(start) = visited.iter().position(|(seen, _)| *seen == text) {
            visited.drain(..start);
            visited.sort_unstable_by(|(left, _), (right, _)| left.cmp(right));
            visited.truncate(1);
            break;
        }
        visited.push((text, next));
    }
    let (_, tautomer) = visited.pop().expect("one tautomer is left");
    tautomer
}

/// `smiles` with the aromaticity smiles-rs perceives under RDKit's default
/// model, or as written when the written aromatic atoms contradict it.
fn aromatic(smiles: Smiles) -> Smiles {
    match smiles.perceive_aromaticity() {
        Ok(perception) => perception.into_aromaticized(),
        Err(_) => smiles,
    }
}
