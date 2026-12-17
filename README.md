# tautome-rs

[![Rust CI](https://github.com/commons-research/tautome-rs/actions/workflows/rust.yml/badge.svg)](https://github.com/commons-research/tautome-rs/actions/workflows/rust.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](https://github.com/commons-research/tautome-rs/blob/main/LICENSE)

Chooses one tautomer for a molecule, so that a peptide written with imidic acids and the same peptide written with amides become the same molecule before anything reads them.

```rust
use smiles_rs::Smiles;
use tautome_rs::HydrogenShifts;

let imidic_acid: Smiles = "CC(C)C[C@H]1C(=O)N2CCC[C@H]2C(O)=N1".parse()?;
let canonical = tautome_rs::canonical(imidic_acid, HydrogenShifts::All);

let amide: Smiles = "CC(C)C[C@H]1C(=O)N2CCC[C@H]2C(=O)N1".parse()?;
assert_eq!(canonical.canonicalize().render(), amide.canonicalize().render());
# Ok::<(), smiles_rs::SmilesErrorWithSpan>(())
```

## The rule

The tautomer is chosen as RDKit's `TautomerEnumerator` chooses it. Tautomers are enumerated with RDKit's transform rules (1,3 heteroatom shifts such as amide and imidic acid, lactam and lactim, keto and enol, imine and enamine, and 1,5 to 1,11 shifts through conjugated and aromatic systems), scored by aromatic rings, carbonyls and penalties for unusual forms, and the highest score wins, ties broken by canonical SMILES. Charge and protonation states are not tautomers and stay as written.

A molecule is split into regions of atoms that exchange hydrogens, and each region is enumerated on its own, capped at 1,000 tautomers and 1,000 transforms. Amide and imidic acid shifts are settled first, so a peptide reaches one tautomer whichever form it is written in. A region that reaches the caps is improved by a beam search of 64 states over at most 100,000 shifts. Every step is deterministic.

`HydrogenShifts::All` applies every rule. `HydrogenShifts::BetweenHeteroatoms` applies only the shifts whose hydrogen leaves and lands on N, O, S, Se or Te (amide and imidic acid, lactam and lactim, azole NH, hydroxypyridine and pyridone), for programs that treat a hydrogen moving on or off carbon as an isomerisation. RDKit's carbon shifts turn an open-chain aldose into a ketose and remove the label of a stereocentre whose hydrogen moves.

The result is written in the aromatic form smiles-rs perceives under RDKit's default model, so one tautomer has one spelling.

## Atom ids and stereochemistry

Explicit hydrogen atoms are folded into their neighbours before the search, as RDKit's `RemoveHs` does. Every other atom keeps its position, so an atom id of the result is the id of the same atom in the input with the folded hydrogens left out. `fold_hydrogens` does only this step, for callers that keep the tautomer as written.

A tetrahedral centre keeps its configuration unless the chosen tautomer gives it a multiple bond, changes its aromaticity or changes its hydrogen count. A double bond keeps `E` or `Z` unless the tautomer changes the bond, its ends or the bonds to the neighbours its label refers to. A centre with a lone pair, such as a sulfoxide, loses its label when the molecule is rewritten, because smiles-rs 0.3 reads tetrahedral orientation for four neighbours only.

## Checks

`tests/cases.toml` lists the molecules the rule is checked on, each with the forms it is written in and the tautomer they all give. `scripts/rdkit_reference.py` prints RDKit's canonical tautomer of any SMILES for comparison.

```sh
cargo test
uv run scripts/rdkit_reference.py tautomer 'CC(=N)O' 'Oc1ccccn1'
uv run scripts/rdkit_reference.py cases
```

An ignored test runs both options over a LOTUS structure table and fails when a molecule panics, a stereocentre or double bond comes out inverted, or a double bond gains an `E`/`Z` label it did not have.

```sh
TAUTOME_LOTUS_TSV=lotus_230106_structures.tsv cargo test --release --test lotus -- --ignored --nocapture
```

The table read here holds the distinct `structure_smiles` of the LOTUS frozen metadata `230106_frozen_metadata.csv.gz` from Zenodo, one row per structure (SHA-256 `b7a0573c55988702e74b524a95507d548de30e4f185e134ead707322fbd19d61`). On its 220 717 structures without explicit hydrogen atoms (AMD Threadripper 3970X, 8 threads):

| | `All` | `BetweenHeteroatoms` |
| --- | --- | --- |
| structures given another tautomer | 27 390 (12.4%) | 7 033 (3.2%) |
| stereocentre labels removed | 8 766 of 1 162 375 | 0 |
| `E`/`Z` labels removed | 360 | 114 |
| time per structure, median | 0.46 ms | 0.16 ms |
| time per structure, 99th percentile | 95 ms | 5.8 ms |
| time per structure, slowest | 3.2 s | 0.54 s |

## Licence

MIT. The search was written by Marco Visani in [biosynfoni-rs](https://github.com/commons-research/biosynfoni-rs), whose history this repository carries.
