//! Stereochemistry and cost of `canonical` over a LOTUS structure table.
//!
//! ```sh
//! TAUTOME_LOTUS_TSV=lotus_230106_structures.tsv cargo test --release --test lotus -- --ignored --nocapture
//! ```
//!
//! The table is tab-separated with the SMILES in the column `structure_smiles`.

use std::panic::{AssertUnwindSafe, catch_unwind};
use std::time::{Duration, Instant};

use smiles_rs::Smiles;
use smiles_rs::bond::Bond;
use tautome_rs::HydrogenShifts;

const THREADS: usize = 8;

#[derive(Default)]
struct Tally {
    shifts: HydrogenShifts,
    molecules: usize,
    unparsed: usize,
    changed: usize,
    panicked: Vec<String>,
    centres_kept: usize,
    centres_dropped: usize,
    centres_dropped_examples: Vec<String>,
    constitution_changed: usize,
    centres_inverted: Vec<String>,
    double_bonds_kept: usize,
    double_bonds_dropped: usize,
    double_bonds_inverted: Vec<String>,
    double_bonds_invented: Vec<String>,
    times: Vec<Duration>,
}

impl Tally {
    fn merge(&mut self, other: Self) {
        self.molecules += other.molecules;
        self.unparsed += other.unparsed;
        self.changed += other.changed;
        self.panicked.extend(other.panicked);
        self.centres_kept += other.centres_kept;
        self.centres_dropped += other.centres_dropped;
        self.centres_dropped_examples
            .extend(other.centres_dropped_examples);
        self.constitution_changed += other.constitution_changed;
        self.centres_inverted.extend(other.centres_inverted);
        self.double_bonds_kept += other.double_bonds_kept;
        self.double_bonds_dropped += other.double_bonds_dropped;
        self.double_bonds_inverted
            .extend(other.double_bonds_inverted);
        self.double_bonds_invented
            .extend(other.double_bonds_invented);
        self.times.extend(other.times);
    }

    fn check(&mut self, text: &str) {
        self.molecules += 1;
        let Ok(input) = text.parse::<Smiles>() else {
            self.unparsed += 1;
            return;
        };
        let started = Instant::now();
        let Ok(output) = catch_unwind(AssertUnwindSafe(|| {
            tautome_rs::canonical(input.clone(), self.shifts)
        })) else {
            self.panicked.push(text.to_owned());
            return;
        };
        self.times.push(started.elapsed());
        if output.nodes().len() != input.nodes().len() {
            return;
        }
        if output.canonicalize().render() != input.canonicalize().render() {
            self.changed += 1;
            if flat(&output) != flat(&input) {
                self.constitution_changed += 1;
            }
        }
        self.compare_centres(text, &input, &output);
        self.compare_double_bonds(text, &input, &output);
    }

    fn compare_centres(&mut self, text: &str, input: &Smiles, output: &Smiles) {
        for atom in 0..input.nodes().len() {
            let mut order: Vec<Option<usize>> = input
                .edges_for_node(atom)
                .map(|edge| {
                    let [a, b] = edge.endpoints();
                    Some(if a == atom { b } else { a })
                })
                .collect();
            if order.len() == 3 {
                order.push(None);
            }
            let Ok(order) = <[Option<usize>; 4]>::try_from(order) else {
                continue;
            };
            let Some(before) = input.tetrahedral_neighbors_anticlockwise(atom, order) else {
                continue;
            };
            match output.tetrahedral_neighbors_anticlockwise(atom, order) {
                Some(after) if after == before => self.centres_kept += 1,
                Some(_) => self.centres_inverted.push(format!("{text} atom {atom}")),
                None => {
                    self.centres_dropped += 1;
                    if self.centres_dropped_examples.len() < 3 {
                        self.centres_dropped_examples
                            .push(format!("{text} atom {atom}"));
                    }
                }
            }
        }
    }

    fn compare_double_bonds(&mut self, text: &str, input: &Smiles, output: &Smiles) {
        for atom in 0..output.nodes().len() {
            for edge in output.edges_for_node(atom) {
                let [a, b] = edge.endpoints();
                let other = if a == atom { b } else { a };
                if edge.bond() != Bond::Double || other < atom {
                    continue;
                }
                let before = input
                    .double_bond_stereo_config(atom, other)
                    .zip(input.double_bond_stereo_atoms(atom, other));
                let after = output
                    .double_bond_stereo_config(atom, other)
                    .zip(output.double_bond_stereo_atoms(atom, other));
                match (before, after) {
                    (None, None) => {}
                    (None, Some(_)) => self
                        .double_bonds_invented
                        .push(format!("{text} bond {atom}={other}")),
                    (Some(_), None) => self.double_bonds_dropped += 1,
                    (Some((config, references)), Some((config_after, references_after))) => {
                        let swapped = usize::from(references.0 != references_after.0)
                            + usize::from(references.1 != references_after.1);
                        if (config == config_after) == (swapped % 2 == 0) {
                            self.double_bonds_kept += 1;
                        } else {
                            self.double_bonds_inverted
                                .push(format!("{text} bond {atom}={other}"));
                        }
                    }
                }
            }
        }
    }
}

/// Canonical text without stereochemistry, aromaticity perceived.
fn flat(smiles: &Smiles) -> String {
    let text = smiles
        .canonicalize()
        .render()
        .replace("@TH1", "")
        .replace("@TH2", "")
        .replace(['@', '/', '\\'], "");
    let parsed: Smiles = text.parse().expect("stereo-free text parses");
    let aromatic = match parsed.perceive_aromaticity() {
        Ok(perception) => perception.into_aromaticized(),
        Err(_) => parsed,
    };
    aromatic.canonicalize().render()
}

#[test]
#[ignore = "needs a LOTUS table in TAUTOME_LOTUS_TSV"]
fn lotus_keeps_stereochemistry_and_never_panics() {
    let path = std::env::var("TAUTOME_LOTUS_TSV").expect("TAUTOME_LOTUS_TSV names the table");
    let table = std::fs::read_to_string(&path).expect("the LOTUS table is readable");
    let mut lines = table.lines();
    let column = lines
        .next()
        .expect("a header")
        .split('\t')
        .position(|name| name == "structure_smiles")
        .expect("a structure_smiles column");
    let smiles: Vec<&str> = lines
        .filter_map(|line| line.split('\t').nth(column))
        .collect();
    // Molecules with explicit hydrogens lose atoms, so their ids are not compared.
    let smiles: Vec<&str> = smiles
        .into_iter()
        .filter(|text| !text.contains("[H]"))
        .collect();

    for shifts in [HydrogenShifts::All, HydrogenShifts::BetweenHeteroatoms] {
        let started = Instant::now();
        let mut tally = Tally {
            shifts,
            ..Tally::default()
        };
        std::thread::scope(|scope| {
            let workers: Vec<_> = smiles
                .chunks(smiles.len().div_ceil(THREADS))
                .map(|chunk| {
                    scope.spawn(move || {
                        let mut tally = Tally {
                            shifts,
                            ..Tally::default()
                        };
                        for text in chunk {
                            tally.check(text);
                        }
                        tally
                    })
                })
                .collect();
            for worker in workers {
                tally.merge(worker.join().expect("a worker finishes"));
            }
        });
        let wall = started.elapsed();

        tally.times.sort_unstable();
        let percentile = |percent: usize| tally.times[(tally.times.len() - 1) * percent / 100];
        println!(
            "{shifts:?}: {} molecules ({} unparsed) in {wall:.1?} on {THREADS} threads, {} rewritten, {} of them to another tautomer",
            tally.molecules, tally.unparsed, tally.changed, tally.constitution_changed
        );
        println!(
            "time per molecule: median {:.2?}, 99th percentile {:.2?}, maximum {:.2?}",
            percentile(50),
            percentile(99),
            percentile(100)
        );
        println!(
            "tetrahedral centres kept {}, dropped {}; E/Z bonds kept {}, dropped {}",
            tally.centres_kept,
            tally.centres_dropped,
            tally.double_bonds_kept,
            tally.double_bonds_dropped
        );
        for (label, failures) in [
            ("centre dropped", &tally.centres_dropped_examples),
            ("panicked", &tally.panicked),
            ("centre inverted", &tally.centres_inverted),
            ("E/Z inverted", &tally.double_bonds_inverted),
            ("E/Z invented", &tally.double_bonds_invented),
        ] {
            for failure in failures.iter().take(10) {
                println!("{label}: {failure}");
            }
        }
        assert!(
            tally.panicked.is_empty(),
            "{} panicked",
            tally.panicked.len()
        );
        assert!(
            tally.centres_inverted.is_empty(),
            "{} centres inverted",
            tally.centres_inverted.len()
        );
        assert!(
            tally.double_bonds_inverted.is_empty(),
            "{} E/Z inverted",
            tally.double_bonds_inverted.len()
        );
        assert!(
            tally.double_bonds_invented.is_empty(),
            "{} E/Z invented",
            tally.double_bonds_invented.len()
        );
    }
}
