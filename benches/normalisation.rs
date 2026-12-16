//! Cost of tautomer normalisation: Fingerprints of LOTUS molecules with it off and on.
//!
//! Needs the LOTUS metadata table (`260413_frozen_metadata.csv`):
//!
//! ```sh
//! BIOSYNFONI_LOTUS_CSV=260413_frozen_metadata.csv cargo bench --bench normalisation
//! ```
//!
//! It takes `BIOSYNFONI_BENCH_MOLECULES` (default 100000) evenly spaced molecules of the
//! distinct `structure_smiles_2D` values, and fingerprints them in each mode with the batch
//! function, on every thread and on one thread. Parsing is part of the time, as in the CLI.

use std::collections::BTreeSet;
use std::env;
use std::time::{Duration, Instant};

use biosynfoni_rs::{OverlapAllowance, SubstructureSet, TautomerNormalisation};

const DEFAULT_MOLECULES: usize = 100_000;

fn read_smiles(path: &str, count: usize) -> Vec<String> {
    let mut reader = csv::Reader::from_path(path).unwrap_or_else(|e| panic!("{path}: {e}"));
    let column = reader
        .headers()
        .unwrap()
        .iter()
        .position(|header| header == "structure_smiles_2D")
        .expect("no column structure_smiles_2D");
    let distinct: BTreeSet<String> = reader
        .records()
        .filter_map(|record| record.ok())
        .filter_map(|record| record.get(column).map(str::to_owned))
        .filter(|smiles| !smiles.is_empty())
        .collect();
    let stride = (distinct.len() / count).max(1);
    distinct.into_iter().step_by(stride).take(count).collect()
}

fn time(smiles: &[String], normalisation: TautomerNormalisation) -> Duration {
    let set = SubstructureSet::default_version();
    let start = Instant::now();
    let results = set.fingerprints(smiles, OverlapAllowance::ALL, normalisation);
    let elapsed = start.elapsed();
    let failed = results.iter().filter(|result| result.is_err()).count();
    assert_eq!(failed, 0, "{failed} SMILES did not parse");
    elapsed
}

fn report(label: &str, smiles: &[String], threads: usize) {
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .unwrap();
    let off = pool.install(|| time(smiles, TautomerNormalisation::Off));
    let on = pool.install(|| time(smiles, TautomerNormalisation::Canonical));
    let per = |elapsed: Duration| elapsed.as_secs_f64() * 1e6 / smiles.len() as f64;
    println!(
        "{label:<14} off {:>8.1} s ({:>6.1} us/molecule)   on {:>8.1} s ({:>6.1} us/molecule)   on/off {:.1}x",
        off.as_secs_f64(),
        per(off),
        on.as_secs_f64(),
        per(on),
        on.as_secs_f64() / off.as_secs_f64(),
    );
}

fn main() {
    let Ok(path) = env::var("BIOSYNFONI_LOTUS_CSV") else {
        println!("set BIOSYNFONI_LOTUS_CSV to the LOTUS metadata table to run this benchmark");
        return;
    };
    let count = env::var("BIOSYNFONI_BENCH_MOLECULES")
        .ok()
        .and_then(|value| value.parse().ok())
        .unwrap_or(DEFAULT_MOLECULES);
    let smiles = read_smiles(&path, count);
    let threads = std::thread::available_parallelism().map_or(1, usize::from);
    println!("{} molecules, {threads} threads available", smiles.len());
    report(&format!("{threads} threads"), &smiles, threads);
    report("1 thread", &smiles, 1);
}
