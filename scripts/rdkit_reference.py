# /// script
# requires-python = ">=3.10"
# dependencies = ["biosynfoni==1.0.0", "rdkit"]
# ///
"""RDKit oracle for biosynfoni-rs.

    uv run scripts/rdkit_reference.py parity [SMILES ...]
        Regenerate tests/rdkit_reference/mod.rs with the Python Biosynfoni
        package. Without SMILES, recomputes the cases already in the file.

    uv run scripts/rdkit_reference.py tautomer SMILES [SMILES ...]
        Print RDKit's canonical tautomer, its score, the input's score and the
        enumeration status, tab-separated, one line per SMILES.
"""

import re
import subprocess
import sys
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")

REFERENCE = Path(__file__).resolve().parent.parent / "tests" / "rdkit_reference" / "mod.rs"

HEADER = """//! Reference values computed with the Python Biosynfoni package (RDKit backend), default version `full_1103`.
//! Regenerate with `uv run scripts/rdkit_reference.py parity`.

pub struct Case {
    pub smiles: &'static str,
    pub fingerprint: [usize; 39],
    pub blocked: [usize; 39],
    pub inter_blocked: [usize; 39],
    pub coverage: f64,
    pub coverage_blocked: f64,
}

pub const CASES: &[Case] = &[
"""


def mol(smiles: str) -> Chem.Mol:
    parsed = Chem.MolFromSmiles(smiles)
    if parsed is None:
        sys.exit(f"RDKit cannot parse {smiles}")
    return parsed


def case(smiles: str) -> str:
    from biosynfoni import Biosynfoni

    def run(intersub: bool, intrasub: bool) -> Biosynfoni:
        return Biosynfoni(mol(smiles), intersub_overlap=intersub, intrasub_overlap=intrasub)

    full, blocked, inter = run(True, True), run(False, False), run(False, True)

    def counts(result: Biosynfoni) -> str:
        return "[" + ", ".join(str(c) for c in result.fingerprint) + "]"

    return (
        f'    Case {{\n        smiles: r"{smiles}",\n'
        f"        fingerprint: {counts(full)},\n"
        f"        blocked: {counts(blocked)},\n"
        f"        inter_blocked: {counts(inter)},\n"
        f"        coverage: {float(full.get_coverage())!r},\n"
        f"        coverage_blocked: {float(blocked.get_coverage())!r},\n    }},\n"
    )


def parity(smiles: list[str]) -> None:
    if not smiles:
        smiles = re.findall(r'smiles: r"([^"]*)"', REFERENCE.read_text())
    REFERENCE.write_text(HEADER + "".join(case(s) for s in smiles) + "];\n")
    subprocess.run(["rustfmt", "--edition", "2024", str(REFERENCE)], check=True)
    print(f"wrote {len(smiles)} cases to {REFERENCE}")


def tautomer(smiles: list[str]) -> None:
    enumerator = rdMolStandardize.TautomerEnumerator()
    score = rdMolStandardize.TautomerEnumerator.ScoreTautomer
    print("input\tcanonical\tcanonical_score\tinput_score\tstatus")
    for s in smiles:
        m = mol(s)
        canonical = enumerator.Canonicalize(m)
        status = enumerator.Enumerate(m).status.name
        print(f"{s}\t{Chem.MolToSmiles(canonical)}\t{score(canonical)}\t{score(m)}\t{status}")


if __name__ == "__main__":
    commands = {"parity": parity, "tautomer": tautomer}
    if len(sys.argv) < 2 or sys.argv[1] not in commands:
        sys.exit(__doc__)
    commands[sys.argv[1]](sys.argv[2:])
