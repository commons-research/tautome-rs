# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit==2026.9.3"]
# ///
"""RDKit's canonical tautomer, for comparison with tautome-rs.

    uv run scripts/rdkit_reference.py tautomer SMILES [SMILES ...]
    uv run scripts/rdkit_reference.py cases
"""

import sys
import tomllib
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")

CASES = Path(__file__).resolve().parent.parent / "tests" / "cases.toml"


def mol(smiles: str) -> Chem.Mol:
    parsed = Chem.MolFromSmiles(smiles)
    if parsed is None:
        sys.exit(f"RDKit cannot parse {smiles}")
    return parsed


def tautomer(smiles: list[str]) -> None:
    enumerator = rdMolStandardize.TautomerEnumerator()
    score = rdMolStandardize.TautomerEnumerator.ScoreTautomer
    print("input\tcanonical\tcanonical_score\tinput_score\tstatus")
    for s in smiles:
        m = mol(s)
        canonical = enumerator.Canonicalize(m)
        status = enumerator.Enumerate(m).status.name
        print(f"{s}\t{Chem.MolToSmiles(canonical)}\t{score(canonical)}\t{score(m)}\t{status}")


def cases(_: list[str]) -> None:
    """Prints every form whose RDKit canonical tautomer differs from its row, stereochemistry ignored."""
    enumerator = rdMolStandardize.TautomerEnumerator()
    flat = lambda m: Chem.MolToSmiles(m, isomericSmiles=False)
    rows = tomllib.loads(CASES.read_text())["case"]
    forms = differ = 0
    for row in rows:
        want = flat(mol(row["canonical"]))
        for form in row["forms"]:
            forms += 1
            got = flat(enumerator.Canonicalize(mol(form)))
            if got != want:
                differ += 1
                print(f"{row.get('name', row['rule'])}\t{form}\trdkit {got}\ttautome-rs {want}")
    print(f"{differ} of {forms} forms differ from RDKit", file=sys.stderr)


if __name__ == "__main__":
    commands = {"tautomer": tautomer, "cases": cases}
    if len(sys.argv) < 2 or sys.argv[1] not in commands:
        sys.exit(__doc__)
    commands[sys.argv[1]](sys.argv[2:])
