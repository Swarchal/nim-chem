# /// script
# requires-python = ">=3.10"
# dependencies = ["rdkit"]
# ///
"""Compare our CIP labels with RDKit's.

Usage: uv run tools/rdkit_cip_check.py [smiles_file]
(defaults to RDKit's bundled NCI first_5K.smi). Builds examples/ciplabels.

For the NCI molecules and RDKit-enumerated stereoisomers of those with
potential stereo, each written as RDKit's canonical SMILES and as two
randomised SMILES, compares:
  * legacyCipLabels with RDKit's default (legacy) perception: atom
    `_CIPCode` R/S and double-bond STEREOE/STEREOZ;
  * cipLabels with RDKit's exact labeller, rdCIPLabeler.AssignCIPLabels
    (atom and bond `_CIPCode`).
"""

import os
import subprocess
import sys
import time

from rdkit import Chem, RDConfig, RDLogger
from rdkit.Chem import rdCIPLabeler
from rdkit.Chem.EnumerateStereoisomers import (
    EnumerateStereoisomers,
    StereoEnumerationOptions,
)

RDLogger.DisableLog("rdApp.*")
N_RANDOM = 2
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EXECUTABLE = os.path.join(ROOT, "examples", "ciplabels")


def build() -> None:
    source = os.path.join(ROOT, "examples", "ciplabels.nim")
    command = ["nim", "c", "-d:release", "--hints:off", f"--path:{ROOT}/src"]
    subprocess.run(command + ["-o:" + EXECUTABLE, source], check=True)


def load_molecules(path: str) -> list[Chem.Mol]:
    molecules = []
    for line in open(path):
        fields = line.split()
        if fields:
            molecule = Chem.MolFromSmiles(fields[0])
            if molecule is not None:
                molecules.append(molecule)
    return molecules


def stereoisomers(molecules: list[Chem.Mol], per_molecule: int = 4) -> list[Chem.Mol]:
    options = StereoEnumerationOptions(
        maxIsomers=per_molecule, unique=True, onlyUnassigned=True
    )
    result = []
    for molecule in molecules:
        if len(Chem.FindPotentialStereo(molecule)) == 0:
            continue
        for isomer in EnumerateStereoisomers(molecule, options=options):
            reread = Chem.MolFromSmiles(Chem.MolToSmiles(isomer))
            if reread is not None:
                result.append(reread)
    return result


def input_smiles(molecules: list[Chem.Mol]) -> list[str]:
    """Canonical and randomised SMILES of every molecule."""
    smiles = []
    for molecule in molecules:
        smiles.append(Chem.MolToSmiles(molecule))
        for _ in range(N_RANDOM):
            smiles.append(Chem.MolToSmiles(molecule, doRandom=True))
    return smiles


def run_ours(smiles: list[str]) -> list[list[str]]:
    output = subprocess.run(
        [EXECUTABLE],
        input="\n".join(smiles),
        capture_output=True,
        text=True,
        check=True,
    ).stdout
    return [line.split("\t") for line in output.splitlines()]


def parse_labels(text: str) -> dict[str, str]:
    labels = {}
    for item in text.split():
        key, label = item.split(":")
        labels[key] = label
    return labels


def rdkit_legacy_labels(molecule: Chem.Mol) -> dict[str, str]:
    labels = {}
    for atom in molecule.GetAtoms():
        if atom.HasProp("_CIPCode"):
            labels[str(atom.GetIdx())] = atom.GetProp("_CIPCode")
    for bond in molecule.GetBonds():
        stereo = bond.GetStereo()
        if stereo in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ):
            first, second = sorted((bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()))
            labels[f"{first}-{second}"] = (
                "E" if stereo == Chem.BondStereo.STEREOE else "Z"
            )
    return labels


def rdkit_exact_labels(molecule: Chem.Mol) -> dict[str, str] | None:
    """rdCIPLabeler's labels, or None if it gives up."""
    try:
        rdCIPLabeler.AssignCIPLabels(molecule)
    except RuntimeError:
        return None
    labels = {}
    for atom in molecule.GetAtoms():
        if atom.HasProp("_CIPCode"):
            labels[str(atom.GetIdx())] = atom.GetProp("_CIPCode")
    for bond in molecule.GetBonds():
        if bond.HasProp("_CIPCode"):
            first, second = sorted((bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()))
            labels[f"{first}-{second}"] = bond.GetProp("_CIPCode")
    return labels


def check(title: str, molecules: list[Chem.Mol]) -> None:
    smiles = input_smiles(molecules)
    start = time.perf_counter()
    rows = run_ours(smiles)
    ours_seconds = time.perf_counter() - start
    assert len(rows) == len(smiles)
    counts = {
        "inputs": len(smiles),
        "errors": 0,
        "legacy labels": 0,
        "legacy differ": 0,
        "exact labels": 0,
        "exact differ": 0,
        "rdkit gave up": 0,
    }
    rdkit_seconds = 0.0
    failures = []
    for text, row in zip(smiles, rows):
        if len(row) > 1 and row[1] == "ERROR":
            counts["errors"] += 1
            failures.append(("error", text, row[2]))
            continue
        ours_legacy = parse_labels(row[1] if len(row) > 1 else "")
        ours_exact = parse_labels(row[2] if len(row) > 2 else "")
        molecule = Chem.MolFromSmiles(text)
        theirs_legacy = rdkit_legacy_labels(molecule)
        counts["legacy labels"] += len(theirs_legacy)
        if ours_legacy != theirs_legacy:
            counts["legacy differ"] += 1
            failures.append(("legacy", text, ours_legacy, theirs_legacy))
        start = time.perf_counter()
        theirs_exact = rdkit_exact_labels(molecule)
        rdkit_seconds += time.perf_counter() - start
        if theirs_exact is None:
            counts["rdkit gave up"] += 1
            continue
        counts["exact labels"] += len(theirs_exact)
        if ours_exact != theirs_exact:
            counts["exact differ"] += 1
            failures.append(("exact", text, ours_exact, theirs_exact))
    print(f"== {title}")
    print(counts)
    print(
        f"ours (legacy and exact, with parsing and process start) {ours_seconds:.2f} s,"
        f" rdCIPLabeler {rdkit_seconds:.2f} s"
    )
    for failure in failures[:15]:
        print(*failure, sep="\t")


def main() -> None:
    path = (
        sys.argv[1]
        if len(sys.argv) > 1
        else os.path.join(RDConfig.RDDataDir, "NCI", "first_5K.smi")
    )
    build()
    molecules = load_molecules(path)
    check("NCI set", molecules)
    check("stereoisomers", stereoisomers(molecules))


if __name__ == "__main__":
    main()
