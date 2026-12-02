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
    `_CIPCode` R/S and double-bond STEREOE/STEREOZ.
"""

import os
import subprocess
import sys
import time

from rdkit import Chem, RDConfig, RDLogger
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


def check(title: str, molecules: list[Chem.Mol]) -> None:
    smiles = input_smiles(molecules)
    start = time.perf_counter()
    rows = run_ours(smiles)
    ours_seconds = time.perf_counter() - start
    assert len(rows) == len(smiles)
    counts = {"inputs": len(smiles), "errors": 0, "labels": 0, "differ": 0}
    failures = []
    for text, row in zip(smiles, rows):
        if len(row) > 1 and row[1] == "ERROR":
            counts["errors"] += 1
            failures.append(("error", text, row[2]))
            continue
        ours = parse_labels(row[1] if len(row) > 1 else "")
        theirs = rdkit_legacy_labels(Chem.MolFromSmiles(text))
        counts["labels"] += len(theirs)
        if ours != theirs:
            counts["differ"] += 1
            failures.append(("legacy", text, ours, theirs))
    print(f"== {title}")
    print(counts, f"(ours {ours_seconds:.2f} s including process start)")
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
