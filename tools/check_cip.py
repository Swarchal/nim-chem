# /// script
# requires-python = ">=3.10"
# dependencies = ["rdkit"]
# ///
"""Compare our CIP labels with RDKit's.

Usage: uv run tools/check_cip.py [smiles_file] [--jobs N]
(defaults to RDKit's bundled NCI first_5K.smi). Builds tools/drivers/ciplabels.

For the NCI molecules and RDKit-enumerated stereoisomers of those with
potential stereo, each written as RDKit's canonical SMILES and as two
randomised SMILES, compares:
  * legacyCipLabels with RDKit's default (legacy) perception: atom
    `_CIPCode` R/S and double-bond STEREOE/STEREOZ;
  * cipLabels with RDKit's exact labeller, rdCIPLabeler.AssignCIPLabels
    (atom and bond `_CIPCode`).
Times are summed over processes: use --jobs 1 to compare speeds.

Results (13,488 inputs): legacyCipLabels gives exactly RDKit's default
labels on every one (33,432 labels), and cipLabels exactly rdCIPLabeler's
(33,912, including r/s and seqtrans) apart from the 12 cage aminals, which
have no N stereo here. Labelling the 4,496 stereoisomers takes 0.58 s
(rdCIPLabeler 0.71 s), or 0.15 s for the legacy labels.
"""

import time

from rdkit import Chem, RDLogger
from rdkit.Chem import rdCIPLabeler
from rdkit.Chem.EnumerateStereoisomers import (
    EnumerateStereoisomers,
    StereoEnumerationOptions,
)

import checklib

RDLogger.DisableLog("rdApp.*")
N_RANDOM = 2


def load_smiles(path: str) -> list[str]:
    """Every input SMILES RDKit reads."""
    result = []
    for line in open(path):
        fields = line.split()
        if fields:
            molecule = Chem.MolFromSmiles(fields[0])
            if molecule is not None:
                result.append(fields[0])
    return result


def isomers_of(smiles: str, per_molecule: int = 4) -> list[str]:
    molecule = Chem.MolFromSmiles(smiles)
    if len(Chem.FindPotentialStereo(molecule)) == 0:
        return []
    options = StereoEnumerationOptions(
        maxIsomers=per_molecule, unique=True, onlyUnassigned=True
    )
    result = []
    for isomer in EnumerateStereoisomers(molecule, options=options):
        isomer_smiles = Chem.MolToSmiles(isomer)
        if Chem.MolFromSmiles(isomer_smiles) is not None:
            result.append(isomer_smiles)
    return result


def input_smiles(smiles: list[str]) -> list[str]:
    """Canonical and randomised SMILES of every molecule (RDKit's random
    SMILES repeat from run to run when made in one process, in order)."""
    result = []
    for text in smiles:
        molecule = Chem.MolFromSmiles(text)
        result.append(Chem.MolToSmiles(molecule))
        for _ in range(N_RANDOM):
            result.append(Chem.MolToSmiles(molecule, doRandom=True))
    return result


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


def compare(job: tuple[str, list[str]]) -> tuple[list[tuple], dict[str, int], float]:
    """For one input and its row of our output: failures, counts to add,
    and the seconds rdCIPLabeler took."""
    text, row = job
    if len(row) > 1 and row[1] == "ERROR":
        return [("error", text, row[2])], {"errors": 1}, 0.0
    ours_legacy = parse_labels(row[1] if len(row) > 1 else "")
    ours_exact = parse_labels(row[2] if len(row) > 2 else "")
    molecule = Chem.MolFromSmiles(text)
    failures = []
    counts = {}
    theirs_legacy = rdkit_legacy_labels(molecule)
    counts["legacy labels"] = len(theirs_legacy)
    if ours_legacy != theirs_legacy:
        counts["legacy differ"] = 1
        failures.append(("legacy", text, ours_legacy, theirs_legacy))
    start = time.perf_counter()
    theirs_exact = rdkit_exact_labels(molecule)
    seconds = time.perf_counter() - start
    if theirs_exact is None:
        counts["rdkit gave up"] = 1
        return failures, counts, seconds
    counts["exact labels"] = len(theirs_exact)
    if ours_exact != theirs_exact:
        counts["exact differ"] = 1
        failures.append(("exact", text, ours_exact, theirs_exact))
    return failures, counts, seconds


def check(title: str, molecules: list[str], executable: str, pool, jobs: int) -> None:
    smiles = input_smiles(molecules)
    output, ours_seconds = checklib.run_lines([executable], smiles, jobs)
    rows = [line.split("\t") for line in output]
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
    for found, added, seconds in checklib.parallel_map(
        pool, compare, list(zip(smiles, rows)), 50
    ):
        failures += found
        for key, value in added.items():
            counts[key] += value
        rdkit_seconds += seconds
    print(f"== {title}")
    print(counts)
    print(
        f"ours (legacy and exact, with parsing and process start) {ours_seconds:.2f} s,"
        f" rdCIPLabeler {rdkit_seconds:.2f} s"
    )
    for failure in failures[:15]:
        print(*failure, sep="\t")


def main() -> None:
    args = checklib.argument_parser(__doc__).parse_args()
    executable = checklib.build("tools/drivers/ciplabels")
    molecules = load_smiles(checklib.smiles_file(args))
    with checklib.make_pool(args.jobs) as pool:
        check("NCI set", molecules, executable, pool, args.jobs)
        isomers = checklib.parallel_map(pool, isomers_of, molecules, 20)
        stereo = [isomer for found in isomers for isomer in found]
        check("stereoisomers", stereo, executable, pool, args.jobs)


if __name__ == "__main__":
    main()
