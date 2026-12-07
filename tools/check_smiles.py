# /// script
# requires-python = ">=3.10"
# dependencies = ["rdkit"]
# ///
"""Cross-check the nim `chem` library against RDKit.

Usage: uv run tools/check_smiles.py [smiles_file] [--jobs N]
(defaults to RDKit's bundled NCI first_5K.smi). Builds tools/drivers/smiprops.

Checks per molecule:
  * formula (element counts + charge) and exact mass agree with RDKit
  * our canonical SMILES describes the same structure (RDKit canonical of ours == of input)
  * the numbers of aromatic atoms and bonds match RDKit's default
    aromaticity model
  * our canonical SMILES is invariant to RDKit-randomised input SMILES, in
    both aromatic and Kekule form
Then the same checks on a stereo set (RDKit-enumerated stereoisomers of the
molecules with potential stereo), plus: kept tetrahedral centres and stereo
double bonds match RDKit's, and stereo survives the round trip.
Average-MW differences are only reported: RDKit uses some older standard
atomic weights (e.g. S 32.067 vs IUPAC 32.06).

Results on the NCI set (4,991 molecules RDKit can read, written in Kekulé
form): all formulas, exact masses and aromatic atom and bond counts agree,
every canonical SMILES round-trips to the same structure in RDKit, and
canonical output is the same for randomised aromatic and Kekulé input. One
molecule (a Mg chelate) is rejected by our valence check. On ~4,500
stereoisomers, canonical output is the same for every randomised input, and
stereo counts and round trips match RDKit apart from 12 cage aminals.
"""

import re

from rdkit import Chem, RDLogger
from rdkit.Chem.Descriptors import MolWt
from rdkit.Chem.EnumerateStereoisomers import (
    EnumerateStereoisomers,
    StereoEnumerationOptions,
)
from rdkit.Chem.rdMolDescriptors import CalcExactMolWt, CalcMolFormula

import checklib

RDLogger.DisableLog("rdApp.*")
N_RANDOM = 3
ELECTRON_MASS = 0.00054857990946
STATS = ["parse_err", "formula", "exact_mass", "aromatic", "stereo", "structure"]


def formula_counts(formula: str) -> tuple[dict[str, int], str]:
    """Element counts + charge, so Hill-order conventions don't matter."""
    match = re.match(r"^(.*?)([+-]\d*)?$", formula)
    counts = {
        element: int(number or 1)
        for element, number in re.findall(r"([A-Z][a-z]?)(\d*)", match.group(1))
    }
    return counts, match.group(2) or ""


def random_smiles(molecule: Chem.Mol, j: int) -> str:
    """Alternate aromatic and Kekule random SMILES (stereo included)."""
    if j % 2:
        kekule = Chem.Mol(molecule)
        Chem.Kekulize(kekule, clearAromaticFlags=True)
        return Chem.MolToSmiles(kekule, doRandom=True, kekuleSmiles=True)
    return Chem.MolToSmiles(molecule, doRandom=True)


def load(path: str) -> list[tuple[str, str]]:
    """(input SMILES, RDKit canonical SMILES) for every input RDKit reads."""
    molecules = []
    for line in open(path):
        fields = line.split()
        if fields:
            molecule = Chem.MolFromSmiles(fields[0])
            if molecule is not None:
                molecules.append((fields[0], Chem.MolToSmiles(molecule)))
    return molecules


def isomers_of(smiles: str, per_molecule: int = 4) -> list[tuple[str, str]]:
    """RDKit-enumerated stereoisomers of a molecule with potential stereo."""
    molecule = Chem.MolFromSmiles(smiles)
    if len(Chem.FindPotentialStereo(molecule)) == 0:
        return []
    options = StereoEnumerationOptions(
        maxIsomers=per_molecule, unique=True, onlyUnassigned=True
    )
    result = []
    for isomer in EnumerateStereoisomers(molecule, options=options):
        isomer_smiles = Chem.MolToSmiles(isomer)
        reread = Chem.MolFromSmiles(isomer_smiles)  # re-perceive like any reader
        if reread is not None:
            result.append((isomer_smiles, Chem.MolToSmiles(reread)))
    return result


def rdkit_stereo_counts(molecule: Chem.Mol) -> tuple[int, int]:
    chiral = sum(
        a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED for a in molecule.GetAtoms()
    )
    bonds = sum(
        b.GetStereo() != Chem.BondStereo.STEREONONE for b in molecule.GetBonds()
    )
    return chiral, bonds


def compare(job: tuple[str, str, list[str]]) -> tuple[list[tuple], bool]:
    """Failures (stat, details...) for one molecule and its row of our
    output, and whether the average MW differs."""
    smiles, rdkit_canonical, row = job
    if row[1] == "ERROR":
        return [("parse_err", smiles, row[2])], False
    molecule = Chem.MolFromSmiles(smiles)
    failures = []
    canonical, formula, mw, exact = row[1], row[2], float(row[3]), float(row[4])
    aromatic_atoms, chiral, stereo_bonds, aromatic_bonds = map(int, row[5:9])
    if formula_counts(formula) != formula_counts(CalcMolFormula(molecule)):
        failures.append(("formula", smiles, formula, CalcMolFormula(molecule)))
    # RDKit subtracts one electron mass per unit of positive charge; we don't
    expected_exact = CalcExactMolWt(molecule)
    if (
        abs(exact - ELECTRON_MASS * Chem.GetFormalCharge(molecule) - expected_exact)
        > 1e-4
    ):
        failures.append(("exact_mass", smiles, exact, expected_exact))
    mw_differs = abs(mw - MolWt(molecule)) > 2e-4 * mw
    if aromatic_atoms != sum(a.GetIsAromatic() for a in molecule.GetAtoms()) or (
        aromatic_bonds != sum(b.GetIsAromatic() for b in molecule.GetBonds())
    ):
        failures.append(("aromatic", smiles, canonical, rdkit_canonical))
    if (chiral, stereo_bonds) != rdkit_stereo_counts(molecule):
        failures.append(
            (
                "stereo",
                smiles,
                canonical,
                rdkit_canonical,
                (chiral, stereo_bonds),
                rdkit_stereo_counts(molecule),
            )
        )
    back = Chem.MolFromSmiles(canonical)
    if back is None or Chem.MolToSmiles(back) != rdkit_canonical:
        failures.append(("structure", smiles, canonical, rdkit_canonical))
    return failures, mw_differs


def check(label, molecules, executable, pool, jobs) -> None:
    inputs = [smiles for smiles, _ in molecules]
    base = [canonical for _, canonical in molecules]
    randomised = [
        random_smiles(Chem.MolFromSmiles(smiles), j)
        for smiles in inputs
        for j in range(N_RANDOM)
    ]
    output, _ = checklib.run_lines([executable], inputs + base + randomised, jobs)
    rows = [line.split("\t") for line in output]
    n = len(molecules)
    input_rows, base_rows, random_rows = rows[:n], rows[n : 2 * n], rows[2 * n :]

    stats = dict(n=n, **{key: 0 for key in STATS}, invariance=0)
    failures = {key: [] for key in stats}
    mw_differences = 0
    jobs_list = [
        (smiles, canonical, row)
        for (smiles, canonical), row in zip(molecules, input_rows)
    ]
    for found, mw_differs in checklib.parallel_map(pool, compare, jobs_list, 50):
        mw_differences += mw_differs
        for failure in found:
            stats[failure[0]] += 1
            failures[failure[0]].append(failure[1:])
    for i, base_row in enumerate(base_rows):
        if base_row[1] == "ERROR" or input_rows[i][1] == "ERROR":
            continue
        for row in random_rows[N_RANDOM * i : N_RANDOM * (i + 1)]:
            if base_row[1] != row[1]:
                stats["invariance"] += 1
                failures["invariance"].append(
                    (base_row[0], row[0], base_row[1], row[1])
                )
                break

    print(f"== {label}")
    print(stats)
    print(
        f"(info) average MW differs from RDKit for {mw_differences} molecules "
        "(atomic-weight edition)"
    )
    for key, found in failures.items():
        for failure in found[:5]:
            print(key, *failure, sep="\t")


def main() -> None:
    args = checklib.argument_parser(__doc__).parse_args()
    executable = checklib.build("tools/drivers/smiprops")
    molecules = load(checklib.smiles_file(args))
    with checklib.make_pool(args.jobs) as pool:
        check("NCI set", molecules, executable, pool, args.jobs)
        isomers = checklib.parallel_map(pool, isomers_of, [s for s, _ in molecules], 20)
        stereo = [isomer for found in isomers for isomer in found]
        check("stereoisomers", stereo, executable, pool, args.jobs)


if __name__ == "__main__":
    main()
