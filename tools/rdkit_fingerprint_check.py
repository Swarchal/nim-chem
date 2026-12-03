# /// script
# requires-python = ">=3.10"
# dependencies = ["rdkit"]
# ///
"""Cross-check Morgan fingerprints against RDKit.

Usage: uv run tools/rdkit_fingerprint_check.py [smiles_file] [--jobs N]
(defaults to RDKit's bundled NCI first_5K.smi). Builds examples/fingerprint.

For the NCI molecules and the stereoisomers RDKit enumerates from them,
compares, molecule by molecule:
  * the starting atom invariants (connectivity and feature),
  * unfolded count fingerprints (ECFP and FCFP, radius 0 to 3), without
    and with chirality (RDKit's default, legacy, stereo perception),
  * folded bit fingerprints (radius 2, 2048 and 1024 bits, without and
    with chirality),
and on edge cases (all isotopes RDKit knows and some it doesn't, labelled
dummy atoms, molecules with over 1,000 atoms matching a feature pattern),
plus similarities between random pairs (Tanimoto, Dice, cosine, Tversky),
computed by RDKit from its fingerprints and by our similarity functions
from ours.
"""

import functools
import random
from collections import Counter

from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import rdFingerprintGenerator as G
from rdkit.Chem import rdMolDescriptors as D
from rdkit.Chem.EnumerateStereoisomers import (
    EnumerateStereoisomers,
    StereoEnumerationOptions,
)

import checklib

RDLogger.DisableLog("rdApp.*")

# The comparisons made for every molecule: (name, our example's arguments,
# kind, radius, number of bits, features, chirality)
MODES = []
for _features in [False, True]:
    _tag = "feature" if _features else "connectivity"
    _flags = ["--features"] if _features else []
    MODES.append(
        (
            f"{_tag} invariants",
            ["invariants", *_flags],
            "invariants",
            0,
            0,
            _features,
            False,
        )
    )
    for _radius in range(4):
        MODES.append(
            (
                f"{_tag} counts r{_radius}",
                ["counts", str(_radius), *_flags],
                "counts",
                _radius,
                0,
                _features,
                False,
            )
        )
for _features in [False, True]:
    _tag = "chiral feature" if _features else "chiral connectivity"
    _flags = ["--chiral"] + (["--features"] if _features else [])
    for _radius in range(4):
        MODES.append(
            (
                f"{_tag} counts r{_radius}",
                ["counts", str(_radius), *_flags],
                "counts",
                _radius,
                0,
                _features,
                True,
            )
        )
for _bits in [2048, 1024]:
    for _chiral in [False, True]:
        MODES.append(
            (
                f"{'chiral ' if _chiral else ''}bits {_bits}",
                ["bits", "2", str(_bits), *(["--chiral"] if _chiral else [])],
                "bits",
                2,
                _bits,
                False,
                _chiral,
            )
        )


@functools.cache
def generator(radius: int, bits: int, features: bool, chiral: bool):
    """An RDKit Morgan generator, made once per process."""
    invariants = G.GetMorganFeatureAtomInvGen() if features else None
    if bits:
        return G.GetMorganGenerator(radius=radius, fpSize=bits, includeChirality=chiral)
    return G.GetMorganGenerator(
        radius=radius, includeChirality=chiral, atomInvariantsGenerator=invariants
    )


def parse_counts(line: str) -> dict[int, int]:
    if not line:
        return {}
    return {int(k): int(v) for k, v in (x.split(":") for x in line.split())}


def compare(job: tuple[str, list[str]]) -> list[tuple[str, tuple] | None]:
    """For one molecule and its row of our output in each mode: per mode,
    None if they agree, else (stat, example)."""
    smiles, rows = job
    molecule = Chem.MolFromSmiles(smiles)
    outcomes = []
    for (name, _, kind, radius, bits, features, chiral), row in zip(MODES, rows):
        if row.startswith("ERROR"):
            # (as before: errors are counted where invariants are compared)
            outcomes.append(("error", (smiles, row)) if kind == "invariants" else None)
            continue
        if kind == "invariants":
            ours = [int(x) for x in row.split()]
            theirs = list(
                D.GetFeatureInvariants(molecule)
                if features
                else D.GetConnectivityInvariants(molecule)
            )
        elif kind == "counts":
            ours = parse_counts(row)
            theirs = (
                generator(radius, 0, features, chiral)
                .GetSparseCountFingerprint(molecule)
                .GetNonzeroElements()
            )
        else:
            ours = [int(x) for x in row.split()]
            theirs = list(
                generator(radius, bits, False, chiral)
                .GetFingerprint(molecule)
                .GetOnBits()
            )
        outcomes.append(None if ours == theirs else (name, (smiles, ours, theirs)))
    return outcomes


def isomers_of(smiles: str) -> list[str]:
    molecule = Chem.MolFromSmiles(smiles)
    if not Chem.FindMolChiralCenters(
        molecule, includeUnassigned=True, useLegacyImplementation=False
    ):
        return []
    options = StereoEnumerationOptions(onlyUnassigned=True, maxIsomers=4, unique=True)
    return [
        Chem.MolToSmiles(x) for x in EnumerateStereoisomers(molecule, options=options)
    ]


def edge_cases() -> list[str]:
    """Every isotope RDKit has a mass for, and mass numbers outside its
    table, on an atom bonded to carbon; labelled dummy atoms (attachment
    points); molecules with over 1,000 atoms matching a feature pattern."""
    table = Chem.GetPeriodicTable()
    edge = []
    for z in range(1, 119):
        symbol = table.GetElementSymbol(z)
        for a in range(1, 300):
            if table.GetMassForIsotope(z, a) > 0 or a % 37 == 0:
                edge.append(f"C[{a}{symbol}]")
    edge += [f"[{a}*]C(=O)O" for a in range(1, 60)] + ["[16*]c1ccccc1", "*CC[2*]"]
    edge += [".".join(["c1ccccc1"] * 200), ".".join(["CC(=O)O"] * 400), "C" * 1500]
    return [x for x in edge if Chem.MolFromSmiles(x) is not None]


def check_set(label, smis, executable, pool, jobs) -> None:
    """Compares every mode on molecules given as RDKit SMILES (RDKit reads
    them again, so atoms are in the order we see them)."""
    outputs = []
    for mode in MODES:
        rows, _ = checklib.run_lines([executable, *mode[1]], smis, jobs)
        outputs.append(rows)
    jobs_list = [(s, [rows[k] for rows in outputs]) for k, s in enumerate(smis)]
    results = checklib.parallel_map(pool, compare, jobs_list, 20)
    stats = Counter(n=len(smis))
    examples = {}
    for m in range(len(MODES)):
        for outcomes in results:
            if outcomes[m] is not None:
                key, example = outcomes[m]
                stats[key] += 1
                examples.setdefault(key, example)
    print(f"== {label}: {dict(stats)}")
    for key, example in examples.items():
        print(f"   {key}: {example}")


def check_similarity(smiles, executable, jobs) -> None:
    """Random pairs, compared by our similarity functions and RDKit's."""
    random.seed(1)
    smis = [Chem.MolToSmiles(Chem.MolFromSmiles(s)) for s in smiles]
    rows, _ = checklib.run_lines([executable, "counts", "2"], smis, jobs)
    smis = [s for s, row in zip(smis, rows) if not row.startswith("ERROR")]
    mols = [Chem.MolFromSmiles(s) for s in smis]
    gen = G.GetMorganGenerator(radius=2, fpSize=2048)
    bits = [gen.GetFingerprint(m) for m in mols]
    counts = [gen.GetSparseCountFingerprint(m) for m in mols]
    pairs = [
        (random.randrange(len(mols)), random.randrange(len(mols))) for _ in range(20000)
    ]
    rows, _ = checklib.run_lines(
        [executable, "similarity"], [f"{smis[i]} {smis[j]}" for i, j in pairs], jobs
    )
    worst = 0.0
    for (i, j), row in zip(pairs, rows):
        ours = [float(x) for x in row.split()]
        theirs = [
            DataStructs.TanimotoSimilarity(bits[i], bits[j]),
            DataStructs.TanimotoSimilarity(counts[i], counts[j]),
            DataStructs.DiceSimilarity(bits[i], bits[j]),
            DataStructs.DiceSimilarity(counts[i], counts[j]),
            DataStructs.CosineSimilarity(bits[i], bits[j]),
            DataStructs.TverskySimilarity(bits[i], bits[j], 0.3, 0.7),
        ]
        worst = max(worst, *(abs(x - y) for x, y in zip(ours, theirs)))
    print(
        "== similarity on 20,000 random pairs (Tanimoto and Dice on bits and counts, "
        f"cosine, Tversky): largest difference {worst:.2g}"
    )


def main() -> None:
    args = checklib.argument_parser(__doc__).parse_args()
    executable = checklib.build("fingerprint")
    smiles = [
        line.split()[0] for line in open(checklib.smiles_file(args)) if line.strip()
    ]
    smiles = [s for s in smiles if Chem.MolFromSmiles(s) is not None]
    with checklib.make_pool(args.jobs) as pool:
        isomers = checklib.parallel_map(pool, isomers_of, smiles, 20)
        stereo = [s for found in isomers for s in found]
        nci = [Chem.MolToSmiles(Chem.MolFromSmiles(s)) for s in smiles]
        edge = [Chem.MolToSmiles(Chem.MolFromSmiles(s)) for s in edge_cases()]
        for label, molecules in [
            ("NCI", nci),
            ("stereoisomers", stereo),
            ("edge cases", edge),
        ]:
            check_set(label, molecules, executable, pool, args.jobs)
    check_similarity(smiles, executable, args.jobs)


if __name__ == "__main__":
    main()
