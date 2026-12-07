# /// script
# requires-python = ">=3.10"
# dependencies = ["rdkit"]
# ///
"""Cross-check substructure search against RDKit.

Usage: uv run tools/check_smarts.py [smiles_file] [--jobs N]
(defaults to RDKit's bundled NCI first_5K.smi). Builds tools/drivers/smartsmatch.

Runs every SMARTS pattern bundled with RDKit (Crippen logP/MR types,
fragment descriptors, R. Lewis' filters, WEHI PAINS) against every molecule
and compares the uniquified matches with RDKit's `GetSubstructMatches`:
the same atom sets, and every reported tuple (query atom -> molecule atom)
a real match.

Then matching with `useChirality` on the stereoisomers RDKit enumerates
from the molecules with potential stereo (as in rdkit_crosscheck.py): each
isomer against every isomer of the same molecule as a whole-molecule query,
and against fragment queries made of each stereocentre with all, or all but
one, of its neighbours. Both toolkits number atoms in SMILES input
order, so the lists are compared directly.

Results: all 1,103 patterns parse, and of the 5.5 million (molecule,
pattern) pairs 4 give different matches, all from the molecule: RDKit
charge-separates perchloric acid when reading it, and treats ferrocene's
bonds to Fe differently. Matching with useChirality agrees on 160,808
(stereoisomer, query) pairs apart from the 12 cage aminals. The run takes
about as long as RDKit's (roughly 4 s per 1,000 molecules for all
patterns).
"""

import csv
import functools
import os
import random
import tempfile
from collections import Counter

from rdkit import Chem, RDConfig, RDLogger
from rdkit.Chem.EnumerateStereoisomers import (
    EnumerateStereoisomers,
    StereoEnumerationOptions,
)

import checklib

RDLogger.DisableLog("rdApp.*")


def patterns() -> list[tuple[str, str]]:
    """(source, SMARTS) for every pattern RDKit bundles and can parse."""
    data = RDConfig.RDDataDir
    found = []
    for line in open(os.path.join(data, "Crippen.txt")):
        if line.strip() and not line.startswith("#"):
            found.append(("crippen", line.split("\t")[1]))
    for line in open(os.path.join(data, "FragmentDescriptors.csv")):
        fields = line.rstrip("\n").split("\t")
        if len(fields) > 2 and not line.startswith("#"):
            found.append(("fragment", fields[2]))
    for line in open(os.path.join(data, "SmartsLib", "RLewis_smarts.txt")):
        if line.strip() and not line.startswith("#"):
            found.append(("lewis", line.split()[0]))
    for row in csv.reader(open(os.path.join(data, "Pains", "wehi_pains.csv"))):
        found.append(("pains", row[0]))
    return [(source, s) for source, s in found if Chem.MolFromSmarts(s) is not None]


@functools.cache
def rdkit_patterns() -> list[Chem.Mol]:
    """The patterns as RDKit queries, parsed once per process."""
    return [Chem.MolFromSmarts(smarts) for _, smarts in patterns()]


def compare_matches(line: str) -> tuple[bool, int, list[int], list[tuple]]:
    """For one molecule's line of our output: whether we couldn't read it,
    the pairs checked, the patterns we couldn't parse, and (pattern,
    example) for each pattern whose matches differ."""
    fields = line.split("\t")
    smiles = fields[0]
    if fields[1:] == ["ERROR"]:
        return True, 0, [], []
    molecule = Chem.MolFromSmiles(smiles)
    checked = 0
    unparsed = []
    differences = []
    for k, (field, query) in enumerate(zip(fields[1:], rdkit_patterns())):
        if field == "PATERR":
            unparsed.append(k)
            continue
        checked += 1
        ours = (
            sorted(tuple(map(int, x.split(","))) for x in field.split(";"))
            if field
            else []
        )
        # uniquified matches keep one tuple per atom set, and which one
        # depends on search order: compare atom sets, and check every tuple
        # is a genuine match
        theirs = molecule.GetSubstructMatches(query, maxMatches=100000)
        valid = (
            set(molecule.GetSubstructMatches(query, uniquify=False, maxMatches=100000))
            if ours
            else set()
        )
        if sorted(sorted(t) for t in ours) != sorted(sorted(t) for t in theirs) or any(
            t not in valid for t in ours
        ):
            differences.append((k, (smiles, len(ours), len(theirs))))
    return False, checked, unparsed, differences


def isomers_of(smiles: str) -> tuple[list[str], bool]:
    """SMILES of the stereoisomers of a molecule with stereocentres (one
    atom order for all), and whether it is a single fragment."""
    molecule = Chem.MolFromSmiles(smiles)
    if not Chem.FindMolChiralCenters(
        molecule, includeUnassigned=True, useLegacyImplementation=False
    ):
        return [], False
    options = StereoEnumerationOptions(onlyUnassigned=True, maxIsomers=4, unique=True)
    isomers = [
        Chem.MolToSmiles(x, canonical=False)
        for x in EnumerateStereoisomers(molecule, options=options)
    ]
    return isomers, len(Chem.GetMolFrags(molecule)) == 1


def rdkit_chiral_match(pair: tuple[str, str]) -> bool:
    target, query = pair
    return Chem.MolFromSmiles(target).HasSubstructMatch(
        Chem.MolFromSmarts(query), useChirality=True
    )


def check_patterns(smiles, executable, pool, jobs) -> None:
    pats = patterns()
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as file:
        file.write("\n".join(s for _, s in pats) + "\n")
        pattern_file = file.name
    output, _ = checklib.run_lines([executable, pattern_file], smiles, jobs)
    os.unlink(pattern_file)

    unparsed = set()
    failures = Counter()
    examples = {}
    errors = 0
    checked = 0
    for error, count, bad_patterns, differences in checklib.parallel_map(
        pool, compare_matches, output, 4
    ):
        errors += error
        checked += count
        unparsed.update(bad_patterns)
        for k, example in differences:
            failures[k] += 1
            examples.setdefault(k, example)

    print(
        f"{len(pats)} patterns x {len(output)} molecules ({errors} unreadable), "
        f"{checked} pairs checked"
    )
    print(f"patterns we can't parse: {len(unparsed)}")
    for k in sorted(unparsed):
        print(f"  {pats[k][0]}: {pats[k][1]}")
    print(
        f"pairs with different matches: {sum(failures.values())} "
        f"over {len(failures)} patterns"
    )
    for k, n in failures.most_common():
        example_smiles, a, b = examples[k]
        print(
            f"  {n:5d} {pats[k][0]}: {pats[k][1]}\n"
            f"        e.g. {example_smiles}: ours {a}, RDKit {b}"
        )


def check_chirality(smiles, executable, pool, jobs) -> None:
    random.seed(1)
    pairs = []
    for isomer_smiles, single in checklib.parallel_map(pool, isomers_of, smiles, 20):
        # stereo re-perceived as from SMILES
        isomers = [Chem.MolFromSmiles(s) for s in isomer_smiles]
        isomers = [x for x in isomers if x is not None]
        if len(isomers) < 2:
            continue
        for target in isomers:
            target_smiles = Chem.MolToSmiles(target)
            pairs += [
                (target_smiles, Chem.MolToSmiles(q, doRandom=True)) for q in isomers
            ]
            for atom in target.GetAtoms():
                if atom.GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED:
                    continue
                neighbours = [n.GetIdx() for n in atom.GetNeighbors()]
                for drop in [None] + neighbours:
                    use = [atom.GetIdx()] + [n for n in neighbours if n != drop]
                    for q in isomers:
                        pairs.append(
                            (
                                target_smiles,
                                Chem.MolFragmentToSmiles(
                                    q,
                                    atomsToUse=use,
                                    isomericSmiles=True,
                                    canonical=False,
                                    rootedAtAtom=random.choice(use) if single else -1,
                                ),
                            )
                        )
    output, _ = checklib.run_lines(
        [executable, "--chiral"], [f"{t}\t{q}" for t, q in pairs], jobs, 2000
    )
    expected = checklib.parallel_map(pool, rdkit_chiral_match, pairs, 500)
    bad = Counter()
    for (target, _), ours, theirs in zip(pairs, output, expected):
        if ours != str(int(theirs)):
            bad[target] += 1
    print(
        f"\nuseChirality: {len(pairs)} (molecule, query) pairs, "
        f"{sum(bad.values())} differ over {len(bad)} molecules"
    )
    for target, n in bad.most_common():
        print(f"  {n:5d} {target}")


def main() -> None:
    args = checklib.argument_parser(__doc__).parse_args()
    executable = checklib.build("tools/drivers/smartsmatch")
    smiles = [
        line.split()[0] for line in open(checklib.smiles_file(args)) if line.strip()
    ]
    smiles = [s for s in smiles if Chem.MolFromSmiles(s) is not None]
    with checklib.make_pool(args.jobs) as pool:
        check_patterns(smiles, executable, pool, args.jobs)
        check_chirality(smiles, executable, pool, args.jobs)


if __name__ == "__main__":
    main()
