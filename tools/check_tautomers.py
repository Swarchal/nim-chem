# /// script
# requires-python = ">=3.10"
# dependencies = ["rdkit"]
# ///
"""Compare our tautomer enumeration and canonical tautomers with RDKit's.

Usage: uv run tools/check_tautomers.py [smiles_file] [--sample N] [--jobs N]
(defaults to RDKit's bundled NCI first_5K.smi). Builds tools/drivers/tautomers.

Both sides run on all CPUs (our driver as several processes, RDKit in a
process pool), and RDKit's results are cached in
~/.cache/nim-chem-checks per RDKit version and input list, so a re-run
only recomputes ours.

Inputs: the NCI molecules, a sample of their stereoisomers and some
hand-picked tautomeric molecules, each as RDKit's canonical SMILES and as a
randomised SMILES. For each, our output (read back by RDKit) is compared
with rdMolStandardize's TautomerEnumerator().Enumerate (as a set of
molecules) and Canonicalize, and with TautomerParent and SuperParent.

RDKit breaks score ties by its own canonical SMILES, and we by ours, so a
different canonical tautomer that is one of RDKit's tautomers with the same
score as RDKit's choice is counted separately as a tie-break difference.

Results (12,814 inputs; 4 unreadable: two ferrocenes with dative bonds and
the Mg chelate): the canonical tautomer is RDKit's for 12,759, a
same-score tie for 24 more, and differs for 27. The tautomer sets are the
same for 12,660; for 64 RDKit stops at its 1,000 rule applications (e.g.
folates) with a different partial set, and 86 differ through the Kekulé
structure the rules match. Tautomer parent agrees for 12,759, super parent
for 12,784. For the NCI set enumeration takes 33 s (RDKit 31 s) and
canonicalisation 31 s (31 s); a cached re-run about 2 minutes.
"""

import random
import time

import checklib
from rdkit import Chem, RDLogger
from rdkit.Chem.EnumerateStereoisomers import (
    EnumerateStereoisomers,
    StereoEnumerationOptions,
)
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")

CACHE_NAME = "tautomers-v3"  # change when rdkit_results changes
BATCH_SIZE = 25  # inputs per run of our driver
MAX_SHOWN = 15

HAND_PICKED = [
    "Oc1ccccc1",
    "O=C1CCCCC1",
    "CC(C)=O",
    "Oc1ccncc1",
    "Oc1ccccn1",
    "Oc1nccc2ccccc12",
    "Cc1ccc2[nH]cnc2c1",
    "c1ccc2[nH]ccc2c1",
    "Cc1cc(C)[nH]n1",
    "Cc1cc(O)[nH]n1",
    "Nc1ncnc2[nH]cnc12",
    "O=c1cc[nH]c(=O)[nH]1",
    "Cc1c[nH]c(=O)[nH]c1=O",
    "Nc1ccn(C2CC(O)C(CO)O2)c(=O)n1",
    "Nc1nc2[nH]cnc2c(=O)[nH]1",
    "O=c1[nH]c(=O)c2[nH]c(=O)[nH]c2[nH]1",
    "N[C@@H](C)C(=O)O",
    "C/C=C/C(=O)CC",
    "CC(C)=NO",
    "CC(=O)CC(C)=O",
    "CC(=O)CC(=O)OC",
    "OC1=C(O)C(=O)C=CC1=O",
    "O=C1C=CC(=O)C=C1",
    "Oc1ccc(O)cc1",
    "Oc1ccc(N=O)cc1",
    "ON=C1C=CC(=O)C=C1",
    "C=C=O",
    "CC#CO",
    "[C-]#[NH+]",
    "OC#N",
    "N=C=O",
    "OP(O)O",
    "O=[PH](O)O",
    "CC[N+](=O)[O-]",
    "NC(N)=N",
    "CN=C(N)N",
    "NC(=O)c1ccccc1",
    "CC(=O)Nc1ccccc1",
    "S=c1[nH]cccc1",
    "Sc1ccccn1",
    "O=C1CC=CO1",
    "Oc1ccco1",
    "O=C1NC(=O)C(=O)N1",
    "CCC(=O)C(C)=O",
    "Oc1cccc2ccccc12",
    "Nc1ccccn1",
    "N=c1cccc[nH]1",
    "CNC(=S)N",
    "c1ccc2c(c1)nc1ccccc1n2",
    "O=C(O)c1cccnc1",
    "OC(=O)C(=O)Cc1ccccc1",
    "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
    "O=C1N=CNC2=C1NC=N2",
]


def load_molecules(path: str) -> list[Chem.Mol]:
    molecules = []
    for line in open(path):
        fields = line.split()
        if fields:
            molecule = Chem.MolFromSmiles(fields[0])
            if molecule is not None:
                molecules.append(molecule)
    return molecules


def stereoisomers(
    molecules: list[Chem.Mol], generator: random.Random
) -> list[Chem.Mol]:
    """Up to two stereoisomers of each molecule with unassigned stereo."""
    options = StereoEnumerationOptions(onlyUnassigned=True, maxIsomers=2, rand=7)
    found = []
    for molecule in molecules:
        isomers = list(EnumerateStereoisomers(molecule, options=options))
        if len(isomers) > 1 or Chem.FindMolChiralCenters(molecule):
            found.extend(isomers)
    return generator.sample(found, min(len(found), 1500))


def rdkit_results(smiles: str) -> dict:
    """RDKit's tautomers, canonical tautomer and parents for one input, and
    the time they took."""
    enumerator = rdMolStandardize.TautomerEnumerator()
    molecule = Chem.MolFromSmiles(smiles)
    start = time.perf_counter()
    enumerated = enumerator.Enumerate(molecule)
    result = {
        "tautomers": sorted(Chem.MolToSmiles(t) for t in enumerated),
        "completed": enumerated.status
        == rdMolStandardize.TautomerEnumeratorStatus.Completed,
        "canonical": Chem.MolToSmiles(enumerator.Canonicalize(molecule)),
        "tautomer parent": Chem.MolToSmiles(rdMolStandardize.TautomerParent(molecule)),
        "super parent": Chem.MolToSmiles(rdMolStandardize.SuperParent(molecule)),
    }
    result["seconds"] = time.perf_counter() - start
    return result


def canonical(smiles: str) -> str | None:
    molecule = Chem.MolFromSmiles(smiles)
    return None if molecule is None else Chem.MolToSmiles(molecule)


def score(smiles: str | None) -> int | None:
    """RDKit's tautomer score (without its filtering of terms by input)."""
    molecule = None if smiles is None else Chem.MolFromSmiles(smiles)
    if molecule is None:
        return None
    return (
        rdMolStandardize.ScoreRings(molecule)
        + rdMolStandardize.ScoreSubstructs(molecule)
        + rdMolStandardize.ScoreHeteroHs(molecule)
    )


def compare(job: tuple[str, list[str] | None, dict]) -> list[tuple[str, str | None]]:
    """For one input, (check, failure message or None if it agrees) for
    each check."""
    smiles, row, expected = job
    if row is None or row[0] == "ERROR":
        return [("read", f"{smiles}: {row}")]
    our_canonical, our_tautomer_parent, our_super_parent, our_list = row
    outcomes: list[tuple[str, str | None]] = [("read", None)]
    expected_tautomers = set(expected["tautomers"])
    our_tautomers = {canonical(t) for t in our_list.split(" ")}
    if our_tautomers == expected_tautomers:
        outcomes.append(("enumerate", None))
    else:
        missing = sorted(expected_tautomers - our_tautomers)
        extra = sorted(map(str, our_tautomers - expected_tautomers))
        key = "enumerate" if expected["completed"] else "enumerate, RDKit at its limits"
        outcomes.append((key, f"{smiles}\n    missing {missing}\n    extra {extra}"))
    got = canonical(our_canonical)
    if got == expected["canonical"]:
        outcomes.append(("canonical", None))
    else:
        message = f"{smiles}: got {got}, expected {expected['canonical']}"
        if got in expected_tautomers and score(got) == score(expected["canonical"]):
            outcomes.append(("canonical tie-break", message))
        else:
            outcomes.append(("canonical", message))
    for key, ours_value in [
        ("tautomer parent", our_tautomer_parent),
        ("super parent", our_super_parent),
    ]:
        got = canonical(ours_value)
        if got == expected[key]:
            outcomes.append((key, None))
        else:
            outcomes.append((key, f"{smiles}: got {got}, expected {expected[key]}"))
    return outcomes


def main() -> None:
    parser = checklib.argument_parser(__doc__)
    parser.add_argument("--sample", type=int, help="check only this many inputs")
    args = parser.parse_args()
    executable = checklib.build("tools/drivers/tautomers")
    generator = random.Random(42)
    molecules = load_molecules(checklib.smiles_file(args))
    molecules += stereoisomers(molecules, generator)
    molecules += [Chem.MolFromSmiles(smiles) for smiles in HAND_PICKED]
    inputs = []
    for molecule in molecules:
        inputs.append(Chem.MolToSmiles(molecule))
        inputs.append(Chem.MolToSmiles(molecule, doRandom=True))
    inputs = list(dict.fromkeys(inputs))
    if args.sample and args.sample < len(inputs):
        inputs = generator.sample(inputs, args.sample)
    print(f"{len(inputs)} inputs, {args.jobs} processes")

    start = time.perf_counter()
    output, our_time = checklib.run_lines(
        [executable], inputs, args.jobs, batch_size=BATCH_SIZE
    )
    ours = {}
    for line in output:
        fields = line.split("\t")
        ours[fields[0]] = fields[1:]
    with checklib.make_pool(args.jobs) as pool:
        results = checklib.cached(
            CACHE_NAME, rdkit_results, inputs, pool, not args.no_cache, chunksize=4
        )
        expected = dict(zip(inputs, results))
        jobs = [(smiles, ours.get(smiles), expected[smiles]) for smiles in inputs]
        all_outcomes = checklib.parallel_map(pool, compare, jobs, chunksize=20)
    counts = {
        key: 0
        for key in [
            "read",
            "enumerate",
            "enumerate, RDKit at its limits",
            "canonical",
            "canonical tie-break",
            "tautomer parent",
            "super parent",
        ]
    }
    failures: dict[str, list[str]] = {key: [] for key in counts}
    for outcomes in all_outcomes:
        for key, message in outcomes:
            if message is None:
                counts[key] += 1
            else:
                failures[key].append(message)
    for key in ["canonical tie-break", "enumerate, RDKit at its limits"]:
        counts[key] = len(failures[key])

    total = len(inputs)
    for key, count in counts.items():
        print(f"{key}: {count}/{total}")
        for line in failures[key][:MAX_SHOWN]:
            print("  ", line)
    rdkit_time = sum(result["seconds"] for result in expected.values())
    print(
        f"time on one CPU, all four results: ours {our_time:.1f} s, "
        f"RDKit {rdkit_time:.1f} s; whole check {time.perf_counter() - start:.1f} s"
    )


if __name__ == "__main__":
    main()
