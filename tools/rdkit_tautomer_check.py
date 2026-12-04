# /// script
# requires-python = ">=3.10"
# dependencies = ["rdkit"]
# ///
"""Compare our tautomer enumeration and canonical tautomers with RDKit's.

Usage: uv run tools/rdkit_tautomer_check.py [smiles_file] [--sample N] [--jobs N]
(defaults to RDKit's bundled NCI first_5K.smi). Builds examples/tautomers.

Both sides run on all CPUs (our example as several processes, RDKit in a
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

import argparse
import hashlib
import json
import multiprocessing
import multiprocessing.pool
import os
import random
import subprocess
import time

import rdkit
from rdkit import Chem, RDConfig, RDLogger
from rdkit.Chem.EnumerateStereoisomers import (
    EnumerateStereoisomers,
    StereoEnumerationOptions,
)
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EXECUTABLE = os.path.join(ROOT, "examples", "tautomers")
CACHE_FORMAT = 2  # bump when rdkit_results changes
BATCH_SIZE = 25  # inputs per run of our example
CACHE_DIR = os.path.join(
    os.environ.get("XDG_CACHE_HOME", os.path.expanduser("~/.cache")), "nim-chem-checks"
)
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


def build() -> None:
    source = os.path.join(ROOT, "examples", "tautomers.nim")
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


def run_ours(batch: list[str]) -> tuple[dict[str, list[str]], float]:
    """Our results for a batch of inputs, and the time they took."""
    start = time.perf_counter()
    result = subprocess.run(
        [EXECUTABLE],
        input="\n".join(batch) + "\n",
        capture_output=True,
        text=True,
        check=True,
    )
    rows = {}
    for line in result.stdout.splitlines():
        fields = line.split("\t")
        rows[fields[0]] = fields[1:]
    return rows, time.perf_counter() - start


def init_worker() -> None:
    RDLogger.DisableLog("rdApp.*")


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


def all_rdkit_results(
    inputs: list[str], pool: multiprocessing.pool.Pool, use_cache: bool = True
) -> dict:
    """RDKit's results for every input, computed in parallel, or read from
    a cache kept per RDKit version and input list (RDKit's answers don't
    change while ours are being worked on)."""
    key = hashlib.sha1("\n".join(inputs).encode()).hexdigest()[:16]
    path = os.path.join(
        CACHE_DIR, f"tautomers-v{CACHE_FORMAT}-{rdkit.__version__}-{key}.json"
    )
    if use_cache and os.path.exists(path):
        with open(path) as cache:
            return json.load(cache)
    results = dict(zip(inputs, pool.imap(rdkit_results, inputs, chunksize=4)))
    os.makedirs(CACHE_DIR, exist_ok=True)
    with open(path, "w") as cache:
        json.dump(results, cache)
    return results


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
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "smiles_file",
        nargs="?",
        default=os.path.join(RDConfig.RDDataDir, "NCI", "first_5K.smi"),
    )
    parser.add_argument("--sample", type=int, help="check only this many inputs")
    parser.add_argument(
        "--jobs", type=int, default=os.cpu_count(), help="processes (default: all CPUs)"
    )
    parser.add_argument(
        "--no-cache", action="store_true", help="recompute RDKit's results"
    )
    args = parser.parse_args()
    build()
    generator = random.Random(42)
    molecules = load_molecules(args.smiles_file)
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
    batches = [inputs[k : k + BATCH_SIZE] for k in range(0, len(inputs), BATCH_SIZE)]
    with multiprocessing.Pool(args.jobs, initializer=init_worker) as pool:
        ours = {}
        our_time = 0.0
        for rows, seconds in pool.imap_unordered(run_ours, batches):
            ours.update(rows)
            our_time += seconds
        expected = all_rdkit_results(inputs, pool, not args.no_cache)
        jobs = [(smiles, ours.get(smiles), expected[smiles]) for smiles in inputs]
        all_outcomes = pool.map(compare, jobs, chunksize=20)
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
