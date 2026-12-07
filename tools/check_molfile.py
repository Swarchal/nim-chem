# /// script
# requires-python = ">=3.10"
# dependencies = ["rdkit"]
# ///
"""Cross-check molfile / SD file reading and writing against RDKit.

Usage: uv run tools/check_molfile.py [smiles_file] [--jobs N]
(defaults to RDKit's bundled NCI first_5K.smi). Builds tools/drivers/molconvert.

Sets: the NCI molecules, plus the stereoisomers RDKit enumerates from those
with potential stereo, each written by RDKit as
  * a V2000 SD file with 2D coordinates (RDKit's layout and wedges),
  * a V3000 SD file with 2D coordinates,
  * a V2000 SD file with 3D coordinates (ETKDG, a sample of the stereo set),
    without and with hydrogen atoms.
For each, our reading must give the same structure as RDKit's reading of the
same file (compared as RDKit canonical isomeric SMILES of our SMILES output),
and the name and data items must survive. Then our rewrite of the file
(V2000 and V3000) must read back in RDKit as the same structure, also with
hydrogens added (`--addhs`: checks their placement keeps the stereo). Finally,
SD files we write from SMILES (laid out in 2D) must read back as the same
structure, stereo included, in RDKit and in our reader (see
tools/check_depict.py for the layouts themselves), and our SMILES
with hydrogens added must read back in RDKit as the input.

Results: our reading agrees with RDKit's on every molecule except the two
whose bonds we don't support (a ferrocene with dative bonds, the Mg
chelate), the 12 cage aminals, 4 skewed cage drawings and one
pseudoasymmetric phosphorus in 3D (563 embedded stereoisomers); names and
data items all survive; every rewritten file reads back in RDKit as the
same structure, with or without hydrogens. SD files written from SMILES
read back in RDKit with the same constitution, and in our reader with the
same stereo apart from double-bond E/Z.
"""

import io
import random
import subprocess
from collections import Counter

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
from rdkit.Chem.EnumerateStereoisomers import (
    EnumerateStereoisomers,
    StereoEnumerationOptions,
)

import checklib

RDLogger.DisableLog("rdApp.*")
CHUNK = 100  # SD records per job
REWRITE_FLAGS = [(), ("--v3000",), ("--addhs",)]
EXECUTABLE = ""  # set in main(); worker processes inherit it


def run(mode: str, text: str, *flags: str) -> str:
    return subprocess.run(
        [EXECUTABLE, mode, *flags],
        input=text,
        capture_output=True,
        text=True,
        check=True,
    ).stdout


def canon(smiles: str, isomeric: bool = True) -> str | None:
    molecule = Chem.MolFromSmiles(smiles)
    return (
        None
        if molecule is None
        else Chem.MolToSmiles(molecule, isomericSmiles=isomeric)
    )


def record(job: tuple[int, Chem.Mol, bool]) -> str:
    """One SD record as RDKit writes it, with a name and two data items."""
    k, molecule, v3000 = job
    molecule = Chem.Mol(molecule)
    molecule.SetProp("_Name", f"mol{k}")
    molecule.SetProp("index", str(k))
    molecule.SetProp("multi line", f"first\nsecond {k}")
    block = Chem.MolToV3KMolBlock(molecule) if v3000 else Chem.MolToMolBlock(molecule)
    return block + f"> <index>\n{k}\n\n> <multi line>\nfirst\nsecond {k}\n\n$$$$\n"


def rdkit_read(text: str) -> list[Chem.Mol | None]:
    return list(Chem.ForwardSDMolSupplier(io.BytesIO(text.encode())))


def check_read_chunk(job: tuple[int, list[str]]) -> list[list[tuple]]:
    """Reading and rewriting a chunk of records (the first numbered
    `offset`): per phase (reading, then each rewrite), (stat, example) for
    every failure in record order."""
    offset, records = job
    text = "".join(records)
    expected = [
        Chem.MolToSmiles(m) if m is not None else None for m in rdkit_read(text)
    ]
    rows = run("sdf2smi", text).splitlines()
    reading = []
    for i, (row, exp) in enumerate(zip(rows, expected)):
        k = offset + i
        fields = row.split("\t")
        if fields[0] == "ERROR":
            reading.append(("read_error", (k, fields[1])))
            continue
        if exp is None:
            continue
        if canon(fields[0]) != exp:
            reading.append(("structure", (k, fields[0], exp)))
        if fields[1] != f"mol{k}" or fields[2:] != [
            f"index={k}",
            f"multi line=first\\nsecond {k}",
        ]:
            reading.append(("props", (k, fields[1:])))
    phases = [reading]
    # rewrite with our writer, read back in RDKit
    for flags in REWRITE_FLAGS:
        back = rdkit_read(run("sdf2sdf", text, *flags))
        key = "rewrite" + "".join(flags)
        good = {r.GetProp("_Name"): Chem.MolToSmiles(r) for r in back if r is not None}
        failures = []
        for i, exp in enumerate(expected):
            k = offset + i
            if exp is not None and good.get(f"mol{k}") != exp:
                failures.append((key, (k, good.get(f"mol{k}"), exp)))
        phases.append(failures)
    return phases


def check_read(label, molecules, pool, v3000=False) -> None:
    records = checklib.parallel_map(
        pool, record, [(k, m, v3000) for k, m in enumerate(molecules)], 20
    )
    jobs = [(k, records[k : k + CHUNK]) for k in range(0, len(records), CHUNK)]
    results = checklib.parallel_map(pool, check_read_chunk, jobs, 1)
    stats = Counter(n=len(records))
    examples = {}
    for phase in range(1 + len(REWRITE_FLAGS)):
        for phases in results:
            for key, example in phases[phase]:
                stats[key] += 1
                examples.setdefault(key, example)
    print(f"== {label}: {dict(stats)}")
    for key, example in examples.items():
        print(f"   {key}: {example}")


def check_written_chunk(job: tuple[int, list[str]]) -> list[tuple]:
    """SD files we write from a chunk of SMILES (the first numbered
    `offset`), read back by RDKit and by us: (stat, SMILES, our SMILES) per
    difference, and "written" once per record written."""
    offset, smis = job
    text = run("smi2sdf", "\n".join(f"{s} {offset + i}" for i, s in enumerate(smis)))
    ours = {}
    for line in run("sdf2smi", text).splitlines():
        fields = line.split("\t")
        if fields[0] != "ERROR":
            ours[int(fields[1])] = fields[0]
    back = {int(r.GetProp("_Name")): r for r in rdkit_read(text) if r is not None}
    events = []
    for i, s in enumerate(smis):
        k = offset + i
        if k not in ours:
            continue
        events.append(("written", None, None))
        r, o = back.get(k), ours[k]
        if r is None or Chem.MolToSmiles(r, isomericSmiles=False) != canon(s, False):
            events.append(("rdkit_constitution", s, o))
        elif Chem.MolToSmiles(r) != canon(s):
            events.append(("rdkit_stereo", s, o))
        if canon(o) != canon(s):
            events.append(("our_roundtrip", s, o))
    return events


def compare_with_hydrogens(job: tuple[str, str]) -> str | None:
    smiles, row = job
    if row.startswith("ERROR"):
        return "error"
    return "changed" if canon(row) != canon(smiles) else None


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


def embed(smiles: str) -> Chem.Mol | None:
    """The molecule with hydrogens and 3D coordinates (ETKDG), or None.
    (Given as SMILES: a molecule passed between processes can embed
    differently.)"""
    with_hydrogens = Chem.AddHs(Chem.MolFromSmiles(smiles))
    if AllChem.EmbedMolecule(with_hydrogens, randomSeed=7) == 0:
        return with_hydrogens
    return None


def main() -> None:
    global EXECUTABLE
    args = checklib.argument_parser(__doc__).parse_args()
    EXECUTABLE = checklib.build("tools/drivers/molconvert")
    random.seed(1)
    smiles = [
        line.split()[0] for line in open(checklib.smiles_file(args)) if line.strip()
    ]
    mols = [m for m in (Chem.MolFromSmiles(s) for s in smiles) if m is not None]
    with checklib.make_pool(args.jobs) as pool:
        readable = [s for s in smiles if Chem.MolFromSmiles(s) is not None]
        isomers = checklib.parallel_map(pool, isomers_of, readable, 20)
        stereo_smiles = [
            s for found in isomers for s in found if Chem.MolFromSmiles(s) is not None
        ]
        stereo = [Chem.MolFromSmiles(s) for s in stereo_smiles]

        check_read("NCI, V2000 2D", mols, pool)
        check_read("NCI, V3000 2D", mols, pool, v3000=True)
        check_read("stereoisomers, V2000 2D", stereo, pool)
        check_read("stereoisomers, V3000 2D", stereo, pool, v3000=True)
        sample = random.sample(stereo_smiles, 600)
        embedded = [m for m in checklib.parallel_map(pool, embed, sample, 4) if m]
        check_read(
            f"stereoisomers, V2000 3D ({len(embedded)} embedded)",
            [Chem.RemoveHs(m) for m in embedded],
            pool,
        )
        check_read("stereoisomers, V2000 3D with H atoms", embedded, pool)

        # writing from SMILES: laid out in 2D
        for label, ms in [("NCI", mols), ("stereoisomers", stereo)]:
            # name each record by its line so skipped SMILES don't shift the rest
            smis = [Chem.MolToSmiles(m) for m in ms]
            jobs = [(k, smis[k : k + CHUNK]) for k in range(0, len(smis), CHUNK)]
            stats = Counter(n=len(smis), not_written=len(smis))
            shown = 0
            for events in checklib.parallel_map(pool, check_written_chunk, jobs, 1):
                for key, s, o in events:
                    if key == "written":
                        stats["not_written"] -= 1
                        continue
                    stats[key] += 1
                    if key == "our_roundtrip" and shown < 3:
                        print("   ", s, o)
                        shown += 1
            print(f"== {label}, written from SMILES (2D layout): {dict(stats)}")

        # hydrogens added to molecules from SMILES
        for label, ms in [("NCI", mols), ("stereoisomers", stereo)]:
            smis = [Chem.MolToSmiles(m) for m in ms]
            rows, _ = checklib.run_lines(
                [EXECUTABLE, "smi2smi", "--addhs"], smis, args.jobs
            )
            stats = Counter(n=len(smis))
            shown = 0
            outcomes = checklib.parallel_map(
                pool, compare_with_hydrogens, list(zip(smis, rows)), 50
            )
            for s, row, outcome in zip(smis, rows, outcomes):
                if outcome is None:
                    continue
                stats[outcome] += 1
                if outcome == "changed" and shown < 3:
                    print("   ", s, row)
                    shown += 1
            print(f"== {label}, hydrogens added (SMILES): {dict(stats)}")


if __name__ == "__main__":
    main()
