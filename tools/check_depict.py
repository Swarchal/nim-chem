# /// script
# requires-python = ">=3.10"
# dependencies = ["rdkit"]
# ///
"""Cross-check 2D layouts against RDKit.

Usage: uv run tools/check_depict.py [smiles_file] [--sheet FILE.html]
[--jobs N] (defaults to RDKit's bundled NCI first_5K.smi). Builds
tools/drivers/molconvert and examples/depict.

For the NCI molecules and the stereoisomers RDKit enumerates from them:
  * stereo through the drawing: RDKit reads our SD files (laid out from
    SMILES; wedges and double-bond geometry, as RDKit reads 2D molfiles)
    as the same molecule, stereo included;
  * layout quality, ours and RDKit's (Compute2DCoords), measured the same
    way: spread of bond lengths, molecules with clashing atoms (closer
    than 0.3 bond lengths) and with crossing bonds;
  * timing of the whole SMILES -> SD file run, and of RDKit's layout
    (summed over processes: use --jobs 1 to compare speeds).
With --sheet, also writes an HTML page with our drawing beside RDKit's for
100 random molecules, to look over.

Results: every NCI molecule reads back as the same structure, and all but
20 of the 3,302 stereoisomers with the same stereo (12 cage aminals; 4
bicyclo[2.2.2]octane bridgeheads RDKit reads differently; 4 ring double
bonds in bridged systems). Against RDKit's layouts: bond length spread
0.08% vs 0.34%, molecules with clashing atoms 2 vs 40 of 4,989, with
crossing bonds 72 vs 78 (stereoisomers 189 vs 136). Layout of the NCI set
takes 0.8 s (RDKit 0.7 s), SVG drawing 0.4 s (RDKit 3.2 s).
"""

import random
import time
from collections import Counter

from rdkit import Chem, RDLogger
from rdkit.Chem import rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D
from rdkit.Chem.EnumerateStereoisomers import (
    EnumerateStereoisomers,
    StereoEnumerationOptions,
)

import checklib

RDLogger.DisableLog("rdApp.*")
BATCH_SIZE = 100

Quality = tuple[float, bool, int]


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


def side(p, a, b) -> float:
    return (b.x - a.x) * (p.y - a.y) - (b.y - a.y) * (p.x - a.x)


def quality(molecule: Chem.Mol) -> Quality:
    """(bond-length spread, clash?, crossings) of a molecule's 2D coordinates."""
    conformer = molecule.GetConformer()
    n = molecule.GetNumAtoms()
    positions = [conformer.GetAtomPosition(i) for i in range(n)]
    bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in molecule.GetBonds()]
    lengths = [(positions[a] - positions[b]).Length() for a, b in bonds]
    if not lengths:
        return 0.0, False, 0
    mean = sum(lengths) / len(lengths)
    spread = (sum((x - mean) ** 2 for x in lengths) / len(lengths)) ** 0.5 / mean
    clash = False
    for i in range(n):
        for j in range(i + 1, n):
            if (
                molecule.GetBondBetweenAtoms(i, j) is None
                and (positions[i] - positions[j]).Length() < 0.3 * mean
            ):
                clash = True
                break
        if clash:
            break
    crossings = 0
    for k, (a1, b1) in enumerate(bonds):
        for a2, b2 in bonds[k + 1 :]:
            if len({a1, b1, a2, b2}) < 4:
                continue
            p1, p2, p3, p4 = positions[a1], positions[b1], positions[a2], positions[b2]
            if (
                side(p3, p1, p2) * side(p4, p1, p2) < 0
                and side(p1, p3, p4) * side(p2, p3, p4) < 0
            ):
                crossings += 1
    return spread, clash, crossings


def summary(qualities: list[Quality]) -> str:
    n = len(qualities)
    spread = sum(q[0] for q in qualities) / n
    clashes = sum(q[1] for q in qualities)
    crossed = sum(q[2] > 0 for q in qualities)
    return (
        f"bond spread {spread:.4f}, "
        f"clashes {clashes} ({100 * clashes / n:.1f}%), "
        f"with crossings {crossed} ({100 * crossed / n:.1f}%)"
    )


def check_block(job: tuple[str, str]) -> tuple[str, tuple | None, Quality | None]:
    """One SD record of ours against the SMILES it was laid out from:
    (stat, example, quality of our layout)."""
    block, smiles = job
    back = Chem.MolFromMolBlock(block)
    if back is None:
        return "RDKit can't read", smiles, None
    layout = quality(Chem.MolFromMolBlock(block, sanitize=False, removeHs=False))
    molecule = Chem.MolFromSmiles(smiles)
    if Chem.MolToSmiles(back) == Chem.MolToSmiles(molecule):
        return "read", None, layout
    flat = Chem.MolToSmiles(back, isomericSmiles=False) == Chem.MolToSmiles(
        molecule, isomericSmiles=False
    )
    key = "stereo differs" if flat else "structure differs"
    return key, (Chem.MolToSmiles(molecule), Chem.MolToSmiles(back)), layout


def rdkit_layout(smiles: str) -> tuple[Quality, float]:
    """The quality of RDKit's layout and the seconds it took."""
    molecule = Chem.MolFromSmiles(smiles)
    start = time.perf_counter()
    rdDepictor.Compute2DCoords(molecule)
    seconds = time.perf_counter() - start
    return quality(molecule), seconds


def check(label: str, inputs: list[str], molconvert: str, pool, jobs: int) -> None:
    """`inputs`: SMILES as RDKit read them (so its atom order is theirs)."""
    smis = [Chem.MolToSmiles(Chem.MolFromSmiles(s)) for s in inputs]
    lines = [f"{s} {k}" for k, s in enumerate(smis)]
    texts = ["\n".join(chunk) + "\n" for chunk in checklib.chunks(lines, BATCH_SIZE)]
    outputs, ours_time = checklib.run_texts([molconvert, "smi2sdf"], texts, jobs)
    blocks = []
    for output in outputs:
        for block in output.split("$$$$\n"):
            if block.strip():
                k = int(block.split("\n", 1)[0])
                blocks.append((block, inputs[k]))
    stats = Counter(n=len(inputs))
    examples = {}
    ours_quality = []
    for key, example, layout in checklib.parallel_map(pool, check_block, blocks, 20):
        if key == "RDKit can't read":
            stats[key] += 1
            examples.setdefault(key, example)
            continue
        stats["read"] += 1
        if key != "read":
            stats[key] += 1
            examples.setdefault(key, example)
        ours_quality.append(layout)
    rdkit_results = checklib.parallel_map(pool, rdkit_layout, inputs, 20)
    rdkit_quality = [q for q, _ in rdkit_results]
    rdkit_time = sum(seconds for _, seconds in rdkit_results)
    print(f"== {label}: {dict(stats)}")
    for key, example in examples.items():
        print(f"   {key}: {example}")
    print(f"   ours:  {summary(ours_quality)}; SMILES -> SD file {ours_time:.2f} s")
    print(f"   RDKit: {summary(rdkit_quality)}; Compute2DCoords {rdkit_time:.2f} s")


def write_sheet(path: str, inputs: list[str], depict: str) -> None:
    sample = [Chem.MolFromSmiles(s) for s in random.sample(inputs, 100)]
    smis = [Chem.MolToSmiles(m) for m in sample]
    ours, _ = checklib.run_lines([depict, "lines"], smis, 1, len(smis))
    rows = []
    for s, molecule, svg in zip(smis, sample, ours):
        drawer = rdMolDraw2D.MolDraw2DSVG(300, 220)
        drawer.DrawMolecule(molecule)
        drawer.FinishDrawing()
        rdkit_svg = drawer.GetDrawingText().split("?>", 1)[-1]
        ours_svg = svg.split("?>", 1)[-1]
        rows.append(
            f"<tr><td>{ours_svg}</td><td>{rdkit_svg}</td><td><code>{s}</code></td></tr>"
        )
    with open(path, "w") as file:
        file.write(
            "<!doctype html><meta charset='utf-8'><title>Layouts</title>"
            "<style>td{border:1px solid #ddd;vertical-align:middle} "
            "svg{max-width:300px;height:auto}"
            "code{font-size:11px;word-break:break-all}</style>"
            "<table><tr><th>ours</th><th>RDKit</th><th>SMILES</th></tr>"
            + "".join(rows)
            + "</table>"
        )
    print("wrote", path)


def main() -> None:
    parser = checklib.argument_parser(__doc__)
    parser.add_argument("--sheet", help="write an HTML page of layouts to this file")
    args = parser.parse_args()
    molconvert = checklib.build("tools/drivers/molconvert")
    depict = checklib.build("examples/depict")
    random.seed(1)
    lines = [
        line.split()[0] for line in open(checklib.smiles_file(args)) if line.strip()
    ]
    nci = [s for s in lines if Chem.MolFromSmiles(s) is not None]
    with checklib.make_pool(args.jobs) as pool:
        isomers = checklib.parallel_map(pool, isomers_of, nci, 20)
        stereo = [s for found in isomers for s in found]
        for label, inputs in [("NCI", nci), ("stereoisomers", stereo)]:
            check(label, inputs, molconvert, pool, args.jobs)
    if args.sheet:
        write_sheet(args.sheet, nci, depict)


if __name__ == "__main__":
    main()
