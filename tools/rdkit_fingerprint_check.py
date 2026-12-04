# /// script
# requires-python = ">=3.10"
# dependencies = ["rdkit"]
# ///
"""Cross-check fingerprints against RDKit.

Usage: uv run tools/rdkit_fingerprint_check.py [smiles_file] [--jobs N]
(defaults to RDKit's bundled NCI first_5K.smi). Builds examples/fingerprint.

For the NCI molecules and the stereoisomers RDKit enumerates from them,
compares, molecule by molecule:
  * the starting atom invariants (connectivity and feature),
  * unfolded count fingerprints (ECFP and FCFP, radius 0 to 3), without
    and with chirality (RDKit's default, legacy, stereo perception),
  * folded bit fingerprints (radius 2, 2048 and 1024 bits, without and
    with chirality),
  * per-atom pi electron counts and MACCS keys,
  * atom-pair and topological-torsion fingerprints: unfolded and folded
    counts, bits with and without count simulation, without and with
    chirality,
  * RDKit path fingerprints: unfolded counts and bits, with the default
    settings and with shorter, linear, hydrogen-free or bond-order-free
    paths,
  * pattern fingerprints (2048 and 1024 bits, plain and tautomeric),
  * layered fingerprints (all layers, the substructure layers, each
    ring and aromaticity layer alone, shorter paths),
  * Morgan, atom-pair, torsion, RDKit path and layered fingerprints with
    random fromAtoms and ignoreAtoms for each molecule,
  * custom atom and bond invariants, count simulation with other bounds,
    Morgan's onlyNonzeroInvariants and includeRedundantEnvironments,
  * 2D pharmacophores (Gobbi's, and a custom factory), bits and counts,
  * 3D atom pairs of molecules RDKit embeds,
and on edge cases (all isotopes RDKit knows and some it doesn't, labelled
dummy atoms, molecules with over 1,000 atoms matching a feature pattern),
plus similarities between random pairs (Tanimoto, Dice, cosine, Tversky),
computed by RDKit from its fingerprints and by our similarity functions
from ours.

Results: everything is identical to RDKit, on the NCI molecules, 3,302
stereoisomers and 4,382 edge cases (pharmacophores not on edge cases), and
for 20,000 random similarity pairs. 3D atom pairs agree for 597 of 598
embedded molecules; for the other, a five-coordinate phosphorus, RDKit
keeps an H atom for its trigonal-bipyramidal stereo, which we don't read.
Timings for the NCI set (ours vs RDKit): ECFP4 58 vs 116 ms, FCFP4 390 vs
763 ms, atom pairs 87 vs 252 ms, torsions 45 vs 326 ms, RDKit paths 2.9 vs
3.6 s, layered 3.7 vs 3.8 s, pattern 0.6 vs 0.8 s, MACCS 1.8 vs 3.1 s;
Tanimoto on all 25 million pairs 2.3 vs 3.4 s, or 1.0 s built with
--passC:-mpopcnt (or -march=native).
"""

import functools
import os
import random
import subprocess
import tempfile
from collections import Counter

from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import rdFingerprintGenerator as G
from rdkit.Chem import AllChem, ChemicalFeatures, MACCSkeys
from rdkit.Chem.Pharm2D import Generate, Gobbi_Pharm2D
from rdkit.Chem.Pharm2D.SigFactory import SigFactory
from rdkit.Chem import rdMolDescriptors as D
from rdkit.Chem.EnumerateStereoisomers import (
    EnumerateStereoisomers,
    StereoEnumerationOptions,
)

import checklib

RDLogger.DisableLog("rdApp.*")

# The comparisons made for every molecule: (name, our example's arguments,
# kind, options)
MODES = []
for _features in [False, True]:
    _tag = "feature" if _features else "connectivity"
    _flags = ["--features"] if _features else []
    MODES.append(
        (
            f"{_tag} invariants",
            ["invariants", *_flags],
            "invariants",
            {"features": _features},
        )
    )
    for _radius in range(4):
        MODES.append(
            (
                f"{_tag} counts r{_radius}",
                ["counts", str(_radius), *_flags],
                "morgan counts",
                {"radius": _radius, "features": _features, "chiral": False},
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
                "morgan counts",
                {"radius": _radius, "features": _features, "chiral": True},
            )
        )
for _bits in [2048, 1024]:
    for _chiral in [False, True]:
        MODES.append(
            (
                f"{'chiral ' if _chiral else ''}bits {_bits}",
                ["bits", "2", str(_bits), *(["--chiral"] if _chiral else [])],
                "morgan bits",
                {"bits": _bits, "chiral": _chiral},
            )
        )
MODES.append(("pi electrons", ["pi"], "pi", {}))
MODES.append(("MACCS keys", ["maccs"], "maccs", {}))
for _kind in ["atom pair", "torsion"]:
    _short = "ap" if _kind == "atom pair" else "tt"
    for _chiral in [False, True]:
        _flags = ["--chiral"] if _chiral else []
        _tag = f"{'chiral ' if _chiral else ''}{_kind}"
        for _bits in [0, 2048]:
            MODES.append(
                (
                    f"{_tag} counts {_bits or 'unfolded'}",
                    [f"{_short}counts", str(_bits), *_flags],
                    f"{_kind} counts",
                    {"bits": _bits, "chiral": _chiral},
                )
            )
        for _bits, _simulation in [(2048, True), (1024, True), (2048, False)]:
            MODES.append(
                (
                    f"{_tag} bits {_bits}{'' if _simulation else ' no count simulation'}",
                    [f"{_short}bits", str(_bits), *_flags]
                    + ([] if _simulation else ["--nosim"]),
                    f"{_kind} bits",
                    {"bits": _bits, "chiral": _chiral, "simulation": _simulation},
                )
            )
for _path_options in [
    {},
    {"maxPath": 5},
    {"branchedPaths": False},
    {"useHs": False},
    {"useBondOrder": False},
]:
    _path_args = [str(_path_options.get("maxPath", 7))]
    _path_args += ["--linear"] if "branchedPaths" in _path_options else []
    _path_args += ["--noHs"] if "useHs" in _path_options else []
    _path_args += ["--nobondorder"] if "useBondOrder" in _path_options else []
    _tag = " ".join(f"{k}={v}" for k, v in _path_options.items())
    MODES.append(
        (
            f"RDKit path counts {_tag}".strip(),
            ["rdkitcounts", *_path_args, "0"],
            "rdkit counts",
            {"bits": 0, **_path_options},
        )
    )
    MODES.append(
        (
            f"RDKit path bits {_tag}".strip(),
            ["rdkitbits", *_path_args, "2048"],
            "rdkit bits",
            {"bits": 2048, **_path_options},
        )
    )
MODES.append(
    ("RDKit path bits 1024", ["rdkitbits", "7", "1024"], "rdkit bits", {"bits": 1024})
)
# custom invariants, count bounds and the other generator options
MODES += [
    (
        "feature Morgan counts r3 onlyNonzeroInvariants",
        ["counts", "3", "--features", "--nonzero"],
        "morgan counts",
        {
            "radius": 3,
            "features": True,
            "chiral": False,
            "extras": {"onlyNonzeroInvariants": True},
        },
    ),
    (
        "Morgan counts includeRedundantEnvironments",
        ["counts", "2", "--redundant"],
        "morgan counts",
        {
            "radius": 2,
            "chiral": False,
            "extras": {"includeRedundantEnvironments": True},
        },
    ),
    (
        "Morgan counts GetMorganAtomInvGen(False)",
        ["counts", "2", "--noring"],
        "morgan counts",
        {"radius": 2, "chiral": False, "extras": {"noring": True}},
    ),
    (
        "Morgan counts custom invariants",
        ["counts", "2", "--custom"],
        "morgan counts",
        {"radius": 2, "chiral": False, "custom": True},
    ),
    (
        "chiral Morgan counts custom invariants",
        ["counts", "2", "--custom", "--chiral"],
        "morgan counts",
        {"radius": 2, "chiral": True, "custom": True},
    ),
    (
        "Morgan counts folded 1024",
        ["counts", "2", "1024"],
        "morgan counts",
        {"radius": 2, "chiral": False, "bits": 1024},
    ),
    (
        "Morgan bits countSimulation",
        ["bits", "2", "2048", "--countsim"],
        "morgan bits",
        {"bits": 2048, "chiral": False, "extras": {"countSimulation": True}},
    ),
    (
        "Morgan bits r3 1024 countBounds=[1, 3, 5]",
        ["bits", "3", "1024", "--countsim", "--bounds=1,3,5"],
        "morgan bits",
        {
            "radius": 3,
            "bits": 1024,
            "chiral": False,
            "extras": {"countSimulation": True, "countBounds": (1, 3, 5)},
        },
    ),
    (
        "atom pair counts custom invariants",
        ["apcounts", "0", "--custom"],
        "atom pair counts",
        {"bits": 0, "chiral": False, "custom": True},
    ),
    (
        "atom pair bits 1024 countBounds=[1, 3]",
        ["apbits", "1024", "--bounds=1,3"],
        "atom pair bits",
        {"bits": 1024, "chiral": False, "simulation": True, "bounds": [1, 3]},
    ),
    (
        "torsion counts custom invariants",
        ["ttcounts", "0", "--custom"],
        "torsion counts",
        {"bits": 0, "chiral": False, "custom": True},
    ),
    (
        "torsion bits countBounds=[2, 4, 6]",
        ["ttbits", "2048", "--bounds=2,4,6"],
        "torsion bits",
        {"bits": 2048, "chiral": False, "simulation": True, "bounds": [2, 4, 6]},
    ),
    (
        "RDKit path counts custom invariants",
        ["rdkitcounts", "7", "0", "--custom"],
        "rdkit counts",
        {"bits": 0, "custom": True},
    ),
    (
        "RDKit path bits countSimulation",
        ["rdkitbits", "7", "2048", "--countsim"],
        "rdkit bits",
        {"bits": 2048, "countSimulation": True},
    ),
    (
        "RDKit path bits 1024 countBounds=[1, 2]",
        ["rdkitbits", "7", "1024", "--countsim", "--bounds=1,2"],
        "rdkit bits",
        {"bits": 1024, "countSimulation": True, "bounds": [1, 2]},
    ),
    ("Gobbi pharmacophores", ["gobbi"], "pharmacophore bits", {"factory": "gobbi"}),
    (
        "Gobbi pharmacophore counts",
        ["gobbicounts"],
        "pharmacophore counts",
        {"factory": "gobbi"},
    ),
    (
        "custom pharmacophores",
        ["pharm"],
        "pharmacophore bits",
        {"factory": "custom"},
    ),
    (
        "custom pharmacophore counts",
        ["pharmcounts"],
        "pharmacophore counts",
        {"factory": "custom"},
    ),
]
for _flags, _max_path, _bits in [
    (0x3F, 7, 2048),
    (0x07, 7, 2048),
    (0x3F, 5, 1024),
    (0x01, 7, 2048),
    (0x08, 7, 2048),
    (0x10, 7, 2048),
    (0x20, 7, 2048),
]:
    MODES.append(
        (
            f"layered bits flags={_flags:#04x} maxPath={_max_path} {_bits}",
            ["layered", str(_flags), str(_max_path), str(_bits)],
            "layered",
            {"flags": _flags, "maxPath": _max_path, "bits": _bits},
        )
    )
for _bits in [2048, 1024]:
    for _tautomeric in [False, True]:
        MODES.append(
            (
                f"pattern bits {_bits}{' tautomeric' if _tautomeric else ''}",
                ["pattern", str(_bits), *(["--tautomeric"] if _tautomeric else [])],
                "pattern",
                {"bits": _bits, "tautomeric": _tautomeric},
            )
        )


@functools.cache
def morgan_generator(radius: int, bits: int, features: bool, chiral: bool, extras=()):
    """An RDKit Morgan generator, made once per process. `extras`: sorted
    (option, value) pairs among countSimulation, countBounds,
    onlyNonzeroInvariants, includeRedundantEnvironments and noring (no
    ring membership in the atom invariants)."""
    extras = dict(extras)
    invariants = G.GetMorganFeatureAtomInvGen() if features else None
    if extras.pop("noring", False):
        invariants = G.GetMorganAtomInvGen(False)
    if "countBounds" in extras:
        extras["countBounds"] = list(extras["countBounds"])
    return G.GetMorganGenerator(
        radius=radius,
        fpSize=bits or 2048,
        includeChirality=chiral,
        atomInvariantsGenerator=invariants,
        **extras,
    )


@functools.cache
def other_generator(kind: str, options: tuple):
    """An RDKit atom-pair, torsion or path generator, made once per process."""
    options = dict(options)
    options.pop("custom", None)
    bits = options.pop("bits", 0) or 2048
    bounds = options.pop("bounds", None)
    extras = {"countBounds": list(bounds)} if bounds else {}
    if kind.startswith("atom pair"):
        return G.GetAtomPairGenerator(
            includeChirality=options["chiral"],
            countSimulation=options.get("simulation", True),
            use2D=options.get("use2D", True),
            fpSize=bits,
            **extras,
        )
    if kind.startswith("torsion"):
        return G.GetTopologicalTorsionGenerator(
            includeChirality=options["chiral"],
            countSimulation=options.get("simulation", True),
            fpSize=bits,
            **extras,
        )
    return G.GetRDKitFPGenerator(fpSize=bits, **options, **extras)


PHARMACOPHORE_FDEF = """
DefineFeature CO C=O
  Family CO
  Weights 1.0,1.0
EndFeature
DefineFeature AM1 [NX3;H2,H1;!$(NC=O)]
  Family AM
  Weights 1.0
EndFeature
DefineFeature AR6 a1aaaaa1
  Family AR6
  Weights 1.0,1.0,1.0,1.0,1.0,1.0
EndFeature
DefineFeature HAL [F,Cl,Br,I]
  Family HAL
  Weights 1.0
EndFeature
DefineFeature AM2 [nH]
  Family AM
  Weights 1.0
EndFeature
"""
# (the same as `customFactory` in examples/fingerprint.nim)


@functools.cache
def pharmacophore_factory(name: str, counts: bool):
    """RDKit's Gobbi signature factory, or the custom one, made once per
    process, for bits or counts."""
    if name == "gobbi":
        features = Gobbi_Pharm2D.factory.featFactory
        bins, prune = Gobbi_Pharm2D.defaultBins, True
    else:
        features = ChemicalFeatures.BuildFeatureFactoryFromString(PHARMACOPHORE_FDEF)
        bins, prune = [(1, 2), (2, 4), (4, 7), (7, 12)], False
    factory = SigFactory(
        features,
        useCounts=counts,
        minPointCount=2,
        maxPointCount=3,
        trianglePruneBins=prune,
    )
    factory.SetBins(bins)
    factory.Init()
    return factory


def custom_invariants(molecule) -> dict:
    """The custom invariants our example's --custom flag uses."""
    return {
        "customAtomInvariants": [
            atom.GetAtomicNum() * 7 + int(atom.GetIsAromatic())
            for atom in molecule.GetAtoms()
        ],
        "customBondInvariants": [k % 3 + 1 for k in range(molecule.GetNumBonds())],
    }


def parse_counts(line: str) -> dict[int, int]:
    if not line:
        return {}
    return {int(k): int(v) for k, v in (x.split(":") for x in line.split())}


def rdkit_result(
    kind: str,
    options: dict,
    molecule,
    from_atoms: list[int] | None = None,
    ignore_atoms: list[int] | None = None,
):
    """RDKit's answer for one comparison, in the form our example prints,
    optionally with fromAtoms and ignoreAtoms (empty lists: all atoms)."""
    atoms = {"fromAtoms": from_atoms or [], "ignoreAtoms": ignore_atoms or []}
    if kind == "invariants":
        if options["features"]:
            return list(D.GetFeatureInvariants(molecule))
        return list(D.GetConnectivityInvariants(molecule))
    if options.get("custom"):
        custom = custom_invariants(molecule)
        if not kind.startswith("morgan"):
            del custom["customBondInvariants"]
        atoms.update(custom)
    if kind in ("morgan counts", "morgan bits"):
        extras = tuple(sorted(options.get("extras", {}).items()))
        generator = morgan_generator(
            options.get("radius", 2),
            options.get("bits", 0),
            options.get("features", False),
            options["chiral"],
            extras,
        )
        if kind == "morgan bits":
            return list(generator.GetFingerprint(molecule, **atoms).GetOnBits())
        if options.get("bits"):
            fingerprint = generator.GetCountFingerprint(molecule, **atoms)
        else:
            fingerprint = generator.GetSparseCountFingerprint(molecule, **atoms)
        return fingerprint.GetNonzeroElements()
    if kind.startswith("pharmacophore"):
        counts = kind.endswith("counts")
        factory = pharmacophore_factory(options["factory"], counts)
        fingerprint = Generate.Gen2DFingerprint(molecule, factory)
        if counts:
            return fingerprint.GetNonzeroElements()
        return list(fingerprint.GetOnBits())
    if kind == "pi":
        return [Chem.GetNumPiElectrons(atom) for atom in molecule.GetAtoms()]
    if kind == "maccs":
        return list(MACCSkeys.GenMACCSKeys(molecule).GetOnBits())
    if kind == "layered":
        fingerprint = Chem.LayeredFingerprint(
            molecule,
            layerFlags=options["flags"],
            maxPath=options["maxPath"],
            fpSize=options["bits"],
            fromAtoms=atoms["fromAtoms"],
        )
        return list(fingerprint.GetOnBits())
    if kind == "pattern":
        fingerprint = Chem.PatternFingerprint(
            molecule, fpSize=options["bits"], tautomerFingerprints=options["tautomeric"]
        )
        return list(fingerprint.GetOnBits())
    generator = other_generator(
        kind,
        tuple(
            sorted(
                (k, tuple(v) if isinstance(v, list) else v) for k, v in options.items()
            )
        ),
    )
    if kind.endswith("bits"):
        return list(generator.GetFingerprint(molecule, **atoms).GetOnBits())
    if options["bits"]:
        return generator.GetCountFingerprint(molecule, **atoms).GetNonzeroElements()
    return generator.GetSparseCountFingerprint(molecule, **atoms).GetNonzeroElements()


def compare(
    job: tuple[str, list[str], list[int]],
) -> list[tuple[str, tuple] | None]:
    """For one molecule, its row of our output in each mode and the modes'
    indices in MODES: per mode, None if they agree, else (stat, example)."""
    smiles, rows, mode_indices = job
    molecule = Chem.MolFromSmiles(smiles)
    outcomes = []
    for index, row in zip(mode_indices, rows):
        name, _, kind, options = MODES[index]
        if row.startswith("ERROR"):
            # (errors are counted once, where invariants are compared)
            outcomes.append(("error", (smiles, row)) if kind == "invariants" else None)
            continue
        if kind.endswith("counts"):
            ours = parse_counts(row)
        else:
            ours = [int(x) for x in row.split()]
        theirs = rdkit_result(kind, options, molecule)
        outcomes.append(None if ours == theirs else (name, (smiles, ours, theirs)))
    return outcomes


# The comparisons made with fromAtoms and ignoreAtoms: (name, our example's
# arguments, kind, options), as in MODES
ATOM_MODES = [
    (
        "Morgan counts r2",
        ["counts", "2", "--atoms"],
        "morgan counts",
        {"radius": 2, "features": False, "chiral": False},
    ),
    (
        "feature Morgan counts r3",
        ["counts", "3", "--features", "--atoms"],
        "morgan counts",
        {"radius": 3, "features": True, "chiral": False},
    ),
    (
        "chiral Morgan counts r2",
        ["counts", "2", "--chiral", "--atoms"],
        "morgan counts",
        {"radius": 2, "features": False, "chiral": True},
    ),
    (
        "Morgan bits 2048",
        ["bits", "2", "2048", "--atoms"],
        "morgan bits",
        {"bits": 2048, "chiral": False},
    ),
    (
        "atom pair counts",
        ["apcounts", "0", "--atoms"],
        "atom pair counts",
        {"bits": 0, "chiral": False},
    ),
    (
        "chiral atom pair bits 2048",
        ["apbits", "2048", "--chiral", "--atoms"],
        "atom pair bits",
        {"bits": 2048, "chiral": True, "simulation": True},
    ),
    (
        "torsion counts",
        ["ttcounts", "0", "--atoms"],
        "torsion counts",
        {"bits": 0, "chiral": False},
    ),
    (
        "torsion bits 2048",
        ["ttbits", "2048", "--atoms"],
        "torsion bits",
        {"bits": 2048, "chiral": False, "simulation": True},
    ),
    (
        "RDKit path counts",
        ["rdkitcounts", "7", "0", "--atoms"],
        "rdkit counts",
        {"bits": 0},
    ),
    (
        "RDKit path counts branchedPaths=False",
        ["rdkitcounts", "7", "0", "--linear", "--atoms"],
        "rdkit counts",
        {"bits": 0, "branchedPaths": False},
    ),
    (
        "RDKit path bits 2048",
        ["rdkitbits", "7", "2048", "--atoms"],
        "rdkit bits",
        {"bits": 2048},
    ),
    (
        "layered bits",
        ["layered", "63", "7", "2048", "--atoms"],
        "layered",
        {"flags": 0x3F, "maxPath": 7, "bits": 2048},
    ),
]


def atom_subsets(smiles: str, seed: int) -> tuple[list[int], list[int]]:
    """Random fromAtoms (often empty) and ignoreAtoms (often empty) for a
    molecule, the same on every run."""
    count = Chem.MolFromSmiles(smiles).GetNumAtoms()
    rng = random.Random(seed)
    from_atoms = []
    if rng.random() < 0.8:
        from_atoms = rng.sample(range(count), rng.randint(1, min(3, count)))
    ignore_atoms = []
    if rng.random() < 0.6:
        ignore_atoms = rng.sample(range(count), rng.randint(1, min(2, count)))
    return from_atoms, ignore_atoms


def atom_list(atoms: list[int]) -> str:
    return ",".join(map(str, atoms)) if atoms else "-"


def compare_with_atoms(
    job: tuple[str, list[int], list[int], list[str]],
) -> list[tuple[str, tuple] | None]:
    """As compare, for one molecule with its fromAtoms and ignoreAtoms."""
    smiles, from_atoms, ignore_atoms, rows = job
    molecule = Chem.MolFromSmiles(smiles)
    outcomes = []
    for k, ((name, _, kind, options), row) in enumerate(zip(ATOM_MODES, rows)):
        if row.startswith("ERROR"):
            outcomes.append(("error", (smiles, row)) if k == 0 else None)
            continue
        if kind.endswith("counts"):
            ours = parse_counts(row)
        else:
            ours = [int(x) for x in row.split()]
        theirs = rdkit_result(kind, options, molecule, from_atoms, ignore_atoms)
        example = (smiles, from_atoms, ignore_atoms, ours, theirs)
        outcomes.append(None if ours == theirs else (name, example))
    return outcomes


def check_atom_subsets(label, smis, executable, pool, jobs) -> None:
    """Compares the fingerprints that take fromAtoms and ignoreAtoms, with
    random ones for each molecule."""
    subsets = [atom_subsets(s, k) for k, s in enumerate(smis)]
    lines = [f"{s} {atom_list(f)} {atom_list(i)}" for s, (f, i) in zip(smis, subsets)]
    outputs = []
    for mode in ATOM_MODES:
        rows, _ = checklib.run_lines([executable, *mode[1]], lines, jobs)
        outputs.append(rows)
    jobs_list = [
        (s, f, i, [rows[k] for rows in outputs])
        for k, (s, (f, i)) in enumerate(zip(smis, subsets))
    ]
    results = checklib.parallel_map(pool, compare_with_atoms, jobs_list, 20)
    stats = Counter(n=len(smis))
    examples = {}
    for m in range(len(ATOM_MODES)):
        for outcomes in results:
            if outcomes[m] is not None:
                key, example = outcomes[m]
                stats[key] += 1
                examples.setdefault(key, example)
    print(f"== {label} with fromAtoms/ignoreAtoms: {dict(stats)}")
    for key, example in examples.items():
        print(f"   {key}: {example}")


def embedded_molblock(smiles: str) -> str | None:
    """A 3D molfile of a molecule embedded by RDKit (with its hydrogens),
    or None if embedding fails."""
    molecule = Chem.AddHs(Chem.MolFromSmiles(smiles))
    if AllChem.EmbedMolecule(molecule, randomSeed=42) != 0:
        return None
    return Chem.MolToMolBlock(molecule)


THREE_D_MODES = [
    ("3D atom pair counts", ["apcounts", "0", "--3d"], {"bits": 0}),
    ("3D atom pair counts 1024", ["apcounts", "1024", "--3d"], {"bits": 1024}),
    ("3D atom pair bits", ["apbits", "2048", "--3d"], {"bits": 2048}),
]


def compare_3d(job: tuple[str, list[str]]) -> list[tuple[str, tuple] | None]:
    """For one molfile and our rows for it: per 3D mode, None if RDKit
    agrees, else (stat, example)."""
    molblock, rows = job
    molecule = Chem.MolFromMolBlock(molblock)
    outcomes = []
    for (name, _, options), row in zip(THREE_D_MODES, rows):
        if row.startswith("ERROR") or molecule is None:
            outcomes.append(("error", (row,)))
            continue
        kind = "atom pair bits" if name.endswith("bits") else "atom pair counts"
        ours = parse_counts(row) if "counts" in name else [int(x) for x in row.split()]
        options = {"chiral": False, "use2D": False, **options}
        theirs = rdkit_result(kind, options, molecule)
        smiles = Chem.MolToSmiles(molecule)
        outcomes.append(None if ours == theirs else (name, (smiles, ours, theirs)))
    return outcomes


def check_3d(smiles: list[str], executable: str, pool, jobs: int) -> None:
    """3D atom pairs of a sample of molecules (of up to 50 heavy atoms, to
    keep embedding quick) embedded by RDKit, read back from an SD file by
    both."""
    small = [s for s in smiles if Chem.MolFromSmiles(s).GetNumAtoms() <= 50]
    sample = random.Random(7).sample(small, min(600, len(small)))
    molblocks = [
        b for b in checklib.parallel_map(pool, embedded_molblock, sample, 10) if b
    ]
    with tempfile.TemporaryDirectory() as directory:
        path = os.path.join(directory, "embedded.sdf")
        with open(path, "w") as handle:
            for block in molblocks:
                handle.write(block + "$$$$\n")
        outputs = []
        for _, arguments, _ in THREE_D_MODES:
            command = [executable, *arguments, f"--sdf={path}"]
            output = subprocess.run(
                command, capture_output=True, text=True, check=True
            ).stdout
            outputs.append(output.splitlines())
    jobs_list = [(b, [rows[k] for rows in outputs]) for k, b in enumerate(molblocks)]
    results = checklib.parallel_map(pool, compare_3d, jobs_list, 20)
    stats = Counter(n=len(molblocks))
    examples = {}
    for m in range(len(THREE_D_MODES)):
        for outcomes in results:
            if outcomes[m] is not None:
                key, example = outcomes[m]
                stats[key] += 1
                examples.setdefault(key, example)
    print(f"== 3D atom pairs (embedded by RDKit): {dict(stats)}")
    for key, example in examples.items():
        print(f"   {key}: {example}")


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
    points); molecules with over 1,000 atoms matching a feature pattern;
    every element double-bonded to carbon and as a bare ion; atoms whose
    pi electrons depend on RDKit's hybridization (hypervalent and
    three-coordinate S, P, Cl, Se, radicals, charges, explicit hydrogen
    atoms, stereo tags); small rings for torsions."""
    table = Chem.GetPeriodicTable()
    edge = []
    for z in range(1, 119):
        symbol = table.GetElementSymbol(z)
        for a in range(1, 300):
            if table.GetMassForIsotope(z, a) > 0 or a % 37 == 0:
                edge.append(f"C[{a}{symbol}]")
    edge += [f"[{a}*]C(=O)O" for a in range(1, 60)] + ["[16*]c1ccccc1", "*CC[2*]"]
    edge += [".".join(["c1ccccc1"] * 200), ".".join(["CC(=O)O"] * 400), "C" * 1500]
    for z in range(1, 119):
        symbol = table.GetElementSymbol(z)
        edge += [f"C=[{symbol}]", f"C=[{symbol}]C", f"C#[{symbol}]", f"[{symbol}+]"]
    edge += [
        "CS(C)=O",
        "CS(=O)(=O)C",
        "C[S@](=O)c1ccccc1",
        "C[S@@+]([O-])c1ccccc1",
        "[O-][Cl](=O)=O",
        "O=[Cl](=O)(=O)[O-]",
        "O=[Se](C)C",
        "CP(=O)(C)C",
        "C=P(C)(C)C",
        "OS(=O)O",
        "O=S(Cl)Cl",
        "FS(F)(F)(F)C=C",
        "C=S=O",
        "C=[S+]C",
        "C[CH2]",
        "[CH2]=C",
        "[CH]=C",
        "[C]=C",
        "C#[C]",
        "[B]=C",
        "[BH]=C",
        "C=[C-]C",
        "C=[N+]=[N-]",
        "C=[O+]C",
        "C[N+](C)(C)[O-]",
        "C=[N+]([O-])C",
        "O=[N+]([O-])c1ccccc1",
        "O=N(=O)c1ccccc1",
        "[O-][n+]1ccccc1",
        "[H]C([H])([H])C=O",
        "[2H]C([2H])=O",
        "[H][H]",
        "[H]",
        "[H]O[H]",
        "C=C=O",
        "O=C=O",
        "S=C=S",
        "C=C=C",
        "[Fe]C=O",
        "[Na+].[O-]C=O",
        "C1CC1",
        "C1=CC1",
        "OC1CC1C=O",
        "C12CC1C2",
        "C1CC2CC12",
        "c1cc2ccc1C2",
        "N[C@@H](C)C(=O)O",
        "F[C@H](Cl)C=C",
        "C[C@H]1CC[C@@H](C)CC1",
        "C/C=C/C",
        "C/C=C\\C",
        "[C@H](F)(Cl)Br",
        "[C@@](C)(=O)",
        "[Si]=C",
        "c1ccc2c(c1)[nH]c1ccccc12",
        "c1ccsc1",
        "c1cc[o+]cc1",
        "[cH-]1cccc1",
    ]
    return [x for x in edge if Chem.MolFromSmiles(x) is not None]


def check_set(label, smis, executable, pool, jobs, pharmacophores=True) -> None:
    """Compares every mode on molecules given as RDKit SMILES (RDKit reads
    them again, so atoms are in the order we see them). Without
    `pharmacophores`, leaves out the pharmacophore modes, which RDKit's
    Python code can't manage for very large molecules."""
    mode_indices = [
        k
        for k, mode in enumerate(MODES)
        if pharmacophores or not mode[2].startswith("pharmacophore")
    ]
    outputs = []
    for k in mode_indices:
        rows, _ = checklib.run_lines([executable, *MODES[k][1]], smis, jobs)
        outputs.append(rows)
    jobs_list = [
        (s, [rows[k] for rows in outputs], mode_indices) for k, s in enumerate(smis)
    ]
    results = checklib.parallel_map(pool, compare, jobs_list, 20)
    stats = Counter(n=len(smis))
    examples = {}
    for m in range(len(mode_indices)):
        for outcomes in results:
            if outcomes[m] is not None:
                key, example = outcomes[m]
                stats[key] += 1
                examples.setdefault(key, example)
    print(f"== {label}: {dict(stats)}", flush=True)
    for key, example in examples.items():
        print(f"   {key}: {example}", flush=True)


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
            # (the edge cases include molecules of over 1,000 atoms)
            check_set(
                label,
                molecules,
                executable,
                pool,
                args.jobs,
                pharmacophores=label != "edge cases",
            )
        check_atom_subsets("NCI", nci, executable, pool, args.jobs)
        check_atom_subsets("stereoisomers", stereo, executable, pool, args.jobs)
        check_3d(smiles, executable, pool, args.jobs)
    check_similarity(smiles, executable, args.jobs)


if __name__ == "__main__":
    main()
