"""What the fingerprint check compares: the fingerprint modes of
tools/drivers/fingerprint.nim, with the RDKit generator each is compared with,
and the edge-case molecules checked besides the NCI set.
"""

from rdkit import Chem
from rdkit.Chem.EnumerateStereoisomers import (
    EnumerateStereoisomers,
    StereoEnumerationOptions,
)

# The comparisons made for every molecule: (name, our driver's arguments,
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


# The comparisons made with fromAtoms and ignoreAtoms: (name, our driver's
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


THREE_D_MODES = [
    ("3D atom pair counts", ["apcounts", "0", "--3d"], {"bits": 0}),
    ("3D atom pair counts 1024", ["apcounts", "1024", "--3d"], {"bits": 1024}),
    ("3D atom pair bits", ["apbits", "2048", "--3d"], {"bits": 2048}),
]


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
