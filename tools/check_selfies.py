# /// script
# requires-python = ">=3.10"
# dependencies = ["rdkit", "selfies"]
# ///
"""Cross-check SELFIES encoding and decoding against the reference `selfies`
package (with RDKit for structures).

Usage: uv run tools/check_selfies.py [smiles_file] [--jobs N]
(defaults to RDKit's bundled NCI first_5K.smi). Builds tools/drivers/selfiesconv.

For the NCI molecules and the stereoisomers RDKit enumerates from them:
  * translating RDKit's Kekulé SMILES must give exactly `selfies.encoder`'s
    SELFIES;
  * our canonical SELFIES, decoded by `selfies.decoder` and read by RDKit,
    must be the same molecule (stereo included);
  * our canonical SELFIES must be the same for randomised input SMILES;
  * decoding `selfies.encoder`'s SELFIES must give exactly
    `selfies.decoder`'s SMILES.
Then random symbol strings must decode exactly as `selfies.decoder` does
and read as the same molecule as RDKit reads: from the robust alphabet
(where SELFIES guarantees a valid molecule), and with stereo, charged,
isotope, bracket and special symbols added, under each preset of semantic
constraints (where our SMILES reader and RDKit's can disagree on unusual
valences).

Results (selfies 2.2): all exact apart from the 12 cage aminals, including
40,000 random strings under all three presets. Read as molecules, robust
alphabet strings agree with RDKit on all but 4 of 10,000 (charged
four-membered rings such as [O-]P1[C+]=[P-][N-]1, aromatic for us and not
RDKit); with other symbols the valence models disagree on some (RDKit
accepts Na with several bonds; we accept five-bonded N).
"""

import random
from collections import Counter

import selfies as sf
from rdkit import Chem, RDLogger
from rdkit.Chem.EnumerateStereoisomers import (
    EnumerateStereoisomers,
    StereoEnumerationOptions,
)

import checklib

RDLogger.DisableLog("rdApp.*")
RANDOM_STRINGS = 10000
EXTRA_SYMBOLS = [
    "[/C]", "[\\C]", "[/N]", "[=N-1]", "[C@@H1]", "[C@H1]", "[C@@]", "[N@]",
    "[13C]", "[2H]", "[H]", "[Na]", "[Fe+2]", "[CH0]", "[NH1]", "[NH3+1]",
    "[O-1]", "[S+1]", "[/\\Ring1]", "[-/Ring1]", "[\\-Ring2]", "[//Ring1]",
    "[#Ring1]", "[=Ring3]", "[Branch3]", "[#Branch3]", "[=Branch3]", "[nop]",
    "[epsilon]", "[CH4]", "[Cl]", "[I]", "[P]", "[=P+1]", "[B-1]", "[Si]",
    "[Se]", "[#N+1]",
]  # fmt: skip
# (preset, our flags, which symbols)
RANDOM_SETS = [
    ("default", [], "robust"),
    ("default", [], "all"),
    ("octet_rule", ["--octet"], "all"),
    ("hypervalent", ["--hypervalent"], "all"),
]

REMOVE_ALL_HYDROGENS = Chem.RemoveHsParameters()
REMOVE_ALL_HYDROGENS.removeDefiningBondStereo = True


def canon(smiles: str) -> str | None:
    """RDKit canonical SMILES, with H atoms RDKit keeps for undefined
    double-bond stereo removed (we don't keep them)."""
    molecule = Chem.MolFromSmiles(smiles)
    if molecule is None:
        return None
    return Chem.MolToSmiles(Chem.RemoveHs(molecule, REMOVE_ALL_HYDROGENS))


def reference_encode(smiles: str) -> str:
    try:
        return sf.encoder(smiles)
    except Exception as error:
        return "ERROR " + type(error).__name__


def reference_decode(text: str) -> str:
    try:
        return sf.decoder(text)
    except Exception as error:
        return "ERROR " + type(error).__name__


class Tally:
    """Counts per outcome, with the first example of each."""

    def __init__(self, n: int) -> None:
        self.stats = Counter(n=n)
        self.examples = {}

    def note(self, key: str, example=None) -> None:
        self.stats[key] += 1
        if example is not None:
            self.examples.setdefault(key, example)

    def report(self, label: str) -> None:
        print(f"== {label}: {dict(self.stats)}")
        for key, example in self.examples.items():
            print(f"   {key}: {example}")


def isomers_of(smiles: str) -> list[str]:
    molecule = Chem.MolFromSmiles(smiles)
    if not Chem.FindMolChiralCenters(
        molecule, includeUnassigned=True, useLegacyImplementation=False
    ):
        return []
    options = StereoEnumerationOptions(onlyUnassigned=True, maxIsomers=4, unique=True)
    # read again by the caller: RDKit's random SMILES of freshly enumerated isomers can
    # disagree with its canonical SMILES on ring stereo
    return [
        Chem.MolToSmiles(x) for x in EnumerateStereoisomers(molecule, options=options)
    ]


def compare_molecule(job: tuple) -> list[list[tuple]]:
    """The notes for one molecule, per check (translation, structure,
    canonical, decoding)."""
    kekule, smiles, reference, translated, encoded, encoded_random, decoded = job
    phases = [[], [], [], []]
    if reference.startswith("ERROR") and translated.startswith("ERROR"):
        phases[0].append(("both reject", None))
    elif translated != reference:
        phases[0].append(("translate", (kekule, translated, reference)))
    if encoded.startswith("ERROR"):
        phases[1].append(("encode error", (smiles, encoded)))
    else:
        back = reference_decode(encoded)
        if canon(back) != canon(smiles):
            phases[1].append(("structure", (smiles, encoded, back)))
    if encoded != encoded_random and not encoded.startswith("ERROR"):
        phases[2].append(("not canonical", (smiles, encoded, encoded_random)))
    if decoded is not None:
        expected = sf.decoder(reference)
        if decoded != expected:
            phases[3].append(("decode", (reference, decoded, expected)))
    return phases


def check_molecules(
    label: str, molecules: list[Chem.Mol], executable: str, pool, jobs
) -> None:
    smiles = [Chem.MolToSmiles(m) for m in molecules]
    kekule = []
    for molecule in molecules:
        copy = Chem.Mol(molecule)
        Chem.Kekulize(copy, clearAromaticFlags=True)
        kekule.append(Chem.MolToSmiles(copy, kekuleSmiles=True))
    randomised = [Chem.MolToSmiles(m, doRandom=True) for m in molecules]
    references = checklib.parallel_map(pool, reference_encode, kekule, 50)
    translated, _ = checklib.run_lines([executable, "translate"], kekule, jobs)
    encoded, _ = checklib.run_lines([executable, "encode"], smiles, jobs)
    encoded_random, _ = checklib.run_lines([executable, "encode"], randomised, jobs)
    good = [e for e in references if not e.startswith("ERROR")]
    decoded_good, _ = checklib.run_lines([executable, "decode"], good, jobs)
    decoded_good.reverse()
    decoded = [
        None if e.startswith("ERROR") else decoded_good.pop() for e in references
    ]
    jobs_list = list(
        zip(kekule, smiles, references, translated, encoded, encoded_random, decoded)
    )
    results = checklib.parallel_map(pool, compare_molecule, jobs_list, 50)
    tally = Tally(len(smiles))
    for phase in range(4):
        for phases in results:
            for key, example in phases[phase]:
                tally.note(key, example)
    tally.report(label)


def random_strings(symbols: list[str]) -> list[str]:
    strings = []
    for _ in range(RANDOM_STRINGS):
        parts = []
        for _ in range(random.choice([1, 1, 1, 2, 3])):
            length = random.randint(1, 60)
            parts.append("".join(random.choice(symbols) for _ in range(length)))
        strings.append(".".join(parts))
    return strings


def compare_random(job: tuple[str, str, str, str]) -> tuple[str, tuple | None]:
    """The note for one random string: our decoding and our round trip
    (decoded, read and written as SMILES) under `preset`."""
    preset, text, ours, back = job
    sf.set_semantic_constraints(preset)
    reference = reference_decode(text)
    if ours != reference:
        return "decode", (text, ours, reference)
    # the same molecule: our reading of the SMILES vs RDKit's
    expected = canon(reference)
    if expected is None and back.startswith("ERROR"):
        return "neither reads", None
    if expected is None:
        return "only we read", (text, reference, back)
    if back.startswith("ERROR"):
        return "only RDKit reads", (text, reference, back, expected)
    if canon(back) != expected:
        return "structure", (text, reference, back, expected)
    return "same", None


def check_random(executable: str, pool, jobs: int) -> None:
    random.seed(1)
    alphabet = sorted(sf.get_semantic_robust_alphabet())
    for preset, flags, which in RANDOM_SETS:
        sf.set_semantic_constraints(preset)
        if which == "all":
            symbols = alphabet + EXTRA_SYMBOLS
        else:
            symbols = sorted(sf.get_semantic_robust_alphabet())
        strings = random_strings(symbols)
        ours, _ = checklib.run_lines([executable, "decode", *flags], strings, jobs)
        back, _ = checklib.run_lines([executable, "roundtrip", *flags], strings, jobs)
        jobs_list = [(preset, *row) for row in zip(strings, ours, back)]
        tally = Tally(len(strings))
        for key, example in checklib.parallel_map(pool, compare_random, jobs_list, 100):
            if key != "same":
                tally.note(key, example)
        tally.report(f"random SELFIES, {preset} constraints, {which} symbols")
    sf.set_semantic_constraints("default")


def main() -> None:
    args = checklib.argument_parser(__doc__).parse_args()
    executable = checklib.build("tools/drivers/selfiesconv")
    lines = [
        line.split()[0] for line in open(checklib.smiles_file(args)) if line.strip()
    ]
    molecules = [m for m in (Chem.MolFromSmiles(s) for s in lines) if m is not None]
    with checklib.make_pool(args.jobs) as pool:
        smiles = [Chem.MolToSmiles(m) for m in molecules]
        isomers = checklib.parallel_map(pool, isomers_of, smiles, 20)
        stereo = [Chem.MolFromSmiles(s) for found in isomers for s in found]
        check_molecules("NCI", molecules, executable, pool, args.jobs)
        check_molecules("stereoisomers", stereo, executable, pool, args.jobs)
        check_random(executable, pool, args.jobs)


if __name__ == "__main__":
    main()
