# /// script
# requires-python = ">=3.10"
# dependencies = ["rdkit"]
# ///
"""Compare our molecule clean-up functions with RDKit's.

Usage: uv run tools/check_standardise.py [smiles_file] [--jobs N]
[--no-cache] (defaults to RDKit's bundled NCI first_5K.smi). Builds tools/drivers/standardise.

Input sets, each written as RDKit's canonical SMILES and as randomised
SMILES:
  * the NCI molecules;
  * NCI molecules mixed with common counter-ions and solvents, and with
    each other;
  * charged forms: NCI acids deprotonated and amines protonated, alone and
    with counter-ions, plus some hand-picked zwitterions and salts;
  * stereoisomers and isotope-labelled NCI molecules.

For each input, our output (read back by RDKit) is compared with:
  * LargestFragmentChooser().choose, with and without preferOrganic;
  * FragmentRemover().remove;
  * Uncharger().uncharge;
  * IsotopeParent and StereoParent with skipStandardize=True;
  * MurckoScaffold.GetScaffoldForMol and MakeScaffoldGeneric of it;
  * NormalizeInPlace, ReionizeInPlace, MetalDisconnector().Disconnect and
    Cleanup;
  * FragmentParent, ChargeParent, IsotopeParent and StereoParent.

Further input sets exercise those: NCI molecules with an acidic group
ionised (for the reionizer), with a metal bonded to them, charge-separated
and other forms the normalization rules change, and lone metal and
chlorine atoms.

RDKit's results are cached (see tools/checklib.py); its timings are those
of the run that filled the cache, summed over processes (use --jobs 1
--no-cache to compare speeds).

Results (73,840 inputs): exactly RDKit's apart from the 12 cage aminals
and the generic scaffolds of 24 inputs with a two-coordinate [I] (we have
no radicals). That needs RDKit's bond order when reading SMILES and SMARTS
(ring-closure bonds last) and RDKit's VF2 match order: the first match is
RDKit's on 169,694 (molecule, pattern) pairs. For the NCI set, cleanup
takes 1.9 s and chargeParent 4.7 s (RDKit about 5.3 s and 10 s).
"""

import random
import time
from collections.abc import Callable

from rdkit import Chem, RDLogger
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem.Scaffolds import MurckoScaffold

import checklib
from standardise_inputs import (
    NORMALIZER_HAND_PICKED,
    charged_forms,
    from_smiles_list,
    input_smiles,
    ionised_forms,
    isotope_forms,
    load_molecules,
    metal_complexes,
    mixtures,
    stereoisomers,
)

RDLogger.DisableLog("rdApp.*")


def normalised(smiles: str) -> str:
    """RDKit's canonical SMILES after reading `smiles` (or `smiles` itself
    if RDKit can't read it)."""
    molecule = Chem.MolFromSmiles(smiles)
    if molecule is None:
        # e.g. F[PH](F)(F)(F)(F)F: compare without sanitizing
        molecule = Chem.MolFromSmiles(smiles, sanitize=False)
        if molecule is None:
            return "unreadable: " + smiles
        return "unsanitized: " + Chem.MolToSmiles(molecule)
    return Chem.MolToSmiles(molecule)


LARGEST = rdMolStandardize.LargestFragmentChooser()
LARGEST_ORGANIC = rdMolStandardize.LargestFragmentChooser(preferOrganic=True)
FRAGMENT_REMOVER = rdMolStandardize.FragmentRemover()
UNCHARGER = rdMolStandardize.Uncharger()


def isotope_parent(molecule: Chem.Mol) -> Chem.Mol:
    return rdMolStandardize.IsotopeParent(molecule, skipStandardize=True)


def stereo_parent(molecule: Chem.Mol) -> Chem.Mol:
    return rdMolStandardize.StereoParent(molecule, skipStandardize=True)


def generic_scaffold(molecule: Chem.Mol) -> Chem.Mol:
    scaffold = MurckoScaffold.GetScaffoldForMol(molecule)
    return MurckoScaffold.MakeScaffoldGeneric(scaffold)


def normalize(molecule: Chem.Mol) -> Chem.Mol:
    rdMolStandardize.NormalizeInPlace(molecule)
    return molecule


def reionize(molecule: Chem.Mol) -> Chem.Mol:
    rdMolStandardize.ReionizeInPlace(molecule)
    return molecule


METAL_DISCONNECTOR = rdMolStandardize.MetalDisconnector()

# each output column of tools/drivers/standardise, in order, with the RDKit
# function it is compared with
COLUMNS: list[tuple[str, Callable[[Chem.Mol], Chem.Mol]]] = [
    ("largest fragment", LARGEST.choose),
    ("largest organic fragment", LARGEST_ORGANIC.choose),
    ("remove fragments", FRAGMENT_REMOVER.remove),
    ("uncharge", UNCHARGER.uncharge),
    ("isotope parent", isotope_parent),
    ("stereo parent", stereo_parent),
    ("murcko scaffold", MurckoScaffold.GetScaffoldForMol),
    ("generic scaffold", generic_scaffold),
    ("normalize", normalize),
    ("reionize", reionize),
    ("disconnect metals", METAL_DISCONNECTOR.Disconnect),
    ("cleanup", rdMolStandardize.Cleanup),
    ("fragment parent", rdMolStandardize.FragmentParent),
    ("charge parent", rdMolStandardize.ChargeParent),
    ("isotope parent (cleanup)", rdMolStandardize.IsotopeParent),
    ("stereo parent (cleanup)", rdMolStandardize.StereoParent),
]
COLUMN_NAMES = [name for name, _ in COLUMNS]


def rdkit_results(text: str) -> tuple[list[str | None], list[float]]:
    """RDKit's result for each column, as normalised SMILES (None if RDKit
    failed), and the seconds each took."""
    molecule = Chem.MolFromSmiles(text)
    results = []
    seconds = []
    for _, function in COLUMNS:
        start = time.perf_counter()
        try:
            output = function(Chem.Mol(molecule))
            # RDKit's writer uses cached H counts, which some functions
            # leave stale, and writes e.g. an N with no H and no radical
            # left by a removed metal as a plain N (read back as NH): refresh
            # the counts and write them all, so the SMILES is the molecule
            # RDKit holds
            output.UpdatePropertyCache(strict=False)
            results.append(normalised(Chem.MolToSmiles(output, allHsExplicit=True)))
        except Exception:
            results.append(None)
        seconds.append(time.perf_counter() - start)
    return results, seconds


def compare(
    job: tuple[str, list[str], list[str | None]],
) -> tuple[list[tuple], int, int]:
    """For one input, its row of our output and RDKit's results: the
    failures, the results RDKit failed to give, and the RDKit results that
    are not valid molecules."""
    text, row, theirs = job
    if len(row) > 1 and row[1] == "ERROR":
        return [("error", text, row[2])], 0, 0
    failures = []
    rdkit_failures = 0
    rdkit_invalid = 0
    for column, ours, expected in zip(COLUMN_NAMES, row[1:], theirs):
        if expected is None:
            rdkit_failures += 1
            continue
        ours = normalised(ours)
        if expected.startswith("unsanitized:") and not ours.startswith("unsanitized:"):
            # RDKit's result isn't a valid molecule (e.g. Uncharger
            # protonating an aromatic C- so the ring can't be kekulized)
            rdkit_invalid += 1
            continue
        if ours != expected:
            failures.append((column, text, ours, expected))
    return failures, rdkit_failures, rdkit_invalid


def check(title: str, molecules: list[Chem.Mol], executable: str, pool, args) -> None:
    smiles = input_smiles(molecules)
    output, ours_seconds = checklib.run_lines([executable], smiles, args.jobs)
    rows = [line.split("\t") for line in output]
    rdkit = checklib.cached(
        "standardize-v1", rdkit_results, smiles, pool, not args.no_cache, 20
    )
    jobs = [(text, row, theirs) for text, row, (theirs, _) in zip(smiles, rows, rdkit)]
    differences = {column: 0 for column in COLUMN_NAMES}
    errors = 0
    rdkit_failures = 0
    rdkit_invalid = 0
    failures = []
    for found, failed, invalid in checklib.parallel_map(pool, compare, jobs, 20):
        rdkit_failures += failed
        rdkit_invalid += invalid
        for failure in found:
            if failure[0] == "error":
                errors += 1
            else:
                differences[failure[0]] += 1
            failures.append(failure)
    timings = [0.0] * len(COLUMNS)
    for text, row, (_, seconds) in zip(smiles, rows, rdkit):
        if not (len(row) > 1 and row[1] == "ERROR"):
            timings = [total + s for total, s in zip(timings, seconds)]
    print(f"== {title}: {len(smiles)} inputs, {errors} errors")
    print("differences:", differences)
    if rdkit_failures:
        print("results RDKit failed to give:", rdkit_failures)
    if rdkit_invalid:
        print("RDKit results that are not valid molecules:", rdkit_invalid)
    rdkit_seconds = ", ".join(
        f"{column} {seconds:.2f} s" for column, seconds in zip(COLUMN_NAMES, timings)
    )
    print(f"ours (all columns, with parsing and writing) {ours_seconds:.2f} s")
    print(f"RDKit: {rdkit_seconds}")
    shown: dict[str, int] = {}
    for failure in failures:
        shown[failure[0]] = shown.get(failure[0], 0) + 1
        if shown[failure[0]] <= 5:
            print(*failure, sep="\t")


def main() -> None:
    args = checklib.argument_parser(__doc__).parse_args()
    executable = checklib.build("tools/drivers/standardise")
    generator = random.Random(1)
    molecules = load_molecules(checklib.smiles_file(args))
    with checklib.make_pool(args.jobs) as pool:
        check("NCI set", molecules, executable, pool, args)
        check("mixtures", mixtures(molecules, generator), executable, pool, args)
        check(
            "charged forms", charged_forms(molecules, generator), executable, pool, args
        )
        check(
            "ionised acids", ionised_forms(molecules, generator), executable, pool, args
        )
        check(
            "metal complexes",
            metal_complexes(molecules, generator),
            executable,
            pool,
            args,
        )
        normalizer_cases = from_smiles_list(NORMALIZER_HAND_PICKED)
        check("normalizer cases", normalizer_cases, executable, pool, args)
        check("isotopes", isotope_forms(molecules, generator), executable, pool, args)
        check("stereoisomers", stereoisomers(molecules), executable, pool, args)


if __name__ == "__main__":
    main()
