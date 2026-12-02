# /// script
# requires-python = ">=3.10"
# dependencies = ["rdkit"]
# ///
"""Compare our molecule clean-up functions with RDKit's.

Usage: uv run tools/rdkit_standardize_check.py [smiles_file]
(defaults to RDKit's bundled NCI first_5K.smi). Builds examples/standardize.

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
  * MurckoScaffold.GetScaffoldForMol and MakeScaffoldGeneric of it.
"""

import os
import random
import subprocess
import sys
import time

from rdkit import Chem, RDConfig, RDLogger
from rdkit.Chem.EnumerateStereoisomers import (
    EnumerateStereoisomers,
    StereoEnumerationOptions,
)
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem.Scaffolds import MurckoScaffold

RDLogger.DisableLog("rdApp.*")
N_RANDOM = 1
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EXECUTABLE = os.path.join(ROOT, "examples", "standardize")

COLUMNS = [
    "largest fragment",
    "largest organic fragment",
    "remove fragments",
    "uncharge",
    "isotope parent",
    "stereo parent",
    "murcko scaffold",
    "generic scaffold",
]

COUNTER_IONS_AND_SOLVENTS = [
    "[Na+]",
    "[K+]",
    "[Li+]",
    "[Ca+2]",
    "[Mg+2]",
    "[Zn+2]",
    "[Cl-]",
    "[Br-]",
    "[I-]",
    "[F-]",
    "Cl",
    "Br",
    "O",
    "[OH-]",
    "N",
    "[NH4+]",
    "CN",
    "C[NH3+]",
    "O=[N+]([O-])[O-]",
    "O=P(O)(O)O",
    "O=P([O-])([O-])[O-]",
    "F[P-](F)(F)(F)(F)F",
    "O=S(=O)(O)O",
    "O=S(=O)([O-])[O-]",
    "CS(=O)(=O)O",
    "CS(=O)(=O)[O-]",
    "Cc1ccc(S(=O)(=O)[O-])cc1",
    "O=C(O)C(F)(F)F",
    "O=C([O-])C(F)(F)F",
    "O=S(=O)(O)C(F)(F)F",
    "CC(=O)O",
    "CC(=O)[O-]",
    "O=C(O)/C=C/C(=O)O",
    "O=C(O)/C=C\\C(=O)O",
    "O=C(O)C(=O)O",
    "O=C(O)C(O)C(O)C(=O)O",
    "OC=O",
    "CCO",
    "CO",
    "CC(C)O",
    "CCCO",
    "CCCCO",
    "CC(C)(C)O",
    "CC(C)=O",
    "CCC(C)=O",
    "CC#N",
    "CS(C)=O",
    "CN(C)C=O",
    "CC(=O)N(C)C",
    "CN1CCCC1=O",
    "ClCCl",
    "ClC(Cl)Cl",
    "ClCCCl",
    "CCOCC",
    "CC(C)OC(C)C",
    "COC(C)(C)C",
    "COCCOC",
    "C1CCOC1",
    "C1COCCO1",
    "CCOC(C)=O",
    "c1ccccc1",
    "Cc1ccccc1",
    "Cc1ccccc1C",
    "c1ccncc1",
    "C1CCCCC1",
    "C1CCCCCC1",
    "CCCCC",
    "CCCCCC",
    "CCCCCCC",
    "C1CCC(NC2CCCCC2)CC1",
]

HAND_PICKED = [
    "[NH3+]CC(=O)[O-]",
    "C[N+](C)(C)CC(=O)[O-]",
    "C[N+](C)(C)CC(=O)[O-].[Na+].[Cl-]",
    "C[N+](C)(C)C.C[N+](C)(C)C.[Cl-]",
    "C[N+](C)(C)CCC(=O)[O-].OC(=O)CC[O-]",
    "O=C([O-])CC(=O)[O-].C[N+](C)(C)C",
    "O=C([O-])c1ccccc1C(=O)[O-].C[N+](C)(C)C",
    "[O-]c1ccccc1.[Na+]",
    "[O-][N+](=O)c1ccccc1",
    "C[n+]1ccccc1.[O-]C(=O)C",
    "[BH4-].[Na+]",
    "[CH2+]C",
    "c1cc[cH+]cc1",
    "[O-][Cl+3]([O-])([O-])[O-]",
    "[O-][Cl+2]([O-])[O-]",
    "c1nn[n-]n1.[Na+]",
    "C[S+](C)C.[I-]",
    "C[N+](C)(C)[O-]",
    "C[NH2+]C.C[NH2+]C.O=S(=O)([O-])[O-]",
    "CC(=O)[O-].CC(=O)[O-].[Ca+2]",
    "CCO.COC",
    "CCN.CNC",
    "OCC.CCO",
    "[13CH3]CO.CCO",
    "[Na+].[Cl-].[K+].[Br-]",
    "O.O.O",
    "Cl.Cl",
    "[Na+]",
]


def build() -> None:
    source = os.path.join(ROOT, "examples", "standardize.nim")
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


def from_smiles_list(smiles_list: list[str]) -> list[Chem.Mol]:
    molecules = [Chem.MolFromSmiles(smiles) for smiles in smiles_list]
    return [molecule for molecule in molecules if molecule is not None]


def mixtures(molecules: list[Chem.Mol], generator: random.Random) -> list[Chem.Mol]:
    """Molecules with a counter-ion or solvent, and pairs of molecules."""
    smiles = []
    for molecule in molecules:
        parent = Chem.MolToSmiles(molecule)
        extra = generator.choice(COUNTER_IONS_AND_SOLVENTS)
        if generator.random() < 0.5:
            smiles.append(parent + "." + extra)
        else:
            smiles.append(extra + "." + parent)
        other = Chem.MolToSmiles(generator.choice(molecules))
        smiles.append(parent + "." + other)
    for extra in COUNTER_IONS_AND_SOLVENTS:
        smiles.append("c1ccccc1C(=O)O." + extra)
        smiles.append(extra + "." + extra)
    return from_smiles_list(smiles)


def set_charge(atom: Chem.Atom, charge: int, hydrogen_change: int) -> None:
    hydrogens = max(0, atom.GetTotalNumHs() + hydrogen_change)
    atom.SetFormalCharge(charge)
    atom.SetNumExplicitHs(hydrogens)
    atom.SetNoImplicit(True)


ACID_OXYGEN = Chem.MolFromSmarts("[OX2H1][C,S,P]=O")
BASIC_NITROGEN = Chem.MolFromSmarts("[NX3;H2,H1,H0;+0;!$(N-[C,S,P]=[O,S,N]);!$(N-a)]")
AROMATIC_NITROGEN = Chem.MolFromSmarts("[nX2;+0]")


def charged_forms(
    molecules: list[Chem.Mol], generator: random.Random
) -> list[Chem.Mol]:
    """Acids deprotonated and amines protonated, some with counter-ions."""
    result = []
    for molecule in molecules:
        acids = [match[0] for match in molecule.GetSubstructMatches(ACID_OXYGEN)]
        bases = [match[0] for match in molecule.GetSubstructMatches(BASIC_NITROGEN)]
        bases += [match[0] for match in molecule.GetSubstructMatches(AROMATIC_NITROGEN)]
        if not acids and not bases:
            continue
        edited = Chem.RWMol(molecule)
        for index in acids:
            set_charge(edited.GetAtomWithIdx(index), -1, -1)
        for index in bases:
            if generator.random() < 0.7:
                set_charge(edited.GetAtomWithIdx(index), 1, 1)
        try:
            Chem.SanitizeMol(edited)
        except Exception:
            continue
        smiles = Chem.MolToSmiles(edited)
        result.append(smiles)
        net_charge = Chem.GetFormalCharge(edited)
        if net_charge < 0:
            result.append(smiles + "." + ".".join(["[Na+]"] * -net_charge))
        elif net_charge > 0:
            result.append(smiles + "." + ".".join(["[Cl-]"] * net_charge))
    return from_smiles_list(result + HAND_PICKED)


def isotope_forms(
    molecules: list[Chem.Mol], generator: random.Random
) -> list[Chem.Mol]:
    result = []
    for molecule in molecules:
        edited = Chem.RWMol(molecule)
        atom = edited.GetAtomWithIdx(generator.randrange(edited.GetNumAtoms()))
        atom.SetIsotope(13 if atom.GetAtomicNum() == 6 else 2 * atom.GetAtomicNum() + 1)
        result.append(Chem.MolToSmiles(edited))
        if generator.random() < 0.3:
            result.append("[2H]" + Chem.MolToSmiles(molecule))
    return from_smiles_list(result)


def stereoisomers(molecules: list[Chem.Mol], per_molecule: int = 2) -> list[Chem.Mol]:
    options = StereoEnumerationOptions(
        maxIsomers=per_molecule, unique=True, onlyUnassigned=True
    )
    result = []
    for molecule in molecules:
        if len(Chem.FindPotentialStereo(molecule)) == 0:
            continue
        for isomer in EnumerateStereoisomers(molecule, options=options):
            result.append(Chem.MolToSmiles(isomer))
    return from_smiles_list(result)


def input_smiles(molecules: list[Chem.Mol]) -> list[str]:
    """Canonical and randomised SMILES of every molecule."""
    smiles = []
    for molecule in molecules:
        smiles.append(Chem.MolToSmiles(molecule))
        for _ in range(N_RANDOM):
            smiles.append(Chem.MolToSmiles(molecule, doRandom=True))
    return smiles


def run_ours(smiles: list[str]) -> list[list[str]]:
    output = subprocess.run(
        [EXECUTABLE],
        input="\n".join(smiles),
        capture_output=True,
        text=True,
        check=True,
    ).stdout
    return [line.split("\t") for line in output.splitlines()]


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


RDKIT_FUNCTIONS = [
    LARGEST.choose,
    LARGEST_ORGANIC.choose,
    FRAGMENT_REMOVER.remove,
    UNCHARGER.uncharge,
    isotope_parent,
    stereo_parent,
    MurckoScaffold.GetScaffoldForMol,
    generic_scaffold,
]


def rdkit_results(molecule: Chem.Mol, timings: dict[str, float]) -> list[str | None]:
    """RDKit's result for each column, as normalised SMILES (None if RDKit
    failed)."""
    results = []
    for column, function in zip(COLUMNS, RDKIT_FUNCTIONS):
        start = time.perf_counter()
        try:
            output = function(Chem.Mol(molecule))
            results.append(normalised(Chem.MolToSmiles(output)))
        except Exception:
            results.append(None)
        timings[column] = timings.get(column, 0.0) + time.perf_counter() - start
    return results


def check(title: str, molecules: list[Chem.Mol]) -> None:
    smiles = input_smiles(molecules)
    start = time.perf_counter()
    rows = run_ours(smiles)
    ours_seconds = time.perf_counter() - start
    assert len(rows) == len(smiles)
    differences = {column: 0 for column in COLUMNS}
    errors = 0
    rdkit_failures = 0
    timings: dict[str, float] = {}
    failures = []
    for text, row in zip(smiles, rows):
        if len(row) > 1 and row[1] == "ERROR":
            errors += 1
            failures.append(("error", text, row[2]))
            continue
        theirs = rdkit_results(Chem.MolFromSmiles(text), timings)
        for column, ours, expected in zip(COLUMNS, row[1:], theirs):
            if expected is None:
                rdkit_failures += 1
                continue
            if normalised(ours) != expected:
                differences[column] += 1
                failures.append((column, text, normalised(ours), expected))
    print(f"== {title}: {len(smiles)} inputs, {errors} errors")
    print("differences:", differences)
    if rdkit_failures:
        print("results RDKit failed to give:", rdkit_failures)
    rdkit_seconds = ", ".join(
        f"{column} {seconds:.2f} s" for column, seconds in timings.items()
    )
    print(f"ours (all columns, with parsing and writing) {ours_seconds:.2f} s")
    print(f"RDKit: {rdkit_seconds}")
    for failure in failures[:15]:
        print(*failure, sep="\t")


def main() -> None:
    path = (
        sys.argv[1]
        if len(sys.argv) > 1
        else os.path.join(RDConfig.RDDataDir, "NCI", "first_5K.smi")
    )
    build()
    generator = random.Random(1)
    molecules = load_molecules(path)
    check("NCI set", molecules)
    check("mixtures", mixtures(molecules, generator))
    check("charged forms", charged_forms(molecules, generator))
    check("isotopes", isotope_forms(molecules, generator))
    check("stereoisomers", stereoisomers(molecules))


if __name__ == "__main__":
    main()
