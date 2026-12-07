# /// script
# requires-python = ">=3.10"
# dependencies = ["rdkit"]
# ///
"""Cross-check descriptors against RDKit.

Usage: uv run tools/check_descriptors.py [smiles_file] [--jobs N]
(defaults to RDKit's bundled NCI first_5K.smi). Builds
tools/drivers/calcdescriptors.

Every descriptor of tools/drivers/calcdescriptors is compared with RDKit's for
each molecule both read: Crippen logP and MR, TPSA, Labute ASA, H-bond
donors and acceptors (RDKit's and Lipinski's), heteroatoms, rotatable
bonds (strict and not), the ring counts, fraction Csp3 and QED with its
properties. Then again with hydrogens as atoms (--addhs / Chem.AddHs).
Reports, per descriptor, how many molecules differ, with examples.

Results: all agree (to 1e-6) on every NCI molecule, with and without H
atoms, apart from perchloric acid (RDKit charge-separates it) and the
ferrocene (different ring set). Ours follow RDKit's C++ descriptors, which
differ from some of its Python versions (Crippen H types, the acceptor
pattern, Labute's H term). NCI timings: Crippen logP 0.5 s (RDKit 1.4 s),
TPSA 6 ms (63 ms), QED 3.9 s (6.4 s).
"""

from collections import Counter

from rdkit import Chem, RDLogger
from rdkit.Chem import QED
from rdkit.Chem import rdMolDescriptors as D

import checklib

RDLogger.DisableLog("rdApp.*")


def rdkit_descriptor(name: str, molecule: Chem.Mol, properties) -> float:
    """RDKit's value of one of our descriptors (by our column name)."""
    if name.startswith("qed"):
        if name == "qed":
            return QED.qed(molecule, qedProperties=properties)
        return {
            "qed_mw": properties.MW,
            "qed_hba": properties.HBA,
            "qed_arom": properties.AROM,
            "qed_alerts": properties.ALERTS,
        }[name]
    strict = D.NumRotatableBondsOptions.Strict
    nonstrict = D.NumRotatableBondsOptions.NonStrict
    functions = {
        "logp": lambda m: D.CalcCrippenDescriptors(m)[0],
        "mr": lambda m: D.CalcCrippenDescriptors(m)[1],
        "tpsa": D.CalcTPSA,
        "labute": D.CalcLabuteASA,
        "hbd": D.CalcNumHBD,
        "hba": D.CalcNumHBA,
        "lipinski_hbd": D.CalcNumLipinskiHBD,
        "lipinski_hba": D.CalcNumLipinskiHBA,
        "heteroatoms": D.CalcNumHeteroatoms,
        "rotatable": lambda m: D.CalcNumRotatableBonds(m, strict),
        "rotatable_nonstrict": lambda m: D.CalcNumRotatableBonds(m, nonstrict),
        "rings": D.CalcNumRings,
        "aromatic": D.CalcNumAromaticRings,
        "aliphatic": D.CalcNumAliphaticRings,
        "saturated": D.CalcNumSaturatedRings,
        "heterocycles": D.CalcNumHeterocycles,
        "aromatic_carbocycles": D.CalcNumAromaticCarbocycles,
        "aromatic_heterocycles": D.CalcNumAromaticHeterocycles,
        "aliphatic_carbocycles": D.CalcNumAliphaticCarbocycles,
        "aliphatic_heterocycles": D.CalcNumAliphaticHeterocycles,
        "saturated_carbocycles": D.CalcNumSaturatedCarbocycles,
        "saturated_heterocycles": D.CalcNumSaturatedHeterocycles,
        "fraction_csp3": D.CalcFractionCSP3,
    }
    return functions[name](molecule)


def compare(job: tuple[str, list[str], list[str], bool]) -> list[tuple]:
    """(stat, example) for one molecule: "not both read", "compared", or a
    differing descriptor with (SMILES, ours, RDKit's)."""
    smiles, header, fields, add_hydrogens = job
    molecule = Chem.MolFromSmiles(smiles)
    if molecule is None or fields[1] == "ERROR":
        return [("not both read", None)]
    if add_hydrogens:
        molecule = Chem.AddHs(molecule)
    properties = QED.properties(molecule)
    outcomes = [("compared", None)]
    for name, value in zip(header[1:], fields[1:]):
        expected = rdkit_descriptor(name, molecule, properties)
        if abs(float(value) - expected) > 1e-6:
            outcomes.append((name, (smiles, value, expected)))
    return outcomes


def main() -> None:
    args = checklib.argument_parser(__doc__).parse_args()
    executable = checklib.build("tools/drivers/calcdescriptors")
    smiles = [
        line.split()[0] for line in open(checklib.smiles_file(args)) if line.strip()
    ]
    with checklib.make_pool(args.jobs) as pool:
        for label, flags, add_hydrogens in [
            ("NCI", [], False),
            ("NCI, H as atoms", ["--addhs"], True),
        ]:
            output, _ = checklib.run_lines(
                [executable, *flags], smiles, args.jobs, header=True
            )
            header = output[0].split("\t")
            jobs = []
            for text, line in zip(smiles, output[1:]):
                fields = line.split("\t")
                assert fields[0] == text
                jobs.append((text, header, fields, add_hydrogens))
            stats, examples = Counter(), {}
            for outcomes in checklib.parallel_map(pool, compare, jobs, 50):
                for key, example in outcomes:
                    stats[key] += 1
                    if example is not None:
                        examples.setdefault(key, example)
            print(f"== {label}: {dict(stats)}")
            for name, example in examples.items():
                print(f"   {name}: {example}")


if __name__ == "__main__":
    main()
