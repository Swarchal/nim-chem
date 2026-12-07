## RDKit's `Cleanup` (`cleanup`: remove H atoms, disconnect metals,
## normalise, reionise and drop stereo that is no longer real) and the
## "parent" functions built on it: `fragmentParent`, `chargeParent`,
## `isotopeParent` and `stereoParent`, plus `removeIsotopes` and
## `removeStereo`, which are `IsotopeParent` and `StereoParent` without the
## clean-up step (`skipStandardise`). Tautomers, with `TautomerParent` and
## `SuperParent`, are in `tautomers`.
##
## Each follows the RDKit routine step by step, including its choices of
## which match to change (RDKit's first substructure match), so the results
## are RDKit's.

import ../core/[mol, stereo, hydrogens]
import ./[fragments, charges, normalise, metals]
import ../io/smiles/[parser, writer]

# ---------------------------------------------------------------------------
# Isotopes and stereo

func removeIsotopes*(m: Mol): Mol =
  ## `m` with every isotope label removed (`[13CH3]` → `C`); hydrogen atoms
  ## such as `[2H]` stay as atoms. RDKit's `IsotopeParent` without its
  ## clean-up step.
  result = m
  for atom in result.atoms.mitems:
    atom.isotope = 0

func removeStereo*(m: Mol): Mol =
  ## `m` without tetrahedral or double-bond stereo. RDKit's `StereoParent`
  ## without its clean-up step.
  result = m
  for atom in result.atoms.mitems:
    atom.chiral = ctNone
  for bondIndex in 0 ..< result.numBonds:
    result.clearDoubleBondStereo(bondIndex)

# ---------------------------------------------------------------------------
# Cleanup and parents

proc cleanup*(m: Mol): Mol =
  ## RDKit's `Cleanup`: remove H atoms, disconnect metals
  ## (`disconnectMetals`), apply the normalisation rules (`normalise`),
  ## reionise (`reionise`) and drop stereo that is no longer real.
  result = removeHs(m)
  result = disconnectMetals(result)
  result = normalise(result)
  result = reionise(result)
  assignStereo(result)

proc cleanupUnlessSkipped(m: Mol, skipStandardise: bool): Mol =
  if skipStandardise:
    m
  else:
    cleanup(m)

proc fragmentParent*(m: Mol, skipStandardise = false): Mol =
  ## RDKit's `FragmentParent`: the largest fragment (`largestFragment`) of
  ## the cleaned-up molecule (`cleanup`, unless `skipStandardise`).
  largestFragment(cleanupUnlessSkipped(m, skipStandardise))

proc chargeParent*(m: Mol, skipStandardise = false): Mol =
  ## RDKit's `ChargeParent`: the fragment parent, neutralised (`uncharge`)
  ## and cleaned up again.
  cleanup(uncharge(fragmentParent(m, skipStandardise)))

proc isotopeParent*(m: Mol, skipStandardise = false): Mol =
  ## RDKit's `IsotopeParent`: the cleaned-up molecule without isotope
  ## labels (`removeIsotopes`).
  removeIsotopes(cleanupUnlessSkipped(m, skipStandardise))

proc stereoParent*(m: Mol, skipStandardise = false): Mol =
  ## RDKit's `StereoParent`: the cleaned-up molecule without stereo
  ## (`removeStereo`).
  removeStereo(cleanupUnlessSkipped(m, skipStandardise))

proc standardiseSmiles*(smiles: string): string =
  ## RDKit's `StandardizeSmiles`: the canonical SMILES of the cleaned-up
  ## molecule.
  cleanup(parseSmiles(smiles)).toSmiles
