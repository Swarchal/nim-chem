## The rest of RDKit's `rdMolStandardize` clean-up: normalising functional
## groups (`normalize`, RDKit's `Normalizer`), moving charges to the most
## acidic groups (`reionize`, `Reionizer`), breaking bonds to metals
## (`disconnectMetals`, `MetalDisconnector`), and RDKit's `Cleanup`, which
## runs all three (`cleanup`). The "parent" functions combine `cleanup`
## with the steps in `standardize`: `fragmentParent`, `chargeParent`,
## `isotopeParent` and `stereoParent`.
##
## Each follows the RDKit routine step by step, including its choices of
## which match to change (RDKit's first substructure match), so the
## results are RDKit's. Tautomers, with `TautomerParent` and
## `SuperParent`, are in `tautomers`.
##
## `normalize` follows RDKit's `normalizeInPlace` (what `Cleanup` uses), not
## the Python `Normalizer().normalize`, which applies each rule to every
## fragment and picks among products by RDKit's SMILES. As in RDKit, the
## normalization rules and the reionizer change the first match, so where
## they could act on inequivalent places the result can depend on atom order
## (it is RDKit's for the same atom order). There are no radicals, so
## `disconnectMetals` doesn't do RDKit's radical bookkeeping (e.g. for
## ferrocene drawn with radical `[C]` atoms).

import std/[algorithm, sequtils, tables]
import
  ./[
    mol, valence, aromaticity, stereo, hydrogens, query, smarts, substruct, reactions,
    descriptors,
  ]
import ./standardize
import ./smiles/[parser, writer]

# ---------------------------------------------------------------------------
# Normalizer

const defaultNormalizations*: array[22, tuple[name, smarts: string]] = [
  # RDKit's default normalization rules (MolStandardize/TransformCatalog/
  # normalizations.in, BSD licence), in RDKit's order
  (
    "Nitro to N+(O-)=O",
    "[N,P,As,Sb;X3:1](=[O,S,Se,Te:2])=[O,S,Se,Te:3]>>[*+1:1]([*-1:2])=[*:3]",
  ),
  ("Sulfone to S(=O)(=O)", "[S+2:1]([O-:2])([O-:3])>>[S+0:1](=[O-0:2])(=[O-0:3])"),
  ("Pyridine oxide to n+O-", "[nH0+0:1]=[OH0+0:2]>>[n+:1][O-:2]"),
  ("Azide to N=N+=N-", "[*:1][N:2]=[N:3]#[N:4]>>[*:1][N:2]=[N+:3]=[N-:4]"),
  ("Diazo/azo to =N+=N-", "[*:1]=[N:2]#[N:3]>>[*:1]=[N+:2]=[N-:3]"),
  ("Sulfoxide to -S+(O-)-", "[!O:1][S+0;X3:2](=[O:3])[!O:4]>>[*:1][S+1:2]([O-:3])[*:4]"),
  (
    "Phosphate to P(O-)=O",
    "[O,S,Se,Te;-1:1][P+;D4:2][O,S,Se,Te;-1:3]>>[*+0:1]=[P+0;D5:2][*-1:3]",
  ),
  (
    "C/S+N to C/S=N+",
    "[C,S&!$([S+]-[O-]);X3+1:1]([NX3:2])[NX3!H0:3]>>[*+0:1]([N:2])=[N+:3]",
  ),
  ("P+N to P=N+", "[P;X4+1:1]([NX3:2])[NX3!H0:3]>>[*+0:1]([N:2])=[N+:3]"),
  (
    "Normalize hydrazine-diazonium",
    "[CX4:1][NX3H:2]-[NX3H:3][CX4:4][NX2+:5]#[NX1:6]>>" &
      "[CX4:1][NH0:2]=[NH+:3][C:4][N+0:5]=[NH:6]",
  ),
  (
    "Recombine 1,3-separated charges",
    "[N,P,As,Sb,O,S,Se,Te;-1:1]-[A+0:2]=[N,P,As,Sb,O,S,Se,Te;+1:3]>>" &
      "[*-0:1]=[*:2]-[*+0:3]",
  ),
  (
    "Recombine 1,3-separated charges",
    "[n,o,p,s;-1:1]:[a:2]=[N,O,P,S;+1:3]>>[*-0:1]:[*:2]-[*+0:3]",
  ),
  (
    "Recombine 1,3-separated charges",
    "[N,O,P,S;-1:1]-[a+0:2]:[n,o,p,s;+1:3]>>[*-0:1]=[*:2]:[*+0:3]",
  ),
  (
    "Recombine 1,5-separated charges",
    "[N,P,As,Sb,O,S,Se,Te;-1:1]-[A+0:2]=[A:3]-[A:4]=[N,P,As,Sb,O,S,Se,Te;+1:5]>>" &
      "[*-0:1]=[*:2]-[*:3]=[*:4]-[*+0:5]",
  ),
  (
    "Recombine 1,5-separated charges",
    "[n,o,p,s;-1:1]:[a:2]:[a:3]:[c:4]=[N,O,P,S;+1:5]>>" &
      "[*-0:1]:[*:2]:[*:3]:[c:4]-[*+0:5]",
  ),
  (
    "Recombine 1,5-separated charges",
    "[N,O,P,S;-1:1]-[c:2]:[a:3]:[a:4]:[n,o,p,s;+1:5]>>" &
      "[*-0:1]=[c:2]:[*:3]:[*:4]:[*+0:5]",
  ),
  (
    "Normalize 1,3 conjugated cation",
    "[N,O!$(*N);+0!H0:1]-[A:2]=[N!$(*~[N,O,P,S;-1]),O;+1H0:3]>>" &
      "[*+1:1]=[*:2]-[*+0:3]",
  ),
  (
    "Normalize 1,3 conjugated cation",
    "[n;+0!H0:1]:[c:2]=[N!$(*~[N,O,P,S;-1]),O;+1H0:3]>>[*+1:1]:[*:2]-[*+0:3]",
  ),
  (
    "Normalize 1,5 conjugated cation",
    "[N,O!$(*N);+0!H0:1]-[A:2]=[A:3]-[A:4]=[N!$(*~[N,O,P,S;-1]),O;+1H0:5]>>" &
      "[*+1:1]=[*:2]-[*:3]=[*:4]-[*+0:5]",
  ),
  (
    "Normalize 1,5 conjugated cation",
    "[n;+0!H0:1]:[a:2]:[a:3]:[c:4]=[N!$(*~[N,O,P,S;-1]),O;+1H0:5]>>" &
      "[n+1:1]:[*:2]:[*:3]:[*:4]-[*+0:5]",
  ),
  ("Charge normalization", "[F,Cl,Br,I,At;-1:1]=[O:2]>>[*-0:1][O-:2]"),
  ("Charge recombination", "[N,P,As,Sb;-1:1]=[C+;v3:2]>>[*+0:1]#[C+0:2]"),
]

const maxNormalizationRestarts = 200 ## RDKit's MAX_RESTARTS

var defaultTransforms {.threadvar.}: seq[Transform]

proc reperceiveAromaticity(m: var Mol) =
  ## RDKit's sanitisation after a rule applies: kekulize and perceive
  ## aromaticity again, leaving the molecule as it is if that fails.
  var kekulized = m
  try:
    setAromaticity(kekulized)
  except KekulizeError:
    return
  m = kekulized

proc normalize*(m: Mol, transforms: openArray[Transform]): Mol =
  ## `m` with the `transforms` applied as RDKit's `Normalizer` does
  ## (`normalizeInPlace`, the version `Cleanup` uses): the first transform
  ## that changes the molecule is applied once, at its first match, and
  ## the search starts again from the first transform, until none applies
  ## (or after 200 rounds).
  result = m
  if result.numAtoms == 0:
    return
  for round in 0 ..< maxNormalizationRestarts:
    var applied = false
    for transform in transforms:
      if applyTransform(result, transform):
        reperceiveAromaticity(result)
        applied = true
        break
    if not applied:
      break
  assignStereo(result)

proc normalize*(m: Mol): Mol =
  ## `m` with RDKit's default normalization rules (`defaultNormalizations`)
  ## applied: charge-separated forms of nitro groups, N-oxides, azides,
  ## diazo groups and sulfoxides (`CS(C)=O` → `C[S+](C)[O-]`), sulfones
  ## with double bonds, and separated charges recombined.
  if defaultTransforms.len == 0:
    for (name, smarts) in defaultNormalizations:
      defaultTransforms.add parseTransform(smarts, name)
  normalize(m, defaultTransforms)

# ---------------------------------------------------------------------------
# Reionizer

const defaultAcidBasePairs*: array[33, tuple[name, acid, base: string]] = [
  # RDKit's default acid/base pairs, strongest acid first (MolStandardize/
  # AcidBaseCatalog/acid_base_pairs.in, BSD licence)
  ("-OSO3H", "OS(=O)(=O)[OH]", "OS(=O)(=O)[O-]"),
  ("-SO3H", "[!O]S(=O)(=O)[OH]", "[!O]S(=O)(=O)[O-]"),
  ("-OSO2H", "O[SD3](=O)[OH]", "O[SD3](=O)[O-]"),
  ("-SO2H", "[!O][SD3](=O)[OH]", "[!O][SD3](=O)[O-]"),
  ("-OPO3H2", "OP(=O)([OH])[OH]", "OP(=O)([OH])[O-]"),
  ("-PO3H2", "[!O]P(=O)([OH])[OH]", "[!O]P(=O)([OH])[O-]"),
  ("-CO2H", "C(=O)[OH]", "C(=O)[O-]"),
  ("thiophenol", "c[SH]", "c[S-]"),
  ("(-OPO3H)-", "OP(=O)([O-])[OH]", "OP(=O)([O-])[O-]"),
  ("(-PO3H)-", "[!O]P(=O)([O-])[OH]", "[!O]P(=O)([O-])[O-]"),
  ("phthalimide", "O=C2c1ccccc1C(=O)[NH]2", "O=C2c1ccccc1C(=O)[N-]2"),
  ("CO3H (peracetyl)", "C(=O)O[OH]", "C(=O)O[O-]"),
  ("alpha-carbon-hydrogen-nitro group", "O=N(O)[CH]", "O=N(O)[C-]"),
  ("-SO2NH2", "S(=O)(=O)[NH2]", "S(=O)(=O)[NH-]"),
  ("-OBO2H2", "OB([OH])[OH]", "OB([OH])[O-]"),
  ("-BO2H2", "[!O]B([OH])[OH]", "[!O]B([OH])[O-]"),
  ("phenol", "c[OH]", "c[O-]"),
  ("SH (aliphatic)", "C[SH]", "C[S-]"),
  ("(-OBO2H)-", "OB([O-])[OH]", "OB([O-])[O-]"),
  ("(-BO2H)-", "[!O]B([O-])[OH]", "[!O]B([O-])[O-]"),
  ("cyclopentadiene", "C1=CC=C[CH2]1", "c1ccc[cH-]1"),
  ("-CONH2", "C(=O)[NH2]", "C(=O)[NH-]"),
  ("imidazole", "c1cnc[nH]1", "c1cnc[n-]1"),
  ("-OH (aliphatic alcohol)", "[CX4][OH]", "[CX4][O-]"),
  ("alpha-carbon-hydrogen-keto group", "O=C([!O])[C!H0+0]", "O=C([!O])[C-]"),
  ("alpha-carbon-hydrogen-acetyl ester group", "OC(=O)[C!H0+0]", "OC(=O)[C-]"),
  ("sp carbon hydrogen", "C#[CH]", "C#[C-]"),
  ("alpha-carbon-hydrogen-sulfone group", "CS(=O)(=O)[C!H0+0]", "CS(=O)(=O)[C-]"),
  ("alpha-carbon-hydrogen-sulfoxide group", "C[SD3](=O)[C!H0+0]", "C[SD3](=O)[C-]"),
  ("-NH2", "[CX4][NH2]", "[CX4][NH-]"),
  ("benzyl hydrogen", "c[CX4H2]", "c[CX3H-]"),
  ("sp2-carbon hydrogen", "[CX3]=[CX3!H0+0]", "[CX3]=[CX2-]"),
  ("sp3-carbon hydrogen", "[CX4!H0+0]", "[CX3-]"),
]

const chargeCorrections: array[3, tuple[smarts: string, charge: int]] = [
  # RDKit's CHARGE_CORRECTIONS: lone alkali, alkaline-earth and chlorine
  # atoms get their usual ionic charge
  ("[Li,Na,K;X0+0]", 1),
  ("[Mg,Ca;X0+0]", 2),
  ("[Cl;X0+0]", -1),
]

var acidQueries {.threadvar.}: seq[Query]
var baseQueries {.threadvar.}: seq[Query]
var chargeCorrectionQueries {.threadvar.}: seq[Query]

func rdkitValences(element: int): seq[int] =
  ## RDKit's (2026) list of allowed valences for an element; -1 means
  ## any valence (most metals have only that).
  case element
  of 1, 9, 17, 35, 55, 87:
    @[1]
  of 2, 10, 18, 36, 86:
    @[0]
  of 3, 11, 19, 37:
    @[1, -1]
  of 4, 8:
    @[2]
  of 5, 13, 31, 49:
    @[3]
  of 6, 14, 32:
    @[4]
  of 7:
    @[3]
  of 12, 20, 38, 56, 88:
    @[2, -1]
  of 15, 33, 51, 83:
    @[3, 5]
  of 16, 34, 52, 84:
    @[2, 4, 6]
  of 50, 82:
    @[2, 4]
  of 53, 85:
    @[1, 3, 5]
  of 54:
    @[0, 2, 4, 6]
  else:
    @[-1]

func rdkitImplicitHydrogens(m: Mol, i: int): int =
  ## The implicit H count RDKit gives a non-aromatic atom whose H count
  ## isn't fixed: enough to reach the next allowed valence of the
  ## isoelectronic element, counting its explicit H (our valence model
  ## doesn't count those for such atoms).
  let atom = m.atoms[i]
  if rdkitValences(atom.element) == @[-1]:
    return 0
  let effective = atom.element - atom.charge
  if effective notin 1 .. 118:
    return 0
  let valences = rdkitValences(effective)
  if valences[0] == -1:
    return 0
  let valence = explicitValence(m, i) + atom.explicitH
  for allowed in valences:
    if allowed < 0:
      break
    if valence <= allowed:
      return allowed - valence
  0

func fixHydrogenCount(m: var Mol, i: int) =
  ## Fixes atom `i`'s H count at RDKit's (explicit plus RDKit's implicit
  ## H), for an atom given explicit H while its count isn't fixed.
  if not m.atoms[i].noImplicit:
    m.atoms[i].explicitH += rdkitImplicitHydrogens(m, i)
    m.atoms[i].noImplicit = true

proc firstMatch(
    m: Mol, queries: seq[Query], reverse: bool, lowest = 0
): (int, seq[int]) =
  ## The first pattern (strongest first, or weakest first with `reverse`)
  ## that matches, with RDKit's first match of it; (-1, @[]) if none does.
  ## Only the patterns from index `lowest` on are tried.
  for k in 0 ..< queries.len - lowest:
    let index =
      if reverse:
        queries.high - k
      else:
        lowest + k
    let match = substructMatch(m, queries[index])
    if match.len > 0:
      return (index, match)
  (-1, @[])

proc reionize*(m: Mol): Mol =
  ## `m` with its ionised groups rearranged as RDKit's `Reionizer` does:
  ## lone metal and chlorine atoms get their ionic charge, then, while the
  ## strongest protonated acid is stronger than the weakest ionised one,
  ## an H moves from the first to the second (so `CC(=O)O.[O-]c1ccccc1`
  ## gives `CC(=O)[O-].Oc1ccccc1`). Acid strengths follow
  ## `defaultAcidBasePairs`.
  result = m
  acidQueries.parsedOnce(defaultAcidBasePairs.mapIt(it.acid))
  baseQueries.parsedOnce(defaultAcidBasePairs.mapIt(it.base))
  chargeCorrectionQueries.parsedOnce(chargeCorrections.mapIt(it.smarts))
  let startCharge = totalCharge(result)
  for k, correction in chargeCorrections:
    for match in substructMatches(result, chargeCorrectionQueries[k]):
      result.atoms[match[0]].charge = correction.charge
  let currentCharge = totalCharge(result)
  var chargeDifference = currentCharge - startCharge
  # if the corrections made the molecule more positive, ionise the
  # strongest acids to balance them
  if currentCharge != 0:
    while chargeDifference > 0:
      let (pairIndex, match) = firstMatch(result, acidQueries, reverse = false)
      if pairIndex < 0:
        break
      let atom = match[^1]
      result.atoms[atom].charge -= 1
      if result.atoms[atom].explicitH > 0:
        result.atoms[atom].explicitH -= 1
      dec chargeDifference
  var alreadyMoved: seq[(int, int)]
  while true:
    let (acidIndex, acidMatch) = firstMatch(result, acidQueries, reverse = false)
    if acidIndex < 0:
      break
    # only an ionised form weaker than that acid takes its H
    let (baseIndex, baseMatch) =
      firstMatch(result, baseQueries, reverse = true, lowest = acidIndex + 1)
    if baseIndex < 0:
      break
    let protonated = acidMatch[^1]
    let ionized = baseMatch[^1]
    if protonated == ionized:
      break # the H would not move
    let key = (min(protonated, ionized), max(protonated, ionized))
    if key in alreadyMoved:
      break # ambiguous where the H goes
    alreadyMoved.add key
    # take an H from the strongest protonated acid
    let implicitBefore = implicitHCount(result, protonated)
    result.atoms[protonated].charge -= 1
    if implicitBefore == 0 and result.atoms[protonated].explicitH > 0:
      result.atoms[protonated].explicitH -= 1
    # and give it to the weakest ionised one
    let valenceBefore = totalValence(result, ionized)
    result.atoms[ionized].charge += 1
    let protonatedAtom = result.atoms[protonated]
    if result.atoms[ionized].noImplicit or
        (protonatedAtom.element in [7, 15] and protonatedAtom.aromatic) or
        valenceBefore notin rdkitValences(result.atoms[ionized].element):
      result.atoms[ionized].explicitH += 1
      fixHydrogenCount(result, ionized)

# ---------------------------------------------------------------------------
# Metal disconnection

const
  metalToNitrogenOxygenFluorineSmarts =
    "[Li,Na,K,Rb,Cs,Fr,Be,Mg,Ca,Sr,Ba,Ra,Sc,Ti,V,Cr,Mn,Fe,Co,Ni,Cu,Zn,Al,Ga,Y,Zr," &
    "Nb,Mo,Tc,Ru,Rh,Pd,Ag,Cd,In,Sn,Hf,Ta,W,Re,Os,Ir,Pt,Au,Hg,Tl,Pb,Bi]~[#7,#8,F]"
  metalToNonMetalSmarts =
    "[Al,Sc,Ti,V,Cr,Mn,Fe,Co,Ni,Cu,Zn,Y,Zr,Nb,Mo,Tc,Ru,Rh,Pd,Ag,Cd,Hf,Ta,W,Re,Os," &
    "Ir,Pt,Au]~[B,C,Si,P,As,Sb,S,Se,Te,Cl,Br,I,At]"

var metalQueries {.threadvar.}: seq[Query]

proc disconnectMetals*(m: Mol): Mol =
  ## `m` with bonds to metals broken as RDKit's `MetalDisconnector` does
  ## (with its default options): bonds from any metal to N, O or F, and
  ## bonds from transition metals and Al to other non-metals (aliphatic C
  ## among them, not aromatic C). Charges are then set from valences: the
  ## non-metal keeps the electrons and the metal becomes a cation
  ## (`CC(=O)O[Na]` → `CC(=O)[O-].[Na+]`).
  result = m
  metalQueries.parsedOnce([metalToNitrogenOxygenFluorineSmarts, metalToNonMetalSmarts])
  # most molecules have no metal: the first pattern's metals include the
  # second's
  let metalElements = elements(metalQueries[0].atoms[0].expr)
  if not m.atoms.anyIt(uint8(it.element) in metalElements):
    return
  let valenceBeforeCut = kekuleValences(m)
  var hydrogensBeforeCut = newSeq[int](m.numAtoms)
  for i in 0 ..< m.numAtoms:
    hydrogensBeforeCut[i] = totalHCount(m, i)
  var cutBonds = initTable[int, int]() # non-metal -> bond orders cut
  var boundMetals = initTable[int, seq[int]]() # non-metal -> its metals, sorted
  var metalChargeExcess = initTable[int, int]()
  for query in metalQueries:
    for match in substructMatches(result, query):
      let (metal, nonMetal) = (match[0], match[1])
      metalChargeExcess[metal] = 0
      let bondIndex = result.bondBetween(metal, nonMetal)
      # an unspecified bond counts as single
      let order = max(1, bondValence(result.bonds[bondIndex].order))
      result = withoutBond(result, bondIndex)
      cutBonds[nonMetal] = cutBonds.getOrDefault(nonMetal) + order
      var metals = boundMetals.getOrDefault(nonMetal)
      if metal notin metals:
        metals.add metal
        metals.sort
      boundMetals[nonMetal] = metals
  # charges of the non-metals, from their valences
  for nonMetal in toSeq(cutBonds.keys).sorted:
    let cut = cutBonds[nonMetal]
    let valences = rdkitValences(result.atoms[nonMetal].element)
    var chargeAfterCut = -cut
    var valenceAfterCut = 0
    if valences[0] != -1:
      valenceAfterCut = valenceBeforeCut[nonMetal] - cut
      for k, allowed in valences:
        if valenceAfterCut > allowed:
          if k + 1 < valences.len:
            continue
          valenceAfterCut = allowed
          break
        chargeAfterCut = valenceAfterCut - allowed
        break
    let totalDegree = result.degree(nonMetal) + hydrogensBeforeCut[nonMetal]
    # no negative charge on an sp2 atom
    if chargeAfterCut == -1 and valenceAfterCut == totalDegree + 1:
      chargeAfterCut = 0
    result.atoms[nonMetal].charge = chargeAfterCut
    # a dative bond (e.g. from a carbonyl, or CO) takes no electrons from
    # the metal
    if cut == 0 or (
      chargeAfterCut == -1 and result.atoms[nonMetal].element == 6 and
      valenceAfterCut == totalDegree + 2
    ):
      chargeAfterCut = 0
    # otherwise the metals it was bonded to give up electrons in turn, the
    # least charged first
    let metals = boundMetals[nonMetal].sortedByIt(metalChargeExcess[it])
    for electron in 0 ..< -chargeAfterCut:
      inc metalChargeExcess[metals[electron mod metals.len]]
  # charges of the metals
  for metal in toSeq(metalChargeExcess.keys).sorted:
    let currentCharge = result.atoms[metal].charge
    let valences = rdkitValences(result.atoms[metal].element)
    let largestValence = max(valences)
    if largestValence != -1 and currentCharge >= largestValence:
      continue
    var charge = metalChargeExcess[metal]
    if currentCharge > 0:
      charge += currentCharge # a positive charge given is kept
    if valences[0] != -1:
      for k, allowed in valences:
        if allowed == -1:
          continue
        if charge > allowed:
          if k + 1 < valences.len:
            continue
          charge = allowed
          break
    if charge > currentCharge:
      result.atoms[metal].charge = charge
    # RDKit lets the metal's H count follow its valence again (so a
    # neutral Na left with no bonds becomes NaH)
    result.atoms[metal].explicitH = 0
    result.atoms[metal].noImplicit = false
    fixHydrogenCount(result, metal)

# ---------------------------------------------------------------------------
# Cleanup and parents

proc cleanup*(m: Mol): Mol =
  ## RDKit's `Cleanup`: remove H atoms, disconnect metals
  ## (`disconnectMetals`), apply the normalization rules (`normalize`),
  ## reionize (`reionize`) and drop stereo that is no longer real.
  result = removeHs(m)
  result = disconnectMetals(result)
  result = normalize(result)
  result = reionize(result)
  assignStereo(result)

proc cleanupUnlessSkipped(m: Mol, skipStandardize: bool): Mol =
  if skipStandardize:
    m
  else:
    cleanup(m)

proc fragmentParent*(m: Mol, skipStandardize = false): Mol =
  ## RDKit's `FragmentParent`: the largest fragment (`largestFragment`) of
  ## the cleaned-up molecule (`cleanup`, unless `skipStandardize`).
  largestFragment(cleanupUnlessSkipped(m, skipStandardize))

proc chargeParent*(m: Mol, skipStandardize = false): Mol =
  ## RDKit's `ChargeParent`: the fragment parent, neutralised (`uncharge`)
  ## and cleaned up again.
  cleanup(uncharge(fragmentParent(m, skipStandardize)))

proc isotopeParent*(m: Mol, skipStandardize = false): Mol =
  ## RDKit's `IsotopeParent`: the cleaned-up molecule without isotope
  ## labels (`removeIsotopes`).
  removeIsotopes(cleanupUnlessSkipped(m, skipStandardize))

proc stereoParent*(m: Mol, skipStandardize = false): Mol =
  ## RDKit's `StereoParent`: the cleaned-up molecule without stereo
  ## (`removeStereo`).
  removeStereo(cleanupUnlessSkipped(m, skipStandardize))

proc standardizeSmiles*(smiles: string): string =
  ## RDKit's `StandardizeSmiles`: the canonical SMILES of the cleaned-up
  ## molecule.
  cleanup(parseSmiles(smiles)).toSmiles
