## Molecule clean-up: splitting into fragments, keeping the largest one,
## removing salts and solvents, neutralising charges, and removing isotopes
## or stereo. Each function returns a new molecule.
##
## These port RDKit's `rdMolStandardize` pieces:
## - `largestFragment` is `LargestFragmentChooser`;
## - `removeFragments` is `FragmentRemover`, with its default fragment list;
## - `uncharge` is `Uncharger`;
## - `removeIsotopes` and `removeStereo` are `IsotopeParent` and
##   `StereoParent` without RDKit's `Cleanup` step (`skipStandardize`).
##
## RDKit's normalisation, reionisation, metal disconnection, `Cleanup` and
## the parent functions that use it are in `molstandardize`.
##
## As in RDKit, `uncharge` neutralises cations in atom order, so the result
## can depend on atom order; it chooses which anions to protonate by our
## canonical ranks where RDKit uses its own (no difference turned up in the
## checks). The largest-fragment tie-break compares our canonical SMILES, not
## RDKit's.

import std/[algorithm, sequtils]
import ./[mol, valence, rings, canon, query, smarts, substruct]
import ./smiles/writer

# ---------------------------------------------------------------------------
# Fragments

func fragmentAtoms*(m: Mol): seq[seq[int]] =
  ## The atom indices of each connected fragment, fragments in order of
  ## their first atom and atoms in increasing order (as RDKit's
  ## `GetMolFrags`).
  let component = connectedComponents(m)
  result = newSeq[seq[int]](componentCount(component))
  for atomIndex, componentIndex in component:
    result[componentIndex].add atomIndex

func fragments*(m: Mol): seq[Mol] =
  ## Each connected fragment as a molecule of its own, keeping stereo and
  ## coordinates.
  for atoms in fragmentAtoms(m):
    result.add subMol(m, atoms)

func fragmentSize(m: Mol, atoms: seq[int]): int =
  ## Atoms in a fragment, counting each atom's hydrogens.
  for i in atoms:
    result += 1 + totalHCount(m, i)

func fragmentWeight(m: Mol, atoms: seq[int]): float =
  ## RDKit's rough fragment "weight" used to break ties between fragments
  ## of the same size.
  for i in atoms:
    let atom = m.atoms[i]
    result +=
      float(100 * atom.element + atom.isotope) - float(atom.charge) * 0.1 +
      float(totalHCount(m, i))

func hasCarbon(m: Mol, atoms: seq[int]): bool =
  atoms.anyIt(m.atoms[it].element == 6)

proc largestFragment*(m: Mol, preferOrganic = false): Mol =
  ## The largest fragment: the one with the most atoms, hydrogens included.
  ## Ties go to the heavier fragment, then to the one whose canonical
  ## SMILES comes first. With `preferOrganic`, any fragment containing
  ## carbon beats any fragment without.
  let fragmentList = fragmentAtoms(m)
  if fragmentList.len <= 1:
    return m
  var best = -1
  var bestSize = 0
  var bestWeight = 0.0
  var bestSmiles = ""
  var bestOrganic = false
  for fragmentIndex, atoms in fragmentList:
    let organic = hasCarbon(m, atoms)
    if preferOrganic and best >= 0:
      if bestOrganic and not organic:
        continue
      if organic and not bestOrganic:
        best = -1
    let size = fragmentSize(m, atoms)
    if best >= 0 and size < bestSize:
      continue
    let weight = fragmentWeight(m, atoms)
    let tied = best >= 0 and size == bestSize
    if tied and weight < bestWeight:
      continue
    # SMILES are only compared (and written) for exact ties
    var smiles = ""
    if tied and weight == bestWeight:
      if bestSmiles == "":
        bestSmiles = subMol(m, fragmentList[best]).toSmiles
      smiles = subMol(m, atoms).toSmiles
      if smiles > bestSmiles:
        continue
    best = fragmentIndex
    bestSize = size
    bestWeight = weight
    bestSmiles = smiles
    bestOrganic = organic
  subMol(m, fragmentList[best])

# ---------------------------------------------------------------------------
# Removing salts and solvents

const defaultFragmentPatterns*: array[61, tuple[name, smarts: string]] = [
  ## RDKit's default salt and solvent fragments (`FragmentRemover`, from
  ## `MolStandardize/FragmentCatalog/fragmentPatterns.in`, BSD licence).
  ## A fragment is removed if it is exactly one of these: the same numbers
  ## of atoms and bonds, and the pattern matches.
  ("hydrogen", "[H]"),
  ("fluorine", "[F]"),
  ("chlorine", "[Cl]"),
  ("bromine", "[Br]"),
  ("iodine", "[I]"),
  ("lithium", "[Li]"),
  ("sodium", "[Na]"),
  ("potassium", "[K]"),
  ("calcium", "[Ca]"),
  ("magnesium", "[Mg]"),
  ("aluminium", "[Al]"),
  ("barium", "[Ba]"),
  ("bismuth", "[Bi]"),
  ("silver", "[Ag]"),
  ("strontium", "[Sr]"),
  ("zinc", "[Zn]"),
  ("ammonia/ammonium", "[#7]"),
  ("water/hydroxide", "[#8]"),
  ("methyl amine", "[#6]-[#7]"),
  ("sulfide", "S"),
  ("nitrate", "[#7](=[#8])(-[#8])-[#8]"),
  ("phosphate", "[P](=[#8])(-[#8])(-[#8])-[#8]"),
  ("hexafluorophosphate", "[P](-[#9])(-[#9])(-[#9])(-[#9])(-[#9])-[#9]"),
  ("sulfate", "[S](=[#8])(=[#8])(-[#8])-[#8]"),
  ("methyl sulfonate", "[#6]-[S](=[#8])(=[#8])(-[#8])"),
  ("trifluoromethanesulfonic acid", "[#8]-[S](=[#8])(=[#8])-[#6](-[#9])(-[#9])-[#9]"),
  ("trifluoroacetic acid", "[#9]-[#6](-[#9])(-[#9])-[#6](=[#8])-[#8]"),
  ("1,2-dichloroethane", "[Cl]-[#6]-[#6]-[Cl]"),
  ("1,2-dimethoxyethane", "[#6]-[#8]-[#6]-[#6]-[#8]-[#6]"),
  ("1,4-dioxane", "[#6]-1-[#6]-[#8]-[#6]-[#6]-[#8]-1"),
  ("1-methyl-2-pyrrolidinone", "[#6]-[#7]-1-[#6]-[#6]-[#6]-[#6]-1=[#8]"),
  ("2-butanone", "[#6]-[#6]-[#6](-[#6])=[#8]"),
  ("acetate/acetic acid", "[#8]-[#6](-[#6])=[#8]"),
  ("acetone", "[#6]-[#6](-[#6])=[#8]"),
  ("acetonitrile", "[#6]-[#6]#[N]"),
  ("benzene", "[#6]1[#6][#6][#6][#6][#6]1"),
  ("butanol", "[#8]-[#6]-[#6]-[#6]-[#6]"),
  ("t-butanol", "[#8]-[#6](-[#6])(-[#6])-[#6]"),
  ("chloroform", "[Cl]-[#6](-[Cl])-[Cl]"),
  ("cycloheptane", "[#6]-1-[#6]-[#6]-[#6]-[#6]-[#6]-[#6]-1"),
  ("cyclohexane", "[#6]-1-[#6]-[#6]-[#6]-[#6]-[#6]-1"),
  ("dichloromethane", "[Cl]-[#6]-[Cl]"),
  ("diethyl ether", "[#6]-[#6]-[#8]-[#6]-[#6]"),
  ("diisopropyl ether", "[#6]-[#6](-[#6])-[#8]-[#6](-[#6])-[#6]"),
  ("dimethyl formamide", "[#6]-[#7](-[#6])-[#6]=[#8]"),
  ("dimethyl sulfoxide", "[#6]-[S](-[#6])=[#8]"),
  ("ethanol", "[#8]-[#6]-[#6]"),
  ("ethyl acetate", "[#6]-[#6]-[#8]-[#6](-[#6])=[#8]"),
  ("formic acid", "[#8]-[#6]=[#8]"),
  ("heptane", "[#6]-[#6]-[#6]-[#6]-[#6]-[#6]-[#6]"),
  ("hexane", "[#6]-[#6]-[#6]-[#6]-[#6]-[#6]"),
  ("isopropanol", "[#8]-[#6](-[#6])-[#6]"),
  ("methanol", "[#8]-[#6]"),
  ("N,N-dimethylacetamide", "[#6]-[#7](-[#6])-[#6](-[#6])=[#8]"),
  ("pentane", "[#6]-[#6]-[#6]-[#6]-[#6]"),
  ("propanol", "[#8]-[#6]-[#6]-[#6]"),
  ("pyridine", "[#6]-1=[#6]-[#6]=[#7]-[#6]=[#6]-1"),
  ("t-butyl methyl ether", "[#6]-[#8]-[#6](-[#6])(-[#6])-[#6]"),
  ("tetrahydrofurane", "[#6]-1-[#6]-[#6]-[#8]-[#6]-1"),
  ("toluene", "[#6]-[#6]~1~[#6]~[#6]~[#6]~[#6]~[#6]~1"),
  ("xylene", "[#6]-[#6]~1~[#6](-[#6])~[#6]~[#6]~[#6]~[#6]~1"),
]

var defaultFragmentQueries {.threadvar.}: seq[Query]

proc removeFragmentsWith(m: Mol, queries: openArray[Query], leaveLast: bool): Mol =
  ## `FragmentRemover::removeInPlace`: drop every fragment that is exactly
  ## one of `queries`, trying the queries in order.
  let fragmentList = fragmentAtoms(m)
  if fragmentList.len == 0:
    return m
  var pieces: seq[(Mol, int)] # (fragment, index in fragmentList)
  for fragmentIndex, atoms in fragmentList:
    pieces.add (subMol(m, atoms), fragmentIndex)
  for query in queries:
    if pieces.len == 0:
      break
    var remaining: seq[(Mol, int)]
    for (fragment, fragmentIndex) in pieces:
      let isMatch =
        fragment.numAtoms == query.atoms.len and fragment.numBonds == query.bonds.len and
        fragment.hasSubstructMatch(query)
      if not isMatch:
        remaining.add (fragment, fragmentIndex)
    if leaveLast and remaining.len == 0:
      # every fragment left is this one kind: keep them all
      break
    pieces = remaining
  var keep: seq[int]
  for (_, fragmentIndex) in pieces:
    keep.add fragmentList[fragmentIndex]
  if keep.len == m.numAtoms:
    return m
  subMol(m, keep.sorted)

proc removeFragments*(m: Mol, leaveLast = true): Mol =
  ## `m` without the fragments in `defaultFragmentPatterns` (common
  ## counter-ions and solvents, such as `[Na+]`, `Cl`, water, acetic acid
  ## or DMSO), as RDKit's `FragmentRemover` gives. With `leaveLast`, if
  ## every remaining fragment matches the same pattern they are all kept
  ## (so `[Na+].[Cl-]` gives `[Na+]`, not an empty molecule).
  defaultFragmentQueries.parsedOnce(defaultFragmentPatterns.mapIt(it.smarts))
  removeFragmentsWith(m, defaultFragmentQueries, leaveLast)

proc removeFragments*(m: Mol, patterns: openArray[string], leaveLast = true): Mol =
  ## `m` without the fragments matching one of the SMARTS `patterns`
  ## exactly (same numbers of atoms and bonds), tried in order.
  removeFragmentsWith(m, patterns.mapIt(parseSmarts(it)), leaveLast)

# ---------------------------------------------------------------------------
# Neutralising charges

const earlyElements: set[0 .. 118] = {
  3,
  4,
  5,
  11,
  12,
  13,
  19,
  20,
  21,
  22,
  30,
  31,
  32,
  37,
  38,
  39,
  40,
  41,
  48,
  49,
  50,
  51,
  55,
  56,
  57,
  58,
  59,
  60,
  61,
  72,
  73,
  80,
  81,
  82,
  83,
  87,
  88,
  89,
  90,
  91,
  92,
  93,
  104 .. 118,
}
  ## RDKit's `isEarlyAtom` (`Atom.cpp`): elements whose anions lose a
  ## hydrogen rather than gain one (e.g. BH4-), and whose cations gain one.

const
  positiveWithHSmarts = "[+,+2,+3,+4;!h0;!$(*~[-]),$(*(~[-])~[-])]"
  positiveWithoutHSmarts = "[+,+2,+3,+4;h0;!$(*~[-])]"
  negativeSmarts = "[-!$(*~[+,+2,+3,+4])]"
  acidAnionSmarts =
    # carboxylate, carbonate, sulfi(a)te and their thio analogues
    "[$([O,S;-][C,S;+0]=[O,S])," &
    # phosphi(a)te, nitrate and their thio analogues
    "$([O,S;-][N,P;+](=[O,S])[O,S;-])," &
    # hali(a)te, perhalate
    "$([O-][Cl,Br,I;+,+2,+3][O-])," &
    # tetrazole
    "$([n-]1nnnc1),$([n-]1ncnn1)]"
  unchargerSmarts =
    [positiveWithHSmarts, positiveWithoutHSmarts, negativeSmarts, acidAnionSmarts]

var unchargerQueries {.threadvar.}: seq[Query]

proc matchedAtoms(m: Mol, query: Query): seq[int] =
  ## The atoms a one-atom query matches, in increasing order (RDKit's
  ## default limit of 1,000 matches applies).
  for match in substructMatches(m, query, maxMatches = 1000):
    result.add match[0]
  result.sort

func hydrogenChangeRemovingNegative(m: Mol, i: int, protonationOnly: bool): int =
  ## RDKit's `hDeltaRemovingNeg`: +1 to protonate an anion, -1 for an early
  ## element that loses an H instead, 0 if the charge can't be removed.
  let early = m.atoms[i].element in earlyElements
  if early and (totalHCount(m, i) == 0 or protonationOnly):
    return 0
  if early: -1 else: 1

func hydrogenChangeRemovingPositive(m: Mol, i: int, protonationOnly: bool): int =
  ## RDKit's `hDeltaRemovingPos`: -1 to deprotonate a cation, +1 for carbon
  ## or an early element that gains an H instead, 0 if the charge can't be
  ## removed.
  let carbonOrEarly = m.atoms[i].element == 6 or m.atoms[i].element in earlyElements
  if carbonOrEarly and protonationOnly:
    return 0
  if not carbonOrEarly and totalHCount(m, i) == 0:
    return 0
  if carbonOrEarly: 1 else: -1

func removeCharge(m: var Mol, i, charge, hydrogenChange: int) =
  ## RDKit's `removeCharge`: fix the H count as an explicit count.
  m.atoms[i].explicitH = totalHCount(m, i) + hydrogenChange
  m.atoms[i].noImplicit = true
  m.atoms[i].charge -= charge

proc uncharge*(
    m: Mol, canonicalOrdering = true, force = false, protonationOnly = false
): Mol =
  ## `m` with charges neutralised where an H can be added or removed, as
  ## RDKit's `Uncharger` gives: anions are protonated (`CC(=O)[O-]` →
  ## `CC(=O)O`) and cations deprotonated (`C[NH3+]` → `CN`), but charges
  ## that balance a cation without H are kept (`C[N+](C)(C)CC(=O)[O-]`
  ## stays a zwitterion), as are charge-separated groups such as nitro.
  ##
  ## With `force`, every charge that can be removed is. With
  ## `protonationOnly`, charges are only removed by adding H to anions or
  ## removing H from cations. With `canonicalOrdering`, the anions to
  ## protonate are chosen by canonical rank, so the choice doesn't depend
  ## on atom order; cations are always neutralised in atom order, as in
  ## RDKit.
  result = m
  unchargerQueries.parsedOnce(unchargerSmarts)
  let positiveWithH = matchedAtoms(m, unchargerQueries[0])
  let positiveWithoutH = matchedAtoms(m, unchargerQueries[1])
  let negative = matchedAtoms(m, unchargerQueries[2])
  let acidAnions = matchedAtoms(m, unchargerQueries[3])

  # positive charge that can't be removed and must stay balanced
  var fixedPositive = 0
  for i in positiveWithoutH:
    fixedPositive += m.atoms[i].charge
  for i in positiveWithH:
    if hydrogenChangeRemovingPositive(m, i, protonationOnly) == 0:
      fixedPositive += m.atoms[i].charge

  let needsNeutralization =
    fixedPositive > 0 and (negative.len > 0 or acidAnions.len > 0)
  let ranks =
    if canonicalOrdering and needsNeutralization:
      canonicalRanks(m)
    else:
      toSeq(0 ..< m.numAtoms)
  var negativeAtoms = negative.mapIt((ranks[it], it))
  var acidAtoms = acidAnions.mapIt((ranks[it], it))
  if canonicalOrdering:
    negativeAtoms.sort
    acidAtoms.sort

  # the anions to neutralise, in order: other anions first, then acids,
  # skipping acid O already balancing a cation in the same group (nitro)
  var isAcid = newSeq[bool](m.numAtoms)
  for (_, i) in acidAtoms:
    isAcid[i] = true
  var candidates: seq[int]
  for (_, i) in negativeAtoms:
    if not isAcid[i]:
      candidates.add i
  var balancedCharge = newSeq[int](m.numAtoms)
  for (_, i) in acidAtoms:
    for (neighbour, _) in m.adj[i]:
      let neighbourCharge = m.atoms[neighbour].charge
      if neighbourCharge > 0:
        if balancedCharge[neighbour] < neighbourCharge:
          inc balancedCharge[neighbour]
          balancedCharge[i] = 1
        break
  for (_, i) in acidAtoms:
    if balancedCharge[i] == 0:
      candidates.add i

  # neutralise the surplus anions (a negative surplus, as in RDKit, means
  # every candidate is neutralised)
  var negativeSurplus = candidates.len
  if not force:
    negativeSurplus -= fixedPositive
  if negativeSurplus != 0:
    for i in candidates:
      let hydrogenChange = hydrogenChangeRemovingNegative(result, i, protonationOnly)
      if hydrogenChange != 0:
        removeCharge(result, i, -1, hydrogenChange)
        dec negativeSurplus
        if negativeSurplus == 0:
          break

  # then cations, while the molecule is still positive overall
  var netCharge = 0
  for atom in result.atoms:
    netCharge += atom.charge
  if netCharge > 0 or force:
    for i in positiveWithH:
      while result.atoms[i].charge > 0 and (netCharge > 0 or force):
        let hydrogenChange = hydrogenChangeRemovingPositive(result, i, protonationOnly)
        if hydrogenChange == 0:
          break
        removeCharge(result, i, 1, hydrogenChange)
        dec netCharge
      if netCharge == 0 and not force:
        break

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
