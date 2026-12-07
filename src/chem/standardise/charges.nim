## Charges: neutralising a molecule (`uncharge`, RDKit's `Uncharger`) and
## moving charges to the most acidic groups (`reionise`, RDKit's
## `Reionizer`). Each function returns a new molecule.
##
## As in RDKit, `uncharge` neutralises cations in atom order, so the result
## can depend on atom order; it chooses which anions to protonate by our
## canonical ranks where RDKit uses its own (no difference turned up in the
## checks). The reioniser changes RDKit's first match, so where it could act
## on inequivalent places the result can depend on atom order (it is
## RDKit's for the same atom order).

import std/[algorithm, sequtils]
import ../core/[mol, valence, canon, hydrogens, rdkitdata]
import ../search/[query, substruct]
import ../io/smarts
import ../descriptors/descriptors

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

  let needsNeutralisation =
    fixedPositive > 0 and (negative.len > 0 or acidAnions.len > 0)
  let ranks =
    if canonicalOrdering and needsNeutralisation:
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

proc reionise*(m: Mol): Mol =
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
    let ionised = baseMatch[^1]
    if protonated == ionised:
      break # the H would not move
    let key = (min(protonated, ionised), max(protonated, ionised))
    if key in alreadyMoved:
      break # ambiguous where the H goes
    alreadyMoved.add key
    # take an H from the strongest protonated acid
    let implicitBefore = implicitHCount(result, protonated)
    result.atoms[protonated].charge -= 1
    if implicitBefore == 0 and result.atoms[protonated].explicitH > 0:
      result.atoms[protonated].explicitH -= 1
    # and give it to the weakest ionised one
    let valenceBefore = totalValence(result, ionised)
    result.atoms[ionised].charge += 1
    let protonatedAtom = result.atoms[protonated]
    if result.atoms[ionised].noImplicit or
        (protonatedAtom.element in [7, 15] and protonatedAtom.aromatic) or
        valenceBefore notin rdkitValenceLists[result.atoms[ionised].element]:
      result.atoms[ionised].explicitH += 1
      fixHydrogenCount(result, ionised)
