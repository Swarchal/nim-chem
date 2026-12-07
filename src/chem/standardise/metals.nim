## Breaking bonds to metals (`disconnectMetals`, RDKit's
## `MetalDisconnector`), moving the bond's electrons onto the non-metal as
## charges.
##
## There are no radicals, so `disconnectMetals` doesn't do RDKit's radical
## bookkeeping (e.g. for ferrocene drawn with radical `[C]` atoms).

import std/[algorithm, sequtils, tables]
import ../core/[mol, valence, aromaticity, hydrogens, rdkitdata]
import ../search/[query, substruct]
import ../io/smarts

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
    let valences = rdkitValenceLists[result.atoms[nonMetal].element]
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
    let valences = rdkitValenceLists[result.atoms[metal].element]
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
