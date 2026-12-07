## Legacy CIP labels: RDKit's original, approximate CIP ranking
## (`assignStereochemistry` with legacy stereo perception, still RDKit's
## default), ported from its `Chirality.cpp`. Its R/S and E/Z labels are
## what RDKit's chiral Morgan fingerprints hash in, so these give the same
## fingerprints.
##
## The ranking is a Morgan-style refinement rather than the real CIP
## hierarchical digraph: atoms start ranked by atomic number, isotope and
## atom map number, then each round re-ranks tied atoms by their
## neighbours' ranks, each neighbour repeated twice its bond order (so an
## aromatic bond counts 1.5), with hydrogens ranking lowest. Labels are
## given where a centre's neighbours (or a double bond's substituents at
## each end) have distinct ranks; the labels found are then folded back
## into the ranking, which can resolve more centres. Most labels agree with
## the exact rules (`exactcip.cipLabels`), but some differ (e.g. some
## sulfoxides), and pseudoasymmetric centres (r/s) get no label.

import std/algorithm
import ../core/[mol, valence, canon, rdkitdata]
import ./ciplabels

const lonePairSlot = -2
  ## position of a three-coordinate centre's lone pair in a reference
  ## list (it ranks lowest, like an H)

func initialInvariant(atom: Atom): int =
  ## Atomic number, isotope (relative to the most common one) and atom map
  ## number, packed as in RDKit's `buildCIPInvariants`. Hydrogen counts,
  ## charges and degrees are deliberately left out.
  var massCode = 0
  if atom.isotope != 0:
    massCode = atom.isotope - rdkitMostCommonIsotopes[atom.element]
    if massCode >= 0:
      inc massCode
  massCode += 512
  massCode =
    if massCode < 0:
      0
    else:
      massCode mod 1024
  let mapCode =
    if atom.atomMap == 0:
      0
    else:
      (atom.atomMap + 1) mod 1024
  ((atom.element mod 128) shl 20) or (massCode shl 10) or mapCode

func neighbourWeight(m: Mol, bondIndex, neighbour: int): int =
  ## How many times a neighbour is listed: twice the bond order, except
  ## that a double bond to a three- or four-coordinate P counts once.
  let order = m.bonds[bondIndex].order
  if order == boDouble and m.atoms[neighbour].element == 15 and
      m.degree(neighbour) in 3 .. 4:
    return 1
  case order
  of boNone: 0
  of boSingle: 2
  of boDouble: 4
  of boTriple: 6
  of boQuadruple: 8
  of boAromatic: 3

func neighbourKey(m: Mol, i: int, ranks: seq[int]): seq[int] =
  ## Atom `i`'s rank followed by its neighbours' ranks (plus one), highest
  ## first, each repeated by its weight, then a 0 for each hydrogen.
  var weighted: seq[(int, int)] # (neighbour rank, weight)
  for (neighbour, bondIndex) in m.adj[i]:
    weighted.add (ranks[neighbour], neighbourWeight(m, bondIndex, neighbour))
  weighted.sort(order = SortOrder.Descending)
  result = @[ranks[i]]
  for (rank, weight) in weighted:
    for k in 0 ..< weight:
      result.add rank + 1
  for k in 0 ..< totalHCount(m, i):
    result.add 0

func iterateRanks(m: Mol, invariants: seq[int]): seq[int] =
  ## RDKit's `iterateCIPRanks`: rank by `invariants`, then refine by
  ## neighbour ranks until every atom is distinct, a round splits no class,
  ## or after `numAtoms div 2 + 1` rounds. Higher rank = higher priority.
  let numAtoms = m.numAtoms
  var keys = newSeq[seq[int]](numAtoms)
  for i in 0 ..< numAtoms:
    keys[i] = @[invariants[i]]
  var numRanks: int
  (result, numRanks) = denseRanks(keys)
  let maxRounds = numAtoms div 2 + 1
  var rounds = 0
  var lastNumRanks = -1
  while numRanks < numAtoms and rounds < maxRounds and lastNumRanks < numRanks:
    for i in 0 ..< numAtoms:
      keys[i] = neighbourKey(m, i, result)
    lastNumRanks = numRanks
    (result, numRanks) = denseRanks(keys)
    inc rounds

func tetrahedralCipLabel(m: Mol, i: int, ranks: seq[int]): CipLabel =
  ## R or S for a chiral atom whose neighbours have distinct ranks.
  let tag = m.atoms[i].chiral
  if tag == ctNone:
    return clNone
  var reference = chiralReference(m, i)
  var seenRanks: seq[int]
  for x in reference:
    if x >= 0:
      if ranks[x] in seenRanks:
        return clNone
      seenRanks.add ranks[x]
  if reference.len == 3:
    reference.insert(lonePairSlot, 0)
  if reference.len != 4:
    return clNone
  var prioritised: seq[(int, int)] # (priority, slot); H or lone pair lowest
  for x in reference:
    prioritised.add ((if x < 0: -1 else: ranks[x]), x)
  prioritised.sort(order = SortOrder.Descending)
  var byPriority: seq[int]
  for (_, x) in prioritised:
    byPriority.add x
  # with the lowest priority first in the tag's frame, the other three
  # anticlockwise (`@`, ctCCW) from highest to lowest is S
  let anticlockwise = (tag == ctCCW) xor (permutationParity(reference, byPriority) == 1)
  if anticlockwise: clS else: clR

func highestSubstituent(m: Mol, endAtom, other: int, ranks: seq[int]): int =
  ## The higher-ranked substituent at one end of a double bond, or -1 if
  ## its two substituents have equal ranks.
  let subs = substituents(m, endAtom, other)
  if subs.len == 1:
    return subs[0]
  if subs.len != 2 or ranks[subs[0]] == ranks[subs[1]]:
    return -1
  if ranks[subs[0]] > ranks[subs[1]]:
    subs[0]
  else:
    subs[1]

func doubleBondCipLabel(m: Mol, bondIndex: int, ranks: seq[int]): CipLabel =
  ## E or Z for a stereo double bond whose ends each have one substituent,
  ## or two with distinct ranks.
  let bond = m.bonds[bondIndex]
  if bond.stereo == bsNone:
    return clNone
  var cis = bond.stereo == bsCis
  for (endAtom, other, referenceAtom) in [
    (bond.a, bond.b, bond.stereoAtoms[0]), (bond.b, bond.a, bond.stereoAtoms[1])
  ]:
    let highest = highestSubstituent(m, endAtom, other, ranks)
    if highest < 0:
      return clNone
    if highest != referenceAtom:
      cis = not cis
  if cis: clZ else: clE

func rerankInvariants(m: Mol, ranks: seq[int], labels: CipLabels): seq[int] =
  ## RDKit's `rerankAtoms`: the current ranks, with labels found so far
  ## added in the lower digits (R above S above none; per double bond, Z 2
  ## and E 1).
  var factor = 100
  while factor < m.numAtoms:
    factor *= 10
  result = newSeq[int](m.numAtoms)
  for i in 0 ..< m.numAtoms:
    result[i] = ranks[i] * factor
    case labels.atoms[i]
    of clR:
      result[i] += 20
    of clS:
      result[i] += 10
    else:
      discard
    for (_, bondIndex) in m.adj[i]:
      case labels.bonds[bondIndex]
      of clZ:
        result[i] += 2
      of clE:
        result[i] += 1
      else:
        discard

func legacyCipRanks*(m: Mol): seq[int] =
  ## The legacy CIP rank of each atom before any stereo is folded in
  ## (RDKit's `_CIPRank` from `assignAtomCIPRanks`): higher is higher
  ## priority, equal ranks are tied.
  var invariants = newSeq[int](m.numAtoms)
  for i, atom in m.atoms:
    invariants[i] = initialInvariant(atom)
  iterateRanks(m, invariants)

func legacyCipLabels*(m: Mol): CipLabels =
  ## R/S for each stereocentre and E/Z for each stereo double bond, as
  ## RDKit's legacy stereo perception assigns them (`_CIPCode`, and
  ## `STEREOE`/`STEREOZ`). Elements its ranking can't tell apart get
  ## `clNone`.
  result = initCipLabels(m.numAtoms, m.numBonds)
  if not hasStereo(m):
    return
  var ranks = legacyCipRanks(m)
  while true:
    var changed = false
    var unassigned = 0
    for i in 0 ..< m.numAtoms:
      if m.atoms[i].chiral == ctNone or result.atoms[i] != clNone:
        continue
      let label = tetrahedralCipLabel(m, i, ranks)
      if label == clNone:
        inc unassigned
      else:
        result.atoms[i] = label
        changed = true
    for bondIndex in 0 ..< m.numBonds:
      if m.bonds[bondIndex].stereo == bsNone or result.bonds[bondIndex] != clNone:
        continue
      let label = doubleBondCipLabel(m, bondIndex, ranks)
      if label == clNone:
        inc unassigned
      else:
        result.bonds[bondIndex] = label
        changed = true
    if unassigned == 0 or not changed:
      break
    ranks = iterateRanks(m, rerankInvariants(m, ranks, result))
