## Atom-pair and topological-torsion fingerprints, identical to RDKit's
## (`GetAtomPairGenerator`, `GetTopologicalTorsionGenerator`).
##
## Both describe atoms by a small code: the element (one of 15 common
## ones, or "other"), the number of neighbours and the number of pi
## electrons (see `electrons.numPiElectrons`); with `includeChirality`,
## also the atom's R/S label (RDKit's legacy one, see `legacyCipLabels`).
##
## * An atom pair is two atoms and the number of bonds between them
##   (Carhart et al. 1985): every pair of atoms in the same fragment, at 1
##   to 30 bonds by default, is one feature.
## * A topological torsion is a path of four bonded atoms (Nilakantan et
##   al. 1987): the end atoms' codes count one neighbour fewer, the middle
##   atoms' two. Bonds to hydrogen atoms are left out; a path round a
##   three-membered ring (back to its first atom) counts too.
##
## The `...Counts` functions give each feature's count: with `nBits = 0`
## under RDKit's unhashed code (its `GetSparseCountFingerprint`), else
## hashed and folded to `nBits` (`GetCountFingerprint`). The
## `...Fingerprint` functions give RDKit's bit vectors (`GetFingerprint`),
## which by default simulate counts: each feature gets 4 bits, set when it
## occurs at least 1, 2, 4 and 8 times.
##
## As in RDKit, chirality survives in the unhashed codes, but hashing
## mixes the R/S bits little into the low bits: folded to 2048 bits with
## count simulation (512 slots), enantiomers' atom pairs usually come out
## the same.

import std/[tables, deques]
import ./[mol, bitvect, ciplabels, legacycip, electrons, fphash]

const
  atomPairElements = [5, 6, 7, 8, 9, 14, 15, 16, 17, 33, 34, 35, 51, 52, 53]
    ## the elements with their own atom type; any other is type 15
  numBranchBits = 3
  numPiBits = 2
  numTypeBits = 4
  numChiralBits = 2
  codeSize = numBranchBits + numPiBits + numTypeBits
  numPathBits = 5
  maxDistanceUnhashed = (1 shl numPathBits) - 2
    ## the longest distance an unhashed atom-pair code can hold

func atomCode(m: Mol, i: int, labels: CipLabels, includeChirality: bool): uint32 =
  ## RDKit's `getAtomCode`: neighbours (mod 7), pi electrons (mod 3) and
  ## element type in 9 bits, then 2 bits for R (1) or S (2).
  let branches = uint32(m.degree(i) mod ((1 shl numBranchBits) - 1))
  let pi = uint32(numPiElectrons(m, i) mod ((1 shl numPiBits) - 1))
  var elementType = atomPairElements.len
  for k, element in atomPairElements:
    if element == m.atoms[i].element:
      elementType = k
      break
  result =
    branches or (pi shl numBranchBits) or
    (uint32(elementType) shl (numBranchBits + numPiBits))
  if includeChirality:
    if labels.atoms[i] == clR:
      result = result or (1'u32 shl codeSize)
    elif labels.atoms[i] == clS:
      result = result or (2'u32 shl codeSize)

proc atomCodes(m: Mol, includeChirality: bool): seq[uint32] =
  let labels =
    if includeChirality:
      legacyCipLabels(m)
    else:
      initCipLabels(m.numAtoms, m.numBonds)
  result = newSeq[uint32](m.numAtoms)
  for i in 0 ..< m.numAtoms:
    result[i] = atomCode(m, i, labels, includeChirality)

func bondDistances(m: Mol, start: int): seq[int] =
  ## Bonds on the shortest path from `start` to each atom (-1 if none).
  result = newSeq[int](m.numAtoms)
  for d in result.mitems:
    d = -1
  result[start] = 0
  var queue = initDeque[int]()
  queue.addLast start
  while queue.len > 0:
    let atom = queue.popFirst()
    for neighbour in m.neighbors(atom):
      if result[neighbour] < 0:
        result[neighbour] = result[atom] + 1
        queue.addLast neighbour

proc atomPairIds(
    m: Mol,
    minDistance, maxDistance: int,
    includeChirality: bool,
    foldTo: int,
    fromAtoms, ignoreAtoms: openArray[int],
): seq[uint32] =
  ## One ID per atom pair: RDKit's unhashed code if `foldTo` is 0, else the
  ## pair's hash modulo `foldTo`. Pairs with an atom in `ignoreAtoms` are
  ## left out and, unless `fromAtoms` is empty, so are pairs with neither
  ## atom in it.
  if minDistance < 1 or maxDistance < minDistance:
    raise newException(ValueError, "need 1 <= minDistance <= maxDistance")
  if foldTo == 0 and maxDistance > maxDistanceUnhashed:
    raise newException(
      ValueError,
      "unhashed atom pairs hold distances up to " & $maxDistanceUnhashed & "; give nBits",
    )
  let fromAtom = atomMask(m, fromAtoms, "fromAtoms")
  let ignored = atomMask(m, ignoreAtoms, "ignoreAtoms")
  let codes = atomCodes(m, includeChirality)
  let chiralBits = if includeChirality: numChiralBits else: 0
  let codeLimit = (1'u32 shl (codeSize + chiralBits)) - 1
  for i in 0 ..< m.numAtoms:
    if ignored[i]:
      continue
    let distances = bondDistances(m, i)
    for j in i + 1 ..< m.numAtoms:
      if ignored[j] or (fromAtoms.len > 0 and not fromAtom[i] and not fromAtom[j]):
        continue
      let distance = distances[j]
      if distance < minDistance or distance > maxDistance:
        continue
      let low = min(codes[i] mod codeLimit, codes[j] mod codeLimit)
      let high = max(codes[i] mod codeLimit, codes[j] mod codeLimit)
      if foldTo == 0:
        result.add uint32(distance) or (low shl numPathBits) or
          (high shl (numPathBits + codeSize + chiralBits))
      else:
        var hash = 0'u32
        hashCombine(hash, low)
        hashCombine(hash, uint32(distance))
        hashCombine(hash, high)
        result.add hash mod uint32(foldTo)

proc atomPairCounts*(
    m: Mol,
    minDistance = 1,
    maxDistance = 30,
    includeChirality = false,
    nBits = 0,
    fromAtoms: openArray[int] = [],
    ignoreAtoms: openArray[int] = [],
): CountTable[uint32] =
  ## How often each atom pair occurs, for pairs `minDistance` to
  ## `maxDistance` bonds apart: under RDKit's unhashed code (`nBits = 0`,
  ## distances up to 30) or hashed and folded to `nBits`. As RDKit's
  ## `fromAtoms` and `ignoreAtoms`: only pairs with an atom in `fromAtoms`
  ## (unless empty), and none with an atom in `ignoreAtoms`.
  for id in atomPairIds(
    m, minDistance, maxDistance, includeChirality, nBits, fromAtoms, ignoreAtoms
  ):
    result.inc id

proc atomPairFingerprint*(
    m: Mol,
    nBits = 2048,
    minDistance = 1,
    maxDistance = 30,
    includeChirality = false,
    countSimulation = true,
    fromAtoms: openArray[int] = [],
    ignoreAtoms: openArray[int] = [],
): BitVect =
  ## The atom-pair fingerprint folded to `nBits` bits, as RDKit's
  ## `GetAtomPairGenerator(...).GetFingerprint` (with count simulation by
  ## default). `fromAtoms` and `ignoreAtoms` as for `atomPairCounts`.
  if nBits <= 0:
    raise newException(ValueError, "nBits must be positive")
  let slots =
    if countSimulation:
      countSimulationSize(nBits)
    else:
      nBits
  var counts = initCountTable[uint32]()
  for id in atomPairIds(
    m, minDistance, maxDistance, includeChirality, slots, fromAtoms, ignoreAtoms
  ):
    counts.inc id
  if countSimulation:
    countSimulatedBits(counts, nBits)
  else:
    foldedBits(counts, nBits)

func extendTorsionPath(
    neighbours: seq[seq[int]],
    atomCount: int,
    path: var seq[int],
    onPath: var seq[bool],
    paths: var seq[seq[int]],
) =
  ## Adds to `paths` every torsion path that `path` grows into.
  let last = path[^1]
  if path.len == atomCount:
    if path[0] < last: # each path once, not also backwards
      paths.add path
    return
  if path.len == atomCount - 1 and atomCount >= 4 and path[0] in neighbours[last]:
    # a ring: walked once, from its lowest atom towards the lower of that
    # atom's two ring neighbours, and back to it
    var startsLowest = path[1] < last
    for atom in path:
      if atom < path[0]:
        startsLowest = false
    if startsLowest:
      paths.add path & path[0]
  for next in neighbours[last]:
    if not onPath[next]:
      onPath[next] = true
      path.add next
      extendTorsionPath(neighbours, atomCount, path, onPath, paths)
      discard path.pop()
      onPath[next] = false

func torsionPaths(m: Mol, atomCount: int): seq[seq[int]] =
  ## The paths RDKit's topological torsions use: every path of `atomCount`
  ## distinct atoms (once, in either direction), plus every ring of
  ## `atomCount - 1` atoms, walked from its lowest atom and back to it.
  ## Bonds to hydrogen atoms are skipped.
  if atomCount == 1:
    for i in 0 ..< m.numAtoms:
      result.add @[i]
    return
  var neighbours = newSeq[seq[int]](m.numAtoms)
  for bond in m.bonds:
    if m.atoms[bond.a].element != 1 and m.atoms[bond.b].element != 1:
      neighbours[bond.a].add bond.b
      neighbours[bond.b].add bond.a
  var onPath = newSeq[bool](m.numAtoms)
  for start in 0 ..< m.numAtoms:
    var path = @[start]
    onPath[start] = true
    extendTorsionPath(neighbours, atomCount, path, onPath, result)
    onPath[start] = false

func shouldReverse(codes: openArray[uint32]): bool =
  ## Whether a torsion's codes read smaller backwards (RDKit writes each
  ## torsion the way round whose codes are lower from the ends in).
  var i = 0
  var j = codes.len - 1
  while i < j:
    if codes[i] > codes[j]:
      return true
    if codes[i] < codes[j]:
      return false
    inc i
    dec j
  false

proc torsionIds(
    m: Mol,
    atomCount: int,
    includeChirality: bool,
    foldTo: int,
    fromAtoms, ignoreAtoms: openArray[int],
): seq[uint64] =
  ## One ID per torsion: RDKit's unhashed code if `foldTo` is 0, else the
  ## torsion's hash modulo `foldTo`. Torsions through an atom in
  ## `ignoreAtoms` are left out and, unless `fromAtoms` is empty, so are
  ## torsions that don't end on one of its atoms.
  if atomCount < 1:
    raise newException(ValueError, "torsionAtomCount must be positive")
  let chiralBits = if includeChirality: numChiralBits else: 0
  if foldTo == 0 and atomCount * (codeSize + chiralBits) > 64:
    raise newException(ValueError, "torsion too long for an unhashed code; give nBits")
  # RDKit's torsion invariants: the atom code less 2, wrapping round
  let fromAtom = atomMask(m, fromAtoms, "fromAtoms")
  let ignored = atomMask(m, ignoreAtoms, "ignoreAtoms")
  let invariants = atomCodes(m, includeChirality)
  var codes: seq[uint32]
  for path in torsionPaths(m, atomCount):
    if fromAtoms.len > 0 and not fromAtom[path[0]] and not fromAtom[path[^1]]:
      continue
    var throughIgnored = false
    for atom in path:
      if ignored[atom]:
        throughIgnored = true
    if throughIgnored:
      continue
    codes.setLen 0
    for k, atom in path:
      var code = (invariants[atom] - 2) mod ((1'u32 shl codeSize) - 1) + 1
      if k != 0 and k != path.len - 1:
        dec code
      codes.add code
    let reverse = shouldReverse(codes)
    if foldTo == 0:
      var id = 0'u64
      for k in 0 ..< codes.len:
        let code =
          if reverse:
            codes[codes.len - 1 - k]
          else:
            codes[k]
        id = id or (uint64(code) shl ((codeSize + chiralBits) * k))
      result.add id
    else:
      var hash = 0'u32
      for k in 0 ..< codes.len:
        hashCombine(
          hash,
          if reverse:
            codes[codes.len - 1 - k]
          else:
            codes[k],
        )
      result.add uint64(hash mod uint32(foldTo))

proc topologicalTorsionCounts*(
    m: Mol,
    torsionAtomCount = 4,
    includeChirality = false,
    nBits = 0,
    fromAtoms: openArray[int] = [],
    ignoreAtoms: openArray[int] = [],
): CountTable[uint64] =
  ## How often each topological torsion (path of `torsionAtomCount` atoms)
  ## occurs: under RDKit's unhashed code (`nBits = 0`) or hashed and
  ## folded to `nBits`. As RDKit's `fromAtoms` and `ignoreAtoms`: only
  ## torsions ending on an atom in `fromAtoms` (unless empty), and none
  ## through an atom in `ignoreAtoms`.
  for id in torsionIds(
    m, torsionAtomCount, includeChirality, nBits, fromAtoms, ignoreAtoms
  ):
    result.inc id

proc topologicalTorsionFingerprint*(
    m: Mol,
    nBits = 2048,
    torsionAtomCount = 4,
    includeChirality = false,
    countSimulation = true,
    fromAtoms: openArray[int] = [],
    ignoreAtoms: openArray[int] = [],
): BitVect =
  ## The topological-torsion fingerprint folded to `nBits` bits, as
  ## RDKit's `GetTopologicalTorsionGenerator(...).GetFingerprint` (with
  ## count simulation by default). `fromAtoms` and `ignoreAtoms` as for
  ## `topologicalTorsionCounts`.
  if nBits <= 0:
    raise newException(ValueError, "nBits must be positive")
  let slots =
    if countSimulation:
      countSimulationSize(nBits)
    else:
      nBits
  var counts = initCountTable[uint64]()
  for id in torsionIds(
    m, torsionAtomCount, includeChirality, slots, fromAtoms, ignoreAtoms
  ):
    counts.inc id
  if countSimulation:
    countSimulatedBits(counts, nBits)
  else:
    foldedBits(counts, nBits)
