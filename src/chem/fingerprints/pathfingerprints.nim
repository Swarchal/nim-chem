## RDKit's own ("Daylight-like") path fingerprint, identical to RDKit's
## (`GetRDKitFPGenerator`, `Chem.RDKFingerprint`).
##
## Every connected set of 1 to 7 bonds (a subgraph; with `branchedPaths =
## false` only linear paths) is one feature. Each bond is hashed from its
## type, its atoms' elements and aromaticity, and how many of the set's
## bonds touch it and its atoms; the feature is the hash of the sorted bond
## hashes and the number of atoms. Each feature sets `nBitsPerFeature` bits:
## its hash, then further bits drawn from a random generator seeded with
## it.
##
## RDKit's layered fingerprint (`Chem.LayeredFingerprint`) is built on the
## same subgraphs, hashed in up to six layers of increasing detail.
##
## As in RDKit, with `fromAtoms` a subgraph is found from each of them, so
## one containing two of them counts twice. The layered fingerprint is for
## molecules, not SMARTS queries (RDKit leaves out the bits of query atoms
## and bonds), and has no `branchedPaths = false`, where RDKit hashes atom
## paths as bond paths.

import std/[tables, sets, algorithm]
import ../core/[mol, rings]
import ./[bitvect, fphash]

func pathAtomInvariants(m: Mol): seq[uint32] =
  ## RDKit's atom invariants for this fingerprint: element and aromaticity.
  result = newSeq[uint32](m.numAtoms)
  for i, atom in m.atoms:
    result[i] = (uint32(atom.element mod 128) shl 1) or uint32(atom.aromatic)

func usesBond(m: Mol, bond: Bond, useHs: bool): bool =
  useHs or (m.atoms[bond.a].element != 1 and m.atoms[bond.b].element != 1)

func extendSubgraph(
    bondNeighbours: seq[seq[int]],
    subgraph: var seq[int],
    candidates: seq[int],
    forbidden: seq[bool],
    minSize, maxSize: int,
    subgraphs: var seq[seq[int]],
) =
  ## RDKit's `recurseWalkRange`: adds `subgraph` (if big enough) and every
  ## larger one grown from it by adding `candidates`, each once.
  if subgraph.len >= minSize:
    subgraphs.add subgraph
  if subgraph.len >= maxSize:
    return
  var remaining = candidates
  var used = forbidden
  while remaining.len > 0:
    let next = remaining.pop()
    if used[next]:
      continue
    used[next] = true
    var nextCandidates = remaining
    for bond in bondNeighbours[next]:
      if not used[bond]:
        nextCandidates.add bond
    subgraph.add next
    extendSubgraph(
      bondNeighbours, subgraph, nextCandidates, used, minSize, maxSize, subgraphs
    )
    discard subgraph.pop()

func branchedSubgraphs(
    m: Mol,
    minSize, maxSize: int,
    useHs: bool,
    fromAtoms: openArray[int] = [],
    ignored: seq[bool] = @[],
): seq[seq[int]] =
  ## Every connected set of `minSize` to `maxSize` bonds, once, leaving out
  ## bonds to `ignored` atoms. With `fromAtoms`, as RDKit: for each of them
  ## in turn, every such set with a bond at that atom (so a set touching
  ## several of them is listed once for each).
  var bondNeighbours = newSeq[seq[int]](m.numBonds)
  for atom in 0 ..< m.numAtoms:
    for (_, first) in m.adj[atom]:
      if not usesBond(m, m.bonds[first], useHs):
        continue
      for (_, second) in m.adj[atom]:
        if second != first and usesBond(m, m.bonds[second], useHs):
          bondNeighbours[first].add second
  var roots = @fromAtoms
  if roots.len == 0:
    roots = @[-1] # no root: every subgraph
  for root in roots:
    var forbidden = newSeq[bool](m.numBonds)
    if ignored.len > 0:
      for bondIndex, bond in m.bonds:
        forbidden[bondIndex] = ignored[bond.a] or ignored[bond.b]
    for start in 0 ..< m.numBonds:
      let bond = m.bonds[start]
      if not usesBond(m, bond, useHs) or forbidden[start]:
        continue
      if root >= 0 and bond.a != root and bond.b != root:
        continue
      forbidden[start] = true
      var subgraph = @[start]
      extendSubgraph(
        bondNeighbours,
        subgraph,
        bondNeighbours[start],
        forbidden,
        minSize,
        maxSize,
        result,
      )

func extendLinearPath(
    m: Mol,
    useHs: bool,
    ignored: seq[bool],
    atoms: var seq[int],
    bonds: var seq[int],
    minSize, maxSize: int,
    seen: var HashSet[seq[int]],
    paths: var seq[seq[int]],
) =
  ## Adds the bond sets of `atoms` (a path of `bonds`) and every longer
  ## path grown from it, each set once. At the longest length, a path may
  ## also end on an atom already in it (other than the one before), as
  ## RDKit's path finder allows.
  if bonds.len >= minSize:
    var key = bonds
    key.sort()
    if not seen.containsOrIncl(key):
      paths.add bonds
  if bonds.len >= maxSize:
    return
  let last = atoms[^1]
  for (next, bondIndex) in m.adj[last]:
    if not usesBond(m, m.bonds[bondIndex], useHs) or (ignored.len > 0 and ignored[next]):
      continue
    let revisits = next in atoms
    if revisits and (bonds.len + 1 < maxSize or atoms.len < 2 or next == atoms[^2]):
      continue
    atoms.add next
    bonds.add bondIndex
    extendLinearPath(m, useHs, ignored, atoms, bonds, minSize, maxSize, seen, paths)
    discard atoms.pop()
    discard bonds.pop()

func linearPaths(
    m: Mol,
    minSize, maxSize: int,
    useHs: bool,
    fromAtoms: openArray[int] = [],
    ignored: seq[bool] = @[],
): seq[seq[int]] =
  ## Every unbranched path of `minSize` to `maxSize` bonds, once, avoiding
  ## `ignored` atoms. With `fromAtoms`, as RDKit: for each of them in turn,
  ## every such path starting there.
  var seen = initHashSet[seq[int]]()
  var starts = @fromAtoms
  if starts.len == 0:
    for atom in 0 ..< m.numAtoms:
      starts.add atom
  for start in starts:
    if ignored.len > 0 and ignored[start]:
      continue
    if fromAtoms.len > 0:
      seen.clear() # each start is a search of its own
    var atoms = @[start]
    var bonds: seq[int]
    extendLinearPath(m, useHs, ignored, atoms, bonds, minSize, maxSize, seen, result)

func subgraphHash(
    m: Mol, subgraph: openArray[int], invariants: seq[uint32], useBondOrder: bool
): uint32 =
  ## RDKit's hash of a set of bonds (`generateBondHashes`, then the sorted
  ## hashes and the atom count combined).
  var degreeInSubgraph = initCountTable[int]()
  for bondIndex in subgraph:
    degreeInSubgraph.inc m.bonds[bondIndex].a
    degreeInSubgraph.inc m.bonds[bondIndex].b
  var bondHashes: seq[uint32]
  for i, bondIndex in subgraph:
    let bond = m.bonds[bondIndex]
    var touching = 0'u32 # bonds of the subgraph sharing an atom with this one
    for j, other in subgraph:
      if j != i:
        let otherBond = m.bonds[other]
        if bond.a in [otherBond.a, otherBond.b] or bond.b in [otherBond.a, otherBond.b]:
          inc touching
    var (firstHash, secondHash) = (invariants[bond.a], invariants[bond.b])
    var firstDegree = uint32(degreeInSubgraph[bond.a])
    var secondDegree = uint32(degreeInSubgraph[bond.b])
    if firstHash < secondHash or (
      firstHash == secondHash and firstDegree < secondDegree
    ):
      swap(firstHash, secondHash)
      swap(firstDegree, secondDegree)
    let bondType =
      if useBondOrder:
        rdkitBondType(bond.order)
      else:
        1'u32
    var hash = touching
    hashCombine(hash, bondType)
    hashCombine(hash, firstHash)
    hashCombine(hash, firstDegree)
    hashCombine(hash, secondHash)
    hashCombine(hash, secondDegree)
    bondHashes.add hash
  if bondHashes.len == 1:
    return bondHashes[0]
  bondHashes.sort()
  bondHashes.add uint32(degreeInSubgraph.len)
  result = 0
  for hash in bondHashes:
    hashCombine(result, hash)

func pathFeatureIds(
    m: Mol,
    minPath, maxPath, nBitsPerFeature: int,
    useHs, branchedPaths, useBondOrder: bool,
    foldTo: int,
    fromAtoms, ignoreAtoms: openArray[int],
    atomInvariants: openArray[uint32],
): seq[uint32] =
  ## The IDs every feature sets (`nBitsPerFeature` each), modulo `foldTo`
  ## unless it is 0.
  if minPath < 1 or maxPath < minPath:
    raise newException(ValueError, "need 1 <= minPath <= maxPath")
  if nBitsPerFeature < 1:
    raise newException(ValueError, "nBitsPerFeature must be positive")
  discard atomMask(m, fromAtoms, "fromAtoms") # (checks the indices)
  var ignored: seq[bool]
  if ignoreAtoms.len > 0:
    ignored = atomMask(m, ignoreAtoms, "ignoreAtoms")
  let invariants =
    if atomInvariants.len > 0:
      @atomInvariants
    else:
      pathAtomInvariants(m)
  if invariants.len != m.numAtoms:
    raise newException(ValueError, "need one atom invariant per atom")
  let subgraphs =
    if branchedPaths:
      branchedSubgraphs(m, minPath, maxPath, useHs, fromAtoms, ignored)
    else:
      linearPaths(m, minPath, maxPath, useHs, fromAtoms, ignored)
  for subgraph in subgraphs:
    let hash = subgraphHash(m, subgraph, invariants, useBondOrder)
    var ids = @[hash]
    if nBitsPerFeature > 1:
      var generator = initMersenneTwister(hash)
      for k in 1 ..< nBitsPerFeature:
        ids.add generator.nextNonNegativeInt()
    for id in ids:
      result.add(
        if foldTo == 0:
          id
        else:
          id mod uint32(foldTo)
      )

func rdkitCounts*(
    m: Mol,
    minPath = 1,
    maxPath = 7,
    nBits = 0,
    nBitsPerFeature = 2,
    useHs = true,
    branchedPaths = true,
    useBondOrder = true,
    fromAtoms: openArray[int] = [],
    ignoreAtoms: openArray[int] = [],
    atomInvariants: openArray[uint32] = [],
): CountTable[uint32] =
  ## How often each ID of the RDKit path fingerprint is set, unfolded
  ## (`nBits = 0`, RDKit's `GetSparseCountFingerprint`) or folded to
  ## `nBits` (`GetCountFingerprint`). With the default 2 bits per feature,
  ## each subgraph adds two IDs. As RDKit's `fromAtoms`: only subgraphs
  ## with a bond at one of those atoms (linear paths: starting at one),
  ## found from each atom in turn, so a subgraph at two of them counts
  ## twice. `ignoreAtoms`: no subgraphs through those atoms.
  ## `atomInvariants`, one per atom, replace the element and aromaticity
  ## that atoms are hashed by (RDKit's `customAtomInvariants`).
  if nBits < 0:
    raise newException(ValueError, "nBits must not be negative")
  for id in pathFeatureIds(
    m, minPath, maxPath, nBitsPerFeature, useHs, branchedPaths, useBondOrder, nBits,
    fromAtoms, ignoreAtoms, atomInvariants,
  ):
    result.inc id

func rdkitFingerprint*(
    m: Mol,
    minPath = 1,
    maxPath = 7,
    nBits = 2048,
    nBitsPerFeature = 2,
    useHs = true,
    branchedPaths = true,
    useBondOrder = true,
    fromAtoms: openArray[int] = [],
    ignoreAtoms: openArray[int] = [],
    atomInvariants: openArray[uint32] = [],
    countSimulation = false,
    countBounds: openArray[int] = defaultCountBounds,
): BitVect =
  ## RDKit's path fingerprint folded to `nBits` bits (`GetRDKitFPGenerator`
  ## and `Chem.RDKFingerprint` with the same settings): subgraphs of
  ## `minPath` to `maxPath` bonds (`branchedPaths = false`: linear paths
  ## only), bonds to hydrogen atoms included unless `useHs = false`, bond
  ## orders hashed in unless `useBondOrder = false`. `fromAtoms`,
  ## `ignoreAtoms` and `atomInvariants` as for `rdkitCounts`. With
  ## `countSimulation`, a feature seen at least `countBounds[k]` times sets
  ## its `k`-th bit.
  let slots = featureSlots(nBits, countSimulation, countBounds)
  var counts = initCountTable[uint32]()
  for id in pathFeatureIds(
    m, minPath, maxPath, nBitsPerFeature, useHs, branchedPaths, useBondOrder, slots,
    fromAtoms, ignoreAtoms, atomInvariants,
  ):
    counts.inc id
  simulatedOrFoldedBits(counts, nBits, countSimulation, countBounds)

type FingerprintLayer* = enum
  ## The layers of `layeredFingerprint`, as RDKit's `layerFlags` bits.
  flTopology ## subgraph shape only (0x01)
  flBondOrder ## and bond orders, aromatic bonds as single (0x02)
  flAtomTypes ## and elements (0x04)
  flRingMembership ## ring bonds (0x08)
  flRingSize ## smallest ring size of each bond (0x10)
  flAromaticity ## aromatic atoms (0x20)

const
  allFingerprintLayers* = {flTopology .. flAromaticity}
  substructureLayers* = {flTopology, flBondOrder, flAtomTypes}
    ## RDKit's `substructLayers` (0x07)

func smallestBondRingSizes(m: Mol): seq[int] =
  ## For each bond, the size of the smallest ring (of the symmetrised SSSR,
  ## RDKit's ring information) that contains it, or 0.
  result = newSeq[int](m.numBonds)
  for ring in symmetrisedSssr(m):
    for bondIndex in ringBondIndices(m, ring):
      if result[bondIndex] == 0 or ring.len < result[bondIndex]:
        result[bondIndex] = ring.len

func orderedDegrees(first, second: int): (uint32, uint32) =
  ## Two degrees, the larger first.
  (uint32(max(first, second)), uint32(min(first, second)))

func layeredFingerprint*(
    m: Mol,
    layers = allFingerprintLayers,
    minPath = 1,
    maxPath = 7,
    nBits = 2048,
    fromAtoms: openArray[int] = [],
): BitVect =
  ## RDKit's layered fingerprint (`Chem.LayeredFingerprint` with the same
  ## settings; `layers` stands for `layerFlags`). Each subgraph of `minPath`
  ## to `maxPath` bonds, ignoring bonds to hydrogen atoms, sets one bit per
  ## layer, each layer describing its bonds in more detail. With
  ## `substructureLayers`, a substructure's bits are a subset of the
  ## molecule's, as for `patternFingerprint`. `fromAtoms` as for
  ## `rdkitCounts`. RDKit's `branchedPaths =
  ## False` isn't offered: RDKit then hashes atom paths as if they were
  ## bonds.
  if minPath < 1 or maxPath < minPath:
    raise newException(ValueError, "need 1 <= minPath <= maxPath")
  if nBits <= 0:
    raise newException(ValueError, "nBits must be positive")
  result = initBitVect(nBits)
  discard atomMask(m, fromAtoms, "fromAtoms") # (checks the indices)
  let ringSizes = smallestBondRingSizes(m)
  var degrees = newSeq[int](m.numAtoms)
  var layerHashes: array[FingerprintLayer, seq[uint32]] # reused for each subgraph
  for subgraph in branchedSubgraphs(m, minPath, maxPath, useHs = false, fromAtoms):
    var atomsInSubgraph = 0
    for bondIndex in subgraph:
      for atom in [m.bonds[bondIndex].a, m.bonds[bondIndex].b]:
        if degrees[atom] == 0:
          inc atomsInSubgraph
        inc degrees[atom]
    for hashes in layerHashes.mitems:
      hashes.setLen(0)
    for bondIndex in subgraph:
      let bond = m.bonds[bondIndex]
      # bonds of the subgraph sharing an atom with this one
      let touching = uint32(degrees[bond.a] + degrees[bond.b] - 2)
      let (higherDegree, lowerDegree) = orderedDegrees(degrees[bond.a], degrees[bond.b])
      if flTopology in layers:
        layerHashes[flTopology].add(
          (touching mod 8) or ((higherDegree mod 8) shl 3) or (
            (lowerDegree mod 8) shl 6
          )
        )
      if flBondOrder in layers:
        let bondHash =
          if bond.order in {boSingle, boAromatic}:
            1'u32
          else:
            rdkitBondType(bond.order)
        layerHashes[flBondOrder].add(
          (bondHash mod 8) or ((touching mod 8) shl 3) or ((higherDegree mod 8) shl 6) or
            ((lowerDegree mod 8) shl 9)
        )
      if flAtomTypes in layers:
        var firstElement = uint32(m.atoms[bond.a].element mod 128)
        var secondElement = uint32(m.atoms[bond.b].element mod 128)
        var firstDegree = uint32(degrees[bond.a])
        var secondDegree = uint32(degrees[bond.b])
        if firstElement < secondElement or
            (firstElement == secondElement and firstDegree < secondDegree):
          swap(firstElement, secondElement)
          swap(firstDegree, secondDegree)
        layerHashes[flAtomTypes].add(
          firstElement or (secondElement shl 7) or ((firstDegree mod 8) shl 14) or
            ((secondDegree mod 8) shl 17) or ((touching mod 8) shl 20)
        )
      if flRingMembership in layers and ringSizes[bondIndex] > 0:
        layerHashes[flRingMembership].add 1
      if flRingSize in layers:
        layerHashes[flRingSize].add uint32(ringSizes[bondIndex] mod 8)
      if flAromaticity in layers:
        let aromaticAtoms =
          uint32(m.atoms[bond.a].aromatic) + uint32(m.atoms[bond.b].aromatic)
        # bit 0: either atom aromatic, bit 1: both
        let aromaticHash =
          (if aromaticAtoms > 0: 1'u32 else: 0'u32) or
          (if aromaticAtoms == 2: 2'u32 else: 0'u32)
        layerHashes[flAromaticity].add(aromaticHash or ((touching mod 8) shl 5))
    for layer, hashes in layerHashes.mpairs:
      if hashes.len == 0:
        continue
      hashes.sort()
      hashes.add uint32(atomsInSubgraph)
      hashes.add uint32(ord(layer) + 1)
      var seed = 0'u32
      for hash in hashes:
        hashCombine(seed, hash)
      result.incl int(seed mod uint32(nBits))
    for bondIndex in subgraph:
      degrees[m.bonds[bondIndex].a] = 0
      degrees[m.bonds[bondIndex].b] = 0
