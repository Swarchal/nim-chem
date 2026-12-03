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

import std/[tables, sets, algorithm]
import ./[mol, bitvect, fphash]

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

func branchedSubgraphs(m: Mol, minSize, maxSize: int, useHs: bool): seq[seq[int]] =
  ## Every connected set of `minSize` to `maxSize` bonds, once.
  var bondNeighbours = newSeq[seq[int]](m.numBonds)
  for atom in 0 ..< m.numAtoms:
    for (_, first) in m.adj[atom]:
      if not usesBond(m, m.bonds[first], useHs):
        continue
      for (_, second) in m.adj[atom]:
        if second != first and usesBond(m, m.bonds[second], useHs):
          bondNeighbours[first].add second
  var forbidden = newSeq[bool](m.numBonds)
  for start in 0 ..< m.numBonds:
    if not usesBond(m, m.bonds[start], useHs):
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
    if not usesBond(m, m.bonds[bondIndex], useHs):
      continue
    let revisits = next in atoms
    if revisits and (bonds.len + 1 < maxSize or atoms.len < 2 or next == atoms[^2]):
      continue
    atoms.add next
    bonds.add bondIndex
    extendLinearPath(m, useHs, atoms, bonds, minSize, maxSize, seen, paths)
    discard atoms.pop()
    discard bonds.pop()

func linearPaths(m: Mol, minSize, maxSize: int, useHs: bool): seq[seq[int]] =
  ## Every unbranched path of `minSize` to `maxSize` bonds, once.
  var seen = initHashSet[seq[int]]()
  for start in 0 ..< m.numAtoms:
    var atoms = @[start]
    var bonds: seq[int]
    extendLinearPath(m, useHs, atoms, bonds, minSize, maxSize, seen, result)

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
): seq[uint32] =
  ## The IDs every feature sets (`nBitsPerFeature` each), modulo `foldTo`
  ## unless it is 0.
  if minPath < 1 or maxPath < minPath:
    raise newException(ValueError, "need 1 <= minPath <= maxPath")
  if nBitsPerFeature < 1:
    raise newException(ValueError, "nBitsPerFeature must be positive")
  let invariants = pathAtomInvariants(m)
  let subgraphs =
    if branchedPaths:
      branchedSubgraphs(m, minPath, maxPath, useHs)
    else:
      linearPaths(m, minPath, maxPath, useHs)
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
): CountTable[uint32] =
  ## How often each ID of the RDKit path fingerprint is set, unfolded
  ## (`nBits = 0`, RDKit's `GetSparseCountFingerprint`) or folded to
  ## `nBits` (`GetCountFingerprint`). With the default 2 bits per feature,
  ## each subgraph adds two IDs.
  for id in pathFeatureIds(
    m, minPath, maxPath, nBitsPerFeature, useHs, branchedPaths, useBondOrder, nBits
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
): BitVect =
  ## RDKit's path fingerprint folded to `nBits` bits (`GetRDKitFPGenerator`
  ## and `Chem.RDKFingerprint` with the same settings): subgraphs of
  ## `minPath` to `maxPath` bonds (`branchedPaths = false`: linear paths
  ## only), bonds to hydrogen atoms included unless `useHs = false`, bond
  ## orders hashed in unless `useBondOrder = false`.
  if nBits <= 0:
    raise newException(ValueError, "nBits must be positive")
  result = initBitVect(nBits)
  for id in pathFeatureIds(
    m, minPath, maxPath, nBitsPerFeature, useHs, branchedPaths, useBondOrder, nBits
  ):
    result.incl int(id)
