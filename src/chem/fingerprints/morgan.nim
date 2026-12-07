## Morgan (circular) fingerprints, identical to RDKit's: the same bit IDs
## as `GetMorganGenerator` / the legacy `GetMorganFingerprint`, so
## fingerprints can be compared with ones RDKit computed.
##
## Each atom starts with an invariant (from its element, degree, H count,
## charge, isotope and ring membership; or, for feature-based "FCFP"
## fingerprints, its pharmacophore roles). Each round hashes in the
## neighbours' invariants, so round `r` describes the atom's environment out
## to `r` bonds. Every distinct environment contributes its hash as a bit
## ID; an environment covering the same bonds as one seen before is
## dropped. Radius 2 corresponds to ECFP4 / FCFP4, radius 3 to ECFP6.
##
## With `includeChirality`, as RDKit's `includeChirality`: a stereocentre
## whose neighbours are all single-bonded with distinct invariants hashes in
## its R/S label, and a stereo double bond's E/Z label changes its bond
## invariant. The labels are RDKit's legacy ones (`legacyCipLabels`), which
## its fingerprints use under its default (legacy) stereo perception.
##
## Quirks of RDKit's generators that are followed here: Morgan has no
## `ignoreAtoms` (RDKit's generator ignores it) and no
## `includeRingMembership` (RDKit's Python `GetMorganGenerator` accepts and
## ignores it; pass `connectivityInvariants(m, includeRingMembership =
## false)` as `atomInvariants` for `GetMorganAtomInvGen(False)`). Feature
## invariants from your own patterns follow RDKit's C++ code, a bit on every
## atom of each match; its Python `GetMorganFeatureAtomInvGen(patterns)`
## ignores the patterns. Chiral fingerprints match RDKit under its default
## (legacy) stereo perception, not `SetUseLegacyStereoPerception(False)`.
##
## Not implemented: Avalon fingerprints (RDKit's come from the separate
## AvalonTools C library) and MHFP (its shingles are RDKit's own canonical
## SMILES strings, which ours are not).

import std/[tables, sets, algorithm, bitops]
import ../core/[mol, elements, valence, rings, rdkitdata]
import ../search/[query, substruct]
import ../io/smarts
import ./[bitvect, fphash]
import ../cip/[ciplabels, legacycip]

type MorganEnv* =
  tuple
    ## One environment: its bit ID (before folding), centre atom and radius.
    id: uint32
    atom, radius: int

func massShift(a: Atom): int =
  ## RDKit's whole-number mass difference of an atom from its element's
  ## average weight: 0 without an isotope label, and for dummy atoms (whose
  ## mass RDKit takes as 0, label or not). The shift is truncated, so a few
  ## isotopes (32P, 28Al, ...) need RDKit's own weights to match it.
  if a.isotope == 0 or a.element == 0:
    0
  else:
    int(isotopeMass(a.element, a.isotope) - rdkitAtomicWeights[a.element])

proc connectivityInvariants*(m: Mol, includeRingMembership = true): seq[uint32] =
  ## Per-atom starting invariants for ECFP-style fingerprints (RDKit's
  ## `GetConnectivityInvariants`): atomic number, degree including H, H
  ## count, charge, isotope mass shift and (unless `includeRingMembership`
  ## is false) ring membership.
  let inRing = ringAtoms(m)
  result = newSeq[uint32](m.numAtoms)
  for i, a in m.atoms:
    let h = totalHCount(m, i)
    var hAtoms = 0
    for nb in m.neighbours(i):
      if m.atoms[nb].element == 1:
        inc hAtoms
    var x = 0'u32
    for v in [
      a.element.uint32,
      uint32(m.degree(i) + h),
      uint32(h + hAtoms),
      cast[uint32](a.charge.int32),
      cast[uint32](a.massShift.int32),
    ]:
      hashCombine(x, v)
    if includeRingMembership and inRing[i]:
      hashCombine(x, 1)
    result[i] = x

const featureSmarts = [
  # donor
  "[$([N;!H0;v3,v4&+1]),$([O,S;H1;+0]),n&H1&+0]",
  # acceptor
  "[$([O,S;H1;v2;!$(*-*=[O,N,P,S])]),$([O,S;H0;v2]),$([O,S;-])," &
    "$([N;v3;!$(N-*=[O,N,P,S])]),n&H0&+0,$([o,s;+0;!$([o,s]:n);!$([o,s]:c:n)])]",
  # aromatic
  "[a]",
  # halogen
  "[F,Cl,Br,I]",
  # basic
  "[#7;+,$([N;H2&+0][$([C,a]);!$([C,a](=O))])," &
    "$([N;H1&+0]([$([C,a]);!$([C,a](=O))])[$([C,a]);!$([C,a](=O))])," &
    "$([N;H0&+0]([C;!$(C(=O))])([C;!$(C(=O))])[C;!$(C(=O))])]",
  # acidic
  "[$([C,S](=[O,S,P])-[O;H1,-1])]",
]

var featurePatterns {.threadvar.}: seq[Query] # parsed on first use

proc featureInvariants*(m: Mol, patterns: openArray[Query] = []): seq[uint32] =
  ## Per-atom starting invariants for FCFP-style fingerprints (RDKit's
  ## `GetFeatureInvariants`): a bit set for each role the atom plays, in
  ## the order donor, acceptor, aromatic, halogen, basic, acidic; or, given
  ## `patterns` (at most 32), bit `j` for every atom of each match of
  ## `patterns[j]` (`GetMorganFeatureAtomInvGen(patterns)`). As in RDKit,
  ## only the first 1,000 (unique) matches of a pattern count.
  if patterns.len > 32:
    raise newException(ValueError, "at most 32 feature patterns")
  featurePatterns.parsedOnce(featureSmarts)
  result = newSeq[uint32](m.numAtoms)
  let patternsUsed =
    if patterns.len > 0:
      @patterns
    else:
      featurePatterns
  for j, q in patternsUsed:
    # RDKit's SubstructMatch defaults: unique matches, at most 1,000
    for match in m.substructMatches(q, uniquify = true, maxMatches = 1000):
      for atom in match:
        result[atom] = result[atom] or (1'u32 shl j)

func morganBondInvariants(
    m: Mol, useBondTypes, includeChirality: bool, labels: CipLabels
): seq[uint32] =
  ## RDKit's Morgan bond invariants: the bond type (or 1 without
  ## `useBondTypes`); with chirality, an E or Z double bond gets
  ## 100 + 10 * type + RDKit's `STEREOE` (3) or `STEREOZ` (2).
  result = newSeq[uint32](m.numBonds)
  for bondIndex, bond in m.bonds:
    result[bondIndex] =
      if not useBondTypes:
        1
      elif includeChirality and labels.bonds[bondIndex] == clE:
        100 + 10 * rdkitBondType(bond.order) + 3
      elif includeChirality and labels.bonds[bondIndex] == clZ:
        100 + 10 * rdkitBondType(bond.order) + 2
      else:
        rdkitBondType(bond.order)

func chiralityValue(label: CipLabel): uint32 =
  ## What a chiral atom hashes in: 3 for R, 2 for S, 1 otherwise.
  case label
  of clR: 3
  of clS: 2
  else: 1

func morganEnvironments*(
    m: Mol,
    invariants: openArray[uint32],
    radius = 2,
    useBondTypes = true,
    includeChirality = false,
    fromAtoms: openArray[int] = [],
    bondInvariants: openArray[uint32] = [],
    onlyNonzeroInvariants = false,
    includeRedundantEnvironments = false,
): seq[MorganEnv] =
  ## The environments of a Morgan fingerprint built from per-atom
  ## `invariants`: every atom at radius 0, then each round's new
  ## environments (the same set as RDKit's, though within a round RDKit
  ## orders them differently). With `fromAtoms`, only environments centred
  ## on those atoms (empty: all atoms). `bondInvariants`, one per bond,
  ## replace the bond types (and E/Z labels). As RDKit's options:
  ## `onlyNonzeroInvariants` leaves out environments centred on atoms whose
  ## starting invariant is 0, and `includeRedundantEnvironments` keeps
  ## environments that cover the same bonds as earlier ones.
  let n = m.numAtoms
  if invariants.len != n:
    raise newException(ValueError, "need one invariant per atom")
  if bondInvariants.len != 0 and bondInvariants.len != m.numBonds:
    raise newException(ValueError, "need one bond invariant per bond")
  var included = atomMask(m, fromAtoms, "fromAtoms")
  if fromAtoms.len == 0:
    included.fill(true)
  if onlyNonzeroInvariants:
    for i in 0 ..< n:
      if invariants[i] == 0:
        included[i] = false
  let labels =
    if includeChirality:
      legacyCipLabels(m)
    else:
      initCipLabels(n, m.numBonds)
  let bondInvariant =
    if bondInvariants.len > 0:
      @bondInvariants
    else:
      morganBondInvariants(m, useBondTypes, includeChirality, labels)
  var chiralAtoms = newSeq[bool](n) # atoms that have started hashing in R/S
  # per atom, the bonds within the current radius: `words` words each
  let words = (m.numBonds + 63) div 64
  var current = @invariants
  for i in 0 ..< n:
    if included[i]:
      result.add (current[i], i, 0)
  var hood, nextHood = newSeq[uint64](n * words)
  var seen = initHashSet[seq[uint64]]()
  var key = newSeq[uint64](words)
  var dead = newSeq[bool](n)
  var next = newSeq[uint32](n)
  var nbrs: seq[(uint32, uint32)]
  var round: seq[(uint32, int)]
  for layer in 0 ..< radius:
    next.fill(0) # dead atoms pass on 0, as in RDKit
    nextHood = hood
    round.setLen 0
    for i in 0 ..< n:
      if dead[i]:
        continue
      if m.degree(i) == 0:
        dead[i] = true
        continue
      nbrs.setLen 0
      for (nb, bi) in m.adj[i]:
        nextHood[i * words + (bi shr 6)].setBit(bi and 63)
        for k in 0 ..< words:
          nextHood[i * words + k] = nextHood[i * words + k] or hood[nb * words + k]
        nbrs.add (bondInvariant[bi], current[nb])
      nbrs.sort()
      var h = layer.uint32
      hashCombine(h, current[i])
      for (bt, inv) in nbrs:
        var pairHash = 0'u32
        hashCombine(pairHash, bt)
        hashCombine(pairHash, inv)
        hashCombine(h, pairHash)
      if includeChirality and m.atoms[i].chiral != ctNone:
        # an atom looks chiral once all its bonds are single and its
        # neighbours' invariants differ; from then on it adds its label
        var looksChiral = chiralAtoms[i]
        if not looksChiral:
          looksChiral = true
          for k, (bt, inv) in nbrs:
            if bt != rdkitBondType(boSingle) or (k > 0 and inv == nbrs[k - 1][1]):
              looksChiral = false
              break
        if looksChiral:
          chiralAtoms[i] = true
          hashCombine(h, chiralityValue(labels.atoms[i]))
      next[i] = h
      round.add (h, i)
    # an environment covering the same bonds as an earlier one adds nothing
    # (of equal ones this round, the smallest hash is kept), and its atom
    # takes no further part; as in RDKit, only environments of `fromAtoms`
    # count as seen
    round.sort()
    for (h, i) in round:
      for k in 0 ..< words:
        key[k] = nextHood[i * words + k]
      if key in seen and not includeRedundantEnvironments:
        dead[i] = true
      elif included[i]:
        seen.incl key
        result.add (h, i, layer + 1)
    swap(current, next)
    swap(hood, nextHood)

proc morganInvariants*(m: Mol, useFeatures = false): seq[uint32] =
  ## The starting invariants Morgan fingerprints use: `featureInvariants`
  ## or `connectivityInvariants`.
  if useFeatures:
    featureInvariants(m)
  else:
    connectivityInvariants(m)

proc morganFeatureIds(
    m: Mol,
    radius: int,
    useFeatures, useBondTypes, includeChirality: bool,
    onlyNonzeroInvariants, includeRedundantEnvironments: bool,
    fromAtoms: openArray[int],
    atomInvariants, bondInvariants: openArray[uint32],
): seq[uint32] =
  ## The bit ID (unfolded) of every environment.
  let invariants =
    if atomInvariants.len > 0:
      @atomInvariants
    else:
      morganInvariants(m, useFeatures)
  for e in morganEnvironments(
    m, invariants, radius, useBondTypes, includeChirality, fromAtoms, bondInvariants,
    onlyNonzeroInvariants, includeRedundantEnvironments,
  ):
    result.add e.id

proc morganCounts*(
    m: Mol,
    radius = 2,
    useFeatures = false,
    useBondTypes = true,
    includeChirality = false,
    fromAtoms: openArray[int] = [],
    onlyNonzeroInvariants = false,
    includeRedundantEnvironments = false,
    atomInvariants: openArray[uint32] = [],
    bondInvariants: openArray[uint32] = [],
    nBits = 0,
): CountTable[uint32] =
  ## The Morgan fingerprint as counts: how often each environment hash
  ## occurs, unfolded (`nBits = 0`, RDKit's `GetSparseCountFingerprint`) or
  ## folded to `nBits` (`GetCountFingerprint`). With `fromAtoms`, only
  ## environments centred on those atoms (RDKit's `fromAtoms`).
  ## `atomInvariants` and `bondInvariants` (one per atom or bond) replace
  ## the starting invariants (RDKit's `customAtomInvariants` and
  ## `customBondInvariants`; e.g. `connectivityInvariants(m,
  ## includeRingMembership = false)` for `GetMorganAtomInvGen(False)`).
  ## `onlyNonzeroInvariants` and `includeRedundantEnvironments` are
  ## `GetMorganGenerator`'s options.
  if nBits < 0:
    raise newException(ValueError, "nBits must not be negative")
  for id in morganFeatureIds(
    m, radius, useFeatures, useBondTypes, includeChirality, onlyNonzeroInvariants,
    includeRedundantEnvironments, fromAtoms, atomInvariants, bondInvariants,
  ):
    result.inc(
      if nBits == 0:
        id
      else:
        id mod uint32(nBits)
    )

proc morganFingerprint*(
    m: Mol,
    radius = 2,
    nBits = 2048,
    useFeatures = false,
    useBondTypes = true,
    includeChirality = false,
    fromAtoms: openArray[int] = [],
    onlyNonzeroInvariants = false,
    includeRedundantEnvironments = false,
    atomInvariants: openArray[uint32] = [],
    bondInvariants: openArray[uint32] = [],
    countSimulation = false,
    countBounds: openArray[int] = defaultCountBounds,
): BitVect =
  ## The Morgan fingerprint folded to `nBits` bits (RDKit's
  ## `GetFingerprint`; radius 2 is ECFP4, or FCFP4 with `useFeatures`).
  ## Options as for `morganCounts`; with `countSimulation`, a feature seen
  ## at least `countBounds[k]` times sets its `k`-th bit (RDKit's
  ## `countSimulation` and `countBounds`).
  let slots = featureSlots(nBits, countSimulation, countBounds)
  var counts = initCountTable[uint32]()
  for id in morganFeatureIds(
    m, radius, useFeatures, useBondTypes, includeChirality, onlyNonzeroInvariants,
    includeRedundantEnvironments, fromAtoms, atomInvariants, bondInvariants,
  ):
    counts.inc id mod uint32(slots)
  simulatedOrFoldedBits(counts, nBits, countSimulation, countBounds)
