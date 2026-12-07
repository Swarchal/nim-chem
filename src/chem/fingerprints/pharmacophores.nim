## 2D pharmacophore fingerprints, identical to RDKit's `Pharm2D`
## (`Generate.Gen2DFingerprint`), including the Gobbi and Poppinger
## pharmacophores (`Gobbi_Pharm2D.factory`).
##
## Each feature definition (a family and a SMARTS pattern) finds features:
## sets of atoms. A 2- or 3-point pharmacophore is a combination of
## features, with the shortest topological distance between each pair of
## them, put into distance bins. Each pharmacophore is one bit, numbered as
## RDKit numbers it: first by its number of points, then by its feature
## families (in alphabetical order), then by its binned distances (a
## "scaffold"; for three points only the scaffolds whose bins can satisfy
## the triangle inequality).
##
## Features are given as (family, SMARTS) pairs, not RDKit feature definition
## (`.fdef`) files, and distances are always shortest-path topological ones
## (RDKit's defaults). No 3D pharmacophores.

import std/[tables, sets, algorithm, deques]
import ../core/mol
import ./bitvect
import ../search/[query, substruct]
import ../io/smarts

type
  PharmacophoreFeature* = object ## A feature definition.
    family*: string ## features of one family are one kind of point
    smarts*: string ## each match is one feature, made of the matched atoms

  PharmacophoreFactory* = object
    ## What `pharmacophoreFingerprint` needs (RDKit's `SigFactory`): the
    ## feature definitions, distance bins and numbers of points.
    families: seq[string] ## distinct families, sorted
    definitions: seq[(int, Query)] ## (family index, pattern), in given order
    bins: seq[(int, int)] ## distance ranges `low ..< high`
    minPointCount, maxPointCount: int
    scaffolds: array[2 .. 3, seq[seq[int]]] ## bin indices per distance
    starts: array[2 .. 3, int] ## the first bit of each number of points
    size: int ## the number of bits

const
  distancePairs2 = [(0, 1)]
  distancePairs3 = [(0, 1), (0, 2), (1, 2)]
    ## the feature pairs whose distances describe 2 and 3 points, in order

func binomial(n, k: int): int =
  if k < 0 or k > n:
    return 0
  result = 1
  for i in 0 ..< k:
    result = result * (n - i) div (i + 1)

func numCombinations(items, slots: int): int =
  ## How many ways `items` things fill `slots` slots, order ignored and
  ## repeats allowed (RDKit's `NumCombinations`).
  binomial(items + slots - 1, slots)

func indexCombinations(items, slots: int): seq[seq[int]] =
  ## Every non-decreasing sequence of `slots` numbers below `items`, in
  ## order (RDKit's `GetIndexCombinations`).
  if slots == 0:
    return @[newSeq[int]()]
  for rest in indexCombinations(items, slots - 1):
    let first =
      if rest.len > 0:
        rest[^1]
      else:
        0
    for value in first ..< items:
      result.add rest & value

func countUpTo(items, slots: int, values: openArray[int]): int =
  ## Where `values` comes in `indexCombinations(items, slots)` (RDKit's
  ## `CountUpTo`).
  var startAt = 0
  for slot in 0 ..< slots:
    if slot == slots - 1:
      result += values[slot] - startAt
    else:
      for i in startAt ..< values[slot]:
        result += numCombinations(items - i, slots - slot - 1)
      startAt = values[slot]

func binsCanFormTriangle(first, second, third: (int, int)): bool =
  ## RDKit's `BinsTriangleInequality`: whether distances in these bins
  ## could be the sides of a triangle.
  first[1] + second[1] >= third[0] and second[1] + third[1] >= first[0] and
    third[1] + first[1] >= second[0]

func possibleScaffolds(
    points: int, bins: seq[(int, int)], pruneByTriangles: bool
): seq[seq[int]] =
  ## The bin combinations for the distances of `points` points, in RDKit's
  ## order (`GetPossibleScaffolds`).
  if points == 2:
    for b in 0 ..< bins.len:
      result.add @[b]
    return
  for b0 in 0 ..< bins.len:
    for b1 in 0 ..< bins.len:
      for b2 in 0 ..< bins.len:
        if not pruneByTriangles or binsCanFormTriangle(bins[b0], bins[b1], bins[b2]):
          result.add @[b0, b1, b2]

proc initPharmacophoreFactory*(
    features: openArray[PharmacophoreFeature],
    bins: openArray[(int, int)],
    minPointCount = 2,
    maxPointCount = 3,
    trianglePruneBins = true,
): PharmacophoreFactory =
  ## A factory for pharmacophores of `minPointCount` to `maxPointCount`
  ## (2 or 3) points from `features`, with distances put into `bins`
  ## (ranges `low ..< high` of bonds apart, in increasing order). As
  ## RDKit's `SigFactory(..., minPointCount, maxPointCount,
  ## trianglePruneBins)` with `SetBins(bins)`.
  if minPointCount < 2 or maxPointCount > 3 or minPointCount > maxPointCount:
    raise newException(ValueError, "need 2 <= minPointCount <= maxPointCount <= 3")
  if bins.len == 0:
    raise newException(ValueError, "need distance bins")
  for k, (low, high) in bins:
    if high <= low or (k > 0 and low < bins[k - 1][1]):
      raise newException(ValueError, "bins must be increasing, non-overlapping ranges")
  for feature in features:
    if feature.family notin result.families:
      result.families.add feature.family
  result.families.sort()
  for feature in features:
    result.definitions.add (
      result.families.find(feature.family), parseSmarts(feature.smarts)
    )
  result.bins = @bins
  result.minPointCount = minPointCount
  result.maxPointCount = maxPointCount
  for points in minPointCount .. maxPointCount:
    result.starts[points] = result.size
    result.scaffolds[points] = possibleScaffolds(points, result.bins, trianglePruneBins)
    result.size +=
      numCombinations(result.families.len, points) * result.scaffolds[points].len

func len*(factory: PharmacophoreFactory): int =
  ## The number of bits in its fingerprints (RDKit's `GetSigSize`).
  factory.size

func families*(factory: PharmacophoreFactory): seq[string] =
  ## The feature families, in the (alphabetical) order bits use.
  factory.families

const gobbiFeatures* = [
  PharmacophoreFeature(
    family: "LH",
    smarts:
      "[$([C;H2,H1](!=*)[C;H2,H1][C;H2,H1][$([C;H1,H2,H3]);!$(C=*)])," &
      "$(C([C;H2,H3])([C;H2,H3])[C;H2,H3])]",
  ),
  PharmacophoreFeature(
    family: "HD", smarts: "[$([N;!H0;v3]),$([N;!H0;+1;v4]),$([O,S;H1;+0]),$([n;H1;+0])]"
  ),
  PharmacophoreFeature(
    family: "HA",
    smarts:
      "[$([O,S;H1;v2]-[!$(*=[O,N,P,S])]),$([O,S;H0;v2]),$([O,S;-])," &
      "$([N&v3;H1,H2]-[!$(*=[O,N,P,S])]),$([N;v3;H0]),$([n,o,s;+0]),F]",
  ),
  PharmacophoreFeature(family: "AR", smarts: "[$([a;D3](@*)(@*)*)]"),
  PharmacophoreFeature(family: "RR", smarts: "[$([A;D3](@*)(@*)*)]"),
  PharmacophoreFeature(family: "X", smarts: "[!#1;!#6;!#7;!#8;!#9;!#16;!#17;!#35;!#53]"),
  PharmacophoreFeature(
    family: "BG",
    smarts:
      "[$([N;H2&+0][$([C,a]);!$([C,a](=O))])," &
      "$([N;H1&+0]([$([C,a]);!$([C,a](=O))])[$([C,a]);!$([C,a](=O))])," &
      "$([N;H0&+0]([C;!$(C(=O))])([C;!$(C(=O))])[C;!$(C(=O))]),$([N,n;X2;+0])]",
  ),
  PharmacophoreFeature(family: "AG", smarts: "[$([C,S](=[O,S,P])-[O;H1])]"),
]
  ## Gobbi and Poppinger's features (Biotech. Bioeng. 61, 47-54, 1998), as
  ## RDKit's `Gobbi_Pharm2D`: hydrophobic (LH), donor (HD), acceptor (HA),
  ## aromatic (AR) and aliphatic (RR) ring attachments, unusual atoms (X),
  ## basic (BG) and acidic (AG) groups.

const gobbiBins* = [(2, 3), (3, 4), (4, 5), (5, 6), (6, 7), (7, 8), (8, 100)]
  ## The Gobbi pharmacophores' distance bins.

var gobbi {.threadvar.}: PharmacophoreFactory # made on first use

proc gobbiFactory*(): PharmacophoreFactory =
  ## RDKit's `Gobbi_Pharm2D.factory`: 2- and 3-point pharmacophores of
  ## `gobbiFeatures` in `gobbiBins` (39,972 bits).
  if gobbi.size == 0:
    gobbi = initPharmacophoreFactory(gobbiFeatures, gobbiBins)
  gobbi

proc moleculeFeatures(m: Mol, factory: PharmacophoreFactory): seq[seq[seq[int]]] =
  ## For each family, its features: atom sets in match order. As RDKit's
  ## feature factory: a match whose atoms are all in an earlier feature of
  ## the same family is not a new feature.
  result = newSeq[seq[seq[int]]](factory.families.len)
  var atomSets = newSeq[seq[HashSet[int]]](factory.families.len)
  for (family, pattern) in factory.definitions:
    # RDKit's SubstructMatch defaults: unique matches, at most 1,000
    for match in m.substructMatches(pattern, uniquify = true, maxMatches = 1000):
      let atoms = match.toHashSet
      var isNew = true
      for earlier in atomSets[family]:
        if atoms <= earlier:
          isNew = false
          break
      if isNew:
        atomSets[family].add atoms
        result[family].add match

func distanceMatrix(m: Mol): seq[seq[int]] =
  ## Bonds on the shortest path between each pair of atoms (-1 if none).
  result = newSeq[seq[int]](m.numAtoms)
  for start in 0 ..< m.numAtoms:
    var distances = newSeq[int](m.numAtoms)
    distances.fill(-1)
    distances[start] = 0
    var queue = initDeque[int]()
    queue.addLast start
    while queue.len > 0:
      let atom = queue.popFirst()
      for neighbour in m.neighbours(atom):
        if distances[neighbour] < 0:
          distances[neighbour] = distances[atom] + 1
          queue.addLast neighbour
    result[start] = distances

func compareAtoms(a, b: seq[int]): int =
  ## Python's ordering of atom tuples: element by element, shorter first.
  for k in 0 ..< min(a.len, b.len):
    if a[k] != b[k]:
      return cmp(a[k], b[k])
  cmp(a.len, b.len)

func orderTriangle(familyIndices: seq[int], distances: seq[int]): (seq[int], seq[int]) =
  ## RDKit's `OrderTriangle`: the canonical order of a 3-point
  ## pharmacophore's distances when some of its families are the same.
  let distinctFamilies = familyIndices.toHashSet.len
  if distinctFamilies == 3:
    return (familyIndices, distances)
  let sums = [
    distances[0] + distances[1],
    distances[0] + distances[2],
    distances[1] + distances[2],
  ]
  let largest = max(sums)
  var familyOrder, distanceOrder: array[3, int]
  if distinctFamilies == 1:
    if sums[0] == largest:
      if distances[0] > distances[1]:
        (familyOrder, distanceOrder) = ([0, 1, 2], [0, 1, 2])
      else:
        (familyOrder, distanceOrder) = ([0, 2, 1], [1, 0, 2])
    elif sums[1] == largest:
      if distances[0] > distances[2]:
        (familyOrder, distanceOrder) = ([1, 0, 2], [0, 2, 1])
      else:
        (familyOrder, distanceOrder) = ([1, 2, 0], [2, 0, 1])
    else:
      if distances[1] > distances[2]:
        (familyOrder, distanceOrder) = ([2, 0, 1], [1, 2, 0])
      else:
        (familyOrder, distanceOrder) = ([2, 1, 0], [2, 1, 0])
  elif familyIndices[0] == familyIndices[1]:
    if distances[1] > distances[2]:
      (familyOrder, distanceOrder) = ([0, 1, 2], [0, 1, 2])
    else:
      (familyOrder, distanceOrder) = ([1, 0, 2], [0, 2, 1])
  elif familyIndices[0] == familyIndices[2]:
    if distances[0] > distances[2]:
      (familyOrder, distanceOrder) = ([0, 1, 2], [0, 1, 2])
    else:
      (familyOrder, distanceOrder) = ([2, 1, 0], [2, 1, 0])
  else:
    if distances[0] > distances[1]:
      (familyOrder, distanceOrder) = ([0, 1, 2], [0, 1, 2])
    else:
      (familyOrder, distanceOrder) = ([0, 2, 1], [1, 0, 2])
  var orderedFamilies, orderedDistances: seq[int]
  for k in 0 ..< 3:
    orderedFamilies.add familyIndices[familyOrder[k]]
    orderedDistances.add distances[distanceOrder[k]]
  (orderedFamilies, orderedDistances)

func binIndex(bins: seq[(int, int)], distance: int): int =
  ## The bin `distance` falls in, found as RDKit finds it, or -1.
  var (low, high) = (0, bins.len)
  while low < high:
    let middle = (low + high) div 2
    if distance < bins[middle][0]:
      high = middle
    elif distance >= bins[middle][1]:
      low = middle + 1
    else:
      return middle
  -1

func bitIndex(
    factory: PharmacophoreFactory, familyIndices: seq[int], distances: seq[int]
): int =
  ## RDKit's `GetBitIdx` for features of sorted `familyIndices` with these
  ## distances (in `distancePairs` order).
  var (families, dists) = (familyIndices, distances)
  let points = families.len
  if points == 3:
    (families, dists) = orderTriangle(families, dists)
  let scaffolds = factory.scaffolds[points]
  var scaffold: seq[int]
  for distance in dists:
    scaffold.add binIndex(factory.bins, distance)
  let offset = countUpTo(factory.families.len, points, families) * scaffolds.len
  factory.starts[points] + offset + scaffolds.find(scaffold)

type PharmacophoreSearch = object
  ## What the search for one molecule's pharmacophores works with.
  features: seq[seq[seq[int]]] ## per family, its features, sorted
  distances: seq[seq[int]]
  shortest, longest: int ## the range the bins cover

proc matchDistances(
    search: PharmacophoreSearch, match: seq[seq[int]], distances: var seq[int]
): bool =
  ## The shortest distance between each pair of the features in `match`
  ## (in `distancePairs` order), or false if one is outside the bins.
  distances.setLen 0
  let pairs =
    if match.len == 2:
      @distancePairs2
    else:
      @distancePairs3
  for (first, second) in pairs:
    var closest = search.longest
    for a in match[first]:
      for b in match[second]:
        if search.distances[a][b] >= 0:
          closest = min(closest, search.distances[a][b])
    if closest == 0 or closest < search.shortest or closest >= search.longest:
      return false
    distances.add closest
  true

proc addMatches(
    search: PharmacophoreSearch,
    factory: PharmacophoreFactory,
    familyIndices: seq[int],
    match: var seq[seq[int]],
    lastPick: int,
    counts: var CountTable[int],
) =
  ## Adds the bit of every way to complete `match` (its first features
  ## chosen) with features of `familyIndices`, one combination at a time.
  ## Features of one family are picked in their sorted order, so each set
  ## of them comes once, ordered as RDKit orders it.
  let position = match.len
  if position == familyIndices.len:
    var distances: seq[int]
    if search.matchDistances(match, distances):
      counts.inc factory.bitIndex(familyIndices, distances)
    return
  let family = familyIndices[position]
  let firstPick =
    if position > 0 and familyIndices[position - 1] == family:
      lastPick + 1
    else:
      0
  for pick in firstPick ..< search.features[family].len:
    let feature = search.features[family][pick]
    # RDKit skips a combination using one atom set twice, even as features
    # of different families
    if feature in match:
      continue
    match.add feature
    search.addMatches(factory, familyIndices, match, pick, counts)
    discard match.pop()

proc pharmacophoreCounts*(m: Mol, factory: PharmacophoreFactory): CountTable[int] =
  ## How often each pharmacophore bit occurs in `m`, once per combination
  ## of features (RDKit's `Gen2DFingerprint` with a factory made with
  ## `useCounts = True`).
  var search = PharmacophoreSearch(
    features: moleculeFeatures(m, factory),
    distances: distanceMatrix(m),
    shortest: factory.bins[0][0],
    longest: factory.bins[^1][1],
  )
  for familyFeatures in search.features.mitems:
    familyFeatures.sort(compareAtoms)
  for points in factory.minPointCount .. factory.maxPointCount:
    for familyIndices in indexCombinations(factory.families.len, points):
      var match: seq[seq[int]]
      search.addMatches(factory, familyIndices, match, -1, result)

proc pharmacophoreFingerprint*(m: Mol, factory: PharmacophoreFactory): BitVect =
  ## The 2D pharmacophore fingerprint of `m`, of `factory.len` bits
  ## (RDKit's `Generate.Gen2DFingerprint(m, factory)`).
  result = initBitVect(factory.size)
  for id in pharmacophoreCounts(m, factory).keys:
    result.incl id

proc gobbiFingerprint*(m: Mol): BitVect =
  ## The Gobbi 2D pharmacophore fingerprint (RDKit's
  ## `Gen2DFingerprint(m, Gobbi_Pharm2D.factory)`).
  pharmacophoreFingerprint(m, gobbiFactory())
