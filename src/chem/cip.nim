## Exact CIP labels: R/S, r/s and E/Z by the full Cahn-Ingold-Prelog
## sequence rules, as in Hanson et al., "Algorithmic Analysis of
## Cahn-Ingold-Prelog Rules of Stereochemistry", J. Chem. Inf. Model. 2018,
## 58, 1755. This is a port of RDKit's `CIPLabeler` (BSD licence), which
## implements that paper, and gives the same labels as
## `rdCIPLabeler.AssignCIPLabels`.
##
## For each stereo element a hierarchical digraph is grown outwards from
## it, expanded only as far as comparisons need: every path from the
## centre is a branch, an atom met again through a ring gets a duplicate
## node (with the atomic number of the atom it repeats, but no further
## branches), and so does the far atom of each extra bond of a multiple
## bond. Substituents are then compared shell by shell under the rules:
##
## - 1a: higher atomic number first (duplicates in delocalised, "mancude",
##   rings and anions get the average atomic number of the atoms they could
##   be, so Kekule structures don't matter);
## - 1b: a ring duplicate nearer the root first;
## - 2: higher atomic mass first, for isotopes;
## - 3: seqcis (Z) before seqtrans (E) double bonds;
## - 4a: stereogenic before non-stereogenic; 4b: like pairs of descriptors
##   (RR, SS) before unlike ones; 4c: r before s;
## - 5: R before S (making a centre pseudoasymmetric, r/s);
## - 6: for highly symmetric centres, the reference branch first.
##
## Rules 3 to 5 need the descriptors of other stereo elements, in
## positions of the digraph: those are labelled first, from the farthest
## inwards ("auxiliary" descriptors).
##
## Only tetrahedral centres and double bonds are labelled (`Mol` has no
## atropisomers, allenes or other stereo). A digraph that grows beyond
## 100,000 nodes is abandoned, leaving its element unlabelled.
##
## Lone pairs on three-coordinate centres are read as RDKit reads them (after
## the neighbours). The labels are checked against RDKit's labeller, not the
## CIP validation suite itself.

import std/algorithm
import ./[mol, valence, rings, aromaticity, isotopes, rdkitdata, canon, ciplabels]

const maxNodeCount = 100_000

type
  Descriptor = enum
    dNone ## not a stereo element
    dUnknown ## could not be decided
    dNotStereo ## "ns": fewer than three substituents
    dR
    dS
    dPseudoR ## r
    dPseudoS ## s
    dSeqTrans
    dSeqCis
    dE
    dZ

  Fraction = object ## an atomic number, possibly averaged
    numerator, denominator: int

  NodeFlag = enum
    nfExpanded ## its edges have been added
    nfRingDuplicate ## a duplicate of an atom met again through a ring
    nfBondDuplicate ## a duplicate for a multiple bond
    nfImplicitH ## an implicit hydrogen (no atom)

  Node = object
    atom: int ## atom index, or -1 for an implicit hydrogen
    distance: int ## from the root, which is at distance 1
    atomicNumber: Fraction
    atomicMass: float ## 0 for duplicates
    aux: Descriptor ## auxiliary descriptor of a stereo element here
    flags: set[NodeFlag]
    edges: seq[int] ## edge indices; the edge to the parent comes first
    visit: seq[int16]
      ## per atom, the distance (+1) at which it is on the path from the
      ## root to this node, or 0; empty for duplicates and hydrogens

  Edge = object
    begNode, endNode: int ## directed away from the current root
    bond: int ## bond index, -1 for an implicit hydrogen

  Digraph = object
    nodes: seq[Node]
    edges: seq[Edge]
    origin: int ## the node of the stereo element's (first) atom
    root: int ## the current root (changed while labelling others)
    rule6Reference: int ## atom that rule 6 prefers, or -1

  CipMol = object ## the molecule, with what the digraphs need precomputed
    mol: Mol
    bondOrders: seq[int] ## Kekule bond orders
    fractions: seq[Fraction] ## "mancude" atomic numbers
    hydrogens: seq[int] ## H counts (not H atoms)

  RuleKind = enum
    rule1a
    rule1b
    rule2
    rule3
    rule4a
    rule4b
    rule4c
    rule5
    rule6
    ruleSet ## the first `numSubRules` rules, in order

  Rule = object
    kind: RuleKind
    reference: Descriptor
      ## for a rule 4b or 5 used to rank around a reference descriptor
      ## (R or S); dNone otherwise
    numSubRules: int ## ruleSet only

  Priority = object
    unique: bool ## all substituents distinct
    pseudoAsymmetric: bool ## distinguished by rule 5 (or 6) only once

  ConfigKind = enum
    ckTetrahedral
    ckDoubleBond

  Config = object ## a stereo element to label
    kind: ConfigKind
    foci: seq[int] ## the centre, or the double bond's two atoms
    carriers: seq[int] ## a double bond's reference atoms (`stereoAtoms`)
    cis: bool ## a double bond's configuration relative to `carriers`
    bondIndex: int
    digraph: Digraph
    label: Descriptor

  TooManyNodesError = object of CatchableError

const
  constitutionalRules = Rule(kind: ruleSet, numSubRules: 3)
  allRules = Rule(kind: ruleSet, numSubRules: 9)

# ---------------------------------------------------------------------------
# fractions

func fraction(n: int): Fraction =
  Fraction(numerator: n, denominator: 1)

func compareFractions(a, b: Fraction): int =
  cmp(a.numerator * b.denominator, b.numerator * a.denominator)

func reduced(numerator, denominator: int): Fraction =
  ## numerator / denominator in lowest terms (as boost::rational keeps it).
  var x = abs(numerator)
  var y = denominator
  while y != 0:
    (x, y) = (y, x mod y)
  if x == 0:
    return Fraction(numerator: 0, denominator: 1)
  Fraction(numerator: numerator div x, denominator: denominator div x)

# ---------------------------------------------------------------------------
# the molecule

type MancudeType = enum
  mtCarbon ## =C(X)-
  mtNitrogen ## =N-
  mtNitrogenPlus ## =[N+]<
  mtNitrogenMinus ## -[N-]-
  mtCarbonMinus ## -[C(X)-]-
  mtOxygenPlus ## -[O+]=
  mtOther

proc seedMancudeTypes(
    cm: CipMol, inRing: seq[bool], types: var seq[MancudeType]
): bool =
  ## Atoms that could be part of a delocalised ring system; whether any
  ## makes a difference.
  let m = cm.mol
  for i in 0 ..< m.numAtoms:
    var bondTypes = cm.hydrogens[i]
    var ring = false
    for (_, bondIndex) in m.adj[i]:
      case cm.bondOrders[bondIndex]
      of 1:
        bondTypes += 0x1
      of 2:
        bondTypes += 0x100
      else:
        bondTypes += 0x1000000
      if inRing[bondIndex]:
        ring = true
    if not ring:
      continue
    let charge = m.atoms[i].charge
    case m.atoms[i].element
    of 6, 14, 32:
      if charge == 0 and bondTypes == 0x0102:
        types[i] = mtCarbon
      elif charge == -1 and bondTypes == 0x0003:
        types[i] = mtCarbonMinus
        result = true
    of 7, 15, 33:
      if charge == 0 and bondTypes == 0x0101:
        types[i] = mtNitrogen
        result = true
      elif charge == -1 and bondTypes == 0x0002:
        types[i] = mtNitrogenMinus
        result = true
      elif charge == 1 and bondTypes == 0x0102:
        types[i] = mtNitrogenPlus
        result = true
    of 8:
      if charge == 1 and bondTypes == 0x0101:
        types[i] = mtOxygenPlus
        result = true
    else:
      discard

proc relaxMancudeTypes(cm: CipMol, types: var seq[MancudeType]) =
  ## Repeatedly drops atoms with only one typed neighbour (chain ends).
  let m = cm.mol
  var counts = newSeq[int](m.numAtoms)
  var queue: seq[int]
  for i in 0 ..< m.numAtoms:
    for neighbour in m.neighbors(i):
      if types[neighbour] != mtOther:
        inc counts[i]
    if counts[i] == 1:
      queue.add i
  var position = 0
  while position < queue.len:
    let i = queue[position]
    inc position
    if types[i] != mtOther:
      types[i] = mtOther
      for neighbour in m.neighbors(i):
        dec counts[neighbour]
        if counts[neighbour] == 1:
          queue.add neighbour

proc visitPart(
    cm: CipMol,
    inRing: seq[bool],
    types: seq[MancudeType],
    parts: var seq[int],
    part, start: int,
) =
  ## Marks the typed atoms reachable from `start` through ring bonds.
  var atom = start
  while atom >= 0:
    var next = -1
    for (neighbour, bondIndex) in cm.mol.adj[atom]:
      if not inRing[bondIndex]:
        continue
      if parts[neighbour] == 0 and types[neighbour] != mtOther:
        parts[neighbour] = part
        if next >= 0:
          visitPart(cm, inRing, types, parts, part, neighbour)
        else:
          next = neighbour
    atom = next

proc mancudeFractions(cm: CipMol): seq[Fraction] =
  ## RDKit's `calcFracAtomNums`: in delocalised ring systems, the average
  ## atomic number of an atom's neighbours in the system (for its
  ## duplicates), with anionic systems shared out over the whole system.
  let m = cm.mol
  let numAtoms = m.numAtoms
  result = newSeq[Fraction](numAtoms)
  for i in 0 ..< numAtoms:
    result[i] = fraction(m.atoms[i].element)
  let inRing = ringBonds(m)
  var types = newSeq[MancudeType](numAtoms)
  for i in 0 ..< numAtoms:
    types[i] = mtOther
  if not seedMancudeTypes(cm, inRing, types):
    return
  relaxMancudeTypes(cm, types)
  var parts = newSeq[int](numAtoms)
  var numParts = 0
  for i in 0 ..< numAtoms:
    if parts[i] == 0 and types[i] != mtOther:
      inc numParts
      parts[i] = numParts
      visitPart(cm, inRing, types, parts, numParts, i)
  var anionParts: seq[int]
  for i in 0 ..< numAtoms:
    if parts[i] == 0:
      continue
    if types[i] in {mtCarbonMinus, mtNitrogenMinus} and parts[i] notin anionParts:
      anionParts.add parts[i]
    var numerator = 0
    var denominator = 0
    for neighbour in m.neighbors(i):
      if parts[neighbour] == parts[i]:
        numerator += m.atoms[neighbour].element
        inc denominator
    result[i] =
      if denominator == 0:
        fraction(0)
      else:
        reduced(numerator, denominator)
  # as RDKit does it: each atom of an anionic part gets the running totals
  # of the atoms before it
  for part in anionParts:
    var numerator = 0
    var denominator = 0
    for i in 0 ..< numAtoms:
      if parts[i] != part:
        continue
      result[i] =
        if denominator == 0:
          fraction(0)
        else:
          reduced(numerator, denominator)
      inc denominator
      for (neighbour, bondIndex) in m.adj[i]:
        let order = cm.bondOrders[bondIndex]
        if order > 1 and parts[neighbour] == part:
          numerator += (order - 1) * m.atoms[neighbour].element

proc initCipMol(m: Mol): CipMol =
  result.mol = m
  var kekule = m
  try:
    kekulize(kekule)
  except KekulizeError:
    kekule = m
  result.bondOrders = newSeq[int](m.numBonds)
  for bondIndex, bond in kekule.bonds:
    result.bondOrders[bondIndex] =
      case bond.order
      of boNone: 0
      of boSingle, boAromatic: 1
      of boDouble: 2
      of boTriple: 3
      of boQuadruple: 4
  result.hydrogens = newSeq[int](m.numAtoms)
  for i in 0 ..< m.numAtoms:
    result.hydrogens[i] = totalHCount(m, i)
  result.fractions = mancudeFractions(result)

func isotopeMassOrZero(element, massNumber: int): float =
  ## RDKit's `getMassForIsotope`: 0 for isotopes it doesn't know.
  let (first, masses) = isotopeMasses[element]
  let k = massNumber - first
  if k in 0 .. masses.high:
    masses[k]
  else:
    0.0

# ---------------------------------------------------------------------------
# the digraph

func isDuplicate(node: Node): bool =
  node.flags * {nfRingDuplicate, nfBondDuplicate} != {}

func isDuplicateOrH(node: Node): bool =
  node.flags * {nfRingDuplicate, nfBondDuplicate, nfImplicitH} != {}

func massNumber(cm: CipMol, node: Node): int =
  if node.atom < 0 or node.isDuplicate:
    0
  else:
    cm.mol.atoms[node.atom].isotope

func elementOf(cm: CipMol, node: Node): int =
  if node.atom < 0:
    1
  else:
    cm.mol.atoms[node.atom].element

func isTerminal(g: Digraph, nodeIndex: int): bool =
  let node = g.nodes[nodeIndex]
  node.visit.len == 0 or (nfExpanded in node.flags and node.edges.len == 1)

func otherEnd(g: Digraph, edgeIndex, nodeIndex: int): int =
  let edge = g.edges[edgeIndex]
  if edge.begNode == nodeIndex: edge.endNode else: edge.begNode

proc addNode(
    g: var Digraph,
    cm: CipMol,
    visit: seq[int16],
    atom: int,
    atomicNumber: Fraction,
    distance: int,
    flags: set[NodeFlag],
): int =
  var node = Node(
    atom: atom,
    distance: distance,
    atomicNumber: atomicNumber,
    flags: flags,
    visit: visit,
  )
  if not node.isDuplicate:
    let element = elementOf(cm, node)
    let isotope = massNumber(cm, node)
    node.atomicMass =
      if isotope == 0:
        rdkitAtomicWeights[element]
      else:
        isotopeMassOrZero(element, isotope)
  if visit.len == 0 or node.isDuplicate:
    node.flags.incl nfExpanded
  g.nodes.add node
  g.nodes.high

proc addEdge(g: var Digraph, begNode, bond, endNode: int) =
  g.edges.add Edge(begNode: begNode, endNode: endNode, bond: bond)
  g.nodes[begNode].edges.add g.edges.high
  g.nodes[endNode].edges.add g.edges.high

proc newChild(g: var Digraph, cm: CipMol, parent, atom: int): int =
  var visit = g.nodes[parent].visit
  let distance = g.nodes[parent].distance + 1
  visit[atom] = int16(distance)
  g.addNode(cm, visit, atom, fraction(cm.mol.atoms[atom].element), distance, {})

proc newTerminalChild(
    g: var Digraph, cm: CipMol, parent, atom: int, flag: NodeFlag
): int =
  ## A duplicate of `atom`, or an implicit hydrogen (`atom` = -1).
  let parentNode = g.nodes[parent]
  let distance =
    if flag in {nfRingDuplicate, nfBondDuplicate}:
      int(parentNode.visit[atom])
    else:
      parentNode.distance + 1
  if flag == nfBondDuplicate:
    let average = cm.fractions[parentNode.atom]
    if average.denominator > 1:
      return g.addNode(cm, @[], atom, average, distance, {flag})
  let element =
    if atom < 0:
      1
    else:
      cm.mol.atoms[atom].element
  g.addNode(cm, @[], atom, fraction(element), distance, {flag})

proc expand(g: var Digraph, cm: CipMol, nodeIndex: int) =
  ## Adds a node's children: neighbours not yet on its path, duplicates
  ## for ring closures and multiple bonds, and implicit hydrogens.
  let atom = g.nodes[nodeIndex].atom
  let nodeEdges = g.nodes[nodeIndex].edges
  let previousBond =
    if nodeEdges.len > 0 and g.edges[nodeEdges[0]].begNode != nodeIndex:
      g.edges[nodeEdges[0]].bond
    else:
      -1
  if g.nodes.len >= maxNodeCount:
    raise newException(TooManyNodesError, "CIP digraph too large")
  let anionic = cm.mol.atoms[atom].charge < 0 and cm.fractions[atom].denominator > 1
  for (neighbour, bondIndex) in cm.mol.adj[atom]:
    let extraBonds = cm.bondOrders[bondIndex] - 1
    if g.nodes[nodeIndex].visit[neighbour] == 0:
      let child = g.newChild(cm, nodeIndex, neighbour)
      g.addEdge(nodeIndex, bondIndex, child)
      if nodeIndex != g.origin:
        if anionic:
          let duplicate = g.newTerminalChild(cm, nodeIndex, neighbour, nfBondDuplicate)
          g.addEdge(nodeIndex, bondIndex, duplicate)
        else:
          for k in 0 ..< extraBonds:
            let duplicate =
              g.newTerminalChild(cm, nodeIndex, neighbour, nfBondDuplicate)
            g.addEdge(nodeIndex, bondIndex, duplicate)
    elif bondIndex == previousBond:
      # the multiple bond back to the parent
      if g.nodes[g.origin].atom != neighbour:
        for k in 0 ..< extraBonds:
          let duplicate = g.newTerminalChild(cm, nodeIndex, neighbour, nfBondDuplicate)
          g.addEdge(nodeIndex, bondIndex, duplicate)
    else:
      # a ring closure
      let duplicate = g.newTerminalChild(cm, nodeIndex, neighbour, nfRingDuplicate)
      g.addEdge(nodeIndex, bondIndex, duplicate)
      if anionic:
        let bondDuplicate =
          g.newTerminalChild(cm, nodeIndex, neighbour, nfBondDuplicate)
        g.addEdge(nodeIndex, bondIndex, bondDuplicate)
      else:
        for k in 0 ..< extraBonds:
          let bondDuplicate =
            g.newTerminalChild(cm, nodeIndex, neighbour, nfBondDuplicate)
          g.addEdge(nodeIndex, bondIndex, bondDuplicate)
  for k in 0 ..< cm.hydrogens[atom]:
    let hydrogen = g.newTerminalChild(cm, nodeIndex, -1, nfImplicitH)
    g.addEdge(nodeIndex, -1, hydrogen)

proc edgesOf(g: var Digraph, cm: CipMol, nodeIndex: int): seq[int] =
  ## A node's edges, expanding it first if needed.
  if nfExpanded notin g.nodes[nodeIndex].flags:
    g.nodes[nodeIndex].flags.incl nfExpanded
    g.expand(cm, nodeIndex)
  g.nodes[nodeIndex].edges

proc edgesToAtom(g: var Digraph, cm: CipMol, nodeIndex, atom: int): seq[int] =
  ## A node's edges (to non-duplicates) that touch `atom`.
  for edgeIndex in g.edgesOf(cm, nodeIndex):
    let edge = g.edges[edgeIndex]
    if g.nodes[edge.endNode].isDuplicate:
      continue
    if g.nodes[edge.begNode].atom == atom or g.nodes[edge.endNode].atom == atom:
      result.add edgeIndex

proc nonTerminalOutEdges(g: var Digraph, cm: CipMol, nodeIndex: int): seq[int] =
  for edgeIndex in g.edgesOf(cm, nodeIndex):
    let edge = g.edges[edgeIndex]
    if edge.begNode == nodeIndex and not g.isTerminal(edge.endNode):
      result.add edgeIndex

proc nodesOfAtom(g: var Digraph, cm: CipMol, atom: int): seq[int] =
  ## Every node for `atom`, breadth-first from the current root (expanding
  ## the whole digraph).
  var queue = @[g.root]
  var position = 0
  while position < queue.len:
    let nodeIndex = queue[position]
    inc position
    if g.nodes[nodeIndex].atom == atom:
      result.add nodeIndex
    for edgeIndex in g.edgesOf(cm, nodeIndex):
      if g.edges[edgeIndex].begNode == nodeIndex:
        queue.add g.edges[edgeIndex].endNode

func seenAtom(g: Digraph, atom: int): bool =
  for node in g.nodes:
    if node.atom == atom:
      return true
  false

proc changeRoot(g: var Digraph, cm: CipMol, newRoot: int) =
  ## Re-roots the digraph by reversing the edges on the path to the root.
  var toFlip: seq[int]
  var queue = @[newRoot]
  var position = 0
  while position < queue.len:
    let nodeIndex = queue[position]
    inc position
    for edgeIndex in g.edgesOf(cm, nodeIndex):
      if g.edges[edgeIndex].endNode == nodeIndex:
        toFlip.add edgeIndex
        queue.add g.edges[edgeIndex].begNode
  for edgeIndex in toFlip:
    swap(g.edges[edgeIndex].begNode, g.edges[edgeIndex].endNode)
  g.root = newRoot

proc initDigraph(cm: CipMol, atom: int): Digraph =
  var visit = newSeq[int16](cm.mol.numAtoms)
  visit[atom] = 1
  result.rule6Reference = -1
  result.origin =
    result.addNode(cm, visit, atom, fraction(cm.mol.atoms[atom].element), 1, {})
  result.root = result.origin

# ---------------------------------------------------------------------------
# sequence rules

func referenceOf(descriptor: Descriptor): Descriptor =
  ## The "R-like" or "S-like" class of a descriptor (for like/unlike).
  case descriptor
  of dR, dSeqCis: dR
  of dS, dSeqTrans: dS
  else: dNone

type PairList = object ## descriptors, as like/unlike to the first one
  descriptors: seq[Descriptor]

func addDescriptor(pairs: var PairList, descriptor: Descriptor) =
  if descriptor in {dR, dS, dSeqTrans, dSeqCis}:
    pairs.descriptors.add referenceOf(descriptor)

func initPairList(reference: Descriptor): PairList =
  result.addDescriptor(reference)

func compareTo(a, b: PairList): int =
  if a.descriptors.len != b.descriptors.len:
    raise newException(ValueError, "descriptor lists should be the same length")
  if a.descriptors.len == 0:
    return 0
  let aReference = a.descriptors[0]
  let bReference = b.descriptors[0]
  for i in 1 ..< a.descriptors.len:
    if aReference == a.descriptors[i] and bReference != b.descriptors[i]:
      return 1
    if aReference != a.descriptors[i] and bReference == b.descriptors[i]:
      return -1
  0

func threeWay[T](x, y: T): int =
  if x < y:
    -1
  elif x == y:
    0
  else:
    1

func sorterRules(rule: Rule): seq[Rule] =
  ## The rules that rank a node's branches for `rule`: a rule in a set
  ## ranks with itself and the rules before it; a rule set, or a rule 4b/5
  ## copy with a reference descriptor, by itself.
  if rule.kind == ruleSet or rule.reference != dNone:
    return @[rule]
  for kind in rule1a .. rule.kind:
    result.add Rule(kind: kind)

proc recursiveCompare(g: var Digraph, cm: CipMol, rule: Rule, a, b: int): int

proc prioritize(
  g: var Digraph,
  cm: CipMol,
  rules: seq[Rule],
  node: int,
  edges: var seq[int],
  deep = true,
): Priority

proc groupsOf(
  g: var Digraph, cm: CipMol, rules: seq[Rule], sorted: seq[int]
): seq[seq[int]]

proc compareRule(g: var Digraph, cm: CipMol, rule: Rule, a, b: int): int

proc ruleSort(
    g: var Digraph, cm: CipMol, rule: Rule, node: int, edges: var seq[int], deep = true
): Priority =
  prioritize(g, cm, sorterRules(rule), node, edges, deep)

proc comparison(g: var Digraph, cm: CipMol, rule: Rule, a, b: int, deep: bool): int =
  if rule.kind == ruleSet:
    return compareRule(g, cm, rule, a, b)
  if deep:
    recursiveCompare(g, cm, rule, a, b)
  else:
    compareRule(g, cm, rule, a, b)

proc compareSubstituents(
    g: var Digraph, cm: CipMol, rules: seq[Rule], node, a, b: int, deep: bool
): int =
  ## The edge back to the parent ranks first; others by `rules` in turn.
  let aOut = g.edges[a].begNode == node
  let bOut = g.edges[b].begNode == node
  if not aOut and bOut:
    return 1
  if aOut and not bOut:
    return -1
  for rule in rules:
    let value = comparison(g, cm, rule, a, b, deep)
    if value != 0:
      return value
  0

proc prioritize(
    g: var Digraph,
    cm: CipMol,
    rules: seq[Rule],
    node: int,
    edges: var seq[int],
    deep = true,
): Priority =
  ## Sorts `edges` highest priority first (insertion sort, as RDKit).
  var unique = true
  var numPseudoAsymmetric = 0
  for i in 0 ..< edges.len:
    var j = i
    while j > 0:
      let value = compareSubstituents(g, cm, rules, node, edges[j - 1], edges[j], deep)
      if value < -1 or value > 1:
        inc numPseudoAsymmetric
      if value < 0:
        swap(edges[j], edges[j - 1])
      else:
        if value == 0:
          unique = false
        break
      dec j
  Priority(unique: unique, pseudoAsymmetric: numPseudoAsymmetric == 1)

proc groupsOf(
    g: var Digraph, cm: CipMol, rules: seq[Rule], sorted: seq[int]
): seq[seq[int]] =
  ## Sorted edges split into runs of equal priority.
  var previous = -1
  for edgeIndex in sorted:
    if previous < 0 or
        compareSubstituents(
          g, cm, rules, g.edges[previous].begNode, previous, edgeIndex, true
        ) != 0:
      result.add @[]
    previous = edgeIndex
    result[^1].add edgeIndex

proc recursiveCompare(g: var Digraph, cm: CipMol, rule: Rule, a, b: int): int =
  ## Compares two branches by one rule, shell by shell outwards.
  result = compareRule(g, cm, rule, a, b)
  if result != 0:
    return
  var aQueue = @[a]
  var bQueue = @[b]
  var position = 0
  while position < aQueue.len and position < bQueue.len:
    let aEdge = aQueue[position]
    let bEdge = bQueue[position]
    inc position
    let aNode = g.edges[aEdge].endNode
    let bNode = g.edges[bEdge].endNode
    var aEdges = g.edgesOf(cm, aNode)
    var bEdges = g.edgesOf(cm, bNode)
    discard ruleSort(g, cm, rule, aNode, aEdges, false)
    discard ruleSort(g, cm, rule, bNode, bEdges, false)
    let sizeDifference = threeWay(aEdges.len, bEdges.len)
    for k in 0 ..< min(aEdges.len, bEdges.len):
      if g.edges[aEdges[k]].endNode == aNode:
        continue # the edge back up
      let value = compareRule(g, cm, rule, aEdges[k], bEdges[k])
      if value != 0:
        return value
    if sizeDifference != 0:
      return sizeDifference
    discard ruleSort(g, cm, rule, aNode, aEdges)
    discard ruleSort(g, cm, rule, bNode, bEdges)
    for k in 0 ..< min(aEdges.len, bEdges.len):
      if g.edges[aEdges[k]].endNode == aNode:
        continue
      let value = compareRule(g, cm, rule, aEdges[k], bEdges[k])
      if value != 0:
        return value
      aQueue.add aEdges[k]
      bQueue.add bEdges[k]
  result = 0

# rule 4b and rule 5: like/unlike pairs of descriptors

func referenceSorter(rule, replacement: Rule): seq[Rule] =
  ## `rule`'s sorter with `rule` replaced by a copy with a reference.
  for r in sorterRules(rule):
    if r.kind != rule.kind:
      result.add r
  result.add replacement

proc fillPairs(
    g: var Digraph, cm: CipMol, rule: Rule, start: int, pairs: var PairList
) =
  ## Adds the descriptors met breadth-first from `start`, branches ranked
  ## around the list's reference descriptor.
  let sorter =
    referenceSorter(rule, Rule(kind: rule.kind, reference: pairs.descriptors[0]))
  var queue = @[start]
  var position = 0
  while position < queue.len:
    let nodeIndex = queue[position]
    inc position
    pairs.addDescriptor(g.nodes[nodeIndex].aux)
    var edges = g.edgesOf(cm, nodeIndex)
    discard prioritize(g, cm, sorter, nodeIndex, edges)
    for edgeIndex in edges:
      let edge = g.edges[edgeIndex]
      if edge.begNode == nodeIndex and not g.isTerminal(edge.endNode):
        queue.add edge.endNode

func compareWithReference(g: Digraph, rule: Rule, a, b: int): int =
  ## Below the root, a rule 4b/5 copy prefers descriptors like its
  ## reference.
  if rule.reference == dNone:
    return 0
  let aDescriptor = g.nodes[g.edges[a].endNode].aux
  let bDescriptor = g.nodes[g.edges[b].endNode].aux
  if aDescriptor notin {dNone, dNotStereo} and bDescriptor notin {dNone, dNotStereo}:
    let aLike = referenceOf(rule.reference) == referenceOf(aDescriptor)
    let bLike = referenceOf(rule.reference) == referenceOf(bDescriptor)
    if aLike and not bLike:
      return 1
    if bLike and not aLike:
      return -1
  0

func referenceFromNodes(
    g: Digraph, nodes: seq[int], descriptors: var seq[Descriptor]
): bool =
  ## The more common descriptor class among `nodes` (both if tied), if any.
  var right = 0
  var left = 0
  for nodeIndex in nodes:
    case g.nodes[nodeIndex].aux
    of dR, dSeqCis:
      inc right
    of dS, dSeqTrans:
      inc left
    else:
      discard
  if right + left == 0:
    return false
  if right > left:
    descriptors.add dR
  elif right < left:
    descriptors.add dS
  else:
    descriptors.add dR
    descriptors.add dS
  true

proc nextLevel(
    g: var Digraph, cm: CipMol, rule: Rule, previous: seq[seq[int]]
): seq[seq[int]] =
  ## The next shell of nodes, grouped by equal priority.
  let sorter = sorterRules(rule)
  for nodes in previous:
    var groupsPerNode: seq[seq[seq[int]]]
    for nodeIndex in nodes:
      var edges = g.nonTerminalOutEdges(cm, nodeIndex)
      discard prioritize(g, cm, sorter, nodeIndex, edges)
      groupsPerNode.add groupsOf(g, cm, sorter, edges)
    if groupsPerNode.len == 0:
      continue
    let size = groupsPerNode[0].len
    for groups in groupsPerNode:
      if groups.len != size:
        raise newException(ValueError, "CIP rule 4b: unequal groups")
    for i in 0 ..< size:
      var equal: seq[int]
      for groups in groupsPerNode:
        for edgeIndex in groups[i]:
          equal.add g.edges[edgeIndex].endNode
      if equal.len > 0:
        result.add equal

proc referenceDescriptors(
    g: var Digraph, cm: CipMol, rule: Rule, node: int
): seq[Descriptor] =
  ## The reference descriptor(s) of a branch: from the first shell holding
  ## any descriptors, the more common class.
  var level = @[@[node]]
  while level.len > 0:
    for nodes in level:
      if referenceFromNodes(g, nodes, result):
        return
    level = nextLevel(g, cm, rule, level)
  @[]

proc comparePairs(
    g: var Digraph,
    cm: CipMol,
    rule: Rule,
    a, b: int,
    aReference, bReference: Descriptor,
): int =
  let aSorter = referenceSorter(rule, Rule(kind: rule.kind, reference: aReference))
  let bSorter = referenceSorter(rule, Rule(kind: rule.kind, reference: bReference))
  var aQueue = @[a]
  var bQueue = @[b]
  var position = 0
  while position < aQueue.len and position < bQueue.len:
    let aNode = aQueue[position]
    let bNode = bQueue[position]
    inc position
    let aDescriptor = referenceOf(g.nodes[aNode].aux)
    let bDescriptor = referenceOf(g.nodes[bNode].aux)
    if aDescriptor == aReference and bDescriptor != bReference:
      return 1
    if aDescriptor != aReference and bDescriptor == bReference:
      return -1
    var edges = g.edgesOf(cm, aNode)
    discard prioritize(g, cm, aSorter, aNode, edges)
    for edgeIndex in edges:
      let edge = g.edges[edgeIndex]
      if edge.begNode == aNode and not g.isTerminal(edge.endNode):
        aQueue.add edge.endNode
    edges = g.edgesOf(cm, bNode)
    discard prioritize(g, cm, bSorter, bNode, edges)
    for edgeIndex in edges:
      let edge = g.edges[edgeIndex]
      if edge.begNode == bNode and not g.isTerminal(edge.endNode):
        bQueue.add edge.endNode
  0

proc compareRule4b(g: var Digraph, cm: CipMol, rule: Rule, a, b: int): int =
  let aBeg = g.edges[a].begNode
  let bBeg = g.edges[b].begNode
  if g.root != aBeg or g.root != bBeg:
    return compareWithReference(g, rule, a, b)
  let aEnd = g.edges[a].endNode
  let bEnd = g.edges[b].endNode
  var aLists, bLists: seq[PairList]
  for descriptor in referenceDescriptors(g, cm, rule, aEnd):
    aLists.add initPairList(descriptor)
  for descriptor in referenceDescriptors(g, cm, rule, bEnd):
    bLists.add initPairList(descriptor)
  if (aLists.len == 0) != (bLists.len == 0):
    raise newException(ValueError, "CIP rule 4b: branches should be equivalent")
  if aLists.len == 1:
    return comparePairs(
      g, cm, rule, aEnd, bEnd, aLists[0].descriptors[0], bLists[0].descriptors[0]
    )
  if aLists.len > 1:
    for pairs in aLists.mitems:
      fillPairs(g, cm, rule, aEnd, pairs)
    for pairs in bLists.mitems:
      fillPairs(g, cm, rule, bEnd, pairs)
    # highest first
    aLists.sort(
      proc(x, y: PairList): int =
        compareTo(y, x)
    )
    bLists.sort(
      proc(x, y: PairList): int =
        compareTo(y, x)
    )
    for i in 0 ..< aLists.len:
      let value = compareTo(aLists[i], bLists[i])
      if value != 0:
        return value
  0

proc compareRule5(g: var Digraph, cm: CipMol, rule: Rule, a, b: int): int =
  let aBeg = g.edges[a].begNode
  let bBeg = g.edges[b].begNode
  if g.root != aBeg or g.root != bBeg:
    return compareWithReference(g, rule, a, b)
  let aEnd = g.edges[a].endNode
  let bEnd = g.edges[b].endNode
  var listRA = initPairList(dR)
  var listRB = initPairList(dR)
  var listSA = initPairList(dS)
  var listSB = initPairList(dS)
  fillPairs(g, cm, rule, aEnd, listRA)
  fillPairs(g, cm, rule, aEnd, listSA)
  fillPairs(g, cm, rule, bEnd, listRB)
  fillPairs(g, cm, rule, bEnd, listSB)
  let compareR = compareTo(listRA, listRB)
  let compareS = compareTo(listSA, listSB)
  if compareR < 0:
    return (if compareS < 0: -1 else: -2)
  if compareR > 0:
    return (if compareS > 0: 1 else: 2)
  0

func ordinal3(descriptor: Descriptor): int =
  case descriptor
  of dE: 1
  of dZ: 2
  else: 0

func ordinal4a(descriptor: Descriptor): int =
  case descriptor
  of dNone, dUnknown, dNotStereo: 0
  of dPseudoR, dPseudoS, dE, dZ: 1
  of dR, dS, dSeqTrans, dSeqCis: 2

func ordinal4c(descriptor: Descriptor): int =
  case descriptor
  of dPseudoR: 2
  of dPseudoS: 1
  else: 0

proc compareRule(g: var Digraph, cm: CipMol, rule: Rule, a, b: int): int =
  ## One rule (or each rule of a set, fully) on two edges' end nodes.
  let aNode = g.nodes[g.edges[a].endNode]
  let bNode = g.nodes[g.edges[b].endNode]
  case rule.kind
  of rule1a:
    compareFractions(aNode.atomicNumber, bNode.atomicNumber)
  of rule1b:
    let aRing = nfRingDuplicate in aNode.flags
    let bRing = nfRingDuplicate in bNode.flags
    if aRing and bRing:
      -threeWay(aNode.distance, bNode.distance)
    elif aRing:
      1
    elif bRing:
      -1
    else:
      0
  of rule2:
    let aElement = elementOf(cm, aNode)
    let bElement = elementOf(cm, bNode)
    if aElement == 0 and bElement == 0:
      0
    elif aElement == 0 or bElement == 0:
      threeWay(aElement, bElement)
    elif massNumber(cm, aNode) == 0 and massNumber(cm, bNode) == 0:
      0
    else:
      threeWay(aNode.atomicMass, bNode.atomicMass)
  of rule3:
    threeWay(ordinal3(aNode.aux), ordinal3(bNode.aux))
  of rule4a:
    # (descriptors on bonds are never set, as in RDKit)
    threeWay(ordinal4a(aNode.aux), ordinal4a(bNode.aux))
  of rule4b:
    compareRule4b(g, cm, rule, a, b)
  of rule4c:
    threeWay(ordinal4c(aNode.aux), ordinal4c(bNode.aux))
  of rule5:
    compareRule5(g, cm, rule, a, b)
  of rule6:
    let reference = g.rule6Reference
    if reference < 0:
      0
    elif aNode.atom == reference and bNode.atom != reference:
      2
    elif aNode.atom != reference and bNode.atom == reference:
      -2
    else:
      0
  of ruleSet:
    var value = 0
    for kind in rule1a .. RuleKind(rule.numSubRules - 1):
      value = recursiveCompare(g, cm, Rule(kind: kind), a, b)
      if value != 0:
        break
    value

# ---------------------------------------------------------------------------
# labelling

proc tetrahedralLabel(
    g: var Digraph, cm: CipMol, centre, node: int, rules: Rule
): Descriptor =
  ## R/S (or r/s) of the centre at `node`, the digraph rooted there.
  var edges = g.edgesOf(cm, node)
  if edges.len < 3:
    return dNotStereo
  let sorter = @[rules]
  var priority = prioritize(g, cm, sorter, node, edges)
  if not priority.unique:
    if edges.len != 4 or rules.numSubRules == 3:
      return dUnknown
    let groups = groupsOf(g, cm, sorter, edges)
    if groups.len == 2:
      g.rule6Reference = g.nodes[g.edges[edges[1]].endNode].atom
      priority = prioritize(g, cm, sorter, node, edges)
      g.rule6Reference = -1
    elif groups.len == 1:
      g.rule6Reference = g.nodes[g.edges[edges[0]].endNode].atom
      discard prioritize(g, cm, sorter, node, edges)
      let firstOrder = edges
      g.rule6Reference = g.nodes[g.edges[edges[1]].endNode].atom
      priority = prioritize(g, cm, sorter, node, edges)
      g.rule6Reference = -1
      if permutationParity(firstOrder, edges) == 1:
        return dUnknown
    if not priority.unique:
      return dUnknown
  # the neighbours by priority, then the H or lone pair
  var byPriority: seq[int]
  for edgeIndex in edges:
    let endNode = g.nodes[g.edges[edgeIndex].endNode]
    if endNode.flags * {nfBondDuplicate, nfImplicitH} != {}:
      continue
    byPriority.add endNode.atom
  var reference = chiralReference(cm.mol, centre)
  if reference.len == 3:
    # a three-coordinate centre's lone pair: RDKit's labeller takes it to
    # follow the neighbours (its legacy ranking, before them), which is
    # why the two disagree on sulfoxides
    reference.add -2
  if reference.len != 4:
    return dUnknown
  let lowSlot = if reference[0] == -1: -1 else: -2
  if byPriority.len == 3:
    byPriority.add lowSlot
  if byPriority.len != 4:
    return dUnknown
  for x in byPriority:
    if x notin reference:
      return dUnknown
  # with the lowest priority first in the tag's frame, the other three
  # anticlockwise (`@`, ctCCW) from highest to lowest is S
  let anticlockwise =
    (cm.mol.atoms[centre].chiral == ctCCW) xor
    (permutationParity(reference, byPriority) == 1)
  if anticlockwise:
    (if priority.pseudoAsymmetric: dPseudoS else: dS)
  else:
    (if priority.pseudoAsymmetric: dPseudoR else: dR)

func internalEdge(g: Digraph, edges: seq[int], focus1, focus2: int): int =
  for edgeIndex in edges:
    let edge = g.edges[edgeIndex]
    if g.nodes[edge.begNode].isDuplicate or g.nodes[edge.endNode].isDuplicate:
      continue
    let begAtom = g.nodes[edge.begNode].atom
    let endAtom = g.nodes[edge.endNode].atom
    if (begAtom == focus1 and endAtom == focus2) or
        (begAtom == focus2 and endAtom == focus1):
      return edgeIndex
  -1

func withoutInternalEdges(g: Digraph, edges: seq[int], focus1, focus2: int): seq[int] =
  for edgeIndex in edges:
    let edge = g.edges[edgeIndex]
    let begAtom = g.nodes[edge.begNode].atom
    let endAtom = g.nodes[edge.endNode].atom
    if not (
      (begAtom == focus1 and endAtom == focus2) or
      (begAtom == focus2 and endAtom == focus1)
    ):
      result.add edgeIndex

proc doubleBondLabel(
    g: var Digraph, cm: CipMol, config: Config, root1: int, rules: Rule
): Descriptor =
  ## E/Z (or seqcis/seqtrans) of a double bond with one end at `root1`.
  let focus1 = config.foci[0]
  let focus2 = config.foci[1]
  let internal = internalEdge(g, g.edgesOf(cm, root1), focus1, focus2)
  if internal < 0:
    return dUnknown
  let root2 = g.otherEnd(internal, root1)
  var edges1 = withoutInternalEdges(g, g.edgesOf(cm, root1), focus1, focus2)
  var edges2 = withoutInternalEdges(g, g.edgesOf(cm, root2), focus1, focus2)
  var carriers = config.carriers
  if g.nodes[root1].atom == focus2:
    swap(carriers[0], carriers[1])
  var cis = config.cis
  let sorter = @[rules]
  g.changeRoot(cm, root1)
  let priority1 = prioritize(g, cm, sorter, root1, edges1)
  if not priority1.unique and rules.numSubRules != 3:
    return dUnknown
  if edges1.len > 1 and carriers[0] != g.nodes[g.edges[edges1[0]].endNode].atom:
    cis = not cis
  g.changeRoot(cm, root2)
  let priority2 = prioritize(g, cm, sorter, root2, edges2)
  if not priority2.unique or not priority1.unique:
    return dUnknown
  if edges2.len > 1 and carriers[1] != g.nodes[g.edges[edges2[0]].endNode].atom:
    cis = not cis
  let pseudo = priority1.pseudoAsymmetric != priority2.pseudoAsymmetric
  if cis:
    (if pseudo: dSeqCis else: dZ)
  else:
    (if pseudo: dSeqTrans else: dE)

proc labelAt(
    config: Config, g: var Digraph, cm: CipMol, node: int, rules: Rule
): Descriptor =
  ## `config`'s descriptor at `node` of digraph `g` (its own or another's).
  case config.kind
  of ckTetrahedral:
    g.changeRoot(cm, node)
    tetrahedralLabel(g, cm, config.foci[0], node, rules)
  of ckDoubleBond:
    doubleBondLabel(g, cm, config, node, rules)

proc labelOwn(config: var Config, cm: CipMol, rules: Rule): Descriptor =
  if config.digraph.root != config.digraph.origin:
    config.digraph.changeRoot(cm, config.digraph.origin)
  labelAt(config, config.digraph, cm, config.digraph.origin, rules)

proc labelAuxiliary(configs: var seq[Config], cm: CipMol, centre: int) =
  ## Labels every other stereo element where it occurs in `centre`'s
  ## digraph, from the farthest inwards.
  var auxiliary: seq[(int, int, int)] # (distance, node, config)
  for k in 0 ..< configs.len:
    if k == centre:
      continue
    let foci = configs[k].foci
    var seen = false
    for focus in foci:
      if configs[centre].digraph.seenAtom(focus):
        seen = true
    if not seen:
      continue
    for nodeIndex in configs[centre].digraph.nodesOfAtom(cm, foci[0]):
      if configs[centre].digraph.nodes[nodeIndex].isDuplicate:
        continue
      var low = nodeIndex
      if foci.len == 2:
        for edgeIndex in configs[centre].digraph.edgesToAtom(cm, nodeIndex, foci[1]):
          let other = configs[centre].digraph.otherEnd(edgeIndex, nodeIndex)
          if configs[centre].digraph.nodes[other].distance <
              configs[centre].digraph.nodes[nodeIndex].distance:
            low = other
      if not configs[centre].digraph.nodes[low].isDuplicate:
        auxiliary.add (configs[centre].digraph.nodes[low].distance, low, k)
  auxiliary.sort(order = SortOrder.Descending)
  var queue: seq[(int, Descriptor)]
  var previousDistance = high(int)
  for (distance, nodeIndex, k) in auxiliary:
    if distance < previousDistance:
      for (queued, descriptor) in queue:
        configs[centre].digraph.nodes[queued].aux = descriptor
      queue.setLen 0
      previousDistance = distance
    let descriptor =
      labelAt(configs[k], configs[centre].digraph, cm, nodeIndex, allRules)
    queue.add (nodeIndex, descriptor)
  for (queued, descriptor) in queue:
    configs[centre].digraph.nodes[queued].aux = descriptor

func toCipLabel(descriptor: Descriptor): CipLabel =
  case descriptor
  of dR: clR
  of dS: clS
  of dPseudoR: clPseudoR
  of dPseudoS: clPseudoS
  of dE: clE
  of dZ: clZ
  of dSeqCis: clSeqCis
  of dSeqTrans: clSeqTrans
  else: clNone

proc cipLabels*(m: Mol): CipLabels =
  ## R/S (r/s for pseudoasymmetric centres) for each stereocentre and E/Z
  ## for each stereo double bond, by the full CIP rules (as RDKit's
  ## `rdCIPLabeler.AssignCIPLabels`). Elements that turn out not to be
  ## stereogenic by the rules get `clNone`.
  result = initCipLabels(m.numAtoms, m.numBonds)
  if not hasStereo(m):
    return
  let cm = initCipMol(m)
  var configs: seq[Config]
  for i in 0 ..< m.numAtoms:
    if m.atoms[i].chiral != ctNone:
      configs.add Config(kind: ckTetrahedral, foci: @[i], digraph: initDigraph(cm, i))
  for bondIndex, bond in m.bonds:
    if bond.stereo != bsNone:
      configs.add Config(
        kind: ckDoubleBond,
        foci: @[bond.a, bond.b],
        carriers: @[bond.stereoAtoms[0], bond.stereoAtoms[1]],
        cis: bond.stereo == bsCis,
        bondIndex: bondIndex,
        digraph: initDigraph(cm, bond.a),
      )
  for k in 0 ..< configs.len:
    try:
      var descriptor = labelOwn(configs[k], cm, constitutionalRules)
      if descriptor == dUnknown:
        labelAuxiliary(configs, cm, k)
        descriptor = labelOwn(configs[k], cm, allRules)
      configs[k].label = descriptor
    except TooManyNodesError:
      configs[k].label = dUnknown
  for config in configs:
    case config.kind
    of ckTetrahedral:
      result.atoms[config.foci[0]] = toCipLabel(config.label)
    of ckDoubleBond:
      result.bonds[config.bondIndex] = toCipLabel(config.label)
