## The hierarchical digraphs the exact CIP labeller (`exactcip`) compares
## substituents on: the molecule with its Kekulé bond orders and "mancude"
## atomic numbers precomputed, and a digraph grown outwards from a stereo
## element only as far as comparisons need.

import ../core/[mol, valence, rings, aromaticity, isotopes, rdkitdata]

const maxNodeCount = 100_000

type
  Descriptor* = enum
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

  Fraction* = object ## an atomic number, possibly averaged
    numerator*, denominator*: int

  NodeFlag* = enum
    nfExpanded ## its edges have been added
    nfRingDuplicate ## a duplicate of an atom met again through a ring
    nfBondDuplicate ## a duplicate for a multiple bond
    nfImplicitH ## an implicit hydrogen (no atom)

  Node* = object
    atom*: int ## atom index, or -1 for an implicit hydrogen
    distance*: int ## from the root, which is at distance 1
    atomicNumber*: Fraction
    atomicMass*: float ## 0 for duplicates
    aux*: Descriptor ## auxiliary descriptor of a stereo element here
    flags*: set[NodeFlag]
    edges*: seq[int] ## edge indices; the edge to the parent comes first
    visit*: seq[int16]
      ## per atom, the distance (+1) at which it is on the path from the
      ## root to this node, or 0; empty for duplicates and hydrogens

  Edge* = object
    begNode*, endNode*: int ## directed away from the current root
    bond*: int ## bond index, -1 for an implicit hydrogen

  Digraph* = object
    nodes*: seq[Node]
    edges*: seq[Edge]
    origin*: int ## the node of the stereo element's (first) atom
    root*: int ## the current root (changed while labelling others)
    rule6Reference*: int ## atom that rule 6 prefers, or -1

  CipMol* = object ## the molecule, with what the digraphs need precomputed
    mol*: Mol
    bondOrders*: seq[int] ## Kekule bond orders
    fractions*: seq[Fraction] ## "mancude" atomic numbers
    hydrogens*: seq[int] ## H counts (not H atoms)

  RuleKind* = enum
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

  Rule* = object
    kind*: RuleKind
    reference*: Descriptor
      ## for a rule 4b or 5 used to rank around a reference descriptor
      ## (R or S); dNone otherwise
    numSubRules*: int ## ruleSet only

  Priority* = object
    unique*: bool ## all substituents distinct
    pseudoAsymmetric*: bool ## distinguished by rule 5 (or 6) only once

  ConfigKind* = enum
    ckTetrahedral
    ckDoubleBond

  Config* = object ## a stereo element to label
    kind*: ConfigKind
    foci*: seq[int] ## the centre, or the double bond's two atoms
    carriers*: seq[int] ## a double bond's reference atoms (`stereoAtoms`)
    cis*: bool ## a double bond's configuration relative to `carriers`
    bondIndex*: int
    digraph*: Digraph
    label*: Descriptor

  TooManyNodesError* = object of CatchableError

const
  constitutionalRules* = Rule(kind: ruleSet, numSubRules: 3)
  allRules* = Rule(kind: ruleSet, numSubRules: 9)

# ---------------------------------------------------------------------------
# fractions

func fraction(n: int): Fraction =
  Fraction(numerator: n, denominator: 1)

func compareFractions*(a, b: Fraction): int =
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
    for neighbour in m.neighbours(i):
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
      for neighbour in m.neighbours(i):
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
    for neighbour in m.neighbours(i):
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

proc initCipMol*(m: Mol): CipMol =
  result.mol = m
  var kekule = m
  try:
    kekulise(kekule)
  except KekuliseError:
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

func isDuplicate*(node: Node): bool =
  node.flags * {nfRingDuplicate, nfBondDuplicate} != {}

func isDuplicateOrH(node: Node): bool =
  node.flags * {nfRingDuplicate, nfBondDuplicate, nfImplicitH} != {}

func massNumber*(cm: CipMol, node: Node): int =
  if node.atom < 0 or node.isDuplicate:
    0
  else:
    cm.mol.atoms[node.atom].isotope

func elementOf*(cm: CipMol, node: Node): int =
  if node.atom < 0:
    1
  else:
    cm.mol.atoms[node.atom].element

func isTerminal*(g: Digraph, nodeIndex: int): bool =
  let node = g.nodes[nodeIndex]
  node.visit.len == 0 or (nfExpanded in node.flags and node.edges.len == 1)

func otherEnd*(g: Digraph, edgeIndex, nodeIndex: int): int =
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

proc edgesOf*(g: var Digraph, cm: CipMol, nodeIndex: int): seq[int] =
  ## A node's edges, expanding it first if needed.
  if nfExpanded notin g.nodes[nodeIndex].flags:
    g.nodes[nodeIndex].flags.incl nfExpanded
    g.expand(cm, nodeIndex)
  g.nodes[nodeIndex].edges

proc edgesToAtom*(g: var Digraph, cm: CipMol, nodeIndex, atom: int): seq[int] =
  ## A node's edges (to non-duplicates) that touch `atom`.
  for edgeIndex in g.edgesOf(cm, nodeIndex):
    let edge = g.edges[edgeIndex]
    if g.nodes[edge.endNode].isDuplicate:
      continue
    if g.nodes[edge.begNode].atom == atom or g.nodes[edge.endNode].atom == atom:
      result.add edgeIndex

proc nonTerminalOutEdges*(g: var Digraph, cm: CipMol, nodeIndex: int): seq[int] =
  for edgeIndex in g.edgesOf(cm, nodeIndex):
    let edge = g.edges[edgeIndex]
    if edge.begNode == nodeIndex and not g.isTerminal(edge.endNode):
      result.add edgeIndex

proc nodesOfAtom*(g: var Digraph, cm: CipMol, atom: int): seq[int] =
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

func seenAtom*(g: Digraph, atom: int): bool =
  for node in g.nodes:
    if node.atom == atom:
      return true
  false

proc changeRoot*(g: var Digraph, cm: CipMol, newRoot: int) =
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

proc initDigraph*(cm: CipMol, atom: int): Digraph =
  var visit = newSeq[int16](cm.mol.numAtoms)
  visit[atom] = 1
  result.rule6Reference = -1
  result.origin =
    result.addNode(cm, visit, atom, fraction(cm.mol.atoms[atom].element), 1, {})
  result.root = result.origin
