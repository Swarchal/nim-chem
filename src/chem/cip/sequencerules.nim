## The CIP sequence rules (1a to 6) for the exact CIP labeller
## (`exactcip`): comparing two branches of a digraph, and sorting the
## substituents of a node by priority.

import std/algorithm
import ./digraph

func referenceOf(descriptor: Descriptor): Descriptor =
  ## The "R-like" or "S-like" class of a descriptor (for like/unlike).
  case descriptor
  of dR, dSeqCis: dR
  of dS, dSeqTrans: dS
  else: dNone

type PairList* = object ## descriptors, as like/unlike to the first one
  descriptors*: seq[Descriptor]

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

proc prioritise*(
  g: var Digraph,
  cm: CipMol,
  rules: seq[Rule],
  node: int,
  edges: var seq[int],
  deep = true,
): Priority

proc groupsOf*(
  g: var Digraph, cm: CipMol, rules: seq[Rule], sorted: seq[int]
): seq[seq[int]]

proc compareRule(g: var Digraph, cm: CipMol, rule: Rule, a, b: int): int

proc ruleSort(
    g: var Digraph, cm: CipMol, rule: Rule, node: int, edges: var seq[int], deep = true
): Priority =
  prioritise(g, cm, sorterRules(rule), node, edges, deep)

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

proc prioritise*(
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

proc groupsOf*(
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
    discard prioritise(g, cm, sorter, nodeIndex, edges)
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
      discard prioritise(g, cm, sorter, nodeIndex, edges)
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
    discard prioritise(g, cm, aSorter, aNode, edges)
    for edgeIndex in edges:
      let edge = g.edges[edgeIndex]
      if edge.begNode == aNode and not g.isTerminal(edge.endNode):
        aQueue.add edge.endNode
    edges = g.edgesOf(cm, bNode)
    discard prioritise(g, cm, bSorter, bNode, edges)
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
