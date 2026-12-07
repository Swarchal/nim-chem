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
import ../core/[mol, valence, canon]
import ./[ciplabels, digraph, sequencerules]

proc tetrahedralLabel(
    g: var Digraph, cm: CipMol, centre, node: int, rules: Rule
): Descriptor =
  ## R/S (or r/s) of the centre at `node`, the digraph rooted there.
  var edges = g.edgesOf(cm, node)
  if edges.len < 3:
    return dNotStereo
  let sorter = @[rules]
  var priority = prioritise(g, cm, sorter, node, edges)
  if not priority.unique:
    if edges.len != 4 or rules.numSubRules == 3:
      return dUnknown
    let groups = groupsOf(g, cm, sorter, edges)
    if groups.len == 2:
      g.rule6Reference = g.nodes[g.edges[edges[1]].endNode].atom
      priority = prioritise(g, cm, sorter, node, edges)
      g.rule6Reference = -1
    elif groups.len == 1:
      g.rule6Reference = g.nodes[g.edges[edges[0]].endNode].atom
      discard prioritise(g, cm, sorter, node, edges)
      let firstOrder = edges
      g.rule6Reference = g.nodes[g.edges[edges[1]].endNode].atom
      priority = prioritise(g, cm, sorter, node, edges)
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
  let priority1 = prioritise(g, cm, sorter, root1, edges1)
  if not priority1.unique and rules.numSubRules != 3:
    return dUnknown
  if edges1.len > 1 and carriers[0] != g.nodes[g.edges[edges1[0]].endNode].atom:
    cis = not cis
  g.changeRoot(cm, root2)
  let priority2 = prioritise(g, cm, sorter, root2, edges2)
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
