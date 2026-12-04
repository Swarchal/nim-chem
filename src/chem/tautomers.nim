## Tautomers, as RDKit's `rdMolStandardize.TautomerEnumerator` finds and
## ranks them: `enumerateTautomers` applies RDKit's tautomer rules
## (moving an H along a path and swapping single and double bonds on it)
## until no new tautomer appears, `tautomerScore` is RDKit's score, and
## `canonicalTautomer` picks the best-scoring tautomer. `tautomerParent`
## and `superParent` are RDKit's `TautomerParent` and `SuperParent`.
##
## As in RDKit, stereo goes from every atom and bond that took part in a
## tautomer change (an L-amino acid loses its centre, since the C-H can
## move to the carbonyl), and the canonical tautomer is not necessarily
## the most stable one, only the same for every tautomer of a molecule.
##
## Differences from RDKit: it breaks ties between equally scored tautomers by
## its own canonical SMILES, which we can't reproduce, so we use ours (for an
## unsymmetrical benzimidazole the two N-H forms score the same, and the
## canonical tautomer can be the other one). The rules are matched against a
## Kekulé structure, which RDKit chooses by its canonical ranks; we port its
## kekulization but use our ranks, so in a few fused or macrocyclic systems
## the double bonds, and so the tautomers reached, differ. When RDKit stops
## at its limits (1,000 tautomers or rule applications, e.g. porphyrins) its
## result depends on the order it visits tautomers (by its SMILES); ours
## visits them in the order found. Custom scoring functions and RDKit's
## callbacks aren't supported.

import std/[algorithm, sequtils, tables]
import ./[mol, valence, rings, aromaticity, canon, stereo, query, smarts, substruct]
import ./[standardize, molstandardize]
import ./smiles/writer

type
  TautomerTransformDef* = tuple[name, smarts, bondOrders, charges: string]
    ## A tautomer rule as RDKit writes them: a SMARTS path whose first
    ## atom loses an H and whose last atom gains one; `bondOrders` gives
    ## the new order of each path bond (`-` `=` `#`), or if empty single
    ## and double bonds are swapped; `charges` gives a charge change per
    ## path atom (`+` `0` `-`), if any.

  TautomerTransform* = object ## A parsed tautomer rule.
    name*: string
    query*: Query
    bondOrders*: seq[BondOrder] ## per query bond; empty: swap single/double
    chargeChanges*: seq[int] ## per query atom; empty: no change

  TautomerScoreTerm = object
    score: int
    query: Query
    requiredElements: seq[int]
    connectivity: Query ## bond-order-blind version (no atoms: always relevant)

const defaultTautomerTransforms*: seq[TautomerTransformDef] = @[
  # RDKit's default tautomer rules (MolStandardize/TautomerCatalog/
  # tautomerTransforms.in, after Sitzmann et al. 2010; BSD licence), in
  # RDKit's order
  ("1,3 (thio)keto/enol f", "[CX4!H0R{0-2}]-[C;z{1-2}]=[O,S,Se,Te;X1]", "", ""),
  ("1,3 (thio)keto/enol r", "[O,S,Se,Te;X2!H0]-[#6;z{1-2}]=[C,cz{0-1}R{0-1}]", "", ""),
  ("1,5 (thio)keto/enol f", "[CX4z0,NX3;!H0]-[C]=[C][Cz1H0]=[O,S,Se,Te;X1]", "", ""),
  ("1,5 (thio)keto/enol r", "[O,S,Se,Te;X2!H0]-[Cz1H0]=[C]-[C]=[Cz0,N]", "", ""),
  ("aliphatic imine f", "[CX4R{0-2}!H0]-[Cz1]=[NX2;N!H0,$(N-a)]", "", ""),
  ("aliphatic imine r", "[NX3;NH2,$([NH1]-a)]-[C;z{1-2}]=[CX3]", "", ""),
  ("special imine f", "[Nz0!H0]-[C]=[Cz0X3R0]", "", ""),
  ("special imine r", "[Cz0R0X4!H0]-[c]=[nz0]", "", ""),
  ("special imine r2", "[Cz0R0X4!H0]-[cr6](=[cr6])-[nr6H0z0]", "==-", ""),
  ("1,3 aromatic heteroatom H shift f", "[#7+0!H0]-[#6R1]=[O,#7X2+0]", "", ""),
  ("1,3 aromatic heteroatom H shift", "[O,#7+0;!H0]-[#6R1]=[#7+0X2]", "", ""),
  (
    "1,3 heteroatom H shift",
    "[#7+0,S,O,Se,Te;!H0]-[#7X2,#6,#15X3H0]=[#7+0,#16,#8,Se,Te]", "", "",
  ),
  (
    "1,5 aromatic heteroatom H shift",
    "[#7+0,#16,#8;!H0]-[#6,#7]=[#6]-[#6,#7]=[#7+0,#16,#8;H0]", "", "",
  ),
  (
    "1,5 aromatic heteroatom H shift",
    "[#7+0,#16,#8,Se,Te;!H0]-[#6,nX2]=[#6,nX2]-[#6,#7X2]=[#7X2+0,S,O,Se,Te]", "", "",
  ),
  (
    "1,5 aromatic heteroatom H shift r",
    "[#7+0,S,O,Se,Te;!H0]-[#6,#7X2]=[#6,nX2]-[#6,nX2]=[#7+0,#16,#8,Se,Te]", "", "",
  ),
  (
    "1,7 aromatic heteroatom H shift f",
    "[#7+0,#8,#16,Se,Te;!H0]-[#6,#7X2]=[#6,#7X2]-[#6,#7X2]=[#6]-[#6,#7X2]" &
      "=[#7X2+0,S,O,Se,Te,Cz0X3]",
    "",
    "",
  ),
  (
    "1,7 aromatic heteroatom H shift r",
    "[#7+0,S,O,Se,Te,Cz0X4;!H0]-[#6,#7X2]=[#6]-[#6,#7X2]=[#6,#7X2]-[#6,#7X2]" &
      "=[NX2,S,O,Se,Te]",
    "",
    "",
  ),
  (
    "1,9 aromatic heteroatom H shift f",
    "[#7+0,O;!H0]-[#6,#7X2]=[#6,#7X2]-[#6,#7X2]=[#6,#7X2]-[#6,#7X2]=[#6,#7X2]" &
      "-[#6,#7X2]=[#7+0,O]",
    "",
    "",
  ),
  (
    "1,11 aromatic heteroatom H shift f",
    "[#7+0,O;!H0]-[#6,nX2]=[#6,nX2]-[#6,nX2]=[#6,nX2]-[#6,nX2]=[#6,nX2]" &
      "-[#6,nX2]=[#6,nX2]-[#6,nX2]=[#7X2+0,O]",
    "",
    "",
  ),
  ("furanone f", "[O,S,N;!H0]-[#6z2r5]=,:[#6X3r5;$([#6]([#6;r5])=,:[#6X3r5])]", "", ""),
  ("furanone r", "[#6r5!H0;$([#6]([#6r5])[#6r5])][#6z2r5]=[O,S,N]", "", ""),
  ("keten/ynol f", "[C!H0]=[C]=[O,S,Se,Te;X1]", "#-", ""),
  ("keten/ynol r", "[O,S,Se,Te;!H0X2]-[C]#[C]", "==", ""),
  ("ionic nitro/aci-nitro f", "[C!H0]-[N+;$([N][O-])]=[O]", "", ""),
  ("ionic nitro/aci-nitro r", "[O!H0]-[N+;$([N][O-])]=[C]", "", ""),
  ("oxim/nitroso f", "[O!H0]-[Nz1]=[C]", "", ""),
  ("oxim/nitroso r", "[C!H0]-[Nz1]=[O]", "", ""),
  ("oxim/nitroso via phenol f", "[O!H0]-[N]=[C]-[C]=[C]-[C]=[OH0]", "", ""),
  ("oxim/nitroso via phenol r", "[O!H0]-[c]=,:[c][c]=,:[c]-[N]=[OH0]", "", ""),
  ("cyano/iso-cyanic acid f", "[O!H0]-[C]#[N]", "==", ""),
  ("cyano/iso-cyanic acid r", "[N!H0]=[C]=[O]", "#-", ""),
  ("formamidinesulfinic acid f", "[O,N;!H0]-[C]=[S,Se,Te;v6]=[O]", "=--", ""),
  ("formamidinesulfinic acid r", "[O!H0]-[S,Se,Te;v4]-[C]=[O,N]", "==-", ""),
  ("isocyanide f", "[C-0!H0]#[N+0]", "#", "-+"),
  ("isocyanide r", "[N+!H0]#[C-]", "#", "-+"),
  ("phosphonic acid f", "[OH]-[PX3H0]", "=", ""),
  ("phosphonic acid r", "[PX4H]=[O]", "-", ""),
]

const tautomerScoreTermDefs = [
  # RDKit's substructure terms for scoring tautomers (Tautomer.cpp):
  # name, SMARTS, score, elements the molecule must have, and a pattern
  # that ignores bond orders, which the molecule must match for the term
  # to count (tautomers keep their connections, so a term whose pattern
  # can't match the input can't match any tautomer; RDKit applies these
  # filters to the input, and so does `canonicalTautomer`)
  (
    "benzoquinone",
    "[#6]1([#6]=[#6][#6]([#6]=[#6]1)=,:[N,S,O])=,:[N,S,O]",
    25,
    @[6],
    "[#6]1(~[#6]~[#6]~[#6](~[#6]~[#6]~1)~[N,S,O])~[N,S,O]",
  ),
  ("oxim", "[#6]=[N][OH]", 4, @[6, 7, 8], "[#6]~[#7]~[#8]"),
  ("C=O", "[#6]=,:[#8]", 2, @[6, 8], "[#6]~[#8]"),
  ("N=O", "[#7]=,:[#8]", 2, @[7, 8], "[#7]~[#8]"),
  ("P=O", "[#15]=,:[#8]", 2, @[15, 8], "[#15]~[#8]"),
  ("C=hetero", "[C]=[!#1;!#6]", 1, @[6], "[C]~[!#1;!#6]"),
  (
    "C(=hetero)-hetero",
    "[C](=[!#1;!#6])[!#1;!#6]",
    2,
    @[6],
    "[C](~[!#1;!#6])~[!#1;!#6]",
  ),
  ("aromatic C = exocyclic N", "[c]=!@[N]", -1, @[6, 7], "[c]~[N]"),
  ("methyl", "[CX4H3]", 1, @[6], ""),
  ("guanidine terminal=N", "[#7]C(=[NR0])[#7H0]", 1, @[6, 7], "[#7]~[#6]~[#7]"),
  (
    "guanidine endocyclic=N",
    "[#7;R][#6;R]([N])=[#7;R]",
    2,
    @[6, 7],
    "[#7]~[#6](~[N])~[#7]",
  ),
  ("aci-nitro", "[#6]=[N+]([O-])[OH]", -4, @[6, 7, 8], "[#6]~[#7](~[#8])~[#8]"),
]

var defaultTautomerTransformList {.threadvar.}: seq[TautomerTransform]
var tautomerScoreTerms {.threadvar.}: seq[TautomerScoreTerm]

# ---------------------------------------------------------------------------
# Rules

proc parseTautomerTransform*(
    smarts: string, bondOrders = "", charges = "", name = ""
): TautomerTransform =
  ## A tautomer rule in RDKit's form (see `TautomerTransformDef`). Raises
  ## `SmartsError`, or `ValueError` for a bad bond order or charge list.
  result.name = name
  result.query = parseSmarts(smarts)
  for c in bondOrders:
    case c
    of '-':
      result.bondOrders.add boSingle
    of '=':
      result.bondOrders.add boDouble
    of '#':
      result.bondOrders.add boTriple
    of ':':
      result.bondOrders.add boAromatic
    else:
      discard # RDKit skips other characters
  for c in charges:
    case c
    of '+':
      result.chargeChanges.add 1
    of '0':
      result.chargeChanges.add 0
    of '-':
      result.chargeChanges.add -1
    else:
      raise newException(ValueError, "unknown charge symbol '" & c & "': " & charges)
  if result.query.numAtoms < 2:
    raise
      newException(ValueError, "a tautomer rule needs at least two atoms: " & smarts)
  if result.bondOrders.len > 0 and result.bondOrders.len < result.query.numBonds:
    raise newException(ValueError, "too few bond orders for " & smarts)
  if result.chargeChanges.len > 0 and result.chargeChanges.len < result.query.numAtoms:
    raise newException(ValueError, "too few charges for " & smarts)

proc defaultTautomerRules*(): seq[TautomerTransform] =
  ## RDKit's default tautomer rules (`defaultTautomerTransforms`), parsed.
  if defaultTautomerTransformList.len == 0:
    for rule in defaultTautomerTransforms:
      defaultTautomerTransformList.add parseTautomerTransform(
        rule.smarts, rule.bondOrders, rule.charges, rule.name
      )
  defaultTautomerTransformList

proc scoreTerms(): seq[TautomerScoreTerm] =
  if tautomerScoreTerms.len == 0:
    for (name, smarts, score, elements, connectivity) in tautomerScoreTermDefs:
      var term = TautomerScoreTerm(
        score: score, query: parseSmarts(smarts), requiredElements: elements
      )
      if connectivity.len > 0:
        term.connectivity = parseSmarts(connectivity)
      tautomerScoreTerms.add term
  tautomerScoreTerms

# ---------------------------------------------------------------------------
# Scoring

func ringScore(m: Mol): int =
  ## RDKit's `scoreRings`: 100 for every ring (of the symmetrized SSSR)
  ## whose bonds are all aromatic, and 150 more if they all join carbons.
  for ring in symmetrizedSssr(m):
    var allAromatic = true
    var allCarbon = true
    for bondIndex in ringBondIndices(m, ring):
      let bond = m.bonds[bondIndex]
      if bond.order != boAromatic:
        allAromatic = false
        break
      if m.atoms[bond.a].element != 6 or m.atoms[bond.b].element != 6:
        allCarbon = false
    if allAromatic:
      result += 100
      if allCarbon:
        result += 150

func heteroHydrogenScore(m: Mol): int =
  ## RDKit's `scoreHeteroHs`: minus one for every H on P, S, Se or Te.
  for i in 0 ..< m.numAtoms:
    if m.atoms[i].element in [15, 16, 34, 52]:
      result -= totalHCount(m, i)

proc relevantScoreTerms(m: Mol): seq[int] =
  ## The score terms that can match some tautomer of `m` (RDKit's
  ## `getRelevantSubstructTermIndices`).
  var present: set[uint8]
  for atom in m.atoms:
    present.incl uint8(atom.element)
  let terms = scoreTerms()
  for k, term in terms:
    if not term.requiredElements.allIt(uint8(it) in present):
      continue
    if term.connectivity.numAtoms > 0 and not hasSubstructMatch(m, term.connectivity):
      continue
    result.add k

proc scoreWithTerms(m: Mol, termIndices: seq[int]): int =
  let terms = scoreTerms()
  result = ringScore(m) + heteroHydrogenScore(m)
  for k in termIndices:
    result += terms[k].score * substructMatches(m, terms[k].query).len

proc tautomerScore*(m: Mol): int =
  ## RDKit's tautomer score (`TautomerScoringFunctions.ScoreTautomer`):
  ## aromatic rings (100 each, 250 if all carbon), groups such as C=O, N=O,
  ## P=O, oximes, benzoquinones and methyls, and a penalty for H on P, S,
  ## Se and Te. The higher the better.
  scoreWithTerms(m, toSeq(0 ..< scoreTerms().len))

# ---------------------------------------------------------------------------
# Enumeration

type TautomerSearch = object
  ## Tautomers found so far, keyed by SMILES without stereo, and the atoms
  ## and bonds any rule has changed.
  tautomers: seq[Mol]
  index: Table[string, int]
  modifiedAtoms: seq[bool]
  modifiedBonds: seq[bool]

func needsDoubleBond(m: Mol, i: int): bool =
  ## Whether aromatic atom `i` needs a double bond in a Kekulé structure:
  ## its valence, with aromatic bonds counted as single, is below its
  ## lowest allowed valence (H counts must be fixed first).
  var valence = m.atoms[i].explicitH
  var aromaticBonds = 0
  for (_, bondIndex) in m.adj[i]:
    let order = m.bonds[bondIndex].order
    if order == boAromatic:
      inc aromaticBonds
    valence += bondValence(order)
  let allowed = allowedValences(m.atoms[i])
  aromaticBonds > 0 and allowed.len > 0 and valence < allowed[0]

proc kekulizeRingSystem(m: var Mol, systemAtoms: seq[int], ranks: seq[int]) =
  ## Places double bonds on the aromatic bonds of one fused ring system as
  ## RDKit's `kekulizeWorker` does: a breadth-first walk from the
  ## lowest-ranked aromatic atom, giving each atom that needs a double bond
  ## one to its lowest-ranked neighbour that also needs one, and going back
  ## to the last choice (up to 100 times) when an atom is left without.
  ## Raises `KekulizeError`.
  const maxBackTracks = 100
  let n = m.numAtoms
  var inSystem = newSeq[bool](n)
  for atom in systemAtoms:
    inSystem[atom] = true
  var isCandidate = newSeq[bool](n)
  var done: seq[int] # atoms dealt with, in order
  for atom in systemAtoms:
    if m.atoms[atom].aromatic:
      isCandidate[atom] = needsDoubleBond(m, atom)
    else:
      done.add atom
  var wasAromatic = newSeq[bool](m.numBonds)
  for bondIndex, bond in m.bonds:
    if bond.order == boAromatic and inSystem[bond.a] and inSystem[bond.b]:
      wasAromatic[bondIndex] = true
      m.bonds[bondIndex].order = boSingle

  proc byRank(a, b: int): int =
    ## Lower rank first, then lower index (as RDKit's `lessByRank`).
    cmp((ranks[a], a), (ranks[b], b))

  var sortedAtoms = systemAtoms
  sortedAtoms.sort(byRank)
  var queue: seq[int] # atoms to visit next (RDKit's stack, used as a queue)
  var options = initTable[int, seq[int]]()
    # atoms that chose among several neighbours: the neighbours left
  var choiceStack: seq[int] # atoms with options left, latest last
  var lastChoice = -1
  var addedDouble = newSeq[bool](m.numBonds)
  var backTracks = 0
  while done.len < sortedAtoms.len or queue.len > 0:
    var current = -1
    if queue.len > 0:
      current = queue[0]
      queue.delete(0)
    else:
      for atom in sortedAtoms:
        if atom notin done:
          current = atom
          break
    done.add current
    let currentIsCandidate = isCandidate[current]
    var choices: seq[int]
    if current in options:
      choices = options[current]
    else:
      var neighbours: seq[int]
      for (neighbour, _) in m.adj[current]:
        if inSystem[neighbour] and neighbour notin done:
          neighbours.add neighbour
      neighbours.sort(byRank)
      var newQueued: seq[int]
      for neighbour in neighbours:
        if neighbour notin queue:
          newQueued.add neighbour
        if currentIsCandidate and isCandidate[neighbour] and
            wasAromatic[m.bondBetween(current, neighbour)]:
          choices.add neighbour
      queue.add newQueued
    if not currentIsCandidate:
      continue
    if choices.len > 0:
      let partner = choices[0]
      choices.delete(0)
      let bondIndex = m.bondBetween(current, partner)
      m.bonds[bondIndex].order = boDouble
      isCandidate[current] = false
      isCandidate[partner] = false
      addedDouble[bondIndex] = true
      if current in options:
        if choices.len == 0:
          options.del current
          discard choiceStack.pop()
          lastChoice =
            if choiceStack.len > 0:
              choiceStack[^1]
            else:
              -1
        else:
          options[current] = choices
      elif choices.len > 0:
        lastChoice = current
        choiceStack.add current
        options[current] = choices
    elif m.atoms[current].element != 0:
      if lastChoice < 0 or backTracks >= maxBackTracks:
        raise newException(
          KekulizeError, "can't kekulize: no double bond possible for atom " & $current
        )
      # go back to the last atom that had a choice, undoing what came after
      let position = done.find(lastChoice)
      let kept = done[0 ..< position]
      for k in countdown(done.high, position):
        queue.insert(done[k], 0)
      for bondIndex in 0 ..< m.numBonds:
        let bond = m.bonds[bondIndex]
        if addedDouble[bondIndex] and bond.a notin kept and bond.b notin kept:
          addedDouble[bondIndex] = false
          m.bonds[bondIndex].order = boSingle
          isCandidate[bond.a] = true
          isCandidate[bond.b] = true
      done = kept
      inc backTracks

proc rdkitKekulize(m: var Mol, ranks: seq[int]) =
  ## Replaces aromatic bonds by single and double bonds as RDKit's
  ## `Kekulize` does, ring system by ring system (rings of the symmetrized
  ## SSSR that share a bond), choosing by `ranks` where there is a choice.
  ## Aromatic flags are kept; H counts are fixed on aromatic atoms first.
  ## Raises `KekulizeError`.
  for i in 0 ..< m.numAtoms:
    var touchesAromatic = m.atoms[i].aromatic
    for (_, bondIndex) in m.adj[i]:
      if m.bonds[bondIndex].order == boAromatic:
        touchesAromatic = true
    if touchesAromatic and not m.atoms[i].noImplicit:
      m.atoms[i].explicitH = totalHCount(m, i)
      m.atoms[i].noImplicit = true
  let rings = symmetrizedSssr(m)
  let ringBondLists = rings.mapIt(ringBondIndices(m, it))
  var grouped = newSeq[bool](rings.len)
  for first in 0 ..< rings.len:
    if grouped[first]:
      continue
    # the rings fused to this one (sharing a bond), directly or not
    var members = @[first]
    grouped[first] = true
    var k = 0
    while k < members.len:
      for other in 0 ..< rings.len:
        if not grouped[other] and
            ringBondLists[members[k]].anyIt(it in ringBondLists[other]):
          grouped[other] = true
          members.add other
      inc k
    var systemAtoms: seq[int]
    var hasAromatic = false
    for r in members:
      for atom in rings[r]:
        if atom notin systemAtoms:
          systemAtoms.add atom
          if m.atoms[atom].aromatic:
            hasAromatic = true
    if hasAromatic:
      kekulizeRingSystem(m, systemAtoms, ranks)
  for bond in m.bonds.mitems:
    if bond.order == boAromatic:
      bond.order = boSingle

proc kekulizedForMatching(m: Mol): Mol =
  ## `m` with Kekulé bonds but its aromatic atom flags kept, which is what
  ## RDKit matches the tautomer rules against (so `c` still matches an
  ## aromatic carbon, while `=` and `-` see the Kekulé bonds). As RDKit
  ## does here, the double bonds are placed by canonical atom ranks, so
  ## they don't depend on atom order (RDKit uses its own ranks, so its
  ## choice can differ).
  result = m
  rdkitKekulize(result, canonicalRanks(m))

proc applyRule(
    tautomer, kekulized: Mol,
    rule: TautomerTransform,
    match: seq[int],
    search: var TautomerSearch,
): Mol =
  ## The product of applying `rule` at `match` in `tautomer` (whose Kekulé
  ## form for matching is `kekulized`), as a Kekulé structure; marks the
  ## atoms and bonds the rule changes. Raises `KekulizeError` if there is
  ## no Kekulé structure.
  result = kekulized
  let first = match[0]
  let last = match[^1]
  search.modifiedAtoms[first] = true
  search.modifiedAtoms[last] = true
  let firstHydrogens = totalHCount(result, first)
  let lastHydrogens = totalHCount(result, last)
  result.atoms[first].explicitH = max(0, firstHydrogens - 1)
  result.atoms[first].noImplicit = true
  result.atoms[last].explicitH = lastHydrogens + 1
  result.atoms[last].noImplicit = true
  for k, ruleBond in rule.query.bonds:
    let bondIndex = result.bondBetween(match[ruleBond.a], match[ruleBond.b])
    let oldOrder = result.bonds[bondIndex].order
    var newOrder = oldOrder
    if rule.bondOrders.len > 0:
      newOrder = rule.bondOrders[k]
    elif oldOrder == boSingle:
      newOrder = boDouble
    elif oldOrder == boDouble:
      newOrder = boSingle
    if oldOrder == boDouble and newOrder != boDouble:
      result.clearDoubleBondStereo(bondIndex)
    result.bonds[bondIndex].order = newOrder
    search.modifiedBonds[bondIndex] = true
  if rule.chargeChanges.len > 0:
    for k, atom in match:
      result.atoms[atom].charge += rule.chargeChanges[k]
  # As RDKit's Kekulize does, find the double bonds again among the bonds
  # that were aromatic, so a rule's orders there only count through the
  # H it moved (special imine r2 would otherwise leave a five-bonded C)
  for bondIndex in 0 ..< result.numBonds:
    if tautomer.bonds[bondIndex].order == boAromatic:
      if result.bonds[bondIndex].order == boDouble:
        result.clearDoubleBondStereo(bondIndex)
      result.bonds[bondIndex].order = boAromatic
  # (RDKit's sanitization kekulizes by atom order, not canonically)
  rdkitKekulize(result, toSeq(0 ..< result.numAtoms))
  for atom in result.atoms.mitems:
    atom.aromatic = false

proc stereoFreeKey(m: Mol): string =
  removeStereo(m).toSmiles

proc searchTautomers(
    m: Mol, rules: openArray[TautomerTransform], maxTautomers, maxTransforms: int
): TautomerSearch =
  ## Applies `rules` to `m` and to every tautomer found, at every match,
  ## until no new tautomer appears (or a limit is reached), as RDKit's
  ## `TautomerEnumerator::enumerate` does.
  result.modifiedAtoms = newSeq[bool](m.numAtoms)
  result.modifiedBonds = newSeq[bool](m.numBonds)
  result.tautomers.add m
  result.index[stereoFreeKey(m)] = 0
  var transformsApplied = 0
  var next = 0
  while next < result.tautomers.len:
    let tautomer = result.tautomers[next]
    let kekulized = prepare(kekulizedForMatching(tautomer))
    inc next
    for rule in rules:
      let matches = substructMatches(kekulized, rule.query)
      if matches.len == 0:
        continue
      inc transformsApplied
      for match in matches:
        if transformsApplied >= maxTransforms or result.tautomers.len >= maxTautomers:
          return
        var product: Mol
        try:
          product = applyRule(tautomer, kekulized.mol, rule, match, result)
        except KekulizeError:
          continue
        setAromaticity(product)
        let key = stereoFreeKey(product)
        if key in result.index:
          continue
        # perception may change other bonds too (an H moving round an
        # imidazole changes which bonds are double); those count as changed
        for bondIndex in 0 ..< m.numBonds:
          if product.bonds[bondIndex].order != m.bonds[bondIndex].order:
            result.modifiedBonds[bondIndex] = true
        result.index[key] = result.tautomers.len
        result.tautomers.add product

proc withoutTautomerStereo(t: Mol, search: TautomerSearch): Mol =
  ## `t` without stereo on the atoms and bonds a tautomer rule changed.
  result = t
  for i in 0 ..< result.numAtoms:
    if search.modifiedAtoms[i]:
      result.atoms[i].chiral = ctNone
  for bondIndex in 0 ..< result.numBonds:
    if search.modifiedBonds[bondIndex]:
      result.clearDoubleBondStereo(bondIndex)

proc finalTautomers(search: TautomerSearch): seq[Mol] =
  for t in search.tautomers:
    result.add withoutTautomerStereo(t, search)

proc enumerateTautomers*(
    m: Mol,
    rules: openArray[TautomerTransform] = defaultTautomerRules(),
    maxTautomers = 1000,
    maxTransforms = 1000,
): seq[Mol] =
  ## The tautomers of `m` (including `m`) under RDKit's tautomer rules
  ## (`defaultTautomerRules`), as RDKit's `TautomerEnumerator.Enumerate`
  ## finds them, sorted by canonical SMILES. Stereo is removed from the
  ## atoms and bonds involved in any tautomer change. The search stops
  ## (leaving the list incomplete, as RDKit's does) after `maxTautomers`
  ## tautomers or after `maxTransforms` rule applications.
  let search = searchTautomers(m, rules, maxTautomers, maxTransforms)
  var bySmiles: seq[(string, Mol)]
  for t in finalTautomers(search):
    var tautomer = t
    assignStereo(tautomer)
    bySmiles.add (tautomer.toSmiles, tautomer)
  bySmiles.sort(
    proc(x, y: (string, Mol)): int =
      cmp(x[0], y[0])
  )
  bySmiles.mapIt(it[1])

proc canonicalTautomer*(m: Mol, maxTautomers = 1000, maxTransforms = 1000): Mol =
  ## RDKit's canonical tautomer (`TautomerEnumerator.Canonicalize`): of
  ## the tautomers of `m` (`enumerateTautomers`), the one with the highest
  ## `tautomerScore`, ties going to the smallest canonical SMILES. Score
  ## terms that can't match `m` (see `tautomerScoreTermDefs`) are skipped,
  ## as RDKit does.
  ##
  ## RDKit breaks ties by its own canonical SMILES and this uses ours, so
  ## between equally scored tautomers (such as the two N-H forms of an
  ## unsymmetrical benzimidazole) the choice can differ from RDKit's.
  let search = searchTautomers(m, defaultTautomerRules(), maxTautomers, maxTransforms)
  let tautomers = finalTautomers(search)
  var best = 0
  if tautomers.len > 1:
    let terms = relevantScoreTerms(m)
    var bestScore = low(int)
    var bestSmiles = ""
    for k, t in tautomers:
      let score = scoreWithTerms(t, terms)
      if score < bestScore:
        continue
      let smiles = t.toSmiles
      if score > bestScore or smiles < bestSmiles:
        best = k
        bestScore = score
        bestSmiles = smiles
  result = tautomers[best]
  assignStereo(result)

# ---------------------------------------------------------------------------
# Parents

proc tautomerParent*(m: Mol, skipStandardize = false): Mol =
  ## RDKit's `TautomerParent`: the canonical tautomer (`canonicalTautomer`)
  ## of the cleaned-up molecule (`cleanup`, unless `skipStandardize`),
  ## cleaned up again.
  let start =
    if skipStandardize:
      m
    else:
      cleanup(m)
  cleanup(canonicalTautomer(start))

proc superParent*(m: Mol, skipStandardize = false): Mol =
  ## RDKit's `SuperParent`: the charge parent (`chargeParent`) without
  ## isotopes or stereo, as its tautomer parent (`tautomerParent`).
  var parent =
    if skipStandardize:
      m
    else:
      cleanup(m)
  parent = chargeParent(parent, skipStandardize = true)
  parent = removeIsotopes(parent)
  parent = removeStereo(parent)
  parent = tautomerParent(parent, skipStandardize = true)
  cleanup(parent)
