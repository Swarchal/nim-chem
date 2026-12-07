## Encoding SMILES or a molecule as SELFIES.

import std/[strutils, tables, algorithm, sequtils]
import ../../core/[mol, elements]
import ../smiles/[parser, writer]
import ./[alphabet, graph]

proc fail(msg, smiles: string) {.noreturn.} =
  raise newException(SelfiesError, msg & " in SMILES " & smiles)

proc parseSmilesAtom(tok: string, a: var GAtom): bool =
  ## An atom token of a Kekulé SMILES: organic subset or bracket atom.
  if tok in organicSubset:
    a = GAtom(element: tok, bare: true, isotope: -1)
    return true
  tok.len >= 3 and tok[0] == '[' and tok[^1] == ']' and
    scanBracketAtom(tok, 1, smiles = true, a)

type AromaticSmiles = object of SelfiesError
  ## the SMILES has aromatic atoms or bonds: kekulise it first

func isAromaticAtom(tok: string): bool =
  ## `c`, `[nH]`, `[13c]`...
  var i = if tok[0] == '[': 1 else: 0
  while i < tok.len and tok[i] in Digits:
    inc i
  i < tok.len and tok[i] in {'a' .. 'z'}

proc kekuleSmilesGraph(smiles: string): Graph =
  ## The graph of a Kekulé SMILES in written order (the reference
  ## package's `smiles_to_mol`).
  var i = 0
  while i < smiles.len:
    # one fragment
    var prevStack = @[-1]
    var branches = 0
    var rings = initTable[string, (char, int, int)]() # bond char, atom, slot
    var chainStart = true
    while i < smiles.len:
      if smiles[i] == '.':
        inc i
        break
      var bondC = '\0'
      if smiles[i] in {'-', '/', '\\', '=', '#'}:
        bondC = smiles[i]
        inc i
        if i == smiles.len:
          fail("hanging bond", smiles)
      elif smiles[i] == ':':
        raise newException(AromaticSmiles, "aromatic bond")
      elif smiles[i] == '$':
        fail("quadruple bonds are not supported", smiles)
      let c = smiles[i]
      let prev = prevStack[^1]
      if c in Letters or c == '[':
        var tok: string
        if c == '[':
          let r = smiles.find(']', i + 1)
          if r < 0:
            fail("hanging '['", smiles)
          tok = smiles[i .. r]
        elif smiles.continuesWith("Br", i) or smiles.continuesWith("Cl", i):
          tok = smiles[i .. i + 1]
        else:
          tok = $c
        i += tok.len
        var a: GAtom
        if not parseSmilesAtom(tok, a):
          if isAromaticAtom(tok):
            raise newException(AromaticSmiles, "aromatic atom " & tok)
          fail(
            "invalid or unsupported atom " & tok & " (SELFIES has no wildcard atoms)",
            smiles,
          )
        let idx = result.addAtom(a, root = prev < 0)
        if prev >= 0:
          result.addBond(prev, idx, bondOrder(bondC), stereoOf(bondC))
        prevStack[^1] = idx
        chainStart = false
      elif chainStart:
        fail("chain begins with '" & c & "'", smiles)
      elif c in {'(', ')'}:
        if bondC != '\0':
          fail("hanging bond", smiles)
        inc i
        if c == '(':
          inc branches
          prevStack.add prev
          chainStart = true
        else:
          if branches == 0:
            fail("hanging ')'", smiles)
          dec branches
          discard prevStack.pop()
      elif c in Digits or c == '%':
        let num =
          if c == '%':
            smiles[i ..< min(i + 3, smiles.len)]
          else:
            $c
        if c == '%' and (num.len != 3 or num[1] notin Digits or num[2] notin Digits):
          fail("invalid ring number", smiles)
        i += num.len
        if num notin rings:
          result.outs[prev].add GBond(dst: -1) # its slot
          rings[num] = (bondC, prev, result.outs[prev].high)
        else:
          let (lc, latom, lpos) = rings[num]
          rings.del num
          if latom == prev:
            fail("ring bond from an atom to itself", smiles)
          if result.findBond(latom, prev) >= 0 or result.findBond(prev, latom) >= 0:
            fail("ring bond between bonded atoms", smiles)
          var (x, y) = (lc, bondC)
          if x == '\0':
            swap(x, y)
          if not (x == y or y == '\0' or (x in {'/', '\\'} and y in {'/', '\\'})):
            fail("mismatched ring bonds", smiles)
          result.addRingBond(
            latom,
            prev,
            max(bondOrder(lc), bondOrder(bondC)),
            stereoOf(lc),
            stereoOf(bondC),
            lpos,
            -1,
          )
      else:
        fail("unexpected '" & c & "'", smiles)
    if branches > 0:
      fail("hanging '('", smiles)
    if rings.len > 0:
      fail("unclosed ring bond", smiles)

func indexLength(index: int): int =
  ## How many symbols `index` takes in base 16.
  result = 1
  var x = index div indexAlphabet.len
  while x > 0:
    inc result
    x = x div indexAlphabet.len

proc addIndex(s: var string, index: int) =
  ## `index` in base 16, most significant digit first, as SELFIES symbols.
  var place = 1
  for _ in 2 .. indexLength(index):
    place *= indexAlphabet.len
  while place > 0:
    s.add indexAlphabet[index div place mod indexAlphabet.len]
    place = place div indexAlphabet.len

proc shouldInvertChirality(g: Graph, atom: int): bool =
  ## The decoder lists an atom's ring bonds first, in the order they are
  ## closed; whether that reorders its neighbours by an odd permutation.
  var closing, opening, other: seq[int]
  for k, b in g.outs[atom]:
    if not b.ring:
      other.add k
    elif atom < b.dst:
      opening.add k
    else:
      closing.add k
  opening.sort(
    proc(x, y: int): int =
      cmp(g.outs[atom][x].dst, g.outs[atom][y].dst)
  )
  let perm = closing & opening & other
  permutationParity(toSeq(0 ..< perm.len), perm) == 1

proc fragmentLengths(g: Graph, smiles: string): seq[int] =
  ## Per atom, how many symbols the fragment written from it has (the atom,
  ## its rings and branches, and the chain after it). A child atom always
  ## comes after its parent, so one pass from the end finds them all.
  result = newSeq[int](g.atoms.len)
  for a in countdown(g.atoms.high, 0):
    var n = 1
    for k, b in g.outs[a]:
      if b.ring:
        if a > b.dst: # written at the ring's later atom
          let digits = indexLength(a - b.dst - 1)
          if digits > maxIndexSymbols:
            fail("ring bond too long for SELFIES", smiles)
          n += 1 + digits
      elif k == g.outs[a].high:
        n += result[b.dst]
      else:
        let digits = indexLength(result[b.dst] - 1)
        if digits > maxIndexSymbols:
          fail("branch too long for SELFIES", smiles)
        n += 1 + digits + result[b.dst]
    result[a] = n

proc writeFragment(g: Graph, root: int, lengths: seq[int], s: var string) =
  ## Writes the fragment from `root`: each atom, then its out-bonds in
  ## order (ring bonds at their later atom; branches, with their length
  ## first; the last bond continues the chain).
  var stack = @[(root, 0, GBond(order: 1))] # atom, next out-bond, bond in
  while stack.len > 0:
    let (cur, k, incoming) = stack[^1]
    if k == 0:
      s.add '['
      s.add bondChar(incoming.order, incoming.stereo)
      s.add atomText(g.atoms[cur])
      s.add ']'
    if k == g.outs[cur].len:
      discard stack.pop()
      continue
    let b = g.outs[cur][k]
    stack[^1][1] = k + 1
    if b.ring:
      if cur > b.dst:
        let back = g.outs[b.dst][g.findBond(b.dst, cur)]
        s.add '['
        if back.order != 1 or (back.stereo == '\0' and b.stereo == '\0'):
          s.add bondChar(back.order, '\0')
        else:
          s.add (if back.stereo == '\0': '-' else: back.stereo)
          s.add (if b.stereo == '\0': '-' else: b.stereo)
        s.add "Ring" & $indexLength(cur - b.dst - 1) & "]"
        s.addIndex(cur - b.dst - 1)
    elif k == g.outs[cur].high:
      stack[^1] = (b.dst, 0, b) # the chain goes on
    else:
      let n = lengths[b.dst]
      s.add "[" & bondChar(b.order, '\0') & "Branch" & $indexLength(n - 1) & "]"
      s.addIndex(n - 1)
      stack.add (b.dst, 0, b)

proc kekuleSmilesToSelfies(
    smiles: string, strict: bool, constraints: SelfiesConstraints
): string =
  var g = kekuleSmilesGraph(smiles)
  if strict:
    for i, a in g.atoms:
      if g.counts[i] > a.capacity(constraints):
        fail(
          "atom " & atomText(a) & " has " & $g.counts[i] & " bonds, more than the " &
            $a.capacity(constraints) & " SELFIES allows",
          smiles,
        )
  for i in 0 ..< g.atoms.len:
    if g.atoms[i].chirality != "" and shouldInvertChirality(g, i):
      g.atoms[i].chirality = if g.atoms[i].chirality == "@": "@@" else: "@"
  let lengths = fragmentLengths(g, smiles)
  for k, root in g.roots:
    if k > 0:
      result.add '.'
    writeFragment(g, root, lengths, result)

proc smilesToSelfies*(smiles: string, strict = true, constraints = scDefault): string =
  ## Encodes SMILES as SELFIES, keeping the SMILES atom order, as the
  ## reference package's `encoder` (whose result it equals for a Kekulé
  ## SMILES). Aromatic SMILES is first rewritten in Kekulé form, keeping
  ## its atoms (explicit H included) in order, though bracket atoms the
  ## writer doesn't need may lose their brackets (`[CH3]` as `C`). With
  ## `strict`, raises `SelfiesError` for an atom with more
  ## bonds than the semantic constraints allow (it would not decode back
  ## to the same molecule); also for wildcard atoms, quadruple bonds and
  ## ring bonds or branches too long for SELFIES.
  if smiles.len == 0:
    raise newException(SelfiesError, "empty SMILES")
  try:
    kekuleSmilesToSelfies(smiles, strict, constraints)
  except AromaticSmiles:
    let kekule =
      parseSmiles(smiles, removeHs = false).toSmiles(canonical = false, kekule = true)
    kekuleSmilesToSelfies(kekule, strict, constraints)

proc toSelfies*(
    m: Mol, canonical = true, strict = true, constraints = scDefault
): string =
  ## `m` as SELFIES: from its canonical Kekulé SMILES (so the same molecule
  ## always gives the same SELFIES), or in atom order. See `smilesToSelfies`.
  kekuleSmilesToSelfies(m.toSmiles(canonical, kekule = true), strict, constraints)
