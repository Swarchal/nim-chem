## Decoding SELFIES into SMILES or a molecule.

import std/[strutils, tables, sets]
import ../../core/[mol, elements]
import ../smiles/parser
import ./[alphabet, graph]

iterator selfiesSymbols*(s: string): string =
  ## The symbols of a SELFIES string, with `.` between fragments (the
  ## reference package's `split_selfies`). Raises `SelfiesError` for an
  ## unclosed `[`.
  var left = s.find('[')
  while left >= 0 and left < s.len:
    let right = s.find(']', left + 1)
    if right < 0:
      raise newException(SelfiesError, "malformed SELFIES string, hanging '[' bracket")
    yield s[left .. right]
    left = right + 1
    if left < s.len and s[left] == '.':
      yield "."
      inc left

func parseAtomSymbol(
    sym: string, atom: var GAtom, order: var int, stereo: var char
): bool =
  ## `[` bond? then an organic-subset element, or a bracket atom
  if sym.len < 3 or sym[0] != '[' or sym[^1] != ']':
    return false
  let bondC =
    if sym[1] in {'=', '#', '/', '\\'}:
      sym[1]
    else:
      '\0'
  let i = if bondC == '\0': 1 else: 2
  order = bondOrder(bondC)
  stereo = stereoOf(bondC)
  let inner = sym[i ..< sym.high]
  if inner in organicSubset:
    atom = GAtom(element: inner, bare: true, isotope: -1)
    return true
  scanBracketAtom(sym, i, smiles = false, atom)

func buildBranchSymbols(): Table[string, (int, int)] =
  for (b, order) in bondSymbols:
    for l in 1 .. 3:
      result["[" & b & "Branch" & $l & "]"] = (order, l)

func buildRingSymbols(): Table[string, (int, int, (char, char))] =
  for l in 1 .. 3:
    for (b, order) in bondSymbols:
      result["[" & b & "Ring" & $l & "]"] = (order, l, ('\0', '\0'))
    for lc in ['-', '/', '\\']:
      for rc in ['-', '/', '\\']:
        if lc != '-' or rc != '-':
          result["[" & lc & rc & "Ring" & $l & "]"] =
            (1, l, (stereoOf(lc), stereoOf(rc)))

const
  branchSymbols = buildBranchSymbols() ## symbol -> (bond order, index length)
  ringSymbols = buildRingSymbols() ## ... and the stereo marks at each end

type
  PendingRing = tuple[a, b, order: int, aStereo, bStereo: char]
  Decoder = object
    g: Graph
    toks: seq[string]
    pos: int
    rings: seq[PendingRing]
    c: SelfiesConstraints
    text: string

proc fail(d: Decoder, sym: string) {.noreturn.} =
  raise newException(SelfiesError, "invalid symbol '" & sym & "' in SELFIES " & d.text)

proc readIndex(d: var Decoder, n: int): int =
  ## The next `n` symbols as base-16 digits (missing or unknown ones: 0).
  for _ in 1 .. n:
    var digit = 0
    if d.pos < d.toks.len:
      digit = max(0, indexAlphabet.find(d.toks[d.pos]))
      inc d.pos
    result = result * indexAlphabet.len + digit

type Frame = object
  ## a derivation in progress: the main chain of a fragment, or a branch
  budget: int ## how many symbols it may read
  used: int ## how many it has read
  state: int ## bonds still available to `prev`
  prev: int ## the atom the next symbol attaches to
  alive: bool

proc deriveFragment(d: var Decoder) =
  ## Reads one fragment's symbols. A branch reads its own number of
  ## symbols, as a frame on an explicit stack (branches can nest
  ## arbitrarily deep). Each frame tracks its atom's remaining bonds:
  ## bond orders are lowered to fit, and a full atom ends the frame.
  var stack = @[Frame(budget: high(int), prev: -1, alive: true)]
  while stack.len > 0:
    if not (
      stack[^1].alive and stack[^1].used < stack[^1].budget and d.pos < d.toks.len
    ):
      # done: the rest of its budget is skipped, and counts for the parent
      let f = stack.pop()
      var used = f.used
      while used < f.budget and d.pos < d.toks.len:
        inc d.pos
        inc used
      if stack.len > 0:
        stack[^1].used += used
      continue
    let sym = d.toks[d.pos]
    inc d.pos
    inc stack[^1].used
    let state = stack[^1].state
    let prev = stack[^1].prev
    # as the reference tells symbols apart: by their 4th- and 3rd-last
    # characters ("[=Branch1]", "[Ring2]")
    let tag =
      if sym.len >= 4:
        (sym[^4], sym[^3])
      else:
        ('\0', '\0')
    if tag == ('c', 'h'):
      let (btype, n) = branchSymbols.getOrDefault(sym)
      if n == 0:
        d.fail(sym)
      if state > 1:
        let branchState = min(state - 1, btype)
        stack[^1].state = state - branchState
        let q = d.readIndex(n)
        stack[^1].used += n
        stack.add Frame(budget: q + 1, state: branchState, prev: prev, alive: true)
    elif tag == ('n', 'g'):
      let (rtype, n, stereo) = ringSymbols.getOrDefault(sym)
      if n == 0:
        d.fail(sym)
      if state != 0:
        let order = min(rtype, state)
        stack[^1].state = state - order
        stack[^1].alive = state - order != 0
        let q = d.readIndex(n)
        stack[^1].used += n
        d.rings.add (max(0, prev - (q + 1)), prev, order, stereo[0], stereo[1])
    elif "eps" in sym:
      if state != 0:
        stack[^1].alive = false
    else:
      var atom: GAtom
      var order: int
      var stereo: char
      if not parseAtomSymbol(sym, atom, order, stereo):
        d.fail(sym)
      let cap = atom.capacity(d.c)
      if cap < 0:
        d.fail(sym) # more H than the atom can have
      order = min([order, state, cap]) # 0 for a fragment's first atom
      stack[^1].state = cap - order
      stack[^1].alive = cap - order != 0
      if order == 0:
        if state == 0:
          stack[^1].prev = d.g.addAtom(atom, root = true)
      else:
        let i = d.g.addAtom(atom, root = false)
        d.g.addBond(prev, i, order, stereo)
        stack[^1].prev = i

proc formRings(d: var Decoder) =
  ## Ring bonds, once all atoms are known: limited by both atoms' free
  ## capacity; a second ring bond between two atoms raises the bond order.
  var made = newSeq[int](d.g.atoms.len)
  for (a, b, order0, aStereo, bStereo) in d.rings:
    if a == b:
      continue
    let aFree = d.g.atoms[a].capacity(d.c) - d.g.counts[a]
    let bFree = d.g.atoms[b].capacity(d.c) - d.g.counts[b]
    if aFree <= 0 or bFree <= 0:
      continue
    let order = min([order0, aFree, bFree])
    let k = d.g.findBond(a, b)
    if k >= 0:
      let old = d.g.outs[a][k].order
      let newOrder = min(order + old, 3)
      d.g.outs[a][k].order = newOrder
      if d.g.outs[a][k].ring:
        d.g.outs[b][d.g.findBond(b, a)].order = newOrder
      d.g.counts[a] += newOrder - old
      d.g.counts[b] += newOrder - old
    else:
      d.g.addRingBond(a, b, order, aStereo, bStereo, made[a], made[b])
      inc made[a]
      inc made[b]

proc toSmilesText(g: Graph): string =
  ## The SMILES for the graph in its order, as the reference decoder writes
  ## it. Ring-bond numbers are not reused (as there) until they would pass
  ## 99, where the reference writes invalid `%100`; from then on the lowest
  ## free number is used.
  var ringNum = initTable[(int, int), int]()
  var openNums = initHashSet[int]()
  var parts: seq[string]
  for root in g.roots:
    var s = ""
    var stack = @[(root, 0, false)] # atom, next out-bond, close a branch
    while stack.len > 0:
      let (cur, k, closing) = stack[^1]
      let outs = g.outs[cur]
      if k == 0:
        s.add (
          if g.atoms[cur].bare: atomText(g.atoms[cur])
          else: "[" & atomText(g.atoms[cur]) & "]"
        )
      if k < outs.len:
        let b = outs[k]
        stack[^1] = (cur, k + 1, closing)
        if b.ring:
          s.add bondChar(b.order, b.stereo)
          let ends = (min(cur, b.dst), max(cur, b.dst))
          var num = ringNum.getOrDefault(ends, 0)
          if num == 0:
            num = ringNum.len + 1
            if num > 99:
              num = 1
              while num in openNums:
                inc num
            ringNum[ends] = num
            openNums.incl num
          else:
            openNums.excl num
          if num >= 10:
            s.add '%'
          s.add $num
        else:
          let branch = k < outs.len - 1
          if branch:
            s.add '('
          s.add bondChar(b.order, b.stereo)
          stack.add (b.dst, 0, branch)
      else:
        discard stack.pop()
        if closing:
          s.add ')'
    parts.add s
  parts.join(".")

proc selfiesToSmiles*(s: string, constraints = scDefault): string =
  ## Decodes SELFIES to SMILES, as the reference package's `decoder`:
  ## Kekulé form, atoms in SELFIES order. Raises `SelfiesError` for a
  ## symbol that isn't valid SELFIES (any sequence of valid symbols
  ## decodes).
  var d = Decoder(c: constraints, text: s)
  for fragment in s.split('.'):
    d.toks.setLen 0
    d.pos = 0
    for sym in selfiesSymbols(fragment):
      if sym != "[nop]":
        d.toks.add sym
    d.deriveFragment()
  d.formRings()
  toSmilesText(d.g)

proc parseSelfies*(
    s: string, sanitise = true, removeHs = true, constraints = scDefault
): Mol =
  ## Reads a molecule from SELFIES (see `selfiesToSmiles` and
  ## `parseSmiles`).
  parseSmiles(selfiesToSmiles(s, constraints), sanitise, removeHs)
