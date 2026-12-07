## The molecular graph SELFIES and SMILES are converted through, and
## reading a bracket atom of either.

import std/strutils
import ../../core/elements
import ./alphabet

# The molecular graph SELFIES and SMILES are derived from: atoms in string
# order, and per atom its outgoing bonds in the order they are written (a
# ring bond appears at both of its atoms).

type
  GAtom* = object
    element*: string
    bare*: bool ## written without brackets (implicit H)
    isotope*: int ## -1: none
    chirality*: string ## "", "@" or "@@"
    hCount*: int ## bracket atoms only
    charge*: int

  GBond* = object
    dst*: int ## -1: placeholder for a ring bond not yet closed
    order*: int
    stereo*: char ## '\0', '/' or '\\'
    ring*: bool

  Graph* = object
    atoms*: seq[GAtom]
    outs*: seq[seq[GBond]]
    counts*: seq[int] ## bond orders at each atom
    roots*: seq[int]

func capacity*(a: GAtom, c: SelfiesConstraints): int =
  bondingCapacity(a.element, a.charge, c) - (if a.bare: 0 else: a.hCount)

proc addAtom*(g: var Graph, a: GAtom, root: bool): int =
  result = g.atoms.len
  if root:
    g.roots.add result
  g.atoms.add a
  g.outs.add @[]
  g.counts.add 0

proc insertBond(g: var Graph, src: int, b: GBond, pos: int) =
  if pos < 0 or pos == g.outs[src].len:
    g.outs[src].add b
  elif g.outs[src][pos].dst < 0:
    g.outs[src][pos] = b
  else:
    g.outs[src].insert(b, pos)

proc addBond*(g: var Graph, src, dst, order: int, stereo: char) =
  g.insertBond(src, GBond(dst: dst, order: order, stereo: stereo), -1)
  g.counts[src] += order
  g.counts[dst] += order

proc addRingBond*(
    g: var Graph, a, b, order: int, aStereo, bStereo: char, aPos, bPos: int
) =
  g.insertBond(a, GBond(dst: b, order: order, stereo: aStereo, ring: true), aPos)
  g.insertBond(b, GBond(dst: a, order: order, stereo: bStereo, ring: true), bPos)
  g.counts[a] += order
  g.counts[b] += order

func findBond*(g: Graph, src, dst: int): int =
  for k, b in g.outs[src]:
    if b.dst == dst:
      return k
  -1

func bondChar*(order: int, stereo: char): string =
  case order
  of 2:
    "="
  of 3:
    "#"
  else:
    (if stereo == '\0': "" else: $stereo)

func atomText*(a: GAtom): string =
  ## The atom as written in SMILES or (without brackets) SELFIES.
  if a.bare:
    return a.element
  if a.isotope >= 0:
    result.add $a.isotope
  result.add a.element
  result.add a.chirality
  if a.hCount != 0:
    result.add "H" & $a.hCount
  elif a.isotope < 0 and a.chirality == "" and a.charge == 0 and
      a.element in organicSubset:
    result.add "H0"
  if a.charge > 0:
    result.add "+" & $a.charge
  elif a.charge < 0:
    result.add "-" & $(-a.charge)

func stereoOf*(c: char): char =
  if c in {'/', '\\'}: c else: '\0'

func bondOrder*(c: char): int =
  case c
  of '=': 2
  of '#': 3
  else: 1

func scanBracketAtom*(s: string, i: int, smiles: bool, atom: var GAtom): bool =
  ## The bracket atom from `s[i]` to the closing `]` (the last character):
  ## isotope, element, `@`/`@@`, H count, charge. In SELFIES the H count is
  ## `H` and one digit and the charge `+1`, `-2`...; in SMILES (`smiles`)
  ## `H` alone means one, charges may be `+`, `++` or `+2`, and an atom map
  ## (dropped) may follow.
  let stop = s.high
  var i = i
  let isoStart = i
  while i < stop and s[i] in Digits:
    inc i
  let iso = s[isoStart ..< i]
  if iso.len > maxNumberDigits or i >= stop or s[i] notin {'A' .. 'Z'}:
    return false
  var element = $s[i]
  inc i
  if i < stop and s[i] in {'a' .. 'z'}:
    element.add s[i]
    inc i
  var chir = ""
  while i < stop and s[i] == '@' and chir.len < 2:
    chir.add '@'
    inc i
  var h = 0
  if i < stop and s[i] == 'H':
    inc i
    if i < stop and s[i] in Digits:
      h = ord(s[i]) - ord('0')
      inc i
    elif smiles:
      h = 1
    else:
      return false
  var charge = 0
  if i < stop and s[i] in {'+', '-'}:
    let c = s[i]
    let sign = if c == '+': 1 else: -1
    inc i
    let start = i
    if smiles:
      var n = 1
      while i < stop and s[i] == c:
        inc n
        inc i
      if n == 1 and i < stop and s[i] in Digits:
        while i < stop and s[i] in Digits:
          inc i
        if i - start > maxNumberDigits:
          return false
        n = parseInt(s[start ..< i])
      charge = sign * n
    else:
      while i < stop and s[i] in {'1' .. '9'}:
        inc i
      if i == start or i - start > maxNumberDigits:
        return false
      charge = sign * parseInt(s[start ..< i])
  if smiles and i < stop and s[i] == ':': # atom map: not kept
    inc i
    if i >= stop or s[i] notin Digits:
      return false
    while i < stop and s[i] in Digits:
      inc i
  if i != stop or element notin selfiesElements:
    return false
  atom = GAtom(
    element: element,
    isotope: (if iso.len > 0: parseInt(iso) else: -1),
    chirality: chir,
    hCount: h,
    charge: charge,
  )
  true
