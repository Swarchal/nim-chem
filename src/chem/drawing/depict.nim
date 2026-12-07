## 2D coordinates for drawing a molecule (depiction): regular rings,
## 120° zig-zag chains, the right cis/trans on stereo double bonds, and a
## clean-up that flips branches to remove overlaps. Bonds are 1.5 long
## (as RDKit's). The layout depends only on the molecule, not on its atom
## order: it is computed on a canonically numbered copy.
##
## Ring systems (rings sharing atoms) are built ring by ring: the first as
## a regular polygon, each next one by placing its unplaced atoms on an
## arc between placed ones (a regular polygon when it shares one bond;
## spiro rings point away from the system). The ring systems and the
## acyclic atoms joining them form a tree, which is laid out outwards from
## the largest ring system.
##
## Limitations: cages and other bridged systems are drawn as projections and
## can have crossing bonds. A stereo double bond in a ring of 8 or more atoms
## is drawn right when that ring is a ring system of its own (macrocycles),
## but not always when it is fused or bridged with others. Fragments of over
## 250 atoms skip the overlap clean-up.

import std/[algorithm, math, sequtils]
import ../core/[mol, rings, canon, vectors]
import ./placement

export bondLength

# ---------------------------------------------------------------------------
# Clean-up: flip branches to remove overlaps

func clashScore(m: Mol, pos: seq[Vec2], atoms: seq[int], inComp: seq[bool]): float =
  ## How crowded the drawing of `atoms` (a component) is: atoms closer
  ## than 0.9 bond lengths (more the closer), plus crossing bonds.
  const near = 0.9 * bondLength
  for p in 0 ..< atoms.len:
    for q in p + 1 ..< atoms.len:
      let (i, j) = (atoms[p], atoms[q])
      let d = len(pos[i] - pos[j])
      if d < near and m.bondBetween(i, j) < 0:
        result += (bondLength / max(d, 0.05)) ^ 2
  # bond crossings
  for b1 in 0 ..< m.numBonds:
    let (a1, c1) = (m.bonds[b1].a, m.bonds[b1].b)
    if not inComp[a1]:
      continue
    for b2 in b1 + 1 ..< m.numBonds:
      let (a2, c2) = (m.bonds[b2].a, m.bonds[b2].b)
      if a2 == a1 or a2 == c1 or c2 == a1 or c2 == c1:
        continue
      let (p1, p2, p3, p4) = (pos[a1], pos[c1], pos[a2], pos[c2])
      if side(p3, p1, p2) * side(p4, p1, p2) < 0 and
          side(p1, p3, p4) * side(p2, p3, p4) < 0:
        result += 1

func movedScore(
    m: Mol, pos: seq[Vec2], atoms: seq[int], inComp, moved: seq[bool]
): float =
  ## The part of `clashScore` that moving the `moved` atoms rigidly can
  ## change: pairs of a moved and an unmoved atom, and pairs of bonds not
  ## both inside the moved part.
  const near = 0.9 * bondLength
  for i in atoms:
    if not moved[i]:
      continue
    for j in atoms:
      if moved[j]:
        continue
      let d = len(pos[i] - pos[j])
      if d < near and m.bondBetween(i, j) < 0:
        result += (bondLength / max(d, 0.05)) ^ 2
  for b1 in 0 ..< m.numBonds:
    let (a1, c1) = (m.bonds[b1].a, m.bonds[b1].b)
    if not inComp[a1] or not (moved[a1] or moved[c1]):
      continue
    let rigid1 = moved[a1] and moved[c1]
    for b2 in 0 ..< m.numBonds:
      if b2 == b1:
        continue
      let (a2, c2) = (m.bonds[b2].a, m.bonds[b2].b)
      if not inComp[a2]:
        continue
      let touched2 = moved[a2] or moved[c2]
      if (rigid1 and moved[a2] and moved[c2]) or (touched2 and b2 < b1):
        continue
      if a2 == a1 or a2 == c1 or c2 == a1 or c2 == c1:
        continue
      let (p1, p2, p3, p4) = (pos[a1], pos[c1], pos[a2], pos[c2])
      if side(p3, p1, p2) * side(p4, p1, p2) < 0 and
          side(p1, p3, p4) * side(p2, p3, p4) < 0:
        result += 1

proc stereoOk(L: Layout): bool =
  ## Every stereo double bond drawn as stored, with each substituent
  ## clearly off the bond's line (else readers can't tell cis from trans).
  for bi, bd in L.m.bonds:
    if bd.order != boDouble or bd.stereo == bsNone:
      continue
    let (pa, pb) = (L.pos[bd.a], L.pos[bd.b])
    let l = len(pb - pa)
    for (x, other) in [(bd.a, bd.b), (bd.b, bd.a)]:
      for nb in L.m.neighbours(x):
        if nb != other and abs(side(L.pos[nb], pa, pb)) < 0.2 * bondLength * l:
          return false
    let (ra, rb) = bd.stereoAtoms
    let same = side(L.pos[ra], pa, pb) * side(L.pos[rb], pa, pb) > 0
    if same != (bd.stereo == bsCis):
      return false
  true

proc cleanUp(L: var Layout, atoms: seq[int]) =
  let m = L.m
  if atoms.len > 250:
    return # (quadratic; large molecules keep the plain layout)
  var inComp = newSeq[bool](m.numAtoms)
  for x in atoms:
    inComp[x] = true
  var score = clashScore(m, L.pos, atoms, inComp)
  if score == 0:
    return
  let inRing = ringBonds(m)
  let wasOk = stereoOk(L)
  for _ in 1 .. 3:
    var improved = false
    for bi, bd in m.bonds:
      if inRing[bi] or bd.order != boSingle or not inComp[bd.a]:
        continue
      # the side of `b` (the smaller one is moved)
      var sideB = newSeq[bool](m.numAtoms)
      var stack = @[bd.b]
      sideB[bd.b] = true
      while stack.len > 0:
        let x = stack.pop
        for y in m.neighbours(x):
          if not sideB[y] and not (x == bd.b and y == bd.a):
            sideB[y] = true
            stack.add y
      var moved = toSeq(0 ..< m.numAtoms).filterIt(sideB[it])
      var pivot = bd.a
      if moved.len * 2 > atoms.len:
        moved = atoms.filterIt(not sideB[it])
        pivot = bd.b
      var isMoved = newSeq[bool](m.numAtoms)
      for x in moved:
        isMoved[x] = true
      let before = movedScore(m, L.pos, atoms, inComp, isMoved)
      if before == 0:
        continue # nothing this bond can fix
      let (pa, pb) = (L.pos[bd.a], L.pos[bd.b])
      var moves: seq[seq[Vec2]]
      # reflection in the bond's line, and small rotations about the pivot
      block:
        let u = (pb - pa) * (1 / len(pb - pa))
        var refl = L.pos
        for x in moved:
          let v = L.pos[x] - pa
          let along = u * (v.x * u.x + v.y * u.y)
          refl[x] = pa + along * 2 - v
        moves.add refl
      for ang in [PI / 6, -PI / 6, PI / 3, -PI / 3]:
        var rot = L.pos
        for x in moved:
          rot[x] = L.pos[pivot] + rotate(L.pos[x] - L.pos[pivot], ang)
        moves.add rot
      for k, candidate in moves:
        let s = score - before + movedScore(m, candidate, atoms, inComp, isMoved)
        # rotations bend angles, so they must gain more
        if s < score - (if k == 0: 1e-9 else: 1.0):
          let old = L.pos
          L.pos = candidate
          if wasOk and not stereoOk(L):
            L.pos = old
            continue
          score = s
          improved = true
          break
      if score == 0:
        return
    if not improved:
      return

# ---------------------------------------------------------------------------

proc orient(L: var Layout, atoms: seq[int]) =
  ## Centres the component and turns its longest extent horizontal (its
  ## first atom on the left).
  var c: Vec2
  for x in atoms:
    c = c + L.pos[x]
  c = c * (1 / float(atoms.len))
  var (sxx, sxy, syy) = (0.0, 0.0, 0.0)
  for x in atoms:
    let d = L.pos[x] - c
    sxx += d.x * d.x
    sxy += d.x * d.y
    syy += d.y * d.y
  let angle = 0.5 * arctan2(2 * sxy, sxx - syy)
  for x in atoms:
    L.pos[x] = rotate(L.pos[x] - c, -angle)
  if atoms.len > 1 and L.pos[atoms[0]].x > 1e-6:
    for x in atoms:
      L.pos[x] = L.pos[x] * -1.0
  # tidy -0.0 and rounding noise
  for x in atoms:
    if abs(L.pos[x].x) < 1e-12:
      L.pos[x].x = 0
    if abs(L.pos[x].y) < 1e-12:
      L.pos[x].y = 0

proc layoutCanonical(m: Mol): seq[Vec2] =
  var L = Layout(
    m: m,
    pos: newSeq[Vec2](m.numAtoms),
    placed: newSeq[bool](m.numAtoms),
    queued: newSeq[bool](m.numAtoms),
    system: newSeqWith(m.numAtoms, -1),
  )
  L.rings = sssr(m)
  # ring systems: rings sharing atoms
  var ringSys = newSeqWith(L.rings.len, -1)
  for r in 0 ..< L.rings.len:
    if ringSys[r] >= 0:
      continue
    ringSys[r] = L.systems.len
    var members = @[r]
    var k = 0
    while k < members.len:
      let a = members[k]
      inc k
      for b in 0 ..< L.rings.len:
        if ringSys[b] < 0 and L.rings[a].anyIt(it in L.rings[b]):
          ringSys[b] = L.systems.len
          members.add b
    L.systems.add members
  for s, members in L.systems:
    for r in members:
      for x in L.rings[r]:
        L.system[x] = s
  L.local = newSeq[seq[Vec2]](L.systems.len)
  for s in 0 ..< L.systems.len:
    layoutSystem(L, s)

  let comp = connectedComponents(m)
  var compAtoms = newSeq[seq[int]](componentCount(comp))
  for i in 0 ..< m.numAtoms:
    compAtoms[comp[i]].add i
  compAtoms.sort(
    proc(a, b: seq[int]): int =
      cmp(a[0], b[0])
  )
  var right = 0.0
  for atoms in compAtoms:
    # start from the largest ring system, else the first atom
    var start = atoms[0]
    var bestSize = 0
    for x in atoms:
      let s = L.system[x]
      if s >= 0:
        var size = 0
        for r in L.systems[s]:
          size += L.rings[r].len
        if size > bestSize:
          bestSize = size
          start = x
    var queue: seq[(int, int)]
    L.pos[start] = (0.0, 0.0)
    L.placed[start] = true
    if L.system[start] >= 0:
      placeSystem(L, L.system[start], start, -1)
      for x in atoms:
        if L.placed[x]:
          L.queued[x] = true
          queue.add (x, -1)
    else:
      L.queued[start] = true
      queue.add (start, -1)
    var head = 0
    while head < queue.len:
      let (x, parent) = queue[head]
      inc head
      expand(L, x, parent, queue)
    cleanUp(L, atoms)
    orient(L, atoms)
    # next to the components before
    var (lo, hi) = (Inf, -Inf)
    for x in atoms:
      lo = min(lo, L.pos[x].x)
      hi = max(hi, L.pos[x].x)
    let shift =
      if atoms == compAtoms[0]:
        -lo
      else:
        right + bondLength * 1.5 - lo
    for x in atoms:
      L.pos[x].x += shift
    right = hi + shift
  # centre the whole drawing
  if m.numAtoms > 0:
    var (lo, hi) = (Inf, -Inf)
    for p in L.pos:
      lo = min(lo, p.x)
      hi = max(hi, p.x)
    let mid = (lo + hi) / 2
    for p in L.pos.mitems:
      p.x -= mid
  L.pos

proc canonicalCopy(m: Mol): (Mol, seq[int]) =
  ## `m` numbered by canonical rank, with bonds and neighbour lists in a
  ## canonical order; and each original atom's new index.
  let rank = canonicalRanks(m)
  var order = newSeq[int](m.numAtoms)
  for i, r in rank:
    order[r] = i
  var c: Mol
  for i in order:
    c.addAtom m.atoms[i]
  var bonds = toSeq(0 ..< m.numBonds)
  bonds.sort(
    proc(x, y: int): int =
      let (a1, b1) = (
        min(rank[m.bonds[x].a], rank[m.bonds[x].b]),
        max(rank[m.bonds[x].a], rank[m.bonds[x].b]),
      )
      let (a2, b2) = (
        min(rank[m.bonds[y].a], rank[m.bonds[y].b]),
        max(rank[m.bonds[y].a], rank[m.bonds[y].b]),
      )
      cmp((a1, b1), (a2, b2))
  )
  for bi in bonds:
    let bd = m.bonds[bi]
    # each bond from its lower-ranked atom
    var (a, b) = (rank[bd.a], rank[bd.b])
    var refs = (rank[bd.stereoAtoms[0]], rank[bd.stereoAtoms[1]])
    if a > b:
      swap(a, b)
      refs = (refs[1], refs[0])
    let nb = c.addBond(a, b, bd.order)
    if bd.stereo != bsNone:
      c.bonds[nb].stereo = bd.stereo
      c.bonds[nb].stereoAtoms = refs
  for a in c.adj.mitems:
    a.sort()
  (c, rank)

proc compute2DCoords*(m: var Mol) =
  ## Sets `m.coords` to a 2D layout (z = 0), replacing any coordinates.
  ## Double-bond cis/trans is drawn as stored; tetrahedral stereo is left
  ## to wedges (see `geometry.chooseWedges`). Stereo double bonds in rings
  ## (8 or more atoms) may come out wrong.
  let (c, rank) = canonicalCopy(m)
  let pos = layoutCanonical(c)
  m.coords = newSeq[Point3](m.numAtoms)
  for i in 0 ..< m.numAtoms:
    let p = pos[rank[i]]
    m.coords[i] = (p.x, p.y, 0.0)

proc with2DCoords*(m: Mol): Mol =
  ## A copy of `m` with 2D coordinates (see `compute2DCoords`).
  result = m
  compute2DCoords(result)
