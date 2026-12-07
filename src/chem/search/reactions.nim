## Reaction SMARTS transforms that edit a molecule in place, as RDKit's
## `ChemicalReaction.RunReactantInPlace` does: one reactant template and
## one product template, every product atom mapped (`:n`) to a reactant
## atom. This is what RDKit's normalisation rules need, e.g.
## `[N;X3:1](=[O:2])=[O:3]>>[*+1:1]([*-1:2])=[*:3]`.
##
## Applying a transform finds the first match of the reactant template
## (RDKit's first match) and changes the matched atoms and bonds:
## - an atom's element, if the product atom names a different one;
## - its charge, H count and isotope, if the product atom gives them
##   (`[*+0:1]`, `[NH:2]`, `[13C:3]`); giving an H count also fixes it
##   (as a bracket atom does);
## - a bond's order, if the product template gives a different order
##   from the reactant template (an unwritten bond means single, or
##   aromatic between aromatic atoms; `~` leaves the bond as it is);
## - bonds between mapped atoms that only one template has are added or
##   removed, and reactant atoms the product leaves out are removed.
##
## Atoms keep their aromaticity flags; re-perceive aromaticity afterwards
## if the transform can change it.

import std/[strutils, sequtils]
import ../core/mol
import ./[query, substruct]
import ../io/smarts

type
  AtomChange = object
    reactantAtom: int ## index in the reactant template
    element: int ## new element, or -1 to keep it
    charge, hydrogens, isotope: int ## new values, where `has...`
    hasCharge, hasHydrogens, hasIsotope: bool

  BondChange = object
    a, b: int ## reactant template atoms
    order: BondOrder ## the new order; boNone removes the bond

  Transform* = object ## A parsed single-reactant, single-product reaction SMARTS.
    name*: string
    smarts*: string
    reactant*: Query
    atomChanges: seq[AtomChange]
    bondChanges: seq[BondChange]
    removedAtoms: seq[int] ## reactant template atoms not in the product

func templateElement(e: Expr[AtomPrim]): int =
  ## The element RDKit gives a template atom: its first element primitive
  ## (0 if it has none, e.g. `*`).
  case e.op
  of eoPrim:
    if e.prim.kind == apAtomicNum: e.prim.value else: 0
  of eoNot:
    0
  of eoAnd, eoOr:
    for arg in e.args:
      let element = templateElement(arg)
      if element != 0:
        return element
    0

func requiredValue(e: Expr[AtomPrim], kind: AtomPrimKind): (bool, int) =
  ## The value a primitive of `kind` must have for `e` to hold, if `e`
  ## requires one (only through AND, not inside OR or NOT).
  case e.op
  of eoPrim:
    if e.prim.kind == kind:
      return (true, e.prim.value)
  of eoAnd:
    for arg in e.args:
      let found = requiredValue(arg, kind)
      if found[0]:
        return found
  of eoNot, eoOr:
    discard
  (false, 0)

func isAromaticTemplate(e: Expr[AtomPrim]): bool =
  ## Whether a template atom can only match aromatic atoms (`c`, `[n+]`,
  ## `[n,o]`).
  case e.op
  of eoPrim:
    e.prim.kind == apAromatic
  of eoNot:
    false
  of eoAnd:
    e.args.anyIt(isAromaticTemplate(it))
  of eoOr:
    e.args.allIt(isAromaticTemplate(it))

func templateBondOrder(q: Query, bondIndex: int): BondOrder =
  ## The bond order of a template bond, as RDKit gives it: boNone if the
  ## template leaves it open (`~` or a combination).
  let bond = q.bonds[bondIndex]
  let e = bond.expr
  if e.op != eoPrim:
    return boNone
  case e.prim
  of bpDefault:
    if isAromaticTemplate(q.atoms[bond.a].expr) and
        isAromaticTemplate(q.atoms[bond.b].expr): boAromatic else: boSingle
  of bpSingle:
    boSingle
  of bpDouble:
    boDouble
  of bpTriple:
    boTriple
  of bpQuadruple:
    boQuadruple
  of bpAromatic:
    boAromatic
  of bpAny, bpRing:
    boNone

func splitReaction(smarts: string): (string, string) =
  ## The reactant and product parts of `reactant>>product` (or
  ## `reactant>agent>product`), checking there is one of each.
  var depth = 0
  var arrows: seq[int]
  for i, c in smarts:
    case c
    of '[', '(':
      inc depth
    of ']', ')':
      dec depth
    of '>':
      if depth == 0:
        arrows.add i
    of '.':
      if depth == 0:
        raise newException(
          SmartsError, "only one reactant and one product are supported: " & smarts
        )
    else:
      discard
  if arrows.len != 2:
    raise newException(SmartsError, "expected reactant>>product: " & smarts)
  (smarts[0 ..< arrows[0]], smarts[arrows[1] + 1 .. ^1])

proc parseTransform*(smarts: string, name = ""): Transform =
  ## Parses a reaction SMARTS with one reactant and one product template,
  ## such as `[N:1]=[N:2]#[N:3]>>[N:1]=[N+:2]=[N-:3]`. Every product atom
  ## must be mapped to a reactant atom. Raises `SmartsError`.
  let (reactantText, productText) = splitReaction(smarts.strip)
  let reactant = parseSmarts(reactantText)
  let product = parseSmarts(productText)
  result.name = name
  result.smarts = smarts
  result.reactant = reactant
  # map number -> reactant template atom (-1 if none)
  var largestMap = 0
  for atom in reactant.atoms:
    largestMap = max(largestMap, atom.atomMap)
  var reactantAtomOfMap = newSeqWith(largestMap + 1, -1)
  for i, atom in reactant.atoms:
    if atom.atomMap > 0:
      if reactantAtomOfMap[atom.atomMap] >= 0:
        raise newException(
          SmartsError, "atom map " & $atom.atomMap & " is repeated: " & smarts
        )
      reactantAtomOfMap[atom.atomMap] = i
  # reactant template atom -> product template atom (-1 if none)
  var productAtomOf = newSeqWith(reactant.numAtoms, -1)
  for i, atom in product.atoms:
    let number = atom.atomMap
    if number <= 0 or number > largestMap or reactantAtomOfMap[number] < 0:
      raise newException(
        SmartsError, "every product atom must be mapped to a reactant atom: " & smarts
      )
    let r = reactantAtomOfMap[number]
    if productAtomOf[r] >= 0:
      raise newException(SmartsError, "atom map " & $number & " is repeated: " & smarts)
    productAtomOf[r] = i
  for r in 0 ..< reactant.numAtoms:
    let p = productAtomOf[r]
    if p < 0:
      result.removedAtoms.add r
      continue
    let reactantExpr = reactant.atoms[r].expr
    let productExpr = product.atoms[p].expr
    var change = AtomChange(reactantAtom: r, element: -1)
    let element = templateElement(productExpr)
    if element != 0 and element != templateElement(reactantExpr):
      change.element = element
    (change.hasCharge, change.charge) = requiredValue(productExpr, apCharge)
    (change.hasHydrogens, change.hydrogens) = requiredValue(productExpr, apTotalH)
    (change.hasIsotope, change.isotope) = requiredValue(productExpr, apIsotope)
    result.atomChanges.add change
  # bonds in the product template
  for productBond in 0 ..< product.numBonds:
    let bond = product.bonds[productBond]
    let ra = reactantAtomOfMap[product.atoms[bond.a].atomMap]
    let rb = reactantAtomOfMap[product.atoms[bond.b].atomMap]
    let order = templateBondOrder(product, productBond)
    let reactantBond = reactant.bondBetween(ra, rb)
    if reactantBond >= 0:
      if order != boNone and order != templateBondOrder(reactant, reactantBond):
        result.bondChanges.add BondChange(a: ra, b: rb, order: order)
    else:
      result.bondChanges.add BondChange(
        a: ra, b: rb, order: (if order == boNone: boSingle else: order)
      )
  # bonds only the reactant template has, between atoms both keep
  for bond in reactant.bonds:
    let (pa, pb) = (productAtomOf[bond.a], productAtomOf[bond.b])
    if pa >= 0 and pb >= 0 and product.bondBetween(pa, pb) < 0:
      result.bondChanges.add BondChange(a: bond.a, b: bond.b, order: boNone)

proc applyTransform*(m: var Mol, t: Transform): bool =
  ## Applies `t` at the first match of its reactant template in `m`.
  ## Returns whether `m` changed (false if there is no match, or the
  ## match already looks like the product).
  let match = substructMatch(m, t.reactant)
  if match.len == 0:
    return false
  for change in t.atomChanges:
    let i = match[change.reactantAtom]
    if change.element >= 0 and m.atoms[i].element != change.element:
      m.atoms[i].element = change.element
      result = true
    if change.hasCharge and m.atoms[i].charge != change.charge:
      m.atoms[i].charge = change.charge
      result = true
    if change.hasHydrogens and
        (not m.atoms[i].noImplicit or m.atoms[i].explicitH != change.hydrogens):
      m.atoms[i].explicitH = change.hydrogens
      m.atoms[i].noImplicit = true
      result = true
    if change.hasIsotope and m.atoms[i].isotope != change.isotope:
      m.atoms[i].isotope = change.isotope
      result = true
  for change in t.bondChanges:
    let (a, b) = (match[change.a], match[change.b])
    let bondIndex = m.bondBetween(a, b)
    if change.order == boNone:
      if bondIndex >= 0:
        m = withoutBond(m, bondIndex)
        result = true
    elif bondIndex < 0:
      m.addBond(a, b, change.order)
      m.atoms[a].chiral = ctNone
      m.atoms[b].chiral = ctNone
      result = true
    elif m.bonds[bondIndex].order != change.order:
      if m.bonds[bondIndex].order == boDouble:
        m.clearDoubleBondStereo(bondIndex)
      m.bonds[bondIndex].order = change.order
      result = true
  if t.removedAtoms.len > 0:
    var removed = newSeq[bool](m.numAtoms)
    for r in t.removedAtoms:
      removed[match[r]] = true
    var keep: seq[int]
    for i in 0 ..< m.numAtoms:
      if not removed[i]:
        keep.add i
    m = subMol(m, keep)
    result = true
