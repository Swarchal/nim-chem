## Bemis-Murcko scaffolds: a molecule's rings and the chains linking them,
## as RDKit's `MurckoScaffold.GetScaffoldForMol` (`MurckoDecompose`) and
## `MakeScaffoldGeneric` give them.
##
## There are no radicals, so where RDKit's generic scaffold keeps a radical
## from a bracket atom such as `[I]` (`[CH]`), ours has the full H count.

import std/sequtils
import ../core/[mol, rings, hydrogens]

func linkerAndRingAtoms(m: Mol): seq[bool] =
  ## Ring atoms and the atoms on paths between rings: what is left after
  ## repeatedly removing non-ring atoms with one remaining neighbour.
  ## (Two different shortest paths between rings would enclose a ring, so
  ## this keeps the same atoms as RDKit's walk along shortest paths.)
  let inRing = ringAtoms(m)
  result = newSeq[bool](m.numAtoms)
  var remainingDegree = newSeq[int](m.numAtoms)
  var stack: seq[int]
  for i in 0 ..< m.numAtoms:
    result[i] = true
    remainingDegree[i] = m.degree(i)
    if not inRing[i] and remainingDegree[i] <= 1:
      stack.add i
  while stack.len > 0:
    let i = stack.pop
    if not result[i]:
      continue
    result[i] = false
    for (neighbour, _) in m.adj[i]:
      if result[neighbour]:
        dec remainingDegree[neighbour]
        if not inRing[neighbour] and remainingDegree[neighbour] <= 1:
          stack.add neighbour
  if not inRing.anyIt(it):
    for i in 0 ..< m.numAtoms:
      result[i] = false

func makeGeneric(m: Mol): Mol =
  ## RDKit's `MakeScaffoldGeneric`: every heavy atom a plain carbon and
  ## every bond single, then hydrogen atoms removed.
  result = m
  for atom in result.atoms.mitems:
    if atom.element != 1:
      atom.element = 6
    atom.aromatic = false
    atom.isotope = 0
    atom.charge = 0
    atom.chiral = ctNone
    atom.noImplicit = false
    atom.explicitH = 0
  for bondIndex in 0 ..< result.numBonds:
    result.bonds[bondIndex].order = boSingle
    result.clearDoubleBondStereo(bondIndex)
  result = removeHs(result)

func murckoScaffold*(m: Mol, generic = false): Mol =
  ## The Bemis-Murcko scaffold: ring atoms, the atoms linking rings, and
  ## atoms double-bonded to either (so a ring C=O stays). Side chains are
  ## removed; an aromatic N that loses a substituent gets an H
  ## (`c1ccn(C)c1` → `c1cc[nH]c1`). A molecule without rings gives an
  ## empty molecule. With `generic`, all atoms become carbon and all bonds
  ## single (`c1ccncc1` → `C1CCCCC1`).
  if m.numAtoms == 0:
    return m
  let keepAtoms = linkerAndRingAtoms(m)
  var edited = m
  var keep: seq[int]
  for i in 0 ..< m.numAtoms:
    if keepAtoms[i]:
      keep.add i
      continue
    var removeIt = true
    for (neighbour, bondIndex) in m.adj[i]:
      if not keepAtoms[neighbour]:
        continue
      let neighbourAtom = edited.atoms[neighbour]
      if m.bonds[bondIndex].order == boDouble:
        removeIt = false
        break
      elif neighbourAtom.aromatic and neighbourAtom.element != 6:
        edited.atoms[neighbour].explicitH = 1
      elif neighbourAtom.aromatic and neighbourAtom.element == 6 and
          neighbourAtom.charge == 1:
        edited.atoms[neighbour].explicitH = 1
      elif neighbourAtom.noImplicit or neighbourAtom.chiral != ctNone:
        edited.atoms[neighbour].noImplicit = false
        edited.atoms[neighbour].explicitH = 0
        edited.atoms[neighbour].chiral = ctNone
    if not removeIt:
      keep.add i
  result = subMol(edited, keep)
  if generic:
    result = makeGeneric(result)
