## Electron counts as RDKit gives them: radical electrons (RDKit's
## `GetNumRadicalElectrons` for a molecule read from SMILES) and pi
## electrons (`GetNumPiElectrons`, which atom-pair and topological-torsion
## fingerprints use).
##
## An atom's pi electrons are 1 if it is aromatic, 0 if RDKit would call it
## sp3, and otherwise the bond order it has beyond one per bond (2 for a
## C=O carbon, 2 for a C#N nitrogen). "sp3" follows RDKit's hybridisation
## rules: four electron domains (bonds, hydrogens and lone pairs), which
## e.g. makes the sulfur of a sulfone or sulfoxide, or the phosphorus of a
## phosphate, sp3, so its S=O and P=O bonds don't count.
##
## `numPiElectrons` assumes, without checking, that the bonds of an atom
## RDKit would call conjugation-capable with four electron domains are
## conjugated (none such turned up in the RDKit checks).

import ./[mol, valence, rdkitdata, aromaticity]

func numRadicalElectrons*(m: Mol, i: int): int =
  ## Unpaired electrons on atom `i`, as RDKit assigns them: only bracket
  ## atoms (`noImplicit`) can have any, when their valence falls short of
  ## what the element allows, e.g. 1 for [CH3] and 2 for [CH2].
  let atom = m.atoms[i]
  if not atom.noImplicit or atom.element == 0:
    return 0
  let valences = rdkitValenceLists[atom.element]
  let outerElectrons = rdkitOuterElectrons[atom.element]
  let charge = atom.charge
  if valences.len == 1 and valences[0] == -1:
    # an element without a valence model (a metal): a bare ion keeps an
    # odd electron, a bonded one none
    if m.degree(i) > 0:
      return 0
    return max(outerElectrons - charge, 0) mod 2
  # an aromatic atom's valence on a Kekulé form, where RDKit counts it (our
  # valence model counts each aromatic bond as 1)
  let valence =
    if atom.aromatic:
      kekuleValences(m)[i]
    else:
      explicitValence(m, i) + atom.explicitH
  let baseCount = if atom.element in [1, 2]: 2 else: 8
  result = baseCount - outerElectrons - valence + charge
  if result < 0:
    result = 0
    if valences.len > 1:
      for allowed in valences:
        if allowed - valence + charge >= 0:
          result = allowed - valence + charge
          break
  let fromOuterShell = outerElectrons - valence - charge
  if fromOuterShell >= 0:
    result = min(result, fromOuterShell)

func totalDegree(m: Mol, i: int): int =
  ## Neighbours plus hydrogens counted on the atom.
  m.degree(i) + totalHCount(m, i)

func electronDomains(m: Mol, i: int): int =
  ## RDKit's `numBondsPlusLonePairs` for a non-aromatic atom: bonded atoms,
  ## hydrogens, lone pairs and radicals around it.
  let atom = m.atoms[i]
  var domains = totalDegree(m, i)
  for (_, bondIndex) in m.adj[i]:
    if m.bonds[bondIndex].order == boNone:
      dec domains
  if atom.element <= 1:
    return domains
  let outerElectrons = rdkitOuterElectrons[atom.element]
  let valence = totalValence(m, i)
  let freeElectrons = outerElectrons - (valence + atom.charge)
  if valence + outerElectrons - atom.charge < 8:
    let radicals = numRadicalElectrons(m, i)
    domains + (freeElectrons - radicals) div 2 + radicals
  else:
    domains + freeElectrons div 2

func isConjugationCandidate(m: Mol, i: int): bool =
  ## RDKit's `isAtomConjugCand` for a non-aromatic atom: one that can take
  ## part in conjugation (not a hypervalent atom, and for elements past
  ## neon not an N- or O-group atom with two or more neighbours).
  let atom = m.atoms[i]
  let valences = rdkitValenceLists[atom.element]
  if atom.charge == 0 and valences[0] >= 0 and totalValence(m, i) > valences[0]:
    return false
  let outerElectrons = rdkitOuterElectrons[atom.element]
  if not (
    atom.element <= 10 or outerElectrons notin [5, 6] or
    (outerElectrons == 6 and totalDegree(m, i) < 2)
  ):
    return false
  # RDKit's `countAtomElec`: electrons the atom could give to a pi system
  let defaultValence = valences[0]
  if defaultValence <= 1:
    return false
  var degree = totalDegree(m, i)
  for (_, bondIndex) in m.adj[i]:
    if m.bonds[bondIndex].order == boNone:
      dec degree
  if degree > 3:
    return false
  let lonePairElectrons = max(outerElectrons - defaultValence - atom.charge, 0)
  var electrons =
    (defaultValence - degree) + lonePairElectrons - numRadicalElectrons(m, i)
  if electrons > 1 and explicitValence(m, i) - m.degree(i) > 1:
    electrons = 1
  electrons > 0

func isSp3(m: Mol, i: int): bool =
  ## Whether RDKit calls non-aromatic atom `i` sp3 hybridised.
  let atom = m.atoms[i]
  if atom.element == 0:
    return false
  if atom.chiral != ctNone and totalDegree(m, i) == 4:
    return true
  let domains =
    if atom.element < 89:
      electronDomains(m, i)
    else:
      totalDegree(m, i)
  if domains != 4:
    return false
  if totalDegree(m, i) > 3:
    return true
  # sp2 instead if one of its bonds is conjugated: a bond is only marked
  # conjugated when both its atoms are candidates, and none of the atoms
  # with four domains, multiple bonds and at most three neighbours (a
  # sulfoxide S, a chlorate Cl) is one; for any other the conjugation is
  # assumed
  not isConjugationCandidate(m, i)

func numPiElectrons*(m: Mol, i: int): int =
  ## Pi electrons on atom `i`, as RDKit's `GetNumPiElectrons` counts them:
  ## 1 for an aromatic atom, else the bond order beyond one per bond (0
  ## for an atom RDKit calls sp3).
  if m.atoms[i].aromatic:
    return 1
  for (_, bondIndex) in m.adj[i]:
    let order = m.bonds[bondIndex].order
    if order != boNone:
      result += bondValence(order) - 1
  if result > 0 and isSp3(m, i):
    result = 0
