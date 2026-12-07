## Core molecule functions: elements, the graph, valences, rings,
## symmetry classes, electrons and legacy CIP ranks. Expected values are
## RDKit's (2025.09) unless a test says otherwise.

import std/[unittest, sequtils, algorithm]
import chem

func near(a, b: float): bool =
  abs(a - b) < 1e-6

func perAtom[T](m: Mol, value: proc(m: Mol, i: int): T {.noSideEffect.}): seq[T] =
  for i in 0 ..< m.numAtoms:
    result.add value(m, i)

func groups(classes: openArray[int]): seq[seq[int]] =
  ## The atoms grouped by class, so classes numbered differently compare
  ## equal when they split the atoms the same way.
  var byClass: seq[(int, int)]
  for atom, atomClass in classes:
    byClass.add (atomClass, atom)
  byClass.sort()
  for (atomClass, atom) in byClass:
    if result.len == 0 or classes[result[^1][0]] != atomClass:
      result.add @[atom]
    else:
      result[^1].add atom
  result = result.sortedByIt(it[0]) # by first atom

suite "elements":
  test "symbols and atomic numbers":
    check atomicNumber("C") == 6
    check atomicNumber("Cl") == 17
    check atomicNumber("cl") == -1
    check atomicNumber("Xx") == -1
    check symbol(35) == "Br"
    check isValidElement(118)
    check not isValidElement(119)

  test "monoisotopic masses (RDKit's most common isotope masses)":
    check near(monoMass(6), 12.0)
    check near(monoMass(17), 34.96885268)
    check near(monoMass(35), 78.9183371)
    check near(monoMass(26), 55.9349375)
    check near(monoMass(92), 238.0507882)

  test "organic subset and aromatic elements":
    check inOrganicSubset(6)
    check inOrganicSubset(53)
    check not inOrganicSubset(26)
    check canBeAromatic(7)
    check inOrganicAromatic(16)
    check not inOrganicAromatic(9)

  test "valences without a model are empty (metals)":
    check defaultValences(6) == @[4]
    check defaultValences(26).len == 0

suite "molecule graph":
  test "building a molecule by hand":
    var m: Mol
    let carbon = m.addAtom(initAtom(6))
    let oxygen = m.addAtom(initAtom(8))
    let bond = m.addBond(carbon, oxygen, boDouble)
    check m.numAtoms == 2
    check m.bondBetween(carbon, oxygen) == bond
    check m.bondBetween(oxygen, carbon) == bond
    check m.bonds[bond].otherAtom(carbon) == oxygen
    check toSeq(m.atomBonds(carbon)) == @[(oxygen, bond)]
    check toSeq(m.neighbours(oxygen)) == @[carbon]
    check m.toSmiles == "C=O"

  test "bond valences":
    check bondValence(boSingle) == 1
    check bondValence(boDouble) == 2
    check bondValence(boTriple) == 3
    check bondValence(boAromatic) == 1

  test "removing a bond":
    let m = parseSmiles("C1CC1C")
    let ringBond = m.bondBetween(0, 2)
    let opened = m.withoutBond(ringBond)
    check opened.numBonds == m.numBonds - 1
    check opened.bondBetween(0, 2) == -1
    check opened.toSmiles == "CCCC"

  test "double-bond stereo set by hand":
    var m = parseSmiles("CC=CC")
    let doubleBond = m.bondBetween(1, 2)
    m.setDoubleBondStereo(doubleBond, 0, 3, cis = false)
    check m.toSmiles == "C/C=C/C"
    m.setDoubleBondStereo(doubleBond, 0, 3, cis = true)
    check m.toSmiles == "C/C=C\\C"
    m.clearDoubleBondStereo(doubleBond)
    check m.toSmiles == "CC=CC"

  test "charge text, permutation parity and chirality flips":
    check chargeSuffix(0) == ""
    check chargeSuffix(1) == "+"
    check chargeSuffix(-1) == "-"
    check chargeSuffix(2) == "+2"
    check permutationParity([1, 2, 3], [1, 2, 3]) == 0
    check permutationParity([1, 2, 3], [2, 1, 3]) == 1
    check permutationParity([1, 2, 3], [2, 3, 1]) == 0
    check flip(ctCW) == ctCCW
    check flip(ctCCW) == ctCW
    check flip(ctNone) == ctNone

suite "valences":
  test "implicit hydrogens":
    check parseSmiles("C=CC#N").perAtom(implicitHCount) == @[2, 1, 0, 0]
    check parseSmiles("[NH2+]=C").perAtom(implicitHCount) == @[0, 2]
    check parseSmiles("CCO.[Na+].[Cl-]").perAtom(implicitHCount) == @[3, 2, 1, 0, 0]
    check parseSmiles("N[C@@H](C)C(=O)O").perAtom(implicitHCount) == @[2, 0, 3, 0, 0, 1]

  test "total valences of non-aromatic atoms":
    check parseSmiles("C=CC#N").perAtom(totalValence) == @[4, 4, 4, 3]
    check parseSmiles("OC(Cl)(Br)F").perAtom(totalValence) == @[2, 4, 1, 1, 1]
    check parseSmiles("[CH3]").perAtom(totalValence) == @[3]
    check parseSmiles("[O]").perAtom(totalValence) == @[0]

  test "Kekulé valences, as RDKit counts them":
    check parseSmiles("CC(=O)Oc1ccccc1C(=O)O").kekuleValences ==
      @[4, 4, 2, 2, 4, 4, 4, 4, 4, 4, 4, 2, 2]
    check parseSmiles("c1ccoc1").kekuleValences == @[4, 4, 4, 2, 4]
    check parseSmiles("c1ccc2ccccc2c1").kekuleValences == newSeqWith(10, 4)

  test "over-valent atoms raise ValenceError":
    let m = parseSmiles("C(C)(C)(C)(C)C", sanitise = false)
    expect ValenceError:
      checkValences(m)
    expect ValenceError:
      discard parseSmiles("C(C)(C)(C)(C)C")

suite "rings and components":
  test "ring atoms and bonds":
    let m = parseSmiles("C1CC1CC1CCC1")
    check m.ringAtoms == @[true, true, true, false, true, true, true, true]
    check m.ringBonds == @[true, true, false, false, true, true, true, true, true]
    check parseSmiles("c1ccc2ccccc2c1").ringBonds == newSeqWith(11, true)

  test "ring bond indices follow the ring":
    let m = parseSmiles("C1CC1CC1CCC1")
    for ring in m.sssr:
      let bonds = m.ringBondIndices(ring)
      check bonds.len == ring.len
      for bond in bonds:
        check m.ringBonds[bond]

  test "connected components":
    let m = parseSmiles("CCO.[Na+].[Cl-]")
    check m.numComponents == 3
    check m.connectedComponents == @[0, 0, 0, 1, 2]
    check componentCount(m.connectedComponents) == 3

  test "ring systems from ring bonds":
    let m = parseSmiles("C1CC1CC1CCC1")
    let systems = m.connectedComponents(m.ringBonds)
    check componentCount(systems) == 3 # two rings and the linking CH2
    check systems[0] == systems[2]
    check systems[4] == systems[7]
    check systems[0] != systems[4]

suite "symmetry classes (as RDKit's CanonicalRankAtoms without tie-breaking)":
  test "same atom groups as RDKit":
    # RDKit numbers the classes differently: compare the groups
    let cases = [
      ("CC(=O)Oc1ccccc1C(=O)O", @[0, 9, 1, 8, 11, 6, 4, 5, 7, 12, 10, 2, 3]),
      ("c1ccc2ccccc2c1", @[0, 0, 4, 8, 4, 0, 0, 4, 8, 4]),
      ("C1CC1CC1CCC1", @[3, 3, 7, 5, 6, 1, 0, 1]),
      ("CC(C)(C)C", @[0, 4, 0, 0, 0]),
      ("C/C=C/C", @[0, 2, 2, 0]),
      ("c1ccoc1", @[0, 0, 2, 4, 2]),
    ]
    for (smiles, rdkitClasses) in cases:
      let m = parseSmiles(smiles)
      check groups(m.symmetryClasses) == groups(rdkitClasses)
      check groups(m.symmetryClasses(useStereo = false)) == groups(rdkitClasses)

  test "stereo splits classes as in RDKit":
    let cases = [
      ("F[C@H](Cl)C[C@H](F)Cl", @[0, 5, 2, 4, 5, 0, 2], @[0, 5, 2, 4, 5, 0, 2]),
      ("F[C@H](Cl)C[C@@H](F)Cl", @[0, 5, 2, 4, 6, 1, 3], @[0, 5, 2, 4, 5, 0, 2]),
      ("C[C@H](O)C(O)[C@@H](C)O", @[0, 6, 3, 5, 2, 7, 1, 4], @[0, 5, 2, 7, 4, 5, 0, 2]),
      ("C[C@H](O)C(O)[C@H](C)O", @[0, 6, 3, 5, 2, 6, 0, 3], @[0, 5, 2, 7, 4, 5, 0, 2]),
    ]
    for (smiles, withStereo, withoutStereo) in cases:
      let m = parseSmiles(smiles)
      check groups(m.symmetryClasses) == groups(withStereo)
      check groups(m.symmetryClasses(useStereo = false)) == groups(withoutStereo)

  test "whether a molecule has stereo":
    check parseSmiles("F[C@H](Cl)C[C@H](F)Cl").hasStereo
    check parseSmiles("C/C=C/C").hasStereo
    check not parseSmiles("FC(Cl)CC(F)Cl").hasStereo

suite "radical electrons":
  test "as RDKit assigns them":
    check parseSmiles("[CH3]").perAtom(numRadicalElectrons) == @[1]
    check parseSmiles("[CH2]C").perAtom(numRadicalElectrons) == @[1, 0]
    check parseSmiles("[CH]").perAtom(numRadicalElectrons) == @[3]
    check parseSmiles("[O]").perAtom(numRadicalElectrons) == @[2]
    check parseSmiles("[NH2+]=C").perAtom(numRadicalElectrons) == @[0, 0]
    check parseSmiles("CCO.[Na+].[Cl-]").perAtom(numRadicalElectrons) == @[
      0, 0, 0, 0, 0
    ]

  test "aromatic atoms have none":
    check parseSmiles("c1ccc2ccccc2c1").perAtom(numRadicalElectrons) == newSeqWith(
      10, 0
    )
    check parseSmiles("c1ccoc1").perAtom(numRadicalElectrons) == @[0, 0, 0, 0, 0]
    check parseSmiles("CC(=O)Oc1ccccc1C(=O)O").perAtom(numRadicalElectrons) ==
      newSeqWith(13, 0)
    check parseSmiles("c1ccsc1").perAtom(numRadicalElectrons) == @[0, 0, 0, 0, 0]
    check parseSmiles("c1cc[nH]c1").perAtom(numRadicalElectrons) == @[0, 0, 0, 0, 0]
    check parseSmiles("[cH-]1cccc1").perAtom(numRadicalElectrons) == @[0, 0, 0, 0, 0]

  test "an aromatic radical (phenyl)":
    check parseSmiles("c1cc[c]cc1").perAtom(numRadicalElectrons) ==
      @[0, 0, 0, 1, 0, 0]

suite "legacy CIP ranks (RDKit's _CIPRank)":
  test "same ranks as RDKit":
    check parseSmiles("CC(=O)Oc1ccccc1C(=O)O").legacyCipRanks ==
      @[0, 8, 12, 10, 6, 4, 2, 1, 3, 5, 7, 11, 9]
    check parseSmiles("C1CC1CC1CCC1").legacyCipRanks == @[2, 2, 5, 3, 4, 1, 0, 1]
    check parseSmiles("OC(Cl)(Br)F").legacyCipRanks == @[1, 0, 3, 4, 2]
    check parseSmiles("N[C@@H](C)C(=O)O").legacyCipRanks == @[3, 1, 0, 2, 5, 4]
    check parseSmiles("C=CC#N").legacyCipRanks == @[0, 1, 2, 3]
    check parseSmiles("[NH2+]=C").legacyCipRanks == @[1, 0]
