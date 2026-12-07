## Tautomer enumeration, scoring and canonical tautomers; expected results
## are RDKit's (rdMolStandardize.TautomerEnumerator, TautomerParent,
## SuperParent), compared as our canonical SMILES.

import std/[unittest, sequtils, algorithm]
import chem

proc same(m: Mol, expected: string): bool =
  ## Whether `m` is the molecule `expected`.
  let ours = m.toSmiles
  let theirs = canonicalSmiles(expected)
  if ours != theirs:
    checkpoint "got " & ours & ", expected " & theirs
  ours == theirs

proc tautomerSmiles(smiles: string): seq[string] =
  parseSmiles(smiles).enumerateTautomers.mapIt(it.toSmiles)

proc expectedSmiles(smilesList: openArray[string]): seq[string] =
  smilesList.mapIt(canonicalSmiles(it)).sorted

suite "SMARTS for tautomer rules":
  test "heteroatom neighbours and ranges":
    let m = parseSmiles("OCC(=O)N")
    check m.substructMatches("[z]") == @[@[1], @[2]]
    check m.substructMatches("[z2]") == @[@[2]]
    check m.substructMatches("[z{1-2}]") == @[@[1], @[2]]
    check m.substructMatches("[z0]") == @[@[0], @[3], @[4]]
    check m.substructMatches("[CR{0-2}]") == @[@[1], @[2]]
    check m.substructMatches("[Z1]") == @[@[1]]
    check m.substructMatches("[D{2-}]") == @[@[1], @[2]]
    check m.substructMatches("[D{-1}]") == @[@[0], @[3], @[4]]
    check parseSmiles("Oc1ccccc1").substructMatches("[cz{0-1}]").len == 6

  test "bad ranges":
    expect SmartsError:
      discard parseSmarts("[R{1-}")
    expect SmartsError:
      discard parseSmarts("[R{12}]")
    expect SmartsError:
      discard parseSmarts("[R{3-1}]")

suite "enumerate tautomers":
  test "as RDKit enumerates them":
    check tautomerSmiles("CC(=O)C") == expectedSmiles(["C=C(C)O", "CC(C)=O"])
    check tautomerSmiles("Oc1ccccc1") == expectedSmiles(["O=C1C=CC=CC1", "Oc1ccccc1"])
    check tautomerSmiles("Cc1ccccn1") == expectedSmiles(["C=C1C=CC=CN1", "Cc1ccccn1"])
    check tautomerSmiles("Oc1ccncc1") ==
      expectedSmiles(["O=C1C=CN=CC1", "O=c1cc[nH]cc1", "Oc1ccncc1"])
    check tautomerSmiles("Cc1ccc2[nH]cnc2c1") ==
      expectedSmiles(["Cc1ccc2[nH]cnc2c1", "Cc1ccc2nc[nH]c2c1"])
    check tautomerSmiles("CC(C)=NO") == expectedSmiles(["CC(C)=NO", "CC(C)N=O"])
    check tautomerSmiles("C/C=C/C(=O)CC") ==
      expectedSmiles(
        ["C=CC=C(O)CC", "C=CCC(=O)CC", "C=CCC(O)=CC", "CC=CC(=O)CC", "CC=CC(O)=CC"]
      )

  test "stereo is removed where a tautomer change happens":
    check tautomerSmiles("N[C@@H](C)C(=O)O") ==
      expectedSmiles(["C=C(N)C(O)O", "CC(=N)C(O)O", "CC(N)=C(O)O", "CC(N)C(=O)O"])
    # a centre away from the tautomeric group keeps its stereo
    check tautomerSmiles("C[C@H](O)CC(C)=O") ==
      expectedSmiles(["C=C(O)C[C@H](C)O", "CC(=O)C[C@H](C)O", "CC(O)=C[C@H](C)O"])

  test "a molecule without tautomers":
    check tautomerSmiles("CCOCC") == @["CCOCC"]

suite "canonical tautomer":
  test "as RDKit picks it":
    for (smiles, expected) in [
      ("Oc1ccncc1", "O=c1cc[nH]cc1"),
      ("O=C1C=CN=CC1", "O=c1cc[nH]cc1"),
      ("Oc1nccc2ccccc12", "O=c1[nH]ccc2ccccc12"),
      ("C=C(C)O", "CC(C)=O"),
      ("OC1=CCCCC1", "O=C1CCCCC1"),
      ("O=C1C=CC=CC1", "Oc1ccccc1"),
      ("N[C@@H](C)C(=O)O", "CC(N)C(=O)O"),
      ("CC(C)N=O", "CC(C)=NO"),
    ]:
      check parseSmiles(smiles).canonicalTautomer.same(expected)

  test "the same for every tautomer":
    let tautomers = parseSmiles("O=c1cc[nH]c(=O)[nH]1").enumerateTautomers
    check tautomers.len > 1
    let first = tautomers[0].canonicalTautomer.toSmiles
    for t in tautomers:
      check t.canonicalTautomer.toSmiles == first

  test "scores":
    check parseSmiles("c1ccccc1").tautomerScore == 250
    check parseSmiles("c1ccncc1").tautomerScore == 100
    check parseSmiles("CC(C)=O").tautomerScore == 5 # C=O, C=hetero, 2 methyls
    check parseSmiles("CS").tautomerScore == 0 # a methyl, an H on S

suite "parents":
  test "tautomer and super parents":
    check parseSmiles("Oc1ccncc1").tautomerParent.same("O=c1cc[nH]cc1")
    check parseSmiles("[Na+].[O-]c1ccncc1").superParent.same("O=c1cc[nH]cc1")
    check parseSmiles("[13CH3][C@H](O)C(C)=O").superParent.same("CC(=O)C(C)O")

suite "custom tautomer rules":
  test "only the rules given are applied (as RDKit with a rules file)":
    let ketoEnol = parseTautomerTransform("[CX4!H0]-[C]=[O;X1]", name = "keto/enol")
    check enumerateTautomers(parseSmiles("CC(C)=O"), [ketoEnol])
      .mapIt(it.toSmiles).sorted == @["C=C(C)O", "CC(C)=O"]
    check enumerateTautomers(parseSmiles("CC(=O)CC(C)=O"), [ketoEnol])
      .mapIt(it.toSmiles).sorted ==
      @[
        "C=C(O)C=C(C)O", "C=C(O)CC(=C)O", "C=C(O)CC(C)=O", "CC(=O)C=C(C)O",
        "CC(=O)CC(C)=O",
      ]

  test "bad rules":
    expect SmartsError:
      discard parseTautomerTransform("[C")
    expect ValueError: # unknown charge symbol
      discard parseTautomerTransform("C=O", charges = "x0")
    expect ValueError: # fewer bond orders than bonds
      discard parseTautomerTransform("C=CO", bondOrders = "-")
    expect ValueError: # one atom
      discard parseTautomerTransform("C")

  test "the default rules are RDKit's":
    check defaultTautomerRules().len == defaultTautomerTransforms.len
