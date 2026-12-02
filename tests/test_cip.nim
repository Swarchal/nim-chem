import std/[unittest, random, strutils]
import chem

proc atomLabels(smiles: string): seq[(int, CipLabel)] =
  ## The labelled atoms of `legacyCipLabels`, as (atom, label).
  let labels = legacyCipLabels(parseSmiles(smiles))
  for i, label in labels.atoms:
    if label != clNone:
      result.add (i, label)

proc bondLabels(smiles: string): seq[CipLabel] =
  let labels = legacyCipLabels(parseSmiles(smiles))
  for label in labels.bonds:
    if label != clNone:
      result.add label

suite "legacy CIP labels":
  test "tetrahedral centres":
    check atomLabels("N[C@@H](C)C(=O)O") == @[(1, clS)] # L-alanine
    check atomLabels("N[C@H](C)C(=O)O") == @[(1, clR)]
    check atomLabels("C[C@H](N)O") == @[(1, clR)]
    check atomLabels("[C@@H](C)(N)O") == @[(0, clR)] # H first in the SMILES
    check atomLabels("C[C@@H](O)C(=O)O") == @[(1, clR)] # (R)-lactic acid

  test "isotopes and atom maps break ties":
    check atomLabels("O[C@]([2H])(C)N") == @[(1, clR)]
    check atomLabels("[CH3:1][C@H](O)[CH3:2]") == @[(1, clS)]
    check atomLabels("C[C@H](O)C").len == 0

  test "three-coordinate centres":
    check atomLabels("C[S@](=O)c1ccccc1") == @[(1, clR)]
    check atomLabels("C[P@](CC)c1ccccc1") == @[(1, clS)]
    # RDKit's legacy ranking; the exact rules give S
    check atomLabels("CCN1c2ccccc2[S@](=O)c2cc([N+](=O)[O-])ccc21") == @[(9, clR)]

  test "double bonds":
    check bondLabels("F/C=C/Cl") == @[clE]
    check bondLabels("F/C=C\\Cl") == @[clZ]
    check bondLabels("C/C(F)=C/Cl") == @[clZ] # F outranks the methyl
    check bondLabels("C/C=N/O") == @[clE] # oxime

  test "labels found are used to rank further centres":
    check atomLabels("C[C@@H](Cl)[C@H](C)[C@@H](C)Cl") == @[(1, clR), (5, clR)]

  test "ring stereo without distinct neighbours gets no label":
    check atomLabels("C[C@H]1CC[C@@H](C)CC1").len == 0

  test "independent of atom order":
    var r = initRand(7)
    for smiles in [
      "N[C@@H](C)C(=O)O", "C[C@@H](Cl)[C@H](C)[C@@H](C)Cl", "C/C(F)=C/Cl",
      "O[C@H]1CC[C@@H](C(=O)O)[C@H](C)C1",
    ]:
      let m = parseSmiles(smiles)
      let labels = legacyCipLabels(m)
      for trial in 0 ..< 10:
        var order = newSeq[int](m.numAtoms)
        for i in 0 ..< order.len:
          order[i] = i
        r.shuffle(order)
        let shuffledLabels = legacyCipLabels(m.renumberAtoms(order))
        for oldIndex in 0 ..< m.numAtoms:
          check shuffledLabels.atoms[order.find(oldIndex)] == labels.atoms[oldIndex]

proc exactLabels(smiles: string): string =
  ## `cipLabels` as "atom:label" items, then "atom-atom:label" for bonds
  ## (the format of RDKit's labels these were checked against).
  let m = parseSmiles(smiles)
  let labels = cipLabels(m)
  var items: seq[string]
  for i, label in labels.atoms:
    if label != clNone:
      items.add $i & ":" & $label
  for i, label in labels.bonds:
    if label != clNone:
      items.add $m.bonds[i].a & "-" & $m.bonds[i].b & ":" & $label
  items.join(" ")

suite "exact CIP labels":
  # expected values from RDKit 2026.03's rdCIPLabeler.AssignCIPLabels
  test "simple centres and double bonds":
    check exactLabels("N[C@@H](C)C(=O)O") == "1:S"
    check exactLabels("[2H][C@](C)(O)[1H]") == "1:R" # rule 2: isotopes
    check exactLabels("C[C@@H](O)/C=C/[C@H](O)C") == "1:R 5:R 3-4:E"
    check exactLabels("OC[C@@H]1O[C@H](O)[C@H](O)[C@@H](O)[C@@H]1O") ==
      "2:S 4:S 6:R 8:S 10:S" # glucose

  test "lone pairs follow the neighbours (unlike the legacy ranking)":
    check exactLabels("C[S@](=O)c1ccccc1") == "1:S"
    check exactLabels("CCN1c2ccccc2[S@](=O)c2cc([N+](=O)[O-])ccc21") == "9:S"
    check atomLabels("CCN1c2ccccc2[S@](=O)c2cc([N+](=O)[O-])ccc21") == @[(9, clR)]

  test "pseudoasymmetric centres (rule 5)":
    check exactLabels("C[C@H]1CC[C@@H](C)CC1") == "1:s 4:s"
    check exactLabels("O[C@H]1[C@H](O)[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O") ==
      "1:r 2:r 4:r 6:r 8:r 10:r" # myo-inositol
    check exactLabels("C[C@H](O)[C@H](O)[C@@H](C)O") == "1:S 3:s 5:R"
    check exactLabels("CCCC[C@@H](CC)CO[P@](O)OC[C@@H](CC)CCCC") == "4:R 9:r 13:S"

  test "like and unlike pairs (rule 4b) and seqtrans double bonds":
    check exactLabels("C[C@@H](O)[C@H]([C@@H](C)O)[C@@H](C)O") == "1:R 4:R 7:R"
    check exactLabels("C[C@H](N)[C@@H]([C@H](C)N)[C@@H](C)N") == "1:S 4:S 7:R"
    check exactLabels("C/C=C(\\[C@H](C)O)[C@@H](C)O") == "3:S 6:R 1-2:e"

  test "independent of atom order":
    var r = initRand(11)
    for smiles in [
      "C[C@H](O)[C@H](O)[C@@H](C)O", "C/C=C(\\[C@H](C)O)[C@@H](C)O",
      "O[C@H]1[C@H](O)[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O",
    ]:
      let m = parseSmiles(smiles)
      let labels = cipLabels(m)
      for trial in 0 ..< 5:
        var order = newSeq[int](m.numAtoms)
        for i in 0 ..< order.len:
          order[i] = i
        r.shuffle(order)
        let shuffledLabels = cipLabels(m.renumberAtoms(order))
        for oldIndex in 0 ..< m.numAtoms:
          check shuffledLabels.atoms[order.find(oldIndex)] == labels.atoms[oldIndex]
        check shuffledLabels.bonds == labels.bonds
