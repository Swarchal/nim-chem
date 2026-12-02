import std/[unittest, random]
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
