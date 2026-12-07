import std/[unittest, tables, sequtils, algorithm, math, random, strutils]
import chem
import ./helpers

proc ids(c: CountTable[uint32]): seq[(uint32, int)] =
  result = toSeq(c.pairs)
  result.sort()

suite "bit vectors":
  test "setting, counting and iterating":
    var v = initBitVect(130)
    check v.len == 130 and v.count == 0
    for i in [0, 63, 64, 129]:
      v.incl i
    check v.count == 4
    check toSeq(v.onBits) == @[0, 63, 64, 129]
    check v[63] and not v[62]
    v[63] = false
    v[64] = true # already set: the count is unchanged
    check not v[63] and v.count == 3
    expect IndexDefect:
      discard v[130]

  test "logic and text forms":
    let a = parseBitVect("1100")
    let b = parseBitVect("1010")
    check $(a and b) == "1000"
    check $(a or b) == "1110"
    check (a and b).count == 1 and (a or b).count == 3
    check parseBitVect($a) == a
    expect ValueError:
      discard tanimoto(a, initBitVect(5))

  test "similarity":
    let a = parseBitVect("11110000")
    let b = parseBitVect("11001100")
    check tanimoto(a, b) == 2 / 6
    check dice(a, b) == 4 / 8
    check abs(cosine(a, b) - 0.5) < 1e-12
    check tversky(a, b, 1, 1) == tanimoto(a, b)
    check tversky(a, b, 0.5, 0.5) == dice(a, b)
    check tversky(parseBitVect("1100"), parseBitVect("1111"), 1, 0) == 1.0
    # empty fingerprints, as in RDKit
    check tanimoto(initBitVect(8), initBitVect(8)) == 0.0
    check dice(initBitVect(8), initBitVect(8)) == 0.0
    check bulkTanimoto(a, [a, b]) == @[1.0, 2 / 6]

suite "Morgan fingerprints":
  # bit IDs from RDKit (GetMorganGenerator(radius=2).GetSparseCountFingerprint)
  test "same IDs as RDKit":
    check morganCounts(parseSmiles("CCO")).ids ==
      @[
        (864662311'u32, 1),
        (1535166686'u32, 1),
        (2245384272'u32, 1),
        (2246728737'u32, 1),
        (3542456614'u32, 1),
        (4018048386'u32, 1),
      ]
    check morganCounts(parseSmiles("CCCO")).ids ==
      @[
        (864662311'u32, 1),
        (1173125914'u32, 1),
        (1365892349'u32, 1),
        (1535166686'u32, 1),
        (2245384272'u32, 2),
        (2246728737'u32, 1),
        (3542456614'u32, 1),
        (4023654873'u32, 1),
      ]
    check toSeq(morganFingerprint(parseSmiles("CCO"), nBits = 64).onBits) ==
      @[2, 16, 30, 33, 38, 39]

  test "radius 0 is the atom invariants":
    let m = parseSmiles("c1ccccc1O")
    var c = initCountTable[uint32]()
    for x in connectivityInvariants(m):
      c.inc x
    check morganCounts(m, radius = 0) == c

  test "similarity, compared with RDKit":
    let a = morganCounts(parseSmiles("CCO"))
    let b = morganCounts(parseSmiles("CCCO"))
    check tanimoto(a, b) == 0.5
    check abs(dice(a, b) - 2 / 3) < 1e-12
    let x = morganFingerprint(parseSmiles("CCO"), nBits = 64)
    let y = morganFingerprint(parseSmiles("CCCO"), nBits = 64)
    check abs(tversky(x, y, 0.3, 0.7) - 0.6756756756756758) < 1e-12

  test "feature invariants":
    # bits: donor 1, acceptor 2, aromatic 4, halogen 8, basic 16, acidic 32
    let m = parseSmiles("OC(=O)c1ccccc1")
    check featureInvariants(m) == @[1'u32, 32, 2, 4, 4, 4, 4, 4, 4] # from RDKit
    check morganCounts(m, useFeatures = true) != morganCounts(m)

  test "independent of atom order and spelling":
    var r = initRand(3)
    for s in [
      "CC(=O)Oc1ccccc1C(=O)O", "C[C@H](N)C(=O)O", "c1ccc2[nH]ccc2c1", "[Na+].[Cl-]"
    ]:
      let m = parseSmiles(s)
      for _ in 1 .. 10:
        check morganCounts(m.shuffled(r), radius = 3) == morganCounts(m, radius = 3)
    check morganCounts(parseSmiles("C1=CC=CC=C1")) ==
      morganCounts(parseSmiles("c1ccccc1"))
    check morganCounts(parseSmiles("[H]OC")) == morganCounts(parseSmiles("CO"))

  test "edge cases":
    check morganCounts(Mol()).len == 0
    check morganFingerprint(parseSmiles("[Na+].[Cl-]")).count == 2
    # isotopes count by whole-mass shift from the average mass, as in RDKit:
    # 13C (13.003 vs 12.011) doesn't change the invariant, 18O does
    check morganCounts(parseSmiles("[13CH4]")) == morganCounts(parseSmiles("C"))
    check morganCounts(parseSmiles("[18OH2]")).ids == @[(864666388'u32, 1)]
    expect ValueError:
      discard morganFingerprint(parseSmiles("C"), nBits = 0)

  test "isotopes and dummy atoms, as RDKit":
    # first-atom invariants from RDKit's GetConnectivityInvariants
    for (smiles, expected) in [
      ("[1*]C(=O)O", 2342113506'u32),
      ("[16*]c1ccccc1", 2342113506'u32),
      ("[51Cr]", 3829170480'u32),
      ("[177Lu]", 1931905113'u32),
      ("[235U]", 529912953'u32),
      ("[99Tc]", 625568639'u32),
      ("[32PH3]", 984478166'u32),
      ("[299C]", 2244242826'u32),
    ]:
      checkpoint smiles
      check connectivityInvariants(parseSmiles(smiles))[0] == expected
    check abs(isotopeMass(24, 51) - 50.9447674) < 1e-9

  test "feature bits stop after 1,000 matching atoms, as in RDKit":
    let f = featureInvariants(parseSmiles(newSeqWith(200, "c1ccccc1").join(".")))
    check f.countIt((it and 4) != 0) == 1000
    check f[999] == 4 and f[1000] == 0

  test "usable from GC-safe code (threads)":
    proc work(s: string): int {.gcsafe.} =
      let m = parseSmiles(s)
      m.morganFingerprint.count + m.morganFingerprint(useFeatures = true).count +
        m.substructMatches(parseSmarts("[OH]")).len

    check work("c1ccccc1O") > 0

suite "chiral Morgan fingerprints":
  test "R/S and E/Z are hashed in as RDKit does (includeChirality)":
    # RDKit 2026.03: GetMorganGenerator(radius=2, includeChirality=True)
    let rIds = parseSmiles("C[C@H](N)O").morganCounts(includeChirality = true)
    check ids(rIds).mapIt(it[0]) ==
      @[
        847957139'u32, 864662311'u32, 1542633699'u32, 1882819289'u32, 2245273601'u32,
        2246728737'u32, 2599973650'u32, 3537119515'u32,
      ]
    let sIds = parseSmiles("C[C@@H](N)O").morganCounts(includeChirality = true)
    check 1882819288'u32 in sIds and 1882819289'u32 notin sIds
    let eIds = parseSmiles("F/C=C/Cl").morganCounts(includeChirality = true)
    check ids(eIds) ==
      @[
        (195319295'u32, 1),
        (475375217'u32, 1),
        (882399112'u32, 1),
        (1016841875'u32, 1),
        (1628885716'u32, 1),
        (1789188163'u32, 1),
        (2246703798'u32, 2),
        (4110200932'u32, 1),
      ]

  test "enantiomers differ only with includeChirality":
    let r = parseSmiles("N[C@@H](C)C(=O)O")
    let s = parseSmiles("N[C@H](C)C(=O)O")
    check r.morganFingerprint == s.morganFingerprint
    check r.morganFingerprint(includeChirality = true) !=
      s.morganFingerprint(includeChirality = true)
    # without stereo, chirality changes nothing
    let plain = parseSmiles("CC(=O)Oc1ccccc1C(=O)O")
    check ids(plain.morganCounts(includeChirality = true)) == ids(plain.morganCounts)

proc sortedCounts[K](c: CountTable[K]): seq[(K, int)] =
  result = toSeq(c.pairs)
  result.sort()

proc piCounts(smiles: string): seq[int] =
  let m = parseSmiles(smiles)
  toSeq(0 ..< m.numAtoms).mapIt(numPiElectrons(m, it))

suite "pi electrons":
  # from RDKit's GetNumPiElectrons
  test "as RDKit counts them":
    check piCounts("CC(=O)O") == @[0, 1, 1, 0]
    check piCounts("CC#N") == @[0, 2, 2]
    check piCounts("C=C=O") == @[1, 2, 1]
    check piCounts("c1ccccc1") == @[1, 1, 1, 1, 1, 1]
    # sp3 sulfur: its S=O bonds don't count on it
    check piCounts("CS(C)=O") == @[0, 0, 0, 1]
    check piCounts("CS(C)(=O)=O") == @[0, 0, 0, 1, 1]

suite "atom-pair and torsion fingerprints":
  # values from RDKit's GetAtomPairGenerator / GetTopologicalTorsionGenerator
  test "same codes as RDKit":
    check atomPairCounts(parseSmiles("CCO")).sortedCounts ==
      @[(558113'u32, 1), (1590306'u32, 1), (1590337'u32, 1)]
    check topologicalTorsionCounts(parseSmiles("CCCO")).sortedCounts ==
      @[(12893306912'u64, 1)]
    # a three-membered ring is a torsion too, back to its first atom
    check topologicalTorsionCounts(parseSmiles("CC1CC1")).sortedCounts ==
      @[(4437590560'u64, 2), (4571807778'u64, 1)]

  test "same bits as RDKit":
    check toSeq(atomPairFingerprint(parseSmiles("CCO"), nBits = 64).onBits) == @[60, 61]
    check toSeq(topologicalTorsionFingerprint(parseSmiles("CCCCO"), nBits = 64).onBits) ==
      @[0, 1]

  test "count simulation sets more bits for repeated features":
    let m = parseSmiles("CCCCCCCC")
    check atomPairFingerprint(m).count >
      atomPairFingerprint(m, countSimulation = false).count

  test "chirality only with includeChirality":
    let r = parseSmiles("N[C@@H](C)C(=O)O")
    let s = parseSmiles("N[C@H](C)C(=O)O")
    check r.atomPairCounts == s.atomPairCounts
    check r.atomPairCounts(includeChirality = true) !=
      s.atomPairCounts(includeChirality = true)
    check r.topologicalTorsionCounts(includeChirality = true) !=
      s.topologicalTorsionCounts(includeChirality = true)
    # as in RDKit, the hash folded to 512 slots loses R/S
    check r.atomPairFingerprint(includeChirality = true) ==
      s.atomPairFingerprint(includeChirality = true)

  test "count similarity on 64-bit torsion codes":
    let a = topologicalTorsionCounts(parseSmiles("CCCCO"))
    check tanimoto(a, a) == 1.0

  test "bad arguments":
    expect ValueError:
      discard atomPairCounts(parseSmiles("CCO"), maxDistance = 31)
    expect ValueError:
      discard atomPairFingerprint(parseSmiles("CCO"), nBits = 4)

suite "RDKit path fingerprint":
  # values from RDKit's GetRDKitFPGenerator
  test "same IDs and bits as RDKit":
    check rdkitCounts(parseSmiles("CCO")).sortedCounts ==
      @[
        (54413874'u32, 1),
        (986785516'u32, 1),
        (1135572127'u32, 1),
        (1524090560'u32, 1),
        (4274652475'u32, 1),
        (4275705116'u32, 1),
      ]
    check toSeq(rdkitFingerprint(parseSmiles("CCO"), nBits = 64).onBits) ==
      @[0, 28, 31, 44, 50, 59]

  test "one bit per feature, linear paths":
    let m = parseSmiles("CC(C)C")
    check rdkitCounts(m, nBitsPerFeature = 1).len < rdkitCounts(m).len
    # isobutane's 3-bond star is a subgraph but not a linear path
    check rdkitCounts(m, branchedPaths = false, nBitsPerFeature = 1).len <
      rdkitCounts(m, nBitsPerFeature = 1).len

suite "MACCS keys":
  # from RDKit's MACCSkeys.GenMACCSKeys
  test "same keys as RDKit":
    check toSeq(maccsKeys(parseSmiles("CC(=O)Oc1ccccc1C(=O)O")).onBits) ==
      @[
        89, 113, 123, 126, 127, 136, 139, 140, 143, 144, 146, 150, 152, 154, 157, 159,
        160, 162, 163, 164, 165,
      ]
    # two aromatic rings (125), a sodium (35), several fragments (166)
    check toSeq(maccsKeys(parseSmiles("c1ccccc1.c1ccncc1.[Na+].[Cl-]")).onBits) ==
      @[35, 44, 49, 65, 98, 103, 121, 125, 134, 137, 145, 161, 162, 163, 165, 166]
    check maccsKeys(Mol()).count == 0 and maccsKeys(Mol()).len == 167

suite "pattern fingerprint":
  # from RDKit's Chem.PatternFingerprint
  test "same bits as RDKit":
    check toSeq(patternFingerprint(parseSmiles("CC(=O)Oc1ccccc1C(=O)O"), 256).onBits) ==
      @[
        0, 1, 4, 5, 9, 10, 11, 13, 15, 21, 22, 24, 27, 28, 29, 35, 36, 37, 38, 39, 40,
        41, 42, 46, 47, 48, 49, 52, 53, 54, 59, 61, 62, 68, 71, 72, 81, 83, 84, 86, 87,
        89, 90, 92, 94, 96, 97, 100, 103, 104, 105, 106, 107, 108, 109, 110, 111, 114,
        118, 119, 120, 123, 124, 127, 130, 131, 133, 134, 136, 137, 138, 139, 140, 141,
        143, 144, 146, 149, 151, 152, 154, 155, 158, 160, 161, 165, 168, 169, 170, 172,
        173, 175, 176, 177, 178, 179, 180, 181, 183, 184, 185, 186, 187, 189, 190, 191,
        193, 195, 199, 202, 204, 205, 209, 212, 213, 214, 217, 218, 219, 225, 227, 228,
        230, 232, 233, 234, 235, 239, 240, 244, 246, 247, 251, 252, 253, 254,
      ]
    check toSeq(
      patternFingerprint(
        parseSmiles("O=c1cc[nH]cc1"), 256, tautomericFingerprint = true
      ).onBits
    ) ==
      @[
        0, 8, 9, 11, 14, 15, 16, 21, 25, 29, 32, 33, 37, 38, 40, 45, 53, 54, 56, 59, 68,
        71, 84, 87, 91, 95, 97, 100, 102, 105, 107, 110, 111, 115, 119, 121, 123, 127,
        130, 131, 133, 134, 136, 137, 138, 139, 140, 141, 143, 150, 151, 154, 155, 158,
        161, 165, 169, 171, 173, 177, 178, 180, 185, 188, 190, 195, 199, 201, 204, 209,
        212, 213, 217, 218, 219, 222, 225, 227, 228, 230, 231, 232, 234, 235, 239, 244,
        245, 249, 251, 252, 254,
      ]

  test "a substructure's bits are a subset":
    let molecule = patternFingerprint(parseSmiles("CC(=O)Oc1ccccc1C(=O)O"))
    for smiles in ["c1ccccc1", "CC(=O)O", "OC(=O)c1ccccc1", "C"]:
      let substructure = patternFingerprint(parseSmiles(smiles))
      check tversky(substructure, molecule, 1.0, 0.0) == 1.0
    check tversky(patternFingerprint(parseSmiles("c1ccncc1")), molecule, 1.0, 0.0) < 1.0

  test "bad arguments":
    expect ValueError:
      discard patternFingerprint(parseSmiles("C"), 0)
    check patternFingerprint(Mol()).count == 0

suite "layered fingerprint":
  # from RDKit's Chem.LayeredFingerprint
  test "same bits as RDKit":
    let aspirin = parseSmiles("CC(=O)Oc1ccccc1C(=O)O")
    check layeredFingerprint(aspirin, nBits = 256).count == 196
    check toSeq(layeredFingerprint(aspirin, nBits = 256).onBits)[0 .. 9] ==
      @[1, 3, 4, 5, 6, 7, 9, 10, 11, 12]
    check toSeq(
      layeredFingerprint(aspirin, substructureLayers, maxPath = 4, nBits = 256).onBits
    ) ==
      @[
        7, 14, 20, 28, 30, 37, 46, 48, 55, 62, 75, 77, 78, 83, 89, 92, 98, 99, 102, 104,
        110, 119, 136, 151, 152, 153, 162, 188, 193, 195, 204, 217, 225, 230, 242, 246,
        247, 248,
      ]

  test "substructure layers screen substructures":
    let molecule =
      layeredFingerprint(parseSmiles("CC(=O)Oc1ccccc1C(=O)O"), substructureLayers)
    for smiles in ["c1ccccc1", "CC(=O)O", "OC(=O)c1ccccc1"]:
      let substructure = layeredFingerprint(parseSmiles(smiles), substructureLayers)
      check tversky(substructure, molecule, 1.0, 0.0) == 1.0

  test "bad arguments":
    expect ValueError:
      discard layeredFingerprint(parseSmiles("C"), nBits = 0)
    expect ValueError:
      discard layeredFingerprint(parseSmiles("C"), minPath = 3, maxPath = 2)
    check layeredFingerprint(parseSmiles("C")).count == 0

suite "fromAtoms and ignoreAtoms":
  # from RDKit's generators with fromAtoms and ignoreAtoms
  let phenetole = parseSmiles("CCOc1ccccc1")

  test "Morgan environments centred on fromAtoms":
    var morgan = toSeq(morganCounts(phenetole, fromAtoms = [0]).pairs)
    morgan.sort()
    check morgan == @[(2148162521'u32, 1), (2246728737'u32, 1), (3542456614'u32, 1)]
    check morganCounts(phenetole, fromAtoms = []) == morganCounts(phenetole)

  test "atom pairs and torsions":
    var pairs =
      toSeq(atomPairCounts(phenetole, fromAtoms = [0], ignoreAtoms = [5]).pairs)
    pairs.sort()
    check pairs ==
      @[
        (558113'u32, 1),
        (689188'u32, 2),
        (689189'u32, 1),
        (689190'u32, 1),
        (705571'u32, 1),
        (1606690'u32, 1),
      ]
    check toSeq(topologicalTorsionCounts(phenetole, fromAtoms = [0]).pairs) ==
      @[(5662326816'u64, 1)]

  test "RDKit paths: a subgraph at two fromAtoms counts twice":
    check rdkitCounts(phenetole, ignoreAtoms = [2]).len == 14
    proc total(counts: CountTable[uint32]): int =
      for count in counts.values:
        result += count

    check total(rdkitCounts(phenetole, fromAtoms = [0])) == 34
    check total(rdkitCounts(phenetole, fromAtoms = [1])) == 78
    check total(rdkitCounts(phenetole, fromAtoms = [0, 1])) == 112

  test "bad atom indices":
    expect ValueError:
      discard morganCounts(phenetole, fromAtoms = [9])
    expect ValueError:
      discard atomPairCounts(phenetole, ignoreAtoms = [-1])
    expect ValueError:
      discard layeredFingerprint(phenetole, fromAtoms = [100])

suite "generator options":
  # from RDKit's fingerprint generators with the same options
  let pyridine = parseSmiles("OCCc1ccncc1")

  test "count simulation and bounds":
    check toSeq(morganFingerprint(pyridine, nBits = 64, countSimulation = true).onBits) ==
      @[
        0, 1, 4, 5, 6, 12, 13, 16, 20, 24, 25, 28, 32, 33, 36, 40, 41, 42, 44, 52, 53,
        56, 57, 60,
      ]
    check toSeq(atomPairFingerprint(pyridine, 64, countBounds = [1, 3]).onBits) ==
      @[2, 8, 9, 10, 11, 12, 14, 18, 20, 28, 30, 44, 45, 46, 47, 48, 50, 62, 63]
    expect ValueError:
      discard atomPairFingerprint(pyridine, 64, countBounds = [])

  test "custom invariants and redundant environments":
    var elements: seq[uint32]
    for atom in pyridine.atoms:
      elements.add uint32(atom.element)
    var counts = toSeq(morganCounts(pyridine, 1, atomInvariants = elements).pairs)
    counts.sort()
    check counts ==
      @[
        (6'u32, 7),
        (7'u32, 1),
        (8'u32, 1),
        (594382387'u32, 1),
        (3205496385'u32, 1),
        (3764335124'u32, 2),
        (3764335127'u32, 2),
        (3764335403'u32, 1),
        (3768580062'u32, 1),
        (3768580064'u32, 1),
      ]
    check morganCounts(pyridine, includeRedundantEnvironments = true).len == 19
    check morganCounts(pyridine).len == 18
    expect ValueError:
      discard morganCounts(pyridine, atomInvariants = [1'u32])

suite "2D pharmacophores":
  test "Gobbi pharmacophores as RDKit":
    check gobbiFactory().len == 39972
    check gobbiFactory().families == @["AG", "AR", "BG", "HA", "HD", "LH", "RR", "X"]
    check toSeq(gobbiFingerprint(parseSmiles("OCCc1ccncc1")).onBits) ==
      @[64, 71, 78, 116, 123, 151, 158, 14869, 15200, 16524, 16855]

  test "bad factories":
    let features = [PharmacophoreFeature(family: "A", smarts: "[#7]")]
    expect ValueError:
      discard initPharmacophoreFactory(features, [(2, 3)], maxPointCount = 4)
    expect ValueError:
      discard initPharmacophoreFactory(features, [(3, 2)])
    expect ValueError:
      discard initPharmacophoreFactory(features, [(2, 5), (4, 6)])

suite "custom pharmacophore factory":
  # the same factory as RDKit's `SigFactory` with these features (as an
  # FDef), minPointCount 2, maxPointCount 3, no triangle pruning
  let factory = initPharmacophoreFactory(
    [
      PharmacophoreFeature(family: "CO", smarts: "C=O"),
      PharmacophoreFeature(family: "AM", smarts: "[NX3;H2,H1;!$(NC=O)]"),
      PharmacophoreFeature(family: "AR6", smarts: "a1aaaaa1"),
      PharmacophoreFeature(family: "HAL", smarts: "[F,Cl,Br,I]"),
      PharmacophoreFeature(family: "AM", smarts: "[nH]"),
    ],
    [(1, 2), (2, 4), (4, 7), (7, 12)],
    trianglePruneBins = false,
  )

  test "size and families":
    check factory.len == 1320 # RDKit's GetSigSize
    check factory.families.sorted == @["AM", "AR6", "CO", "HAL"]

  test "bits as RDKit's Gen2DFingerprint":
    check toSeq(
      pharmacophoreFingerprint(parseSmiles("NCc1ccc(Cl)cc1C=O"), factory).onBits
    ) == @[5, 10, 14, 20, 24, 34, 384, 448, 594, 938]
    check toSeq(
      pharmacophoreFingerprint(parseSmiles("O=C(N)c1ccc[nH]1"), factory).onBits
    ) == @[9]
    check toSeq(pharmacophoreFingerprint(parseSmiles("CCCC"), factory).onBits).len == 0

  test "counts agree with bits":
    let m = parseSmiles("NCc1ccc(Cl)cc1C=O")
    let counts = pharmacophoreCounts(m, factory)
    check toSeq(counts.keys).sorted == toSeq(
      pharmacophoreFingerprint(m, factory).onBits
    )
