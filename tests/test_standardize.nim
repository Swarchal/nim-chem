## Clean-up and scaffolds; expected results are RDKit's (rdMolStandardize,
## MurckoScaffold), compared as our canonical SMILES.

import std/[unittest, random]
import chem
import ./helpers

proc same(m: Mol, expected: string): bool =
  ## Whether `m` is the molecule `expected` (an empty string is the empty
  ## molecule).
  let ours = m.toSmiles
  let theirs =
    if expected == "":
      ""
    else:
      canonicalSmiles(expected)
  if ours != theirs:
    checkpoint "got " & ours & ", expected " & theirs
  ours == theirs

suite "fragments":
  test "splitting":
    let m = parseSmiles("CC(=O)[O-].[Na+].c1ccccc1")
    check fragmentAtoms(m) == @[@[0, 1, 2, 3], @[4], @[5, 6, 7, 8, 9, 10]]
    check fragments(m).len == 3
    check fragments(m)[2].same("c1ccccc1")
    check fragments(parseSmiles("[C@H](F)(Cl)Br.O"))[0].same("[C@H](F)(Cl)Br")

  test "largest fragment":
    check parseSmiles("CC(=O)O.[Na+].c1ccccc1").largestFragment.same("c1ccccc1")
    check parseSmiles("CCO.CCN").largestFragment.same("CCN")
    check parseSmiles("[Na+].[Cl-]").largestFragment.same("[Cl-]")
    check parseSmiles("CCCC.OC(=O)C=CC(=O)O").largestFragment.same("CCCC")
    check parseSmiles("[Na+].[Cl-].[K+].[Br-]").largestFragment.same("[Br-]")
    # ties: same size and weight, then the first canonical SMILES
    check parseSmiles("CCO.COC").largestFragment.same("CCO")
    check parseSmiles("COC.CCO").largestFragment.same("CCO")
    let chlorides = parseSmiles("[Cl-].[Cl-].[Cl-].[Cl-].[Cl-].C")
    check chlorides.largestFragment.same("C") # CH4 counts 5 atoms
    check parseSmiles("[Cl-].[Cl-].[NH4+]").largestFragment.same("[NH4+]")
    check parseSmiles("[NH4+].[Cl-].[Cl-].C").largestFragment(preferOrganic = true).same(
      "C"
    )

  test "removing salts and solvents":
    check parseSmiles("CN.Cl").removeFragments.same("CN")
    check parseSmiles("c1ccccc1.O.O").removeFragments.same("c1ccccc1")
    check parseSmiles("CC(=O)O.CCN").removeFragments.same("CCN")
    check parseSmiles("CCO.CCN.ClCCl").removeFragments.same("CCN")
    check parseSmiles("CC(=O)O.CS(C)=O").removeFragments.same("CS(C)=O")
    # with leaveLast, the last kind of fragment is kept
    check parseSmiles("[Na+].[Cl-]").removeFragments.same("[Na+]")
    check parseSmiles("O.O.O").removeFragments.same("O.O.O")
    check parseSmiles("O.O.O").removeFragments(leaveLast = false).same("")
    check parseSmiles("CCO.CCN").removeFragments(["[#7]", "CN", "CCN"]).same("CCO")

suite "uncharging":
  test "acids and bases":
    check parseSmiles("CC(=O)[O-]").uncharge.same("CC(=O)O")
    check parseSmiles("C[NH3+]").uncharge.same("CN")
    check parseSmiles("[NH3+]CC(=O)[O-]").uncharge.same("NCC(=O)O")
    check parseSmiles("O=C([O-])CC(=O)O").uncharge.same("O=C(O)CC(=O)O")
    check parseSmiles("[CH2+]C").uncharge.same("CC")
    check parseSmiles("C[NH3+].C[NH3+].[Cl-]").uncharge.same("CN.CN.Cl")

  test "charges that stay":
    for smiles in [
      "C[N+](C)(C)C", "C[N+](C)(C)CC(=O)[O-]", "CC(=O)[O-].C[N+](C)(C)C",
      "[O-][N+](=O)c1ccccc1", "[O-]c1ccccc1.[Na+]", "[BH4-].[Na+]", "c1nn[n-]n1.[Na+]",
      "C[N+](C)(C)[O-]", "CC(=O)[O-].CC(=O)[O-].[Ca+2]",
    ]:
      check parseSmiles(smiles).uncharge.same(smiles)

  test "balancing cations without H":
    check parseSmiles("O=C([O-])c1ccccc1C(=O)[O-].C[N+](C)(C)C").uncharge.same(
      "C[N+](C)(C)C.O=C([O-])c1ccccc1C(=O)O"
    )
    # more fixed cations than anions: RDKit then protonates every anion
    check parseSmiles("C[N+](C)(C)C.C[N+](C)(C)C.[Cl-]").uncharge.same(
      "C[N+](C)(C)C.C[N+](C)(C)C.Cl"
    )
    check parseSmiles("C[N+](C)(C)CC(=O)[O-]").uncharge(force = true).same(
      "C[N+](C)(C)CC(=O)O"
    )

suite "isotopes and stereo":
  test "removing them":
    let labelled = parseSmiles("[13CH3][C@H](N)O")
    check labelled.removeIsotopes.same("C[C@H](N)O")
    check labelled.removeStereo.same("[13CH3]C(N)O")
    let deuterated = parseSmiles("[2H]/C=C/C")
    check deuterated.removeIsotopes.same("[H]/C=C/C")
    check deuterated.removeStereo.same("[2H]C=CC")

suite "Murcko scaffolds":
  test "scaffolds and generic scaffolds":
    for (smiles, scaffold, generic) in [
      ("CC(=O)Nc1ccc(O)cc1", "c1ccccc1", "C1CCCCC1"),
      ("c1ccc2c(c1)CCN2CC(=O)O", "c1ccc2c(c1)CCN2", "C1CCC2CCCC2C1"),
      ("CCCC", "", ""),
      ("C1CC1CCc1ccccc1C", "c1ccc(CCC2CC2)cc1", "C1CCC(CCC2CC2)CC1"),
      ("O=C1CCC(=O)N1", "O=C1CCC(=O)N1", "CC1CCC(C)C1"),
      ("c1ccn(C)c1", "c1cc[nH]c1", "C1CCCC1"),
      ("C[C@H]1CC[C@@H](C)CC1C", "C1CCCCC1", "C1CCCCC1"),
      ("c1ccccc1C=C(C)C", "c1ccccc1", "C1CCCCC1"),
      ("[nH]1cccc1CC1CC1", "c1c[nH]c(CC2CC2)c1", "C1CCC(CC2CC2)C1"),
      ("C1CC1.C1CCC1", "C1CC1.C1CCC1", "C1CC1.C1CCC1"),
      ("O=C1CC[C@@H](CC)N1", "O=C1CCCN1", "CC1CCCC1"),
      (
        "c1ccccc1P(c1ccccc1)c1ccccc1", "c1ccc(P(c2ccccc2)c2ccccc2)cc1",
        "C1CCC(C(C2CCCCC2)C2CCCCC2)CC1",
      ),
    ]:
      let m = parseSmiles(smiles)
      check m.murckoScaffold.same(scaffold)
      check m.murckoScaffold(generic = true).same(generic)

suite "independent of atom order":
  test "every function":
    var r = initRand(7)
    for smiles in [
      "CC(=O)O.[Na+].c1ccccc1", "CCO.COC", "O=C([O-])c1ccccc1C(=O)[O-].C[N+](C)(C)C",
      "C[N+](C)(C)CC(=O)[O-].[Na+].[Cl-]", "[13CH3][C@H](N)O.Cl", "O=C1CC[C@@H](CC)N1",
      "c1ccn(C)c1CCc1ccncc1",
    ]:
      let m = parseSmiles(smiles)
      for _ in 0 ..< 5:
        let s = shuffled(m, r)
        check s.largestFragment.toSmiles == m.largestFragment.toSmiles
        check s.removeFragments.toSmiles == m.removeFragments.toSmiles
        check s.uncharge.toSmiles == m.uncharge.toSmiles
        check s.removeIsotopes.toSmiles == m.removeIsotopes.toSmiles
        check s.removeStereo.toSmiles == m.removeStereo.toSmiles
        check s.murckoScaffold.toSmiles == m.murckoScaffold.toSmiles
        check s.murckoScaffold(generic = true).toSmiles ==
          m.murckoScaffold(generic = true).toSmiles
