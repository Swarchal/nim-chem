## Reaction transforms, normalization, reionization, metal disconnection,
## cleanup and the parent functions; expected results are RDKit's
## (rdMolStandardize, ChemicalReaction.RunReactantInPlace), compared as our
## canonical SMILES.

import std/[unittest, random]
import chem
import ./helpers

proc same(m: Mol, expected: string): bool =
  ## Whether `m` is the molecule `expected`.
  let ours = m.toSmiles
  let theirs = canonicalSmiles(expected)
  if ours != theirs:
    checkpoint "got " & ours & ", expected " & theirs
  ours == theirs

suite "reaction transforms":
  test "applied in place at the first match":
    var acid = parseSmiles("OC(=O)CC(=O)O")
    check applyTransform(
      acid, parseTransform("[C:1](=[O:2])[OH:3]>>[C:1](=[O:2])[O-:3]")
    )
    check acid.same("O=C([O-])CC(=O)O")
    var chloride = parseSmiles("ClCCBr")
    check applyTransform(chloride, parseTransform("[C:1][Cl:2]>>[C:1]"))
    check chloride.same("CCBr")
    var diene = parseSmiles("C=CC=C")
    check applyTransform(diene, parseTransform("[C:1]=[C:2]>>[C:1][C:2]"))
    check diene.same("C=CCC")

  test "no match, or nothing to change":
    var ethane = parseSmiles("CC")
    check not applyTransform(ethane, parseTransform("[N:1]>>[N+:1]"))
    var ammonium = parseSmiles("C[NH3+]")
    check not applyTransform(ammonium, parseTransform("[N+:1]>>[N+:1]"))

  test "unsupported reactions":
    expect SmartsError:
      discard parseTransform("[C:1]>>[C:1][O:2]") # adds an atom
    expect SmartsError:
      discard parseTransform("[C:1].[O:2]>>[C:1][O:2]") # two reactants
    expect SmartsError:
      discard parseTransform("[C:1][O:2]") # not a reaction

suite "normalize":
  test "RDKit's rules":
    for (smiles, expected) in [
      ("CS(C)=O", "C[S+](C)[O-]"),
      ("C[S+2]([O-])([O-])C", "CS(C)(=O)=O"),
      ("C[C+](N)N", "CC(N)=[NH2+]"),
      ("CNNC[N+]#N", "CN=[NH+]CN=N"),
      ("C[N+](C)=C(C)[O-]", "CC(=O)N(C)C"),
      ("[O-]c1cccc[n+]1C", "Cn1ccccc1=O"),
      ("C[N+](C)=CC=C[O-]", "CN(C)C=CC=O"),
      ("NC=[N+](C)C", "CN(C)C=[NH2+]"),
      ("C[C+]=[N-]", "CC#N"),
      ("O=[N+]([O-])c1ccccc1", "O=[N+]([O-])c1ccccc1"),
      ("C[P+]([O-])([O-])[O-]", "CP(=O)([O-])[O-]"),
    ]:
      check parseSmiles(smiles).normalize.same(expected)

suite "reionize":
  test "moving H to the strongest acid":
    for (smiles, expected) in [
      ("CC(=O)O.[O-]c1ccccc1", "CC(=O)[O-].Oc1ccccc1"),
      ("OS(=O)(=O)c1ccccc1.CC(=O)[O-]", "CC(=O)O.O=S(=O)([O-])c1ccccc1"),
      ("[O-]c1ccccc1C(=O)O", "O=C([O-])c1ccccc1O"),
      ("OC(=O)CC(=O)[O-]", "O=C([O-])CC(=O)O"),
      ("CC(=O)[O-].[Na+]", "CC(=O)[O-].[Na+]"),
    ]:
      check parseSmiles(smiles).reionize.same(expected)

  test "charging lone metal and chlorine atoms":
    check parseSmiles("CC(=O)O.[Na]").reionize.same("CC(=O)[O-].[Na+]")
    check parseSmiles("[Na].[Cl]").reionize.same("[Cl-].[Na+]")

suite "disconnect metals":
  test "bonds to metals":
    for (smiles, expected) in [
      ("CC(=O)O[Na]", "CC(=O)[O-].[Na+]"),
      ("C[Mg]Br", "C[Mg]Br"),
      ("N[Pt](N)(Cl)Cl", "[Cl-].[Cl-].[NH2-].[NH2-].[Pt+4]"),
      ("CC(=O)O[Zn]OC(C)=O", "CC(=O)[O-].CC(=O)[O-].[Zn+2]"),
      ("[Fe]c1ccccc1", "[Fe]c1ccccc1"),
      ("C[Fe]C", "[CH3-].[CH3-].[Fe+2]"),
      ("C[Hg]SC", "C[Hg]SC"),
      ("[O-][Mn](=O)(=O)=O.[K+]", "[K+].[Mn+8].[O-2].[O-2].[O-2].[O-2]"),
    ]:
      check parseSmiles(smiles).disconnectMetals.same(expected)

suite "cleanup and parents":
  test "cleanup":
    check parseSmiles("CC(=O)O[Na]").cleanup.same("CC(=O)[O-].[Na+]")
    check parseSmiles("CS(C)=O.[Na].OC(=O)c1ccccc1").cleanup.same(
      "C[S+](C)[O-].O=C([O-])c1ccccc1.[Na+]"
    )
    check standardizeSmiles("CC(=O)O[Na]") == canonicalSmiles("CC(=O)[O-].[Na+]")

  test "parents":
    check parseSmiles("CC(=O)O[Na].c1ccccc1").fragmentParent.same("c1ccccc1")
    for (smiles, expected) in [
      ("CC(=O)O[Na]", "CC(=O)O"),
      ("C[NH3+].[Cl-]", "CN"),
      ("[O-]c1ccccc1C(=O)O.[Na+]", "O=C(O)c1ccccc1O"),
      ("C[N+](C)(C)CC(=O)[O-]", "C[N+](C)(C)CC(=O)[O-]"),
    ]:
      check parseSmiles(smiles).chargeParent.same(expected)
    check parseSmiles("[13CH3]S(C)=O").isotopeParent.same("C[S+](C)[O-]")
    check parseSmiles("C[C@H](O)S(C)=O").stereoParent.same("CC(O)[S+](C)[O-]")

suite "independent of atom order":
  test "every function":
    var r = initRand(11)
    for smiles in [
      "CS(C)=O.[Na].OC(=O)c1ccccc1", "CC(=O)O[Zn]OC(C)=O", "C[N+](C)=CC=C[O-]",
      "[O-]c1ccccc1C(=O)O.[Na+]", "N[Pt](N)(Cl)Cl", "C[C@H](O)S(C)=O.Cl",
    ]:
      let m = parseSmiles(smiles)
      for _ in 0 ..< 5:
        let s = shuffled(m, r)
        check s.cleanup.toSmiles == m.cleanup.toSmiles
        check s.chargeParent.toSmiles == m.chargeParent.toSmiles
