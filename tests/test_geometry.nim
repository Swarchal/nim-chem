## Coordinates and stereo: the vector helpers, MDL atom parities, choosing
## wedge bonds for a 2D drawing, and placing new hydrogen atoms.

import std/[unittest, math, sequtils]
import chem
import chem/core/vectors

func near(a, b: float): bool =
  abs(a - b) < 1e-9

func distance(m: Mol, a, b: int): float =
  let (first, second) = (m.coords[a], m.coords[b])
  sqrt((first.x - second.x) ^ 2 + (first.y - second.y) ^ 2 + (first.z - second.z) ^ 2)

suite "vectors":
  test "2D":
    let a: Vec2 = (3.0, 4.0)
    let b: Vec2 = (1.0, 0.0)
    check a + b == (4.0, 4.0)
    check a - b == (2.0, 4.0)
    check a * 2.0 == (6.0, 8.0)
    check near(len(a), 5.0)
    check near(cross(b, a), 4.0)
    check near(len(unit(a)), 1.0)
    check unit((0.0, 0.0)) == (0.0, 0.0)
    check near(normal(b).x, 0.0) and near(normal(b).y, 1.0)
    check near(angleOf(dir(PI / 3)), PI / 3)
    let turned = rotate(b, PI / 2)
    check near(turned.x, 0.0) and near(turned.y, 1.0)

  test "3D":
    let x: Vec3 = (1.0, 0.0, 0.0)
    let y: Vec3 = (0.0, 1.0, 0.0)
    check cross(x, y) == (0.0, 0.0, 1.0)
    check near(dot(x, y), 0.0)
    check near(norm((2.0, 3.0, 6.0)), 7.0)
    check near(norm(unit((2.0, 3.0, 6.0))), 1.0)

suite "MDL atom parities":
  test "parity and chirality tag convert both ways":
    for smiles in [
      "N[C@@H](C)C(=O)O", "N[C@H](C)C(=O)O", "F[C@](Cl)(Br)I", "C[C@@H]1CCCC[C@H]1O"
    ]:
      let m = parseSmiles(smiles)
      for i in 0 ..< m.numAtoms:
        let parity = mdlParity(m, i)
        if m.atoms[i].chiral == ctNone:
          check parity == 0
        else:
          check parity in [1, 2]
          check chiralFromParity(m, i, parity) == m.atoms[i].chiral

  test "enantiomers have opposite parities":
    let left = parseSmiles("N[C@@H](C)C(=O)O")
    let right = parseSmiles("N[C@H](C)C(=O)O")
    check mdlParity(left, 1) + mdlParity(right, 1) == 3

  test "parities other than 1 and 2 give no tag":
    let m = parseSmiles("N[C@@H](C)C(=O)O")
    check chiralFromParity(m, 1, 0) == ctNone
    check chiralFromParity(m, 1, 3) == ctNone

suite "wedges":
  test "one wedge per stereocentre, narrow end at the centre":
    let m = parseSmiles("N[C@@H](C)C(=O)O").with2DCoords
    let wedges = chooseWedges(m)
    check wedges.len == m.numBonds
    var wedged = 0
    for (narrowAtom, wedge) in wedges:
      if wedge != bwNone:
        inc wedged
        check narrowAtom == 1
    check wedged == 1

  test "no wedges without stereo":
    let m = parseSmiles("NC(C)C(=O)O").with2DCoords
    for (narrowAtom, wedge) in chooseWedges(m):
      check wedge == bwNone
      check narrowAtom == -1

  test "two stereocentres in a ring":
    let m = parseSmiles("C[C@@H]1CCCC[C@H]1O").with2DCoords
    var wedgedCentres: seq[int]
    for (narrowAtom, wedge) in chooseWedges(m):
      if wedge != bwNone:
        wedgedCentres.add narrowAtom
    check wedgedCentres.len == 2
    check 1 in wedgedCentres
    check 6 in wedgedCentres

suite "placing hydrogens":
  test "added hydrogens get 2D positions near their atom":
    let m = parseSmiles("N[C@@H](C)C(=O)O").with2DCoords.addHs
    check m.coords.len == m.numAtoms
    for i in 0 ..< m.numAtoms:
      if m.atoms[i].element == 1:
        let heavy = toSeq(m.neighbours(i))[0]
        let length = distance(m, i, heavy)
        check length > 0.5 and length < 2.0
        check m.coords[i].z == 0.0

  test "stereo is unchanged by adding and removing hydrogens":
    let m = parseSmiles("N[C@@H](C)C(=O)O").with2DCoords
    check m.addHs.removeHs.toSmiles == m.toSmiles
