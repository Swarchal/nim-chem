## Fragments: splitting a molecule into its connected parts, keeping the
## largest one (`largestFragment`, RDKit's `LargestFragmentChooser`), and
## removing salts and solvents (`removeFragments`, RDKit's
## `FragmentRemover` with its default fragment list). Each function returns
## a new molecule.
##
## The largest-fragment tie-break compares our canonical SMILES, not
## RDKit's.

import std/[algorithm, sequtils]
import ../core/[mol, valence, rings]
import ../search/[query, substruct]
import ../io/smarts
import ../io/smiles/writer

# ---------------------------------------------------------------------------
# Fragments

func fragmentAtoms*(m: Mol): seq[seq[int]] =
  ## The atom indices of each connected fragment, fragments in order of
  ## their first atom and atoms in increasing order (as RDKit's
  ## `GetMolFrags`).
  let component = connectedComponents(m)
  result = newSeq[seq[int]](componentCount(component))
  for atomIndex, componentIndex in component:
    result[componentIndex].add atomIndex

func fragments*(m: Mol): seq[Mol] =
  ## Each connected fragment as a molecule of its own, keeping stereo and
  ## coordinates.
  for atoms in fragmentAtoms(m):
    result.add subMol(m, atoms)

func fragmentSize(m: Mol, atoms: seq[int]): int =
  ## Atoms in a fragment, counting each atom's hydrogens.
  for i in atoms:
    result += 1 + totalHCount(m, i)

func fragmentWeight(m: Mol, atoms: seq[int]): float =
  ## RDKit's rough fragment "weight" used to break ties between fragments
  ## of the same size.
  for i in atoms:
    let atom = m.atoms[i]
    result +=
      float(100 * atom.element + atom.isotope) - float(atom.charge) * 0.1 +
      float(totalHCount(m, i))

func hasCarbon(m: Mol, atoms: seq[int]): bool =
  atoms.anyIt(m.atoms[it].element == 6)

proc largestFragment*(m: Mol, preferOrganic = false): Mol =
  ## The largest fragment: the one with the most atoms, hydrogens included.
  ## Ties go to the heavier fragment, then to the one whose canonical
  ## SMILES comes first. With `preferOrganic`, any fragment containing
  ## carbon beats any fragment without.
  let fragmentList = fragmentAtoms(m)
  if fragmentList.len <= 1:
    return m
  var best = -1
  var bestSize = 0
  var bestWeight = 0.0
  var bestSmiles = ""
  var bestOrganic = false
  for fragmentIndex, atoms in fragmentList:
    let organic = hasCarbon(m, atoms)
    if preferOrganic and best >= 0:
      if bestOrganic and not organic:
        continue
      if organic and not bestOrganic:
        best = -1
    let size = fragmentSize(m, atoms)
    if best >= 0 and size < bestSize:
      continue
    let weight = fragmentWeight(m, atoms)
    let tied = best >= 0 and size == bestSize
    if tied and weight < bestWeight:
      continue
    # SMILES are only compared (and written) for exact ties
    var smiles = ""
    if tied and weight == bestWeight:
      if bestSmiles == "":
        bestSmiles = subMol(m, fragmentList[best]).toSmiles
      smiles = subMol(m, atoms).toSmiles
      if smiles > bestSmiles:
        continue
    best = fragmentIndex
    bestSize = size
    bestWeight = weight
    bestSmiles = smiles
    bestOrganic = organic
  subMol(m, fragmentList[best])

# ---------------------------------------------------------------------------
# Removing salts and solvents

const defaultFragmentPatterns*: array[61, tuple[name, smarts: string]] = [
  ## RDKit's default salt and solvent fragments (`FragmentRemover`, from
  ## `MolStandardize/FragmentCatalog/fragmentPatterns.in`, BSD licence).
  ## A fragment is removed if it is exactly one of these: the same numbers
  ## of atoms and bonds, and the pattern matches.
  ("hydrogen", "[H]"),
  ("fluorine", "[F]"),
  ("chlorine", "[Cl]"),
  ("bromine", "[Br]"),
  ("iodine", "[I]"),
  ("lithium", "[Li]"),
  ("sodium", "[Na]"),
  ("potassium", "[K]"),
  ("calcium", "[Ca]"),
  ("magnesium", "[Mg]"),
  ("aluminium", "[Al]"),
  ("barium", "[Ba]"),
  ("bismuth", "[Bi]"),
  ("silver", "[Ag]"),
  ("strontium", "[Sr]"),
  ("zinc", "[Zn]"),
  ("ammonia/ammonium", "[#7]"),
  ("water/hydroxide", "[#8]"),
  ("methyl amine", "[#6]-[#7]"),
  ("sulfide", "S"),
  ("nitrate", "[#7](=[#8])(-[#8])-[#8]"),
  ("phosphate", "[P](=[#8])(-[#8])(-[#8])-[#8]"),
  ("hexafluorophosphate", "[P](-[#9])(-[#9])(-[#9])(-[#9])(-[#9])-[#9]"),
  ("sulfate", "[S](=[#8])(=[#8])(-[#8])-[#8]"),
  ("methyl sulfonate", "[#6]-[S](=[#8])(=[#8])(-[#8])"),
  ("trifluoromethanesulfonic acid", "[#8]-[S](=[#8])(=[#8])-[#6](-[#9])(-[#9])-[#9]"),
  ("trifluoroacetic acid", "[#9]-[#6](-[#9])(-[#9])-[#6](=[#8])-[#8]"),
  ("1,2-dichloroethane", "[Cl]-[#6]-[#6]-[Cl]"),
  ("1,2-dimethoxyethane", "[#6]-[#8]-[#6]-[#6]-[#8]-[#6]"),
  ("1,4-dioxane", "[#6]-1-[#6]-[#8]-[#6]-[#6]-[#8]-1"),
  ("1-methyl-2-pyrrolidinone", "[#6]-[#7]-1-[#6]-[#6]-[#6]-[#6]-1=[#8]"),
  ("2-butanone", "[#6]-[#6]-[#6](-[#6])=[#8]"),
  ("acetate/acetic acid", "[#8]-[#6](-[#6])=[#8]"),
  ("acetone", "[#6]-[#6](-[#6])=[#8]"),
  ("acetonitrile", "[#6]-[#6]#[N]"),
  ("benzene", "[#6]1[#6][#6][#6][#6][#6]1"),
  ("butanol", "[#8]-[#6]-[#6]-[#6]-[#6]"),
  ("t-butanol", "[#8]-[#6](-[#6])(-[#6])-[#6]"),
  ("chloroform", "[Cl]-[#6](-[Cl])-[Cl]"),
  ("cycloheptane", "[#6]-1-[#6]-[#6]-[#6]-[#6]-[#6]-[#6]-1"),
  ("cyclohexane", "[#6]-1-[#6]-[#6]-[#6]-[#6]-[#6]-1"),
  ("dichloromethane", "[Cl]-[#6]-[Cl]"),
  ("diethyl ether", "[#6]-[#6]-[#8]-[#6]-[#6]"),
  ("diisopropyl ether", "[#6]-[#6](-[#6])-[#8]-[#6](-[#6])-[#6]"),
  ("dimethyl formamide", "[#6]-[#7](-[#6])-[#6]=[#8]"),
  ("dimethyl sulfoxide", "[#6]-[S](-[#6])=[#8]"),
  ("ethanol", "[#8]-[#6]-[#6]"),
  ("ethyl acetate", "[#6]-[#6]-[#8]-[#6](-[#6])=[#8]"),
  ("formic acid", "[#8]-[#6]=[#8]"),
  ("heptane", "[#6]-[#6]-[#6]-[#6]-[#6]-[#6]-[#6]"),
  ("hexane", "[#6]-[#6]-[#6]-[#6]-[#6]-[#6]"),
  ("isopropanol", "[#8]-[#6](-[#6])-[#6]"),
  ("methanol", "[#8]-[#6]"),
  ("N,N-dimethylacetamide", "[#6]-[#7](-[#6])-[#6](-[#6])=[#8]"),
  ("pentane", "[#6]-[#6]-[#6]-[#6]-[#6]"),
  ("propanol", "[#8]-[#6]-[#6]-[#6]"),
  ("pyridine", "[#6]-1=[#6]-[#6]=[#7]-[#6]=[#6]-1"),
  ("t-butyl methyl ether", "[#6]-[#8]-[#6](-[#6])(-[#6])-[#6]"),
  ("tetrahydrofurane", "[#6]-1-[#6]-[#6]-[#8]-[#6]-1"),
  ("toluene", "[#6]-[#6]~1~[#6]~[#6]~[#6]~[#6]~[#6]~1"),
  ("xylene", "[#6]-[#6]~1~[#6](-[#6])~[#6]~[#6]~[#6]~[#6]~1"),
]

var defaultFragmentQueries {.threadvar.}: seq[Query]

proc removeFragmentsWith(m: Mol, queries: openArray[Query], leaveLast: bool): Mol =
  ## `FragmentRemover::removeInPlace`: drop every fragment that is exactly
  ## one of `queries`, trying the queries in order.
  let fragmentList = fragmentAtoms(m)
  if fragmentList.len == 0:
    return m
  var pieces: seq[(Mol, int)] # (fragment, index in fragmentList)
  for fragmentIndex, atoms in fragmentList:
    pieces.add (subMol(m, atoms), fragmentIndex)
  for query in queries:
    if pieces.len == 0:
      break
    var remaining: seq[(Mol, int)]
    for (fragment, fragmentIndex) in pieces:
      let isMatch =
        fragment.numAtoms == query.atoms.len and fragment.numBonds == query.bonds.len and
        fragment.hasSubstructMatch(query)
      if not isMatch:
        remaining.add (fragment, fragmentIndex)
    if leaveLast and remaining.len == 0:
      # every fragment left is this one kind: keep them all
      break
    pieces = remaining
  var keep: seq[int]
  for (_, fragmentIndex) in pieces:
    keep.add fragmentList[fragmentIndex]
  if keep.len == m.numAtoms:
    return m
  subMol(m, keep.sorted)

proc removeFragments*(m: Mol, leaveLast = true): Mol =
  ## `m` without the fragments in `defaultFragmentPatterns` (common
  ## counter-ions and solvents, such as `[Na+]`, `Cl`, water, acetic acid
  ## or DMSO), as RDKit's `FragmentRemover` gives. With `leaveLast`, if
  ## every remaining fragment matches the same pattern they are all kept
  ## (so `[Na+].[Cl-]` gives `[Na+]`, not an empty molecule).
  defaultFragmentQueries.parsedOnce(defaultFragmentPatterns.mapIt(it.smarts))
  removeFragmentsWith(m, defaultFragmentQueries, leaveLast)

proc removeFragments*(m: Mol, patterns: openArray[string], leaveLast = true): Mol =
  ## `m` without the fragments matching one of the SMARTS `patterns`
  ## exactly (same numbers of atoms and bonds), tried in order.
  removeFragmentsWith(m, patterns.mapIt(parseSmarts(it)), leaveLast)
