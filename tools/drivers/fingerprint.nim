## Fingerprints for SMILES on stdin, for cross-checking against RDKit.
##
## Morgan:
##   fingerprint counts [radius] [nBits] [--features] [--chiral]
##               "id:count ..." per line (nBits 0 = unfolded)
##   fingerprint bits [radius] [nBits] [--features] [--chiral] [--countsim]
##               on-bit indices
##   fingerprint invariants [--features]        per-atom starting invariants
##   fingerprint similarity    lines "SMILES SMILES" -> Tanimoto (bits),
##                             Tanimoto (counts), Dice (bits), Dice (counts),
##                             cosine, Tversky 0.3/0.7 (radius 2, 2048 bits)
##   Morgan options: --nonzero (onlyNonzeroInvariants), --redundant
##   (includeRedundantEnvironments), --noring (connectivity invariants
##   without ring membership).
## Atom pairs, topological torsions, RDKit paths (counts: nBits 0 = unfolded):
##   fingerprint apcounts|ttcounts [nBits] [--chiral] [--3d]
##   fingerprint apbits|ttbits [nBits] [--chiral] [--nosim] [--3d]
##   fingerprint rdkitcounts|rdkitbits [maxPath] [nBits] [--linear] [--noHs]
##               [--nobondorder] [--countsim]
##   --3d: atom pairs with distances from the coordinates (with --sdf).
## Others:
##   fingerprint maccs         MACCS keys (on-bit indices)
##   fingerprint pattern [nBits] [--tautomeric]   pattern fingerprint (on bits)
##   fingerprint layered [layerFlags] [maxPath] [nBits]   layered fingerprint
##   fingerprint gobbi|gobbicounts   Gobbi 2D pharmacophores (bits or counts)
##   fingerprint pharm|pharmcounts   2D pharmacophores of `customFactory` below
##   fingerprint pi            per-atom pi electron counts
## Options for several modes:
##   --custom      custom atom invariants (element * 7 + aromatic) and, for
##                 Morgan, bond invariants (bond index mod 3 + 1)
##   --bounds=a,b  count simulation bounds
##   --atoms       each line is "SMILES FROM IGNORE": comma-separated atom
##                 indices ("-" for none) passed as fromAtoms and ignoreAtoms
##                 to the fingerprints that take them (Morgan: fromAtoms only)
##   --sdf=FILE    read the molecules of an SD file instead of stdin
## A line that can't be read gives "ERROR message".

import std/[os, strutils, tables, algorithm, sequtils]
import chem

const modes = [
  "counts", "bits", "invariants", "similarity", "apcounts", "ttcounts", "apbits",
  "ttbits", "rdkitcounts", "rdkitbits", "maccs", "pattern", "layered", "gobbi",
  "gobbicounts", "pharm", "pharmcounts", "pi",
]
let args = commandLineParams()
if args.len == 0 or args[0] notin modes:
  quit "usage: fingerprint MODE [numbers] [--flags] (see the source)"
let mode = args[0]
let features = "--features" in args
let chiral = "--chiral" in args
let countSimulation = "--nosim" notin args
let morganCountSimulation = "--countsim" in args
let withAtoms = "--atoms" in args
let customInvariants = "--custom" in args
let use2D = "--3d" notin args
var countBounds = @defaultCountBounds
var sdfFile = ""
for arg in args:
  if arg.startsWith("--bounds="):
    countBounds = arg["--bounds=".len ..^ 1].split(",").mapIt(parseInt(it))
  if arg.startsWith("--sdf="):
    sdfFile = arg["--sdf=".len ..^ 1]
var fromAtoms, ignoreAtoms: seq[int] # from the current line, with --atoms
let nums = args[1 ..^ 1].filterIt(not it.startsWith("--")).mapIt(parseInt(it))

proc number(index, default: int): int =
  if nums.len > index:
    nums[index]
  else:
    default

let customFactory = initPharmacophoreFactory(
  [
    PharmacophoreFeature(family: "CO", smarts: "C=O"),
    PharmacophoreFeature(family: "AM", smarts: "[NX3;H2,H1;!$(NC=O)]"),
    PharmacophoreFeature(family: "AR6", smarts: "a1aaaaa1"),
    PharmacophoreFeature(family: "HAL", smarts: "[F,Cl,Br,I]"),
    PharmacophoreFeature(family: "AM", smarts: "[nH]"),
  ],
  [(1, 2), (2, 4), (4, 7), (7, 12)],
  minPointCount = 2,
  maxPointCount = 3,
  trianglePruneBins = false,
)
  ## a factory unlike Gobbi's: multi-atom features, a family with two
  ## definitions, a bin for distance 1, no triangle pruning

proc countsLine[K](counts: CountTable[K]): string =
  var items = toSeq(counts.pairs)
  items.sort()
  items.mapIt($it[0] & ":" & $it[1]).join(" ")

proc bitsLine(bits: BitVect): string =
  toSeq(bits.onBits).join(" ")

proc atomList(text: string): seq[int] =
  if text != "-":
    result = text.split(",").mapIt(parseInt(it))

proc customAtomInvariants(m: Mol): seq[uint32] =
  if customInvariants:
    for atom in m.atoms:
      result.add uint32(atom.element * 7 + int(atom.aromatic))

proc customBondInvariants(m: Mol): seq[uint32] =
  if customInvariants:
    for bondIndex in 0 ..< m.numBonds:
      result.add uint32(bondIndex mod 3 + 1)

proc morganAtomInvariants(m: Mol): seq[uint32] =
  if "--noring" in args:
    connectivityInvariants(m, includeRingMembership = false)
  else:
    customAtomInvariants(m)

proc fingerprintLine(m: Mol): string =
  ## The output line for `m` in every mode but "similarity".
  case mode
  of "counts":
    countsLine(
      morganCounts(
        m,
        number(0, 2),
        useFeatures = features,
        includeChirality = chiral,
        fromAtoms = fromAtoms,
        onlyNonzeroInvariants = "--nonzero" in args,
        includeRedundantEnvironments = "--redundant" in args,
        atomInvariants = morganAtomInvariants(m),
        bondInvariants = customBondInvariants(m),
        nBits = number(1, 0),
      )
    )
  of "bits":
    bitsLine(
      morganFingerprint(
        m,
        number(0, 2),
        number(1, 2048),
        useFeatures = features,
        includeChirality = chiral,
        fromAtoms = fromAtoms,
        onlyNonzeroInvariants = "--nonzero" in args,
        includeRedundantEnvironments = "--redundant" in args,
        atomInvariants = morganAtomInvariants(m),
        bondInvariants = customBondInvariants(m),
        countSimulation = morganCountSimulation,
        countBounds = countBounds,
      )
    )
  of "invariants":
    morganInvariants(m, features).join(" ")
  of "apcounts":
    countsLine(
      atomPairCounts(
        m,
        includeChirality = chiral,
        nBits = number(0, 0),
        fromAtoms = fromAtoms,
        ignoreAtoms = ignoreAtoms,
        use2D = use2D,
        atomInvariants = customAtomInvariants(m),
      )
    )
  of "ttcounts":
    countsLine(
      topologicalTorsionCounts(
        m,
        includeChirality = chiral,
        nBits = number(0, 0),
        fromAtoms = fromAtoms,
        ignoreAtoms = ignoreAtoms,
        atomInvariants = customAtomInvariants(m),
      )
    )
  of "apbits":
    bitsLine(
      atomPairFingerprint(
        m,
        number(0, 2048),
        includeChirality = chiral,
        countSimulation = countSimulation,
        fromAtoms = fromAtoms,
        ignoreAtoms = ignoreAtoms,
        use2D = use2D,
        atomInvariants = customAtomInvariants(m),
        countBounds = countBounds,
      )
    )
  of "ttbits":
    bitsLine(
      topologicalTorsionFingerprint(
        m,
        number(0, 2048),
        includeChirality = chiral,
        countSimulation = countSimulation,
        fromAtoms = fromAtoms,
        ignoreAtoms = ignoreAtoms,
        atomInvariants = customAtomInvariants(m),
        countBounds = countBounds,
      )
    )
  of "rdkitcounts", "rdkitbits":
    let maxPath = number(0, 7)
    let useHs = "--noHs" notin args
    let branchedPaths = "--linear" notin args
    let useBondOrder = "--nobondorder" notin args
    if mode == "rdkitcounts":
      countsLine(
        rdkitCounts(
          m,
          maxPath = maxPath,
          nBits = number(1, 0),
          useHs = useHs,
          branchedPaths = branchedPaths,
          useBondOrder = useBondOrder,
          fromAtoms = fromAtoms,
          ignoreAtoms = ignoreAtoms,
          atomInvariants = customAtomInvariants(m),
        )
      )
    else:
      bitsLine(
        rdkitFingerprint(
          m,
          maxPath = maxPath,
          nBits = number(1, 2048),
          useHs = useHs,
          branchedPaths = branchedPaths,
          useBondOrder = useBondOrder,
          fromAtoms = fromAtoms,
          ignoreAtoms = ignoreAtoms,
          atomInvariants = customAtomInvariants(m),
          countSimulation = morganCountSimulation,
          countBounds = countBounds,
        )
      )
  of "maccs":
    bitsLine(maccsKeys(m))
  of "layered":
    var layers: set[FingerprintLayer]
    let flags = number(0, 0x3F)
    for layer in FingerprintLayer:
      if (flags and (1 shl ord(layer))) != 0:
        layers.incl layer
    bitsLine(
      layeredFingerprint(
        m,
        layers,
        maxPath = number(1, 7),
        nBits = number(2, 2048),
        fromAtoms = fromAtoms,
      )
    )
  of "pattern":
    bitsLine(
      patternFingerprint(
        m, number(0, 2048), tautomericFingerprint = "--tautomeric" in args
      )
    )
  of "gobbi":
    bitsLine(gobbiFingerprint(m))
  of "gobbicounts":
    countsLine(pharmacophoreCounts(m, gobbiFactory()))
  of "pharm":
    bitsLine(pharmacophoreFingerprint(m, customFactory))
  of "pharmcounts":
    countsLine(pharmacophoreCounts(m, customFactory))
  else:
    toSeq(0 ..< m.numAtoms).mapIt($numPiElectrons(m, it)).join(" ")

proc similarityLine(m, other: Mol): string =
  let (a, b) = (m.morganFingerprint, other.morganFingerprint)
  let (ca, cb) = (m.morganCounts, other.morganCounts)
  [
    tanimoto(a, b),
    tanimoto(ca, cb),
    dice(a, b),
    dice(ca, cb),
    cosine(a, b),
    tversky(a, b, 0.3, 0.7),
  ].join(" ")

if sdfFile.len > 0:
  for record in readSdf(sdfFile):
    if record.error.len > 0:
      echo "ERROR ", record.error
      continue
    try:
      echo fingerprintLine(record.mol)
    except ChemError as e:
      echo "ERROR ", e.msg
  quit()

for line in stdin.lines:
  let fields = line.strip.split(maxsplit = 1)
  if fields.len == 0:
    continue
  try:
    let m = parseSmiles(fields[0])
    if withAtoms:
      let lists = fields[1].splitWhitespace
      fromAtoms = atomList(lists[0])
      ignoreAtoms = atomList(lists[1])
    if mode == "similarity":
      echo similarityLine(m, parseSmiles(fields[1]))
    else:
      echo fingerprintLine(m)
  except ChemError as e:
    echo "ERROR ", e.msg
