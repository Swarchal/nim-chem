## Fingerprints for SMILES on stdin, for cross-checking against RDKit.
##
## Morgan:
##   fingerprint counts [radius] [--features] [--chiral]   "id:count ..." per line
##   fingerprint bits [radius] [nBits] [--features] [--chiral]   on-bit indices
##   fingerprint invariants [--features]        per-atom starting invariants
##   fingerprint similarity    lines "SMILES SMILES" -> Tanimoto (bits),
##                             Tanimoto (counts), Dice (bits), Dice (counts),
##                             cosine, Tversky 0.3/0.7 (radius 2, 2048 bits)
## Atom pairs, topological torsions, RDKit paths (counts: nBits 0 = unfolded):
##   fingerprint apcounts|ttcounts [nBits] [--chiral]
##   fingerprint apbits|ttbits [nBits] [--chiral] [--nosim]
##   fingerprint rdkitcounts|rdkitbits [maxPath] [nBits] [--linear] [--noHs]
##               [--nobondorder]
## Others:
##   fingerprint maccs         MACCS keys (on-bit indices)
##   fingerprint pattern [nBits] [--tautomeric]   pattern fingerprint (on bits)
##   fingerprint layered [layerFlags] [maxPath] [nBits]   layered fingerprint
##   fingerprint pi            per-atom pi electron counts
## With --atoms, each line is "SMILES FROM IGNORE": comma-separated atom
## indices ("-" for none) passed as fromAtoms and ignoreAtoms to the
## fingerprints that take them (Morgan: fromAtoms only).
## A line that can't be read gives "ERROR message".

import std/[os, strutils, tables, algorithm, sequtils]
import chem

const modes = [
  "counts", "bits", "invariants", "similarity", "apcounts", "ttcounts", "apbits",
  "ttbits", "rdkitcounts", "rdkitbits", "maccs", "pattern", "layered", "pi",
]
let args = commandLineParams()
if args.len == 0 or args[0] notin modes:
  quit "usage: fingerprint MODE [numbers] [--flags] (see the source)"
let mode = args[0]
let features = "--features" in args
let chiral = "--chiral" in args
let countSimulation = "--nosim" notin args
let withAtoms = "--atoms" in args
var fromAtoms, ignoreAtoms: seq[int] # from the current line, with --atoms
let nums = args[1 ..^ 1].filterIt(not it.startsWith("--")).mapIt(parseInt(it))
let radius =
  if nums.len > 0:
    nums[0]
  else:
    2
let nBits =
  if nums.len > 1:
    nums[1]
  else:
    2048

proc number(index, default: int): int =
  if nums.len > index:
    nums[index]
  else:
    default

proc countsLine[K](counts: CountTable[K]): string =
  var items = toSeq(counts.pairs)
  items.sort()
  items.mapIt($it[0] & ":" & $it[1]).join(" ")

proc bitsLine(bits: BitVect): string =
  toSeq(bits.onBits).join(" ")

proc atomList(text: string): seq[int] =
  if text != "-":
    result = text.split(",").mapIt(parseInt(it))

proc otherFingerprint(m: Mol): string =
  ## The line for every mode but Morgan's.
  case mode
  of "apcounts":
    countsLine(
      atomPairCounts(
        m,
        includeChirality = chiral,
        nBits = number(0, 0),
        fromAtoms = fromAtoms,
        ignoreAtoms = ignoreAtoms,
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
  else:
    toSeq(0 ..< m.numAtoms).mapIt($numPiElectrons(m, it)).join(" ")

for line in stdin.lines:
  let smi = line.strip.split(maxsplit = 1)
  if smi.len == 0:
    continue
  try:
    let m = parseSmiles(smi[0])
    if withAtoms:
      let lists = smi[1].splitWhitespace
      fromAtoms = atomList(lists[0])
      ignoreAtoms = atomList(lists[1])
    if mode notin ["counts", "bits", "invariants", "similarity"]:
      echo otherFingerprint(m)
      continue
    if mode == "similarity":
      let other = parseSmiles(smi[1])
      let (a, b) = (m.morganFingerprint, other.morganFingerprint)
      let (ca, cb) = (m.morganCounts, other.morganCounts)
      echo [
        tanimoto(a, b),
        tanimoto(ca, cb),
        dice(a, b),
        dice(ca, cb),
        cosine(a, b),
        tversky(a, b, 0.3, 0.7),
      ].join(" ")
      continue
    case mode
    of "counts":
      var items = toSeq(
        morganCounts(
          m,
          radius,
          useFeatures = features,
          includeChirality = chiral,
          fromAtoms = fromAtoms,
        ).pairs
      )
      items.sort()
      echo items.mapIt($it[0] & ":" & $it[1]).join(" ")
    of "bits":
      echo toSeq(
        morganFingerprint(
          m,
          radius,
          nBits,
          useFeatures = features,
          includeChirality = chiral,
          fromAtoms = fromAtoms,
        ).onBits
      )
        .join(" ")
    else:
      echo morganInvariants(m, features).join(" ")
  except ChemError as e:
    echo "ERROR ", e.msg
