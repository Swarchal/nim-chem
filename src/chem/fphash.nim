## Pieces RDKit's fingerprints share, so ours give the same bits: boost's
## `hash_combine`, RDKit's bond type numbers, the random generator RDKit
## draws extra bits per feature from, and the "count simulation" that sets
## more bits the more often a feature occurs. Internal: `chem` doesn't
## export this module.

import std/tables
import ./[mol, bitvect]

func hashCombine*(seed: var uint32, value: uint32) {.inline.} =
  ## boost::hash_combine, as RDKit uses it (on 32-bit values).
  seed = seed xor (value + 0x9e3779b9'u32 + (seed shl 6) + (seed shr 2))

func rdkitBondType*(order: BondOrder): uint32 =
  ## RDKit's `Bond::BondType` numbering.
  case order
  of boNone: 0
  of boSingle: 1
  of boDouble: 2
  of boTriple: 3
  of boQuadruple: 4
  of boAromatic: 12

const
  twisterSize = 4 ## state words
  twisterShift = 2 ## the word each one is mixed with, ahead of it

type MersenneTwister* = object
  ## The random generator RDKit draws extra fingerprint bits from: boost's
  ## `mersenne_twister` with mt19937's constants but a state of only 4
  ## words (rather than 624).
  state: array[twisterSize, uint32]
  index: int

func initMersenneTwister*(seed: uint32): MersenneTwister =
  result.state[0] = seed
  for i in 1 ..< twisterSize:
    let previous = result.state[i - 1]
    result.state[i] = 1812433253'u32 * (previous xor (previous shr 30)) + uint32(i)
  result.index = twisterSize

func next*(generator: var MersenneTwister): uint32 =
  ## The next 32-bit output.
  const upperMask = 0x80000000'u32
  const lowerMask = 0x7fffffff'u32
  if generator.index >= twisterSize:
    for i in 0 ..< twisterSize:
      let mixed =
        (generator.state[i] and upperMask) or
        (generator.state[(i + 1) mod twisterSize] and lowerMask)
      var twisted =
        generator.state[(i + twisterShift) mod twisterSize] xor (mixed shr 1)
      if (mixed and 1) != 0:
        twisted = twisted xor 0x9908b0df'u32
      generator.state[i] = twisted
    generator.index = 0
  var y = generator.state[generator.index]
  inc generator.index
  y = y xor (y shr 11)
  y = y xor ((y shl 7) and 0x9d2c5680'u32)
  y = y xor ((y shl 15) and 0xefc60000'u32)
  y xor (y shr 18)

func nextNonNegativeInt*(generator: var MersenneTwister): uint32 =
  ## A number in 0 .. 2^31 - 1, as boost's `uniform_int<>(0, INT_MAX)`
  ## draws it from the generator (its top 31 bits).
  generator.next() shr 1

const countBounds* = [1, 2, 4, 8]
  ## RDKit's default count simulation: a feature seen at least 1, 2, 4 or 8
  ## times sets 1, 2, 3 or 4 bits.

func countSimulationSize*(nBits: int): int =
  ## How many feature slots a count-simulated fingerprint of `nBits` bits
  ## has (each feature hash is folded to this, then given 4 bits).
  if nBits <= countBounds.len:
    raise newException(ValueError, "nBits must be more than " & $countBounds.len)
  nBits div countBounds.len

func countSimulatedBits*[K](counts: CountTable[K], nBits: int): BitVect =
  ## The bit vector RDKit makes from feature counts already folded to
  ## `countSimulationSize(nBits)`: slot `s` seen `n` times sets bits
  ## 4s .. 4s+k-1 for each bound in `countBounds` that `n` reaches.
  result = initBitVect(nBits)
  for slot, count in counts:
    for k, bound in countBounds:
      if count >= bound:
        result.incl int(slot) * countBounds.len + k

func foldedBits*[K](counts: CountTable[K], nBits: int): BitVect =
  ## A bit for each feature in `counts` (already folded to `nBits`).
  result = initBitVect(nBits)
  for id in counts.keys:
    result.incl int(id)

func atomMask*(m: Mol, atoms: openArray[int], name: string): seq[bool] =
  ## A flag per atom of `m`, set for `atoms` (`fromAtoms` or
  ## `ignoreAtoms`; `name` is for the error).
  result = newSeq[bool](m.numAtoms)
  for atom in atoms:
    if atom < 0 or atom >= m.numAtoms:
      raise newException(ValueError, name & ": no atom " & $atom)
    result[atom] = true
