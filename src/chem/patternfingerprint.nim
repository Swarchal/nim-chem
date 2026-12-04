## RDKit's pattern fingerprint (`Chem.PatternFingerprint`), for screening
## substructure searches: if a query is a substructure of a molecule, every
## bit set in the query's fingerprint is set in the molecule's.
##
## Thirteen small SMARTS patterns (bonds, paths, branches, small rings and
## fused-ring motifs) are matched against the molecule, every embedding
## counted (not uniquified). Each embedding sets one bit from the pattern
## and the elements and bond types it covers, and one bit counting how many
## embeddings the pattern has so far.
##
## Only for molecules, not SMARTS queries (RDKit leaves out the bits of query
## atoms and bonds).

import ./[mol, bitvect, fphash, query, smarts, substruct]

const patternSmarts = [
  "[*]~[*]", "[*]~[*]~[*]", "[R]~1~[R]~[R]~1", "[*]~[*](~[*])~[*]",
  "[R]~1[R]~[R]~[R]~1", "[*]~[*]~[*](~[*])~[*]", "[R]~1~[R]~[R]~[R]~[R]~1",
  "[R]~1~[R]~[R]~[R]~[R]~[R]~1", "[R](@[R])(@[R])~[R]~[R](@[R])(@[R])",
  "[R](@[R])(@[R])~[R]@[R]~[R](@[R])(@[R])", "[*]~[R](@[R])@[R](@[R])~[*]",
  "[*]~[R](@[R])@[R]@[R](@[R])~[*]", "[*]",
] ## RDKit's patterns, in its order (a pattern's number, from 1, is hashed in).

var patternQueries {.threadvar.}: seq[Query] # parsed on first use

const
  countSalt = 0xBEEF'u32 ## RDKit hashes this in once per embedding
  tautomerSalt = 0xFFFFFFFF'u32 ## RDKit's hash of the int -1

func isTautomerBond(bond: Bond): bool =
  ## Bonds RDKit's tautomeric bits treat alike: single, double or aromatic.
  bond.order in {boSingle, boDouble, boAromatic}

proc patternFingerprint*(m: Mol, nBits = 2048, tautomericFingerprint = false): BitVect =
  ## RDKit's pattern fingerprint of `m` (`Chem.PatternFingerprint` with
  ## `fpSize = nBits`). With `tautomericFingerprint`, each embedding also
  ## sets a bit that ignores whether its bonds are single, double or
  ## aromatic (`tautomerFingerprints = True`), so tautomers share it.
  if nBits <= 0:
    raise newException(ValueError, "nBits must be positive")
  result = initBitVect(nBits)
  if patternQueries.len == 0:
    for smarts in patternSmarts:
      patternQueries.add parseSmarts(smarts)
  let prepared = prepare(m)
  for patternIndex, pattern in patternQueries:
    let patternNumber = uint32(patternIndex + 1)
    var countId = patternNumber + uint32(pattern.atoms.len + pattern.bonds.len)
    let embeddings =
      substructMatches(prepared, pattern, uniquify = false, maxMatches = high(int))
    for embedding in embeddings:
      hashCombine(countId, countSalt)
      result.incl int(countId mod uint32(nBits))
      var bitId = patternNumber
      for atom in embedding:
        hashCombine(bitId, uint32(m.atoms[atom].element))
      var tautomerBitId = bitId
      for patternBond in pattern.bonds:
        let bond =
          m.bonds[m.bondBetween(embedding[patternBond.a], embedding[patternBond.b])]
        if tautomericFingerprint and isTautomerBond(bond):
          hashCombine(tautomerBitId, tautomerSalt)
        hashCombine(bitId, rdkitBondType(bond.order))
      result.incl int(bitId mod uint32(nBits))
      if tautomericFingerprint:
        result.incl int(tautomerBitId mod uint32(nBits))
