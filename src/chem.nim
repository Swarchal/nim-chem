## chem: basic cheminformatics for Nim.
##
## .. code-block:: nim
##   import chem
##   let mol = parseSmiles("CC(=O)Oc1ccccc1C(=O)O")
##   echo mol.molecularFormula   # C9H8O4
##   echo mol.toSmiles           # canonical SMILES

import
  chem/[
    elements, mol, valence, rings, aromaticity, canon, stereo, sanitization,
    descriptors, qed, query, smarts, substruct, geometry, hydrogens, molfile, sdf,
    bitvect, fingerprints, selfies, depict, svg, ciplabels, legacycip, cip, standardize,
    scaffolds, reactions, molstandardize, tautomers, electrons, atompairs,
    pathfingerprints, maccs, patternfingerprint, pharmacophores,
  ]
import chem/smiles/[parser, writer]

export
  elements, mol, valence, rings, aromaticity, canon, stereo, sanitization, descriptors,
  qed, query, smarts, substruct, geometry, hydrogens, molfile, sdf, bitvect,
  fingerprints, selfies, depict, svg, ciplabels, legacycip, cip, standardize, scaffolds,
  reactions, molstandardize, tautomers, electrons, atompairs, pathfingerprints, maccs,
  patternfingerprint, pharmacophores, parser, writer

proc canonicalSmiles*(smiles: string): string =
  ## Convenience: parse a SMILES string and write it back canonically.
  parseSmiles(smiles).toSmiles(canonical = true)
