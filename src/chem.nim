## chem: basic cheminformatics for Nim.
##
## .. code-block:: nim
##   import chem
##   let mol = parseSmiles("CC(=O)Oc1ccccc1C(=O)O")
##   echo mol.molecularFormula   # C9H8O4
##   echo mol.toSmiles           # canonical SMILES
##
## The library is split into packages:
## - `core`: the molecule graph, elements, valences, rings, aromaticity,
##   hydrogens, stereo perception and canonical ranking;
## - `io`: SMILES, SMARTS, SELFIES, molfiles and SD files;
## - `search`: query molecules, substructure search and reaction transforms;
## - `cip`: CIP stereo labels (exact and RDKit's legacy ones);
## - `fingerprints`: Morgan, RDKit path, layered, pattern, atom-pair,
##   topological-torsion, MACCS and 2D pharmacophore fingerprints;
## - `standardise`: fragments, charges, normalisation, metals, parents,
##   tautomers and scaffolds;
## - `descriptors`: physicochemical descriptors and QED;
## - `drawing`: 2D coordinates and SVG.
##
## Conventions:
## - The basic steps that perceive or edit a structure change the molecule
##   in place and take a `var Mol`: `sanitise`, `kekulise`, `setAromaticity`,
##   `assignStereo`, `applyTransform`, `addAtom`, `addBond`. Everything else,
##   including all of `standardise`, `addHs` and `removeHs`, returns a new
##   molecule and leaves its argument alone.
## - Spelling is British (`sanitise`, `normalise`, `neighbours`, `colour`),
##   except in references to RDKit's own names (`rdMolStandardize`,
##   `Normalizer`).

import
  chem/core/[
    elements, mol, valence, rings, aromaticity, canon, stereo, sanitisation, geometry,
    hydrogens, electrons,
  ]
import chem/io/[smarts, molfile, sdf]
import chem/io/selfies/[alphabet, decoder, encoder]
import chem/io/smiles/[parser, writer]
import chem/search/[query, substruct, reactions]
import chem/cip/[ciplabels, legacycip, exactcip]
import
  chem/fingerprints/[
    bitvect, morgan, atompairs, pathfingerprints, maccs, patternfingerprint,
    pharmacophores,
  ]
import
  chem/standardise/
    [fragments, charges, normalise, metals, parents, tautomers, scaffolds]
import chem/descriptors/[descriptors, qed]
import chem/drawing/[depict, svg]

export
  elements, mol, valence, rings, aromaticity, canon, stereo, sanitisation, geometry,
  hydrogens, electrons
export smarts, molfile, sdf, parser, writer, decoder, encoder
export alphabet except selfiesElements, bondSymbols, maxIndexSymbols, maxNumberDigits
export query, substruct, reactions
export ciplabels, legacycip, exactcip
export
  bitvect, morgan, atompairs, pathfingerprints, maccs, patternfingerprint,
  pharmacophores
export fragments, charges, normalise, metals, parents, tautomers, scaffolds
export descriptors, qed
export depict, svg

proc canonicalSmiles*(smiles: string): string =
  ## Convenience: parse a SMILES string and write it back canonically.
  parseSmiles(smiles).toSmiles(canonical = true)
