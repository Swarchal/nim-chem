## Tautomers of SMILES read from stdin, one molecule per line. Each output
## line has tab-separated columns:
##   - input SMILES
##   - canonical tautomer
##   - tautomer parent
##   - super parent
##   - the tautomers, space-separated
## If the input can't be read, the columns are the input, ERROR and the
## message.

import std/[strutils, sequtils]
import chem

for line in stdin.lines:
  let smiles = line.strip
  if smiles.len == 0:
    continue
  try:
    let molecule = parseSmiles(smiles)
    let tautomers = molecule.enumerateTautomers.mapIt(it.toSmiles)
    let columns = [
      molecule.canonicalTautomer.toSmiles,
      molecule.tautomerParent.toSmiles,
      molecule.superParent.toSmiles,
      tautomers.join(" "),
    ]
    echo smiles, "\t", columns.join("\t")
  except ChemError as error:
    echo smiles, "\tERROR\t", error.msg.replace("\t", " ")
