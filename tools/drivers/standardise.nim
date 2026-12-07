## Clean up SMILES read from stdin, one molecule per line. Each output line
## has tab-separated columns:
##   - input SMILES
##   - canonical SMILES of the largest fragment
##   - largest fragment preferring organic ones
##   - molecule with salts and solvents removed
##   - uncharged
##   - without isotopes
##   - without stereo
##   - Murcko scaffold
##   - generic scaffold
##   - normalised
##   - reionised
##   - with metals disconnected
##   - cleaned up
##   - fragment parent
##   - charge parent
##   - isotope parent
##   - stereo parent
## If the input can't be read, the columns are the input, ERROR and the
## message.

import std/[strutils]
import chem

for line in stdin.lines:
  let smiles = line.strip
  if smiles.len == 0:
    continue
  try:
    let molecule = parseSmiles(smiles)
    # the parents start from the cleaned-up molecule: clean it up once
    let cleaned = molecule.cleanup
    let columns = [
      molecule.largestFragment.toSmiles,
      molecule.largestFragment(preferOrganic = true).toSmiles,
      molecule.removeFragments.toSmiles,
      molecule.uncharge.toSmiles,
      molecule.removeIsotopes.toSmiles,
      molecule.removeStereo.toSmiles,
      molecule.murckoScaffold.toSmiles,
      molecule.murckoScaffold(generic = true).toSmiles,
      molecule.normalise.toSmiles,
      molecule.reionise.toSmiles,
      molecule.disconnectMetals.toSmiles,
      cleaned.toSmiles,
      cleaned.fragmentParent(skipStandardise = true).toSmiles,
      cleaned.chargeParent(skipStandardise = true).toSmiles,
      cleaned.isotopeParent(skipStandardise = true).toSmiles,
      cleaned.stereoParent(skipStandardise = true).toSmiles,
    ]
    echo smiles, "\t", columns.join("\t")
  except ChemError as error:
    echo smiles, "\tERROR\t", error.msg.replace("\t", " ")
