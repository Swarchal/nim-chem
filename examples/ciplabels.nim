## Print CIP labels for SMILES read from stdin, one molecule per line:
##   input SMILES <tab> legacy labels <tab> exact labels
## where labels are space-separated `<atom>:<label>` items for atoms and
## `<atom>-<atom>:<label>` items for double bonds (atom indices in input
## order), or ERROR <tab> message.

import std/[strutils]
import chem

proc formatLabels(molecule: Mol, labels: CipLabels): string =
  var items: seq[string]
  for i, label in labels.atoms:
    if label != clNone:
      items.add $i & ":" & $label
  for i, label in labels.bonds:
    if label != clNone:
      let bond = molecule.bonds[i]
      items.add $min(bond.a, bond.b) & "-" & $max(bond.a, bond.b) & ":" & $label
  items.join(" ")

for line in stdin.lines:
  let smiles = line.strip
  if smiles.len == 0:
    continue
  try:
    let molecule = parseSmiles(smiles)
    echo smiles,
      "\t",
      formatLabels(molecule, legacyCipLabels(molecule)),
      "\t",
      formatLabels(molecule, cipLabels(molecule))
  except ChemError as error:
    echo smiles, "\tERROR\t", error.msg.replace("\t", " ")
