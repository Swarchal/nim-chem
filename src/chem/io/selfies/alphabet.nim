## SELFIES (Krenn et al., 2020): a string notation for molecules in which
## every sequence of symbols decodes to a valid molecule. Compatible with
## the reference `selfies` package (version 2): `selfiesToSmiles` gives the
## same SMILES as its `decoder`, and `smilesToSelfies` the same SELFIES as
## its `encoder` for a Kekulé SMILES.
##
## A SELFIES string is a sequence of bracketed symbols:
## - atoms, with the bond to the previous atom: `[C]`, `[=O]`, `[#N]`,
##   `[/C]`, `[NH1+1]`, `[C@@H1]`, `[13CH4]`;
## - `[Branch1]`..`[Branch3]` (`[=Branch1]`, `[#Branch1]` ...): the next 1-3
##   symbols, read as base-16 digits (`indexAlphabet`), give the branch
##   length;
## - `[Ring1]`..`[Ring3]` (`[=Ring1]`, `[/\Ring1]` ...): the next 1-3
##   symbols give how far back the ring bond reaches;
## - `.` between fragments.
## Decoding tracks each atom's remaining bonding capacity (the semantic
## constraints, `bondingCapacity`) and lowers bond orders that don't fit,
## which is what makes every string valid.
##
## Not supported: the reference package's attribution maps and custom
## constraint dictionaries (its three presets are). `smilesToSelfies` matches
## the reference exactly for Kekulé SMILES; an aromatic SMILES is kekulised
## by our writer first, keeping the atom order but not bracket spellings it
## doesn't need (`[nH]` in a ring becomes `[N]` where the reference writes
## `[NH1]`: the same molecule). Molecules SELFIES can't represent raise
## `SelfiesError` when encoding: wildcard atoms, quadruple bonds, atoms with
## more bonds than the constraints allow (e.g. hypervalent iodine under the
## default ones; pass `strict = false` or another preset), and rings or
## branches longer than 4,095 symbols.
##
## This module has the symbols, bonding capacities and alphabet; `decoder`
## and `encoder` convert between SELFIES and SMILES.

import std/[tables, sets, algorithm, sequtils]
import ../../core/mol

type
  SelfiesError* = object of ChemError
  SelfiesConstraints* = enum
    ## the reference package's preset semantic constraints
    scDefault
    scOctetRule
    scHypervalent

const
  indexAlphabet* = [
    "[C]", "[Ring1]", "[Ring2]", "[Branch1]", "[=Branch1]", "[#Branch1]", "[Branch2]",
    "[=Branch2]", "[#Branch2]", "[O]", "[N]", "[=N]", "[=C]", "[#C]", "[S]", "[P]",
  ] ## the symbols standing for the digits 0-15 in branch and ring indices
  selfiesElements* = [
    "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P",
    "S", "Cl", "Ar", "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu",
    "Zn", "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc",
    "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn", "Sb", "Te", "I", "Xe", "Cs", "Ba", "Hf",
    "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl", "Pb", "Bi", "Po", "At", "Rn",
    "Fr", "Ra", "Rf", "Db", "Sg", "Bh", "Hs", "Mt", "Ds", "Rg", "Cn", "Fl", "Lv", "La",
    "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu",
    "Ac", "Th", "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es", "Fm", "Md", "No",
    "Lr",
  ] ## elements the reference package accepts
  bondSymbols* = [("", 1), ("=", 2), ("#", 3)]
  defaultCapacities = {
    "H": 1,
    "F": 1,
    "Cl": 1,
    "Br": 1,
    "I": 1,
    "B": 3,
    "B+1": 2,
    "B-1": 4,
    "O": 2,
    "O+1": 3,
    "O-1": 1,
    "N": 3,
    "N+1": 4,
    "N-1": 2,
    "C": 4,
    "C+1": 3,
    "C-1": 3,
    "P": 5,
    "P+1": 4,
    "P-1": 6,
    "S": 6,
    "S+1": 5,
    "S-1": 5,
  }.toTable
  otherCapacity = 8 ## for atoms not in the table
  maxIndexSymbols* = 3 ## [Ring3], [Branch3]: indices below 16^3
  maxNumberDigits* = 9 ## longer isotopes or charges are rejected (int range)

func chargeKey(element: string, charge: int): string =
  if charge == 0:
    element
  elif charge > 0:
    element & "+" & $charge
  else:
    element & "-" & $(-charge)

func capacityOfKey(key: string, constraints: SelfiesConstraints): int =
  case constraints
  of scDefault:
    discard
  of scOctetRule:
    case key
    of "S":
      return 2
    of "S+1":
      return 3
    of "S-1":
      return 1
    of "P":
      return 3
    of "P+1":
      return 4
    of "P-1":
      return 2
    else:
      discard
  of scHypervalent:
    case key
    of "Cl", "Br", "I":
      return 7
    of "N":
      return 5
    else:
      discard
  defaultCapacities.getOrDefault(key, otherCapacity)

func bondingCapacity*(element: string, charge = 0, constraints = scDefault): int =
  ## The most bonds (counted by order, H included) an atom may have under
  ## the semantic constraints.
  capacityOfKey(chargeKey(element, charge), constraints)

func robustAlphabet*(constraints = scDefault): seq[string] =
  ## The symbols the semantic constraints cover (the reference package's
  ## `get_semantic_robust_alphabet`), sorted: a vocabulary for generating
  ## SELFIES.
  var s = initHashSet[string]()
  for key in defaultCapacities.keys:
    let cap = capacityOfKey(key, constraints)
    for (b, order) in bondSymbols:
      if order <= cap:
        s.incl "[" & b & key & "]"
  for i in 1 .. 3:
    for sym in ["Ring", "=Ring", "Branch", "=Branch", "#Branch"]:
      s.incl "[" & sym & $i & "]"
  for sym in indexAlphabet:
    s.incl sym
  result = toSeq(s)
  result.sort()
