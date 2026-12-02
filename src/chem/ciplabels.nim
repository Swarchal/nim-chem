## CIP stereo descriptors, shared by the legacy (`legacycip`) and exact
## (`cip`) labellers.

type
  CipLabel* = enum
    clNone = "" ## no descriptor (not a stereo element, or undecidable)
    clR = "R"
    clS = "S"
    clPseudoR = "r" ## pseudoasymmetric centre
    clPseudoS = "s"
    clE = "E"
    clZ = "Z"

  CipLabels* = object
    atoms*: seq[CipLabel] ## one per atom: R, S, r, s or none
    bonds*: seq[CipLabel] ## one per bond: E, Z or none

func initCipLabels*(numAtoms, numBonds: int): CipLabels =
  CipLabels(atoms: newSeq[CipLabel](numAtoms), bonds: newSeq[CipLabel](numBonds))
