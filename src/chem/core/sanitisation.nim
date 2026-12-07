## The standard clean-up run after parsing.

import ./[mol, valence, aromaticity, stereo]

proc sanitise*(m: var Mol) =
  ## Kekulises, checks valences on the Kekulé structure, perceives
  ## aromaticity, then removes stereo that is not real (`assignStereo`).
  ## Raises `KekuliseError` or `ValenceError`.
  kekulise(m)
  checkValences(m)
  setAromaticity(m)
  assignStereo(m)
