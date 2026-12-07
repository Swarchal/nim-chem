import std/[os, strutils]

# Package

version = "0.1.0"
author = "Scott Warchal"
description =
  "Basic cheminformatics for Nim, compatible with RDKit: SMILES, SMARTS, SELFIES and molfile I/O, substructure search, descriptors, fingerprints, standardisation, tautomers, CIP labels and 2D depiction"
license = "MIT"
srcDir = "src"

# Dependencies

requires "nim >= 2.0.0"

# Tasks

task test, "Run the unit tests (tests/test_*.nim)":
  for path in listFiles("tests"):
    let name = path.extractFilename
    if name.startsWith("test_") and name.endsWith(".nim"):
      exec "nim c -r --hints:off " & path

task check, "Compare against RDKit with every tools/check_*.py script (needs uv)":
  for path in listFiles("tools"):
    let name = path.extractFilename
    if name.startsWith("check_") and name.endsWith(".py"):
      exec "uv run " & path
