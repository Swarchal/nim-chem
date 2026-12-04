# chem

Basic cheminformatics for Nim, in the spirit of (a very small part of) RDKit.

```nim
import chem

let m = parseSmiles("O=C(O)c1ccccc1OC(C)=O")
echo m.toSmiles            # CC(=O)Oc1ccccc1C(=O)O   (canonical)
echo m.molecularFormula    # C9H8O4
echo m.molWeight           # 180.159
echo m.crippenLogP, " ", m.tpsa, " ", m.qed   # 1.3101 63.6 0.5501...  (as RDKit)
echo canonicalSmiles("OCC") == canonicalSmiles("C(O)C")   # true

let acid = parseSmarts("[CX3](=O)[OX2H1]")
echo m.substructMatches(acid)                 # @[@[1, 0, 2]]  (C, =O, OH)
echo m.hasSubstructMatch(parseSmiles("c1ccccc1OC(C)=O"))   # true

for rec in readSdf("compounds.sdf"):
  if rec.error.len == 0:
    echo rec.name, " ", rec.mol.toSmiles, " ", rec.props.getOrDefault("IC50")
writeFile("aspirin.mol", m.toMolBlock("aspirin"))

let fp = m.morganFingerprint(radius = 2, nBits = 2048)   # ECFP4, RDKit's bits
echo tanimoto(fp, parseSmiles("OC(=O)c1ccccc1O").morganFingerprint)   # 0.448...

writeFile("aspirin.svg", m.toSvg)                         # laid out and drawn
let acidAtoms = m.substructMatch(acid)
writeFile("acid.svg", m.toSvg(highlightAtoms = acidAtoms,
                              highlightBonds = m.bondsBetween(acidAtoms)))

let ala = parseSmiles("N[C@@H](C)C(=O)O")
echo ala.cipLabels.atoms[1]                               # S
writeFile("ala.svg", ala.toSvg(DrawOptions(stereoLabels: true)))   # with (S)

let salt = parseSmiles("[Na+].[O-]C(=O)c1ccccc1OC(C)=O")
echo salt.largestFragment.uncharge.toSmiles               # CC(=O)Oc1ccccc1C(=O)O
echo parseSmiles("CC(=O)O[Na]").cleanup.toSmiles          # CC([O-])=O.[Na+]
echo parseSmiles("Oc1ccccc1C(=O)O[Na]").chargeParent.toSmiles  # O=C(O)c1ccccc1O
echo m.murckoScaffold.toSmiles                            # c1ccccc1
echo parseSmiles("Oc1ccncc1").canonicalTautomer.toSmiles  # O=c1cc[nH]cc1
```

![drawings](docs/example.svg)

## Features

- **SMILES parsing** (OpenSMILES subset): organic subset and bracket atoms
  (isotope, `@`/`@@`, H count, charge, atom maps), all bond types incl. `/` `\`,
  branches, ring closures (`%nn`), `.` components. Errors raise `SmilesError`
  with a character position.
- **SMILES writing**, canonical (default) or in input order, aromatic
  (default) or Kekulé (`toSmiles(kekule = true)`).
- **SELFIES**: reading (`parseSelfies`, or `selfiesToSmiles`) and writing
  (`toSelfies`, canonical by default; `smilesToSelfies`, in SMILES order),
  compatible with the reference `selfies` package (version 2): the same
  SMILES from decoding, the same SELFIES from encoding a Kekulé SMILES,
  and its three presets of semantic constraints. `robustAlphabet` gives
  the symbols every sequence of which decodes to a molecule.
- **Aromaticity**: Kekulization (`kekulize`, via a blossom matching, so odd
  fused systems like azulene work) and perception (`setAromaticity`, Hückel
  4n+2 over SSSR rings and fused combinations, RDKit-compatible electron
  counting; for fused systems that are only aromatic as a whole, such as
  azulene, only the perimeter bonds become aromatic). Parsing sanitizes by
  default, so `C1=CC=CC=C1` and `c1ccccc1` give the same molecule and
  canonical SMILES; impossible aromatic input raises `KekulizeError`.
- **Rings**: SSSR (`sssr`), symmetrized SSSR (`symmetrizedSssr`: every
  ring that isn't a sum of smaller ones, so cubane has 6), ring
  bonds/atoms, ring count.
- **Substructure search**: SMARTS parsing (`parseSmarts`: atom primitives
  `* a A # D H h R r v X x z Z + - @ @@`, RDKit's ranges such as
  `R{0-2}`, isotopes, element symbols, recursive `$(...)`, the `! & , ;` operators, bond primitives `- = # $ : ~ @ / \`)
  and backtracking subgraph matching (`substructMatches`,
  `substructMatch`, `hasSubstructMatch`), with RDKit's semantics: matches
  are uniquified by atom set by default and found in RDKit's order (so
  `substructMatch` gives RDKit's `GetSubstructMatch`), and `useChirality`
  also checks tetrahedral and cis/trans stereo. A molecule can be used as
  the query (`toQuery`), matching elements, aromaticity, charges and bond
  orders.
- **Stereochemistry**: tetrahedral centres (`@`/`@@`, including sulfoxides,
  phosphines and bridgehead/aziridine N) and double-bond E/Z, stored as
  cis/trans on the double bond rather than as `/` `\` marks. Parsing removes
  stereo that isn't real (e.g. `CC[C@@](C)(O)CC`), keeping ring cis/trans
  (1,4-disubstituted cyclohexanes) and pseudoasymmetric centres.
- **Canonical ranking** by iterative partition refinement + tie-breaking,
  with stereo labels as invariants, so canonical SMILES is unique for
  stereoisomers too: meso compounds, ring cis/trans and equivalent `/` `\`
  spellings all give one string.
- **Molfiles and SD files**: V2000 and V3000 reading (`parseMolBlock`)
  and writing (`toMolBlock`; V3000 on request or above 999 atoms/bonds),
  with charges, isotopes, atom maps, radicals and explicit valences.
  Stereo is read from 3D coordinates, 2D wedge/hash bonds (and "either"
  marks), or atom parities when there are no coordinates; coordinates are
  kept on the molecule (`coords`) and written back, with wedges chosen for
  each chiral atom in 2D. SD files are read record by record from a string,
  stream or file (`sdfRecords`, `readSdf`), keeping names and data items;
  unreadable records are reported rather than stopping the read.
- **CIP labels**: `cipLabels` gives R/S for stereocentres (r/s when
  pseudoasymmetric) and E/Z for stereo double bonds by the full CIP
  sequence rules (1a to 6, after Hanson et al. 2018, ported from RDKit's
  `CIPLabeler`), with the same labels as RDKit's
  `rdCIPLabeler.AssignCIPLabels`. `legacyCipLabels` gives exactly the
  labels of RDKit's default (legacy) stereo perception (`_CIPCode`,
  `STEREOE`/`STEREOZ`): an approximate, Morgan-style CIP ranking that
  RDKit's chiral fingerprints rely on. The two differ on about 3% of
  labels, e.g. sulfoxides and pseudoasymmetric centres.
- **Clean-up** (as RDKit's `rdMolStandardize`): split into fragments
  (`fragments`, `fragmentAtoms`), keep the largest (`largestFragment`,
  optionally preferring organic fragments), remove RDKit's default salts
  and solvents (`removeFragments`, or your own SMARTS list), neutralise
  charges (`uncharge`, RDKit's `Uncharger`: acids protonated and amines
  deprotonated, but zwitterions with a quaternary N and charge-separated
  groups such as nitro kept), and drop isotopes or stereo
  (`removeIsotopes`, `removeStereo`). RDKit's `Cleanup` (`cleanup`) and
  its steps: breaking bonds to metals (`disconnectMetals`), its
  normalization rules for charge-separated and other groups (`normalize`,
  e.g. sulfoxides to `[S+][O-]`, or your own rules as reaction SMARTS),
  and moving charges to the most acidic groups (`reionize`); with the
  parents built on it (`fragmentParent`, `chargeParent`, `isotopeParent`,
  `stereoParent`) and `standardizeSmiles`.
- **Reaction SMARTS transforms** (`parseTransform`, `applyTransform`):
  single-reactant rules applied in place at the first match, as RDKit's
  `RunReactantInPlace`.
- **Tautomers** (as RDKit's `TautomerEnumerator`): `enumerateTautomers`
  applies RDKit's 37 tautomer rules (keto/enol, imine/enamine, aromatic
  heteroatom H shifts, nitroso/oxime, ...) until no new tautomer appears,
  removing stereo from the atoms and bonds that take part;
  `tautomerScore` is RDKit's score; `canonicalTautomer` picks the
  best-scoring tautomer; `tautomerParent` and `superParent` are RDKit's
  `TautomerParent` and `SuperParent`.
- **Murcko scaffolds** (`murckoScaffold`, as RDKit's `GetScaffoldForMol`):
  rings, linkers and the atoms double-bonded to them; with
  `generic = true`, all carbon and single bonds (`MakeScaffoldGeneric`).
- **Explicit hydrogens**: the SMILES and molfile readers turn plain
  hydrogen atoms into H counts, as RDKit does (`removeHs = false` keeps
  them), so `[H]C` reads as `C`. Hydrogens that carry information stay:
  isotopes, charged or mapped H, H bonded to H, a dummy or several atoms,
  and an H needed for double-bond cis/trans or for a three-coordinate
  stereocentre. `removeHs` and `addHs` convert either way, keeping stereo;
  with coordinates, `addHs` places the new atoms (in the plane for 2D,
  roughly tetrahedral in 3D).
- **Valence model**: implicit hydrogens, charge-aware allowed valences,
  over-valence detection (`ValenceError`, disable with `sanitize = false`).
- **Descriptors**: Hill formula, average MW, monoisotopic mass (exact
  masses for 3,111 isotope labels), atom/heavy atom/bond/ring counts, and
  RDKit's physicochemical descriptors with the same values: Crippen logP
  and molar refractivity (`crippenLogP`, `crippenMR`, with per-atom types
  and contributions), TPSA, Labute ASA, H-bond donors and acceptors
  (RDKit's and Lipinski's), heteroatoms, rotatable bonds (strict or not),
  ring counts by kind (`ringCounts`: aromatic, saturated, heterocycles,
  ...), fraction sp3 carbon, rule-of-five violations and QED drug-likeness
  (`qed`, `qedProperties`, all three weightings).
- **Repeated matching**: `prepare` computes what SMARTS primitives look at
  (H counts, rings, valences) once, for matching many patterns against one
  molecule; `matchesAt` tests which atoms a pattern can start on (atom
  typing).
- **Fingerprints**: Morgan circular fingerprints (`morganFingerprint`,
  folded to a bit vector; `morganCounts`, unfolded counts;
  `morganEnvironments`, which atom and radius gave each ID), ECFP-style or
  FCFP-style (`useFeatures`), with the same IDs and bits as RDKit's Morgan
  generator. Atom-pair and topological-torsion fingerprints
  (`atomPairFingerprint`, `topologicalTorsionFingerprint`, with RDKit's
  count simulation by default; `atomPairCounts`,
  `topologicalTorsionCounts`, unhashed codes or folded counts), RDKit's
  path fingerprint (`rdkitFingerprint`, `rdkitCounts`: branched or linear
  paths, with or without H and bond orders), RDKit's layered fingerprint
  (`layeredFingerprint`, any of its six layers), the pattern fingerprint
  for substructure screening (`patternFingerprint`, optionally with
  tautomer-insensitive bits), MACCS keys (`maccsKeys`) and 2D
  pharmacophore fingerprints (`pharmacophoreFingerprint`,
  `pharmacophoreCounts`: RDKit's `Pharm2D`, with the Gobbi pharmacophores,
  `gobbiFingerprint`, or your own features and distance bins), all with
  RDKit's IDs and bits; the pi electron counts atom pairs use
  (`numPiElectrons`, with RDKit's hybridization) and radical electrons
  (`numRadicalElectrons`). Similarity: Tanimoto, Dice, cosine and Tversky
  on bit vectors, Tanimoto and Dice on counts, and `bulkTanimoto`. With
  `includeChirality`, R/S and E/Z are hashed in as RDKit does. As in
  RDKit, Morgan, atom-pair, torsion, path and layered fingerprints can be
  limited to features from some atoms (`fromAtoms`), and all but Morgan
  and layered can leave atoms out (`ignoreAtoms`). RDKit's other generator
  options are there too: custom atom and bond invariants
  (`atomInvariants`, `bondInvariants`), count simulation with any bounds
  (`countSimulation`, `countBounds`, also for Morgan and path
  fingerprints), Morgan's `onlyNonzeroInvariants` and
  `includeRedundantEnvironments`, feature invariants from your own
  patterns, and 3D atom pairs (`use2D = false`, distances from the
  coordinates). `BitVect`
  also converts to and from bit strings. Safe to call from threads
  (`gcsafe`).
- **2D layout** (`compute2DCoords`, `with2DCoords`): regular rings
  (fused, spiro and bridged ring systems built ring by ring, cages relaxed
  by stress majorization), 120° zig-zag chains, linear triple bonds and
  allenes, double-bond cis/trans as stored (including in macrocycles, laid
  out as a turning walk), and a clean-up that flips and turns branches to
  remove overlaps. The drawing depends only on the molecule, not its atom
  order. Molfiles and SD files written from SMILES are laid out, so their
  stereo is in the drawing (wedges and double-bond geometry).
- **SVG drawing** (`toSvg`, `toSvgGrid`): Kekulé bonds with double bonds
  inside rings, wedge and hash bonds, crossed double bonds where cis/trans
  is unknown, labels with hydrogens, charges, isotopes and atom maps,
  element colours, highlighted atoms and bonds (e.g. a substructure match,
  `bondsBetween`), CIP labels beside stereocentres and double bonds
  (`DrawOptions(stereoLabels: true)`), and grids of molecules with
  legends. Plain SVG 1.1.
- **Graph API**: build molecules with `addAtom`/`addBond`, `renumberAtoms`
  (stereo-preserving), connected components.

## Modules

| module | contents |
|---|---|
| `chem/mol` | `Mol`, `Atom`, `Bond` types and graph operations |
| `chem/elements` | periodic table: symbols, masses, default valences |
| `chem/isotopes` | exact isotope masses (generated by `tools/gen_isotopes.py`) |
| `chem/valence` | implicit H, valence validation |
| `chem/rings` | SSSR, ring-bond detection, components, ring count |
| `chem/aromaticity` | Kekulization, aromaticity perception |
| `chem/canon` | canonical atom ranks, symmetry classes |
| `chem/stereo` | stereo perception (`assignStereo`) |
| `chem/ciplabels`, `chem/cip`, `chem/legacycip` | `CipLabel`; CIP labels by the full rules, and by RDKit's legacy ranking |
| `chem/standardize` | fragments, largest fragment, salt removal, uncharging, isotope and stereo removal |
| `chem/molstandardize` | normalization, reionization, metal disconnection, `cleanup`, parents |
| `chem/reactions` | reaction SMARTS transforms applied in place |
| `chem/tautomers` | tautomer enumeration, canonical tautomer, tautomer and super parents |
| `chem/scaffolds` | Murcko scaffolds |
| `chem/sanitization` | `sanitize`: kekulize, valence check, aromaticity, stereo |
| `chem/query` | `Query` (atom/bond expression graphs), `toQuery` |
| `chem/smarts` | SMARTS parser |
| `chem/substruct` | substructure matching, `PreparedMol` |
| `chem/molfile`, `chem/sdf` | molfile and SD file I/O |
| `chem/geometry` | stereo from coordinates, wedges and atom parities, H placement |
| `chem/hydrogens` | `removeHs`, `addHs` |
| `chem/smiles/parser`, `chem/smiles/writer` | SMILES I/O |
| `chem/selfies` | SELFIES I/O |
| `chem/descriptors` | formula, masses, counts, Crippen, TPSA, Labute ASA, Lipinski |
| `chem/qed` | QED drug-likeness |
| `chem/rdkitdata` | RDKit's atomic weights, radii, valences, Crippen types (generated by `tools/gen_rdkit_data.py`) |
| `chem/fingerprints` | Morgan fingerprints, atom invariants |
| `chem/atompairs` | atom-pair and topological-torsion fingerprints |
| `chem/pathfingerprints` | RDKit path and layered fingerprints |
| `chem/patternfingerprint` | RDKit pattern fingerprint |
| `chem/maccs` | MACCS keys |
| `chem/pharmacophores` | 2D pharmacophore fingerprints (Gobbi and your own) |
| `chem/electrons` | pi and radical electron counts |
| `chem/bitvect` | `BitVect`, similarity measures |
| `chem/depict` | 2D layout |
| `chem/svg` | SVG drawing |

## Testing

```sh
nimble test                                 # unit tests
uv run tools/rdkit_crosscheck.py            # compare against RDKit
uv run tools/rdkit_smarts_check.py          # substructure search against RDKit
uv run tools/rdkit_molfile_check.py         # molfile / SD file I/O against RDKit
uv run tools/rdkit_fingerprint_check.py     # fingerprints against RDKit
uv run tools/rdkit_cip_check.py             # CIP labels against RDKit
uv run tools/rdkit_standardize_check.py     # clean-up, cleanup parents, scaffolds
uv run tools/rdkit_tautomer_check.py        # tautomers, tautomer and super parents
uv run tools/rdkit_selfies_check.py         # SELFIES against the selfies package
uv run tools/rdkit_descriptor_check.py      # descriptors against RDKit
uv run tools/rdkit_depict_check.py          # 2D layouts (--sheet FILE.html to compare by eye)
```

Each check takes an optional SMILES file (default: RDKit's bundled 5K NCI
set) and `--jobs N` (default: all CPUs). They run our example programs in
batches and RDKit's side in a process pool, sharing helpers in
`tools/checklib.py`. The standardize and tautomer checks cache RDKit's
results in `~/.cache/nim-chem-checks`, keyed by the inputs and the RDKit
version (`--no-cache` recomputes them). Timings they print are summed over
processes, so compare speeds with `--jobs 1`. Each process's memory is
capped (three quarters of the machine's, shared between `--jobs`
processes), so a runaway one fails with `MemoryError` rather than
exhausting the machine.

On RDKit's bundled 5K NCI set (4,991 molecules RDKit can read, written in
Kekulé form): all formulas, exact masses and aromatic atom and bond counts agree,
every canonical SMILES round-trips to the same structure in RDKit, and
canonical output is the same for randomised aromatic and Kekulé input
SMILES. One molecule (a Mg chelate) is rejected by our valence check.

The script also checks ~4,500 stereoisomers that RDKit enumerates from
the NCI molecules with potential stereo. Canonical output is the same for
every randomised input; stereo counts and round trips match RDKit, except
for 12 cage-aminal isomers (see limitations).

The SMARTS check runs the 1,103 SMARTS patterns bundled with RDKit (Crippen
atom types, fragment descriptors, R. Lewis' filters, WEHI PAINS) against
the same 4,991 molecules: all parse, and of the 5.5 million
(molecule, pattern) pairs, 4 give different matches, all from the
molecule rather than the pattern: RDKit charge-separates perchloric acid
when reading it, and treats ferrocene's bonds to Fe differently. Matching
with `useChirality` agrees on 160,808 (stereoisomer, query) pairs apart
from the 12 cage aminals. The whole SMARTS run takes about as long as
RDKit's (roughly 4 s per 1,000 molecules for all 1,103 patterns).

The molfile check has RDKit write the NCI molecules and the stereoisomers
as SD files (V2000 and V3000 with 2D coordinates, and V2000 with 3D
coordinates for a sample of 563 embedded stereoisomers), with names and
multi-line data items. Our reading agrees with RDKit's on every molecule
except the two whose bonds we don't support (a ferrocene drawn with dative
bonds, and the Mg chelate), the 12 cage aminals, 4 skewed cage drawings and
one pseudoasymmetric phosphorus in 3D; names and data items all survive;
and every file we rewrite reads back in RDKit as the same structure as our
reading, with or without hydrogens added. The 3D files are also read with
all their H atoms, with the same results. SD files we write from SMILES
read back in RDKit with the same constitution, and in our reader with the
same stereo apart from double-bond E/Z. SMILES written after `addHs` read
back in RDKit as the input (apart from the cage aminals).

The fingerprint check compares, for the NCI molecules, the stereoisomers
and 4,382 edge cases (every isotope RDKit knows and some it doesn't,
labelled dummy atoms, molecules with over 1,000 atoms matching a feature
pattern, every element double-bonded to carbon, hypervalent and
three-coordinate S, P, Cl and Se, radicals, small rings), the Morgan
starting atom invariants (connectivity and feature), unfolded count
fingerprints at radius 0 to 3 (ECFP- and FCFP-style) and folded 2048- and
1024-bit fingerprints, without and with chirality; pi electron counts;
MACCS keys; atom-pair and topological-torsion fingerprints (unhashed and
folded counts, bits with and without count simulation, without and with
chirality); RDKit path fingerprints (counts and bits, by default and
with shorter, linear, H-free and bond-order-free paths); layered
fingerprints (all layers, the substructure layers, each ring and
aromaticity layer alone, shorter paths); and pattern fingerprints (2048
and 1024 bits, with and without tautomer bits); and Morgan, atom-pair,
torsion, path and layered fingerprints with random `fromAtoms` and
`ignoreAtoms` for each NCI molecule and stereoisomer; custom atom and
bond invariants, other count bounds and Morgan's other options; and 2D
pharmacophores (Gobbi's and a custom set of features and bins, bits and
counts, for the NCI molecules and stereoisomers): all are
identical to RDKit's, as are Tanimoto, Dice, cosine and Tversky
similarities of 20,000 random pairs. 3D atom pairs agree for 597 of 598
NCI molecules RDKit embeds; for the other, a five-coordinate phosphorus,
RDKit keeps an H atom for its trigonal-bipyramidal stereo, which we don't
read.
Fingerprints are faster than RDKit's (ECFP4 for the NCI set: 58 vs 116 ms;
FCFP4: 390 vs 763 ms; atom pairs 87 vs 252 ms; torsions 45 vs 326 ms;
RDKit paths 2.9 vs 3.6 s; layered 3.7 vs 3.8 s; pattern 0.6 vs 0.8 s;
MACCS 1.8 vs 3.1 s), and so is similarity: Tanimoto on all 25 million
NCI pairs takes 2.3 s (RDKit 3.4 s), or 1.0 s when built with
`--passC:-mpopcnt` (or `-march=native`) so bit counting uses the CPU
instruction.

The CIP check reads the stereoisomers as RDKit's canonical SMILES and two
randomised SMILES each (13,488 inputs): `legacyCipLabels` gives exactly
RDKit's default labels on every one (33,432 R/S and E/Z labels), and
`cipLabels` exactly `rdCIPLabeler`'s (33,912 labels, including r/s and
seqtrans) apart from the cage aminals, which have no N stereo here (see
limitations). Labelling the 4,496 stereoisomers takes 0.58 s
(`rdCIPLabeler` 0.71 s), or 0.15 s for the legacy labels.

The clean-up check runs every clean-up function, `cleanup` and the
parents, and both scaffolds on the NCI molecules, the same mixed with
common counter-ions and solvents and with each other, charged forms (acids
deprotonated and amines protonated, alone and with counter-ions, plus
zwitterions and other salts), molecules with one acidic group ionised (any
of the reionizer's, often not the most acidic; some with a lone Na, K,
Li, Mg, Ca or Cl atom), molecules with a metal bonded in place of an H,
hand-picked charge-separated forms for the normalization rules, isotope
labelled molecules and stereoisomers, each as RDKit's canonical SMILES and
one randomised SMILES (73,840 inputs). The results are exactly RDKit's
(`LargestFragmentChooser`, `FragmentRemover`, `Uncharger`,
`NormalizeInPlace`, `ReionizeInPlace`, `MetalDisconnector`, `Cleanup`,
`FragmentParent`, `ChargeParent`, `IsotopeParent` and `StereoParent` with
and without clean-up, `GetScaffoldForMol`, `MakeScaffoldGeneric`) apart
from the cage aminals (12 inputs) and the generic scaffolds of 24 inputs
with a two-coordinate `[I]` (see limitations). Reaching that meant reading
SMILES and SMARTS with RDKit's bond order (ring-closure bonds last, by
ring number) and matching substructures in RDKit's VF2 order, so the
first match of a pattern is RDKit's: it is on 169,694 (molecule, pattern)
pairs. For the 4,990 NCI molecules, `cleanup` takes 1.9 s and
`chargeParent` 4.7 s (RDKit about 5.3 s and 10 s); the eight functions
without clean-up take 4.1 s in all, including reading and writing SMILES,
where RDKit takes about 2 s for each.

The tautomer check runs RDKit's `TautomerEnumerator` (`Enumerate`,
`Canonicalize`), `TautomerParent` and `SuperParent` on the NCI molecules,
1,500 of their stereoisomers and some hand-picked tautomeric molecules,
each as RDKit's canonical SMILES and one randomised SMILES (12,814
inputs; 4 we can't read: two ferrocenes with dative bonds and the Mg
chelate). The canonical tautomer is RDKit's for 12,759, and for 24 more
it is another tautomer with the same score (a tie RDKit breaks by its own
SMILES); 27 differ otherwise. The tautomer sets are the same for 12,660;
for 64 RDKit stops at its limit of 1,000 rule applications (e.g. folates
and polyacetylated sugars) and finds a different partial set, and 86
differ through the Kekulé structure the rules are matched against (see
limitations). The tautomer parent is RDKit's for 12,759 and the super
parent for 12,784. Speed is similar: for the NCI set, enumeration takes
33 s (RDKit 31 s) and canonicalisation 31 s (31 s). The check runs on all
CPUs and caches RDKit's results, so a re-run takes about 2 minutes
(`--sample N` checks a random subset).

The SELFIES check compares with the reference `selfies` package (2.2) on
the NCI molecules and stereoisomers: translating RDKit's Kekulé SMILES
gives exactly the reference encoder's SELFIES, and decoding the
reference's SELFIES exactly its SMILES; our canonical SELFIES, decoded by
the reference, is the same molecule (apart from the 12 cage aminals), and
the same for randomised input. On 40,000 random symbol strings (under all
three constraint presets, with stereo, charged, isotope and other bracket
symbols) decoding gives exactly the reference's SMILES. Read as molecules,
strings of robust-alphabet symbols agree with RDKit on all but 4 of 10,000
(charged four-membered rings such as `[O-]P1[C+]=[P-][N-]1`, which we
perceive as aromatic and RDKit does not); with other symbols the two
valence models disagree on some decoded strings (RDKit accepts Na with
several bonds; we accept five-bonded N).

The descriptor check compares every descriptor above with RDKit's
(`rdMolDescriptors`, `QED`) on the NCI molecules, as read and with
hydrogens added as atoms: all agree on every molecule (to 1e-6, in practice
to rounding) apart from two. RDKit charge-separates perchloric acid when
reading it (changing logP, MR, TPSA, Labute ASA, acceptors and QED), and
the ferrocene's ring set differs. RDKit's own Python versions of some of
these differ from its C++ ones (Crippen's H types, the acceptor pattern,
Labute's hydrogen term); ours follow the C++ ones, which the
`rdMolDescriptors` and `Descriptors` functions use. Speed is similar or
better: for the NCI set Crippen logP takes 0.5 s (RDKit 1.4 s), TPSA 6 ms
(63 ms) and QED 3.9 s (6.4 s).

The layout check writes the NCI molecules and stereoisomers from SMILES as
SD files and has RDKit read them back: every NCI molecule reads as the same
structure, and all but 20 of the 3,302 stereoisomers with the same stereo
(the 12 cage aminals; 4 bicyclo[2.2.2]octane bridgeheads, which our reader
gets right and RDKit reads differently; 4 ring double bonds in bridged
ring systems, see limitations). Measured the same way as RDKit's own
layouts, ours have more even bonds (relative spread of bond lengths 0.08%
vs 0.34%), fewer molecules with clashing atoms (2 vs 40 of 4,989) and about
as many with crossing bonds (72 vs 78; for the stereoisomers, many of them
cages, 189 vs 136). Layout of the NCI set takes 0.8 s (RDKit 0.7 s);
drawing the laid-out molecules as SVG 0.4 s (RDKit 3.2 s).

## Known limitations

- **2D layout**: cages and other bridged systems are drawn as projections
  and can have crossing bonds; a stereo double bond inside a ring of 8 or
  more atoms is drawn right when that ring is a ring system of its own
  (macrocycles), but not always when it is fused or bridged with others.
  Large molecules (over 250 atoms in a fragment) skip the overlap
  clean-up. Label widths in SVG are estimated (no font metrics), and
  labels are placed left or right of the atom only.
- **Aromaticity model**: follows RDKit's default model on everything
  tested, but is an independent implementation. Fused ring combinations are
  only considered up to 6 rings at a time, and neutral boron is never
  aromatic (as in RDKit). As in RDKit, a ring carbon with an exocyclic
  double bond to carbon gives the ring one electron, so
  p-quinodimethane (`C=c1ccc(=C)cc1`) is aromatic. With `sanitize = false` no kekulization or
  perception happens, and aromatic flags are kept exactly as written.
- **SELFIES**: the reference package's attribution maps and its custom
  constraint dictionaries are not supported (the three presets are).
  `smilesToSelfies` matches the reference exactly for Kekulé SMILES; an
  aromatic SMILES is kekulized by our writer first, keeping the atom order
  but not bracket spellings it doesn't need (`[nH]` in a ring becomes
  `[N]`, where the reference writes `[NH1]`: the same molecule).
  Molecules SELFIES can't represent raise `SelfiesError` when encoding:
  wildcard atoms, quadruple bonds, atoms with more bonds than the
  constraints allow (e.g. hypervalent iodine under the default ones; pass
  `strict = false` or another preset), and rings or branches longer than
  4,095 symbols.
- **Fingerprints**: no Avalon fingerprints (RDKit's come from the
  separate AvalonTools C library) or MHFP (its shingles are RDKit's own
  canonical SMILES strings, which ours are not), and of RDKit's 3D
  fingerprints only atom pairs (not 3D pharmacophores). `fromAtoms` and
  `ignoreAtoms` follow RDKit's generators, quirks included: Morgan has no
  `ignoreAtoms` (RDKit's generator ignores it), and a path-fingerprint
  subgraph at two of the `fromAtoms` counts twice. Likewise Morgan has no
  `includeRingMembership`, which RDKit's Python `GetMorganGenerator`
  accepts but ignores; `connectivityInvariants(m, includeRingMembership =
  false)` passed as `atomInvariants` gives `GetMorganAtomInvGen(False)`.
  Feature invariants from your own patterns follow RDKit's C++ code (a
  bit on every atom of each match): its Python
  `GetMorganFeatureAtomInvGen(patterns)` ignores the patterns. 2D
  pharmacophore features are given as (family, SMARTS) pairs, not RDKit
  feature definition (`.fdef`) files, and only with shortest-path
  topological distances (RDKit's defaults). Pattern and layered fingerprints are for molecules, not SMARTS
  queries (RDKit leaves out the bits of query atoms and bonds); the
  layered fingerprint has no `branchedPaths = False`, where RDKit hashes
  atom paths as bond paths. Chiral fingerprints use RDKit's legacy CIP labels, so they match
  RDKit under its default (legacy) stereo perception, not with
  `SetUseLegacyStereoPerception(False)`. As in RDKit, folding the
  atom-pair hash to 512 slots (2048 bits with count simulation) usually
  loses R/S, so enantiomers get the same chiral atom-pair bits.
  `numPiElectrons` assumes, without checking, that the bonds of an atom
  RDKit would call conjugation-capable with four electron domains are
  conjugated (none such turned up in the checks).
- **CIP labels**: the legacy labels are RDKit's approximation, not the
  full CIP rules: some centres (e.g. sulfoxides) get the opposite label,
  and pseudoasymmetric centres (r/s) none. The exact labels follow
  RDKit's reading of lone pairs on three-coordinate centres (after the
  neighbours), and RDKit's labeller rather than the CIP validation suite
  itself, which hasn't been run here; digraphs over 100,000 nodes are
  given up (no label).
- **Tautomers**: RDKit breaks ties between equally scored tautomers by
  its own canonical SMILES, which we can't reproduce, so we use ours: for
  e.g. an unsymmetrical benzimidazole the two N-H forms score the same and
  the canonical tautomer can be the other one. The rules are matched
  against a Kekulé structure, which RDKit chooses by its canonical atom
  ranks; we port its kekulization but use our ranks, so in a few fused or
  macrocyclic systems the double bonds, and so the tautomers reached,
  differ. When RDKit stops at its limits (1,000 tautomers or rule
  applications, e.g. for porphyrins) its result depends on the order it
  visits tautomers (by its SMILES); ours visits them in the order found.
  Custom scoring functions and RDKit's callbacks aren't supported.
- **Clean-up scope**: `normalize` follows RDKit's
  `normalizeInPlace` (what `Cleanup` uses), not the Python
  `Normalizer().normalize`, which applies each rule to every fragment and
  picks among products by RDKit's SMILES. Reaction transforms support only
  one reactant and one product, with every product atom mapped. As in
  RDKit, the normalization rules and the reionizer change the first
  match, and `uncharge` neutralises cations in atom order, so where these
  could act on inequivalent places the result can depend on atom order
  (it is RDKit's for the same atom order). `uncharge` chooses which
  anions to protonate by our canonical ranks where RDKit uses its own (no
  difference was found in the check). The largest-fragment tie-break
  compares our canonical SMILES, not RDKit's.
  There are no radicals, so where RDKit's generic scaffold keeps a
  radical from a bracket atom such as `[I]` (`[CH]`), ours has the full
  H count, and metal disconnection doesn't do RDKit's radical bookkeeping
  (e.g. for ferrocene drawn with radical `[C]` atoms).
- **Stereo scope**: tetrahedral centres and double-bond cis/trans only; no
  allenes, atropisomers or `@SP`/`@TB`/`@OH`/`@AL` (these raise
  `SmilesError`). Double bonds in rings smaller than 8 carry no stereo.
- **Stereo choices that differ from RDKit**:
  - cage aminals (hexamethylenetetramine-type) lose their N tags, since the
    cage fixes every N (RDKit keeps them);
  - contradictory `/` `\` marks on one double bond raise `SmilesError`
    (RDKit warns and drops the stereo).
- **RDKit compatibility quirk**: for three-coordinate centres with a lone
  pair and only single bonds (amine N, phosphine P, sulfonium S+), RDKit
  reads `@`/`@@` inverted once per ring-closure digit on the atom. We do
  the same when reading and writing, so SMILES round-trip with RDKit, but
  other toolkits that follow OpenSMILES literally may read those few cases
  differently. Sulfoxides and four-coordinate centres are unaffected.
- **Molfiles without coordinates**: a molecule without coordinates is
  laid out before writing. With `layout = false`, or if the layout leaves
  no single bond to wedge for some chiral atom, it is written with zero
  coordinates instead: tetrahedral stereo goes into the atom parities
  (which this library and e.g. Open Babel read back, but RDKit ignores),
  and double-bond E/Z is lost. A molecule's own 2D coordinates are written
  as they are; if they leave no single bond free to wedge for some chiral
  atom, writing raises `ChemError`. Query features (query atoms such as `A`/`Q`/`L`,
  atom lists, query bond types such as "any") raise `MolfileError`;
  dative bonds (type 9), S-groups and other V3000 collections are not read.
  `toSdf` raises `ValueError` for data items SD files can't hold (a blank
  or `$$$$` line in a value, `<`/`>` in a name).
- **Stereo from 2D drawings** follows RDKit's reading on all but 4 of 3,302
  RDKit-drawn stereoisomers, all bridged cages drawn with overlapping
  bonds, where the plain bonds at a wedged centre lie on one side of it:
  we read the drawing as 3D geometry, RDKit by the order of the bonds
  around the centre. When writing, wedges both readings agree on are
  preferred, so other programs read our drawings as we do.
- **Hydrogens kept where RDKit removes them**: a mapped H (RDKit drops the
  map) and an H on a three-coordinate stereocentre such as `C[S@]([H])=O`
  (RDKit drops the stereo). `addHs` positions are not optimised and can
  clash with nearby atoms.
- **SMARTS scope**: no component-level grouping (`(C).(C)`), reaction
  SMARTS, `@?` or non-tetrahedral chirality. `/` `\` marks only give
  cis/trans to plain `=` query bonds, and `@`/`@@` is checked wherever it
  appears in an atom expression. `R` and `r` use `symmetrizedSssr`, which
  agrees with RDKit's ring counts on the NCI set; in a few cages RDKit's
  ring set is smaller (pentaprismane: RDKit finds only the 4-rings).
  Inside recursive SMARTS, a written H on the first atom (`[$([C@H](C)F)]`)
  is read as it is elsewhere, first in the neighbour order; RDKit reads it
  second there (but first outside `$()`), so such patterns give the
  opposite stereo match to RDKit's.
- **Canonical ties under stereo** are resolved by choosing, at each
  tie-break, the option with the smallest stereo labels; when several
  options tie, each is completed and the smallest full encoding wins. This
  search is capped at 5,000 tie-break trials per molecule, after which the
  first option is taken, so a pathologically symmetric molecule carrying
  many unresolved stereo centres could still depend on atom order.
- **Canonicalisation is slow for very large molecules**: refinement is
  roughly quadratic on long chains (about 3 s for a 4,000-atom chain).
  Non-canonical output (`toSmiles(canonical = false)`) stays fast.
- Average atomic weights are current IUPAC values; RDKit uses some older ones
  (e.g. S 32.067), so MWs can differ by ~0.01 per such atom.
- Exact mass is not corrected for electron mass on charged species (RDKit's
  is; the cross-check script allows for this).
- Valences follow simple default lists, so some valid structures are
  rejected, e.g. Mg with four bonds in chelate complexes.
