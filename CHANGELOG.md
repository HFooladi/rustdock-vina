# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.5.0] - 2026-12-03

### Added
- Zenodo archiving and citation metadata (`.zenodo.json`, `CITATION.cff`):
  each GitHub release now gets a DOI, and GitHub offers "Cite this
  repository".
- `VALIDATION.md`: what has been checked about rustdock and how -- scoring
  exactness, five-seed docking parity, DUDE-Z screening, reproducibility,
  input handling, the deliberate deviations from Vina, and what is *not*
  validated. Reproduction commands included.
- The parity harness records which build produced a run
  (`provenance.json`, printed in each report), because the per-complex rows
  belong to one build: #27's intra-pair fix shifts search trajectories, so
  the same complex and seed can give a different pose after it.

### Fixed
- The benchmark reports left the nine complexes neither engine can read
  (receptors containing `As`, `B`, `Mo` or `Xe`) in the denominators while
  only rustdock reported results for them, by typing those atoms as carbon.
  Six of rustdock's published top-1 successes came from such complexes. They
  are now excluded from every number and named in each report
  (`foreign_atom_types` in `parity.py` finds them from the input, not from a
  run), and all four single-seed tables plus the README have been
  regenerated: CASF-2016 top-1 reads 154/280 Vina vs 147/280 rustdock where
  it read 154/285 vs 150/285. The five-seed paired statistics, which are the
  headline claim, were already computed over complexes both engines docked
  and are unchanged.

### Fixed
- A malformed PDBQT is now refused instead of docked. rustdock used to read a
  PDBQT record by record and ignore anything it did not recognise, so a file
  that no program should accept still produced poses and an exit status of
  zero: an **empty ligand file** docked to nine poses at 0.000 kcal/mol, and a
  ligand missing its `ENDROOT`, missing an `ENDBRANCH`, carrying no torsion
  tree at all, or holding no atoms docked as if nothing were wrong. Both
  parsers now read a PDBQT as the grammar AutoDock Vina 1.2.7 reads
  (`parse_pdbqt.cpp`): a ligand needs one `ROOT`...`ENDROOT` block, balanced
  `BRANCH`/`ENDBRANCH` records, a `TORSDOF` line and at least one atom, and a
  record that is unknown or in the wrong place is an error naming the line.
  The messages follow Vina's, with the line number added.
- An atom type rustdock does not know is an error, as in Vina, rather than a
  silent fallback to carbon's radii. rustdock also matched type names
  case-insensitively, so `CL`, `CA` and `ZN` were accepted where Vina
  (`string_to_ad_type`) insists on `Cl`, `Ca` and `Zn`; matching exactly is
  what keeps sodium (`Na`) apart from acceptor nitrogen (`NA`). Of the 713
  CASF-2016 and PoseBusters complexes, the nine whose receptors contain `As`,
  `B`, `Mo` or `Xe` are now refused -- exactly the nine Vina refuses -- and
  the other 704 score unchanged.
- `Se` is read as sulfur, Vina's one type alias (`atom_equivalence_data`).
  Selenium occurs in real structures (selenomethionine) and was being typed
  as an unknown atom with carbon's radii.
- A search box too large to grid is refused with a message naming the memory
  it would need, instead of aborting the process. `--size 2000,2000,2000`
  asked for 1.2 TB per atom class, and a failed allocation in Rust aborts
  rather than returning an error, so rustdock died with
  `memory allocation of 1214767763000 bytes failed` and dumped core. The cell
  counts are now computed in `f64` and checked against a memory budget (a
  quarter of what the system reports available, between 256 MiB and 8 GiB)
  before anything is allocated; `Grid::new` also checks the point count for
  overflow, which would have allocated a grid smaller than its own indices.
- A box with a side of zero or less, or a non-finite side or centre, is an
  error, as in Vina (`Grid box dimensions must be greater than 0 Angstrom`).
  `--size 0,0,0` used to build a one-point grid and report a pose.
- A search space over 27000 Angstrom^3 is warned about, as Vina warns.
- A PDBQT carrying a non-ASCII byte no longer takes the process down. The
  atom record is a fixed-column format, so each field is a byte range, and
  slicing a `str` by byte range panics when the range cuts a multibyte
  character in half -- `ATOM  1234é` aborted with
  `end byte index 11 is not a char boundary` and dumped core. Each field is
  now taken with `str::get`, and a range that does not land on a character
  boundary is an ordinary parse error naming the field.

### Added
- `parse_receptor_pdbqt`, the rigid receptor's own grammar, as Vina's
  `parse_pdbqt_rigid`: a flat list of atoms where `TER`, `END...` and
  `REMARK` are ignored and a torsion tree is an error. Passing a receptor and
  a ligand the wrong way round is now caught instead of silently docked.
- The atom types `Si`, `At` and `W` (Vina's hydrated-ligand placeholder),
  which Vina accepts and rustdock used to reject.
- A warning when no receptor atom lies within 8 Angstrom of the search box,
  which catches a `--center` given in the wrong frame of reference: every
  pose then scores about zero. It stays a warning, since docking into empty
  space is a legitimate control.
- `tests/parser_robustness.rs`: property tests (proptest, on stable, run by
  every `cargo test`) asserting that the parsers answer rather than crash on
  arbitrary bytes, arbitrary text, PDBQT keywords in a random order, an atom
  record truncated at every length, and a multibyte character at every byte
  offset of a record. Reverting the fix above makes two of them fail.
- CI runs the test suite on macOS and Windows as well as Linux, the three
  platforms the release builds binaries for. Its first Windows run found
  that Git was rewriting the line endings of the `.pdbqt` fixtures on
  checkout, which breaks the byte-for-byte round-trip test; a `.gitattributes`
  now keeps molecular fixtures as committed. A test pins that a CRLF PDBQT
  parses to the same molecule as the LF one, since a Windows user's files
  will have CRLF.

### Changed
- **Breaking:** `AtomType::from_pdbqt_string(&str) -> AtomType` is replaced
  by `AtomType::parse(&str) -> Option<AtomType>`, which reports an unknown
  type rather than returning `AtomType::Unknown`.
- **Breaking:** `parse_pdbqt` now parses a *ligand* only. Use
  `parse_receptor_pdbqt` for the rigid receptor.

## [0.4.0] - 2026-11-23

### Added
- `rustdock dock --local_only` minimizes the ligand from where it stands and
  writes the one pose, as AutoDock Vina's `Vina::optimize`: BFGS on the
  precomputed grids with nothing capped, `(25 + movable atoms) / 3` steps,
  and a steepening out-of-box penalty over up to five rounds. The pose is
  written as a plain PDBQT, which Vina can read back -- it rejects a
  one-pose file carrying `MODEL` tags -- and the breakdown is printed in
  Vina's layout. On the crystal pose of a PoseBusters complex rustdock
  reaches -5.241 kcal/mol where Vina reaches -5.196, and Vina itself scores
  rustdock's pose at -5.241, so the minimizer finds the deeper minimum of
  the same function.
- `write_pose` writes one pose that way, beside `write_docking_results` for
  a docking run's modes. `MonteCarlo::local_optimize` is the library entry
  point, returning a `LocalPose`.
- `rustdock dock --score_only` scores the ligand where it stands and prints
  AutoDock Vina's ten-line breakdown, label for label, so a script that reads
  Vina's output keeps working. The search box may be left out, since nothing
  reads it. On a rigid receptor every line matches Vina 1.2.7 to 0.001
  kcal/mol. With `--flex`, Vina takes the unbound system's energy from its
  grids while reporting the bound internal energy exactly, so its affinity
  sits about 0.25 kcal/mol from this one and rustdock says so; every other
  line still matches. (`rustdock score` keeps its own layout.)
- `--autobox` takes the search box from the ligand's extent with Vina's 4 A
  of padding, as `Vina::grid_dimensions_from_ligand`. As in Vina it applies
  only to `--score_only` and `--local_only`.
- A configuration file written for AutoDock Vina 1.2.7 now runs unchanged.
  `--config` reads every `dock` option in Vina's spelling (`receptor`,
  `ligand`, `batch`, `flex`, `out`, `dir`, `scoring`, `exhaustiveness`,
  `num_modes`, `min_rmsd`, `energy_range`, `spacing`, `cpu`, `seed`,
  `score_only`, `local_only`, `autobox`), not
  just the search box, and the command line overrides it as Boost does. An
  unknown key, a key set twice, or an option rustdock does not implement is
  an error naming the line, rather than a silently different run.
- Vina's flag spellings as aliases: `--num_modes`, `--energy_range`,
  `--spacing`, and `--center_x/_y/_z`, `--size_x/_y/_z` for setting the
  search box one axis at a time.
- `--min_rmsd`, the minimum heavy-atom RMSD between output modes (Vina's
  default, 1 A, was previously fixed).
- A virtual-screening parity benchmark (`benchmark/screening/`): ten DUDE-Z
  targets with all their actives and decoys (41,108 compounds), docked by
  rustdock and AutoDock Vina 1.2.7 with two seeds. ROC AUC, BEDROC and
  enrichment factors match Vina's within its seed-to-seed noise.

### Fixed
- The ligand's reported internal energy counted pairs that cannot move.
  Vina scores an intramolecular pair only when its two atoms can change
  their distance (`mobility(i, j) == DISTANCE_VARIABLE` in `model.cpp`'s
  `initialize_pairs`), which excludes every pair inside one rigid body and
  any atom against the axis its body turns about. rustdock applied only the
  "more than three bonds apart" half of that rule, so `REMARK INTRA`,
  `REMARK UNBOUND` and `REMARK INTER + INTRA` were out by the constant
  those fixed pairs contribute -- 0.078 kcal/mol on a PoseBusters ligand.
  They now reproduce Vina's own values to within 0.0003
  (`ligand_internal_energy_matches_vina`). The affinity never included this
  constant, since it cancels against the unbound reference, so docking
  results are unaffected beyond floating-point noise.
- The `rmsd l.b.` and `rmsd u.b.` columns, in both the docking table and the
  `REMARK VINA RESULT` lines, held the same number: one plain RMSD over
  every atom, hydrogens included. They are now AutoDock Vina's two distinct
  measures, ported from `model.cpp`: the upper bound pairs heavy atoms by
  index, and the lower bound pairs each heavy atom with the nearest of the
  same element, taking the larger of the two directions, so a symmetric
  group that has rotated onto itself no longer counts as movement. On a
  nine-mode Vina docking the two bounds now reproduce every value Vina
  printed to within 0.0006 A, the precision of PDBQT coordinates
  (`rmsd_bounds_match_vina`).
- With `--flex`, the distances now cover the moving side chains as well as
  the ligand, as Vina's do.

### Changed
- `--receptor` may now come from the config file, so it is no longer
  required on the command line.
- Without `--out` or `--dir`, poses go to `<ligand>_out.pdbqt` beside the
  ligand, as in Vina, instead of the working directory.
- `--seed 0` draws a random seed and prints it, as in Vina; every run now
  logs its seed, so it can be reproduced.
- Several `--ligand` files with a single `--out` is now an error. rustdock
  docks each ligand on its own, so they would have overwritten each other.
- `Molecule` now carries the rigid bodies of its torsion tree (`body_of`,
  `body_axis`) and `Molecule::variable` answers whether two atoms can move
  relative to each other. The new public `ligand_internal_energy` gives a
  pose's internal energy, the quantity Vina's `--score_only` prints.
- **Breaking (library):** `DockingResult::rmsd` is replaced by `rmsd_lb` and
  `rmsd_ub`, the two measures Vina reports. The new public `rmsd_bounds`
  gives both for any two poses of a molecule, and `AtomType::element` gives
  the `Element` that the lower bound matches atoms by.

## [0.3.0] - 2026-11-01

### Added
- `rustdock score --flex` scores a pose with flexible side chains as AutoDock
  Vina 1.2.7 does: the ligand against the side chains, the side chains against
  the rigid receptor and against each other, with Vina's fixed atoms and pair
  rules. `io::parse_flex_pdbqt` reads Vina's flex residue files and
  `scoring::score_pose_with_flex` scores them.
- `rustdock dock --flex` docks with flexible side chains as Vina 1.2.7 does:
  the search turns their torsions with the ligand's (Vina's mutation,
  randomization and BFGS over all of them), scores every moving atom on the
  grid and every moving pair, and clusters modes on all moving heavy atoms.
  Each output model has the moved residues after the ligand.
  `MonteCarlo::target_with_flex` builds such a target, and
  `DockingResult::flex` holds a pose's side chains. On three parity fixtures
  docking reaches the same top pose as Vina, with top affinities within 0.03
  kcal/mol.
- `scoring::score_pose`, which scores a pose with any force field and returns
  the breakdown `rustdock score` prints.
- A parity regression suite (`tests/parity.rs`) that runs in CI. It checks
  rustdock's crystal-pose scores (Vina and Vinardo) and its rescoring of
  Vina's docked poses against AutoDock Vina 1.2.7 to within 0.02 kcal/mol, on
  20 PoseBusters complexes. It also checks that docking 5 of them still finds
  the crystal pose. `benchmark/parity/make_golden.py` regenerates the fixtures.
- The parity suite also scores 10 of its complexes with up to three flexible
  side chains each, prepared with Meeko, and checks every flex energy term
  against Vina 1.2.7's `--score_only --flex` to within 0.02 kcal/mol. It
  docks three of them with their side chains and checks the top affinity
  against Vina's (`flex_docking_matches_vina`).
- The parity harness docks with flexible side chains (`parity.py run
  --flex`): up to three residues next to the ligand, prepared with Meeko.
  On CASF-2016 (234 complexes Meeko could prepare, five seeds) rustdock's
  top-1 success is 44.4% against Vina's 44.0%, in 10.6 s against 15.6 s.
- The parity harness docks with several seeds (`--seeds`) and several
  complexes at once on pinned cores (`--jobs`), and reports success rates
  over seeds with a paired comparison. The README's parity tables now come
  from five seeds; the Vina-scoring reports are rerun since the bond-inference
  fix.

### Changed
- Reading a docking output with flexible side chains as a ligand stops at
  the first `BEGIN_RES`, so only the ligand is read.
- BRANCH records are matched to atoms by serial number, as Vina does, not by
  position in the file, and a BRANCH naming an atom that has not been read is
  an error instead of being skipped.

### Fixed
- During Monte Carlo the ligand-receptor energy is capped at 10 per atom, as
  in Vina 1.2.7, not 1.5. 1.5 is the default of Vina's `monte_carlo`, but
  `Vina::global_search` sets `hunt_cap` to `(10, 10, 10)` before docking
  (`vina.cpp`). The five-seed parity is rerun with the fix: rustdock's
  Vinardo edge over Vina (+2.2 and +1.8 points) is gone (+0.8 and −0.3), and
  with Vina scoring the paired differences are −1.1 and +0.3 points.

## [0.2.0] - 2026-10-19

### Changed
- The command-line binary is now `rustdock` instead of `vina`, so it can be
  installed next to AutoDock Vina. Release archives are named
  `rustdock-<version>-<platform>`.
- `--flex` is now an error instead of being parsed and ignored; flexible
  receptor residues are not implemented.
- The docking search is now a port of AutoDock Vina 1.2.7's
  (`optimization::vina_search`). On the 29-complex CASF-2016 pilot, top-1
  success rose from 11/29 to 15/29 (Vina: 16/29), any-mode success from
  16/29 to 26/29 (Vina: 24/29), and the median top-1 RMSD fell from 3.94 to
  1.34 A (Vina: 1.31), at 0.72x Vina's total wall time. As in Vina:
  - `exhaustiveness` independent Monte Carlo chains, each running
    `70 * 3 * (50 + atoms + 10 * dof) / 2` steps, instead of
    `num_modes * exhaustiveness` short runs;
  - each step mutates one thing (position, orientation, or one torsion set
    to a random angle) and is minimized by Vina's dense BFGS and line search
    for `(25 + atoms) / 3` steps before the Metropolis test at 1.2;
  - grids span exactly the search box, and atoms outside it are clamped and
    penalized; clashes are softened during the search (`hunt_cap`);
  - each chain keeps its distinct low minima; chains merge at 2 A, modes
    are deduplicated at `min_rmsd`, then refined and rescored on exact
    energies;
  - a mode's energy is its intermolecular energy plus its internal energy
    relative to the best mode's.
- Intramolecular pair energies are tabulated per pair of atom classes
  (as Vina's `precalculate`); they were 90% of each evaluation.
- `MonteCarloParams` now holds Vina's settings (`exhaustiveness`,
  `temperature`, `mutation_amplitude`, `hunt_cap`, `min_rmsd`,
  `local_steps`); the old per-move probabilities and step limits are gone.
  In `Optimizer::generate_poses`, `num_poses` is the number of modes and
  `max_steps` the Monte Carlo steps per chain (`0` for Vina's default).
- Monte Carlo now minimizes each proposal before the Metropolis test, matching
  Vina's basin-hopping; temperature raised to Vina's 1.2.
- Logging defaults to `info`, and `dock` prints a Vina-style results table.
- `--scoring ad4` warns that it is experimental and unvalidated.
- The local optimizer rotates about the entry pose's centroid rather than the
  current one, so rotation and torsion derivatives decouple.
- Affinity grids are built ~5x faster (1IEP: 169 ms to 31 ms; a 1-run dock
  0.5 s to 0.2 s). Pair energies come from radial tables per receptor/ligand
  class, as in Vina's precalculation, and all ligand classes are filled in one
  sweep that only visits receptor atoms within the cutoff. Grid values match
  exact scoring to ~2e-4 relative.

### Added
- Batch screening: `dock --batch <files or dirs> --dir <out>` docks many
  ligands into one box in parallel, sharing one set of receptor grids, and
  writes `scores.tsv` with every best affinity. A ligand that fails is
  listed with its error and skipped. `--cpu` sets the thread count. Each
  ligand's poses are identical to docking it alone with the same seed. 100
  CASF-2016 ligands into 1e66's pocket on 96 threads took 141 s, against
  1024 s for Vina 1.2.7's `--batch` and 210 s for 12 parallel Vina
  processes of 8 threads; best affinities agree with Vina's at Pearson
  0.98. Library API: `MonteCarlo::target` and `MonteCarlo::dock_into`, with
  grids shared through `grid::ReceptorGrids`.
- Vinardo scoring (`--scoring vinardo`, `VinardoForceField`), following
  AutoDock Vina 1.2.7: Vina's typing and torsional term with Vinardo's radii,
  one Gaussian, and its hydrophobic and H-bond ramps. On the CASF-2016 pilot
  it rescores crystal poses within 0.02 kcal/mol of Vina's Vinardo and docks
  19/29 top-1 (Vina: 18/29). The parity harness takes `--scoring vinardo`.
  On the full sets, top-1 success is CASF-2016 153/285 (Vina: 144/285) and
  PoseBusters 222/428 (Vina: 210/428), crystal poses rescore within 0.03
  kcal/mol of Vina's, and Vina rescores rustdock's output within 0.011
  (`PARITY_full_vinardo.md`, `PARITY_posebusters_vinardo.md`).
- `benchmark/parity/`: a CASF-2016 docking parity harness against AutoDock
  Vina 1.2.7. Both programs dock identical Meeko/Open Babel-prepared inputs;
  the report gives top-1 success, symmetry-aware RMSD, PoseBusters validity,
  wall time and crystal-pose rescoring per complex. Tools install with uv.
  It also runs the PoseBusters benchmark set (`--subset posebusters`). Top-1
  success: CASF-2016 154/285 (Vina: 154/285), PoseBusters 238/428 (Vina:
  236/428), at 0.7x and 0.8x Vina's median wall time
  (`PARITY_full.md`, `PARITY_posebusters.md`).
- `dock --seed` makes a docking run reproducible.
- The docking search now scores ligand-receptor energy from precomputed
  per-atom-class affinity grids (`GridSet`), as Vina does, instead of summing
  over receptor atoms for every pose. The final polish of each run and all
  reported energies still use exact pairwise scoring. On the 1IEP redocking
  benchmark a run is ~6x cheaper, and at equal wall-clock the extra runs raise
  top-pose recovery (< 2 A) from 2/16 to 7/16 seeds. New `dock` flags:
  `--grid-spacing` (default 0.375 A) and `--no-grid`. Force fields opt in via
  `ForceField::grid_cutoff`; AD4 (charge-dependent) stays pairwise.
- The local optimizer computes its gradient analytically (per-atom forces
  folded into force, torque and per-torsion projections, as Vina does) instead
  of by finite differences, which cost `7 + n_torsions` energy evaluations per
  gradient. New `ForceField::atom_pair_derivative` (closed form for Vina,
  central difference by default). On 1IEP a 64-run grid dock drops from 1.4 s
  to 0.6 s and an exact dock from 8.0 s to 2.0 s; at 128 runs (0.7 s) the top
  pose is within 2 A of the crystal pose for 15/16 seeds.

### Fixed
- Bonds are inferred as in Vina's `model::assign_bonds`: closer than 1.1
  times the sum of the covalent radii (not a flat 2.1 A, or 1.3 A to
  hydrogen), and not when a third atom is closer to both. In 2wnc the amine
  hydrogen sits between the N and its methyl carbon, so Vina types that
  carbon hydrophobic. Crystal-pose rescoring of the CASF-2016 and
  PoseBusters sets went from max 0.38 to 0.023 kcal/mol off Vina's.
- Macrocycles opened by Meeko now dock and score as in Vina 1.2.7. The
  closure types `CG0`-`CG3` and `G0`-`G3` are read (the atom type is read to
  the end of the line, not two columns); bonds are inferred only within a
  rigid fragment, so a dummy no longer bonds to the carbon it sits on; and
  Vina's closure rules apply: dummies are not scored against the receptor or
  other atoms, pairs within three bonds of the closure are excluded, and
  during the search each dummy is pulled onto its carbon by a `50 * r`
  attraction. Crystal-pose scores of the 12 CASF-2016 macrocycles went from
  up to 1.23 kcal/mol off Vina's to within 0.013.
- During Monte Carlo the ligand-receptor energy is capped at 1.5 per atom
  (`MonteCarloParams::hunt_cap_receptor`, Vina's `hunt_cap[1]`), not 10.
- PDBQT output now round-trips. Docking results are written in Vina's
  layout (`MODEL n`, `REMARK VINA RESULT: affinity rmsd_lb rmsd_ub`, then
  `INTER + INTRA`, `INTER`, `INTRA`, `UNBOUND`) followed by the ligand's own
  records with only the coordinates changed, so Meeko's `REMARK SMILES`
  lines, the `ROOT`/`BRANCH` tree, `TORSDOF`, atom names and charges survive.
  Previously all of these were dropped and the atom columns were shifted. A
  Meeko ligand written back unchanged is byte-identical; on the CASF pilot,
  Meeko reads every rustdock output and Vina rescores rustdock's top pose
  within 0.007 kcal/mol of the affinity rustdock reports. New
  `Molecule::pdbqt_records` holds the records.
- Vina scoring now matches AutoDock Vina 1.2.7 exactly. Rescoring the 29
  CASF-2016 pilot crystal poses, the median gap fell from 1.73 to 0.003
  kcal/mol (max 6.57 to 0.012), and pilot top-1 docking success rose from
  8/29 to 11/29 (Vina: 16/29). Typing now follows Vina's
  `model::assign_types`:
  - any N or O bonded to a polar hydrogen is a donor, not only `NA`/`OA`,
    which had dropped every backbone N-H and amide/amine donor;
  - metals are donors;
  - `SA` is not an acceptor;
  - halogens and metals count as heteroatoms, so carbons bonded to them are
    polar, not hydrophobic;
  - sodium (`Na`) parsed as an acceptor nitrogen (`NA`); type names are now
    case-sensitive like Vina's, which adds Vina's other metals (K, Cu, Ni, Co,
    Cd, Hg, U).
- Affinity divides by Vina's weighted torsion count
  (`Molecule::vina_torsion_count`: torsions that only spin a terminal group
  count 0.5) instead of the number of torsions. `calculate_affinity` and
  `ForceField::apply_torsional_normalization` take it as `f64`. `dock` and
  `score` use the force field's normalization rather than Vina's weight for
  every force field.
- PDBQT files with negative residue numbers (legal in PDB, and written by
  Open Babel) failed to parse. `Atom::residue_num` is now `i32`.
- Per-run seeds in `generate_poses` were `master + i`, so docks with nearby
  master seeds repeated most of their runs (masters 0-15 over 8 runs shared
  just 23 distinct seeds). Run seeds are now mixed with splitmix64.
- Vina `xs` atom typing is now derived from the bond graph: carbons bonded to a
  heteroatom are `C_P` and not hydrophobic, and hydrogen-bond donors require an
  actual bonded polar hydrogen. Together these were worth about 5 kcal/mol of
  spurious attraction on the 1IEP benchmark.
- Ligand connectivity is now always inferred. Previously only the ~6 rotatable
  bonds from `BRANCH` records existed, so no bond-graph-dependent property
  could be computed.
- The ligand's intramolecular energy is now part of the search objective, so
  torsional moves can no longer fold the ligand through itself for free.
- Local optimization respects the search box; it could previously walk the
  ligand out of the box entirely and report the near-zero energy of a pose no
  longer touching the receptor.
- The L-BFGS optimizer was silently running as steepest descent (its curvature
  history could never populate) and its torsion degrees of freedom were inert.
  Both now work, and torsion angles no longer desynchronize from coordinates.
- Each search run now starts from a random pose in the box; box containment is
  tested on the ligand centroid rather than every atom, which no ligand larger
  than the box could ever satisfy.
- Binding modes are clustered by RMSD, so the reported modes are distinct
  rather than repeated copies of one pose.
- Unknown `--scoring` values, a missing `--ligand`, and malformed `--center`/
  `--size` are now errors instead of silent no-ops. Unrecognized config keys
  are reported.

### Removed
- Placeholder `Molecule::calculate_internal_energy` (a bare inverse-distance
  sum) and the empty `optimization::genetic` module. `VinaScore` is now a
  working scorer rather than a stub.

## [0.1.0] - 2025-03-27

### Added
- Initial release
- Core molecular docking functionality
- Vina and (experimental) AutoDock4 scoring functions
- Parallelized search algorithm
- Command-line interface
- Test suite and documentation 