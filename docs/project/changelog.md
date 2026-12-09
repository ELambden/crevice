# Changelog

What changed in each release. The complete list, including known limitations,
is in [CHANGELOG.md](../../CHANGELOG.md) in the repository.

## 0.6.1 (9 December 2026)

**The global widest route, and allosteric networks.**

- **The global widest route.** A profile has one centre per slice, so it
  cannot follow a wider route that swings well off the axis or turns sideways
  between slices, and its minimum can then understate the bottleneck. After
  the profile, CREVICE now finds the widest route through the same lumen in
  3D and records it in `metadata["global_route"]`, flagged `wider` when it
  beats the profile's minimum radius by more than 0.05 Å (see
  [Profile](../tools/profile.md)). The profile itself is unchanged. It is on
  by default for single structures (`--no-global-route` skips it), where it
  takes two to three times as long as the profile; trajectories compute it
  only with `--global-route`. `crevice profile` writes
  `<stem>_global_route.csv`.
- **Allosteric networks.** The residue network around a channel or cavity is
  now called its allosteric network, with **direct contacts** (the channel to
  the residues that line it) kept apart from **network contacts** (residue to
  residue). Figure labels follow the new names; commands, options and output
  files are unchanged (see [Allosteric networks](../tools/network.md)).

## 0.6.0 (24 November 2026)

**Profiles follow the widest route; stricter crossing lists; numba required.**

- **Profiles follow the widest route.** Where a pore splits around a wall
  feature into a narrow side lobe and a wider branch that rejoin a little
  further along the axis, a profile could report the lobe's constriction.
  Each slice now keeps both candidates, and each point uses the one on the
  widest route through all the slices (see [Profile](../tools/profile.md)).
  The channel's extent and mouths are unchanged, and so is every entry of the
  HOLE benchmark except MthK (1LNQ) with `simple.rad`, which now resolves with
  `--lateral-exits`.
- **Unresolved crossings** are listed only when the jump between two saved
  frames passes through the lumen. Event counts and currents are unchanged.
- **Casts** from `void_cast` and `static-suite` now default to a minimum
  clearance of 0 Å, like `report` (`--cast-min-radius 0.4` restores the
  earlier casts).
- **`report`** prints its summary line as `report files=...`.
- **numba is required**, so every install gets the compiled profile kernels;
  `crevice[fast]` still installs.

## 0.5.3 (16 November 2026)

**Trajectory timing against HOLE, and a faster NumPy path.**

- **Trajectory timing against HOLE.** On a 1001-frame OmpF porin simulation
  (one pore, one core each), CREVICE took 986 s and HOLE 1187 s. CREVICE
  resolved 933 frames and refused the other 68 by default (53 with too little
  clearance at the fixed start point, 15 with a capped end). See [Benchmarks](../methods/benchmarks.md).
- **Channel profiles without numba** are about 10 % faster, with
  byte-identical results. Installing `crevice[fast]` remains several times
  faster.
- **`scripts/check_chimerax.py`** no longer leaves a stale virtual-display
  lock in `/tmp` when ChimeraX times out.

## 0.5.2 (10 November 2026)

**Example data for permeation, and a fix to crossing counts across the
periodic boundary.**

- **Permeation counts across the periodic boundary.** A molecule that moved
  past the middle of the water layer between a membrane and its periodic
  image within one saved interval could be counted as crossing when it only
  dipped into the nearer pore mouth. Each remembered side now keeps the
  periodic copy of the channel it refers to. Fast water with extents that
  reach far into the bulk (such as `--membrane-planes`) was affected most; a
  cylinder deep in the pore, and ion counts, were barely or not at all.
- **Two example datasets** for `crevice fetch --example`: `aqp4-excerpt`
  (water through aquaporin-4) and `ompf-excerpt` (ions through the OmpF porin
  under an applied field), each with a worked example page:
  [water through AQP4](../examples/aqp4-water-permeation.md) and
  [ions through OmpF](../examples/ompf-ion-permeation.md).

## 0.5.1 (9 November 2026)

**Small fixes.**

- `crevice report` counts every file it wrote, including subfolders and the
  HTML view, in its summary line.
- `crevice view --show/--hide entry` (or `exit`, `lining`) on a bundle with no
  layer of that kind changes nothing and says so, instead of stopping.
- Clearer wording of the error for a channel capped at both ends, and cast
  volumes in the documentation name the settings they depend on.
- Point clearances use CREVICE's own distance formula throughout, not
  SciPy's compiled KD-tree distance, which differed from the `fast` (numba)
  kernels in the last bits on macOS arm64.
- The benchmark scripts run on Windows.

## 0.5.0 (8 November 2026)

**Per-slice enclosure probe, side portals of capped channels, faster
profiles, one contact definition, and permeation traces and profiles.**

- **Channel profiles choose the enclosure probe slice by slice** (0.30–3.00 Å)
  instead of one probe for the whole channel, so a narrow filter and a leaky
  wall can both be followed. Extents, minima and casts change; each slice's
  probe is recorded (`metadata.enclosure_probes_A`). `trajectory` repeats the
  choice in every frame. A number for `--enclosure-radius` runs that probe in
  every slice.
- **Capped channel ends** (`--lateral-exits`) are placed where the widest
  route to bulk leaves the lumen, so TWIK-1 (3UKM) reports its two side
  portals with the default probe. An end that already lies in bulk solvent is
  open instead of refused.
- **Status lines** on standard error say what each analysis found;
  `--quiet` (or `CREVICE_PROGRESS=0`) turns them off.
- **Faster profiles**, and the optional `fast` extra (numba kernels, identical
  results).
- **Residue networks** use the heavy-atom centre distance everywhere, and the
  `salt_bridge_candidate` label uses the same charged sites as the typed
  interactions.
- **Permeation** follows the compartment rule by default
  (`--permeation-convention strict` keeps the earlier rule), and the rate,
  pd and current intervals are widened for correlated events. New outputs:
  axial position traces of each permeating molecule, the lumen density and
  free energy along the axis, and the occupancy distribution;
  `--membrane-planes` takes the axial extent from the bilayer in every frame.
- **Removed:** the single-probe automatic choice and the per-frame
  `--probe-fallback` of 0.4, the fixed-axis scan (`--search-radius 0`,
  `--padding`), the grid tunnel search (`cavities --tunnels`, use
  `crevice paths`) and the grid cavity search inside `report` (use
  `crevice cavities`). Install CREVICE 0.4.1 to reproduce 0.4 results.

## 0.4.1 (24 October 2026)

**Bug fixes: trajectory memory, region sensitivity and the test suite.**

- **Trajectory memory.** Cavity and region trajectories no longer keep every
  frame's residue contacts until the run ends. A 1000-frame GLUT1 membrane
  simulation now peaks at 0.57 GB instead of 7.3 GB; output files are
  unchanged. In the Python result, each frame record no longer holds
  `boundary["network"]` (pass `retain_networks=True` to keep it).
- **Region sensitivity.** `--sensitivity` for `crevice trajectory --cavities`
  and `--region` keeps the run's non-protein obstacles in every rerun; in
  0.4.0 the reruns measured a protein-only region. The main results were not
  affected.
- **Tests.** Two tests that failed on Python 3.10–3.11 and Windows now
  compare numbers to rounding and paths in their recorded form.

## 0.4.0 (22 October 2026)

**Nine commands, water and ion permeation, MDAnalysis input, uncertainty on
every trajectory summary, and a benchmark suite against other tools.**

- **Nine commands instead of 25:** `fetch`, `profile`, `cavities`, `paths`,
  `residues`, `report`, `trajectory`, `region` and `view`. The 0.3 names
  still work as deprecated aliases with identical outputs until 1.0. See
  [Upgrading to 0.4](../getting-started/upgrading-0.4.md).
- **Permeation.** `crevice trajectory --permeation` counts complete crossings
  of water, ions or any selected species through a channel and reports flux,
  occupancy, water osmotic and diffusive permeabilities and the ion current;
  the conductance is given only when a voltage is known. See
  [Permeation](../tools/permeation.md).
- **MDAnalysis objects as input.** The Python API accepts a `Universe` or
  `AtomGroup` wherever it accepts a topology path, and every `plot_*`
  function returns its figure.
- **Uncertainty.** Every per-frame trajectory summary gains an effective
  sample size, a blocking standard error and a block-bootstrap interval;
  `--sensitivity` reruns the headline numbers with margin, probe and grid
  changed one at a time; narrow channels on a coarse grid are warned about.
  See [Uncertainty](../methods/uncertainty.md).
- **Benchmarks.** A reproducible suite compares profiles with HOLE, tunnels
  with CAVER, pocket volumes with pyKVFinder, POVME and MDpocket, the
  geometric conductance estimate with measured conductances, and run times.
  See [Benchmarks against other tools](../methods/benchmarks.md).
- **Exact slice centres.** Profile radii are measured at the exact top of
  each slice's clearance hill, so they no longer shift with grid spacing or
  sample count; radii increase slightly (1GRM minimum 1.337 Å instead of
  1.330 Å).
- **HETATM residues in a polymer chain** (D-amino acids, selenomethionine,
  modified residues) are protein in PDB files too, as they already were for
  mmCIF files; `--hetero-polymer exclude` keeps the 0.3 behaviour.
- **Portable output folders.** Manifests and viewer scripts hold no absolute
  paths, so a folder works when moved or copied to another machine.
- **Fixes.** Profiles no longer fail at some sample counts when the lumen
  touches the search window; `crevice trajectory` no longer stops when a
  fixed `--origin` loses its clearance in a frame.
- **Known limitation.** A cavity or region trajectory keeps every frame in
  memory, about 7 MB per frame for a membrane protein; analyse long
  trajectories in frame ranges. See [Limitations](../getting-started/limitations.md).

## 0.3.3 (19 October 2026)

- **Windows.** The test suite passes on Windows (two tests compared paths with
  backslashes incorrectly; CREVICE itself was unaffected).
- **`crevice view`** opens an output directory written on another operating
  system, for example a Windows bundle copied to Linux or macOS.

## 0.3.2 (19 October 2026)

**Faster, more portable, more transparent; no change to any result.**

- **Faster.** `region-trajectory` is about 1.8× faster, `paths` 1.2–1.6×,
  `publish` 1.3–1.4× and `profile --lateral-exits` 1.25× on one core, with
  every output file byte for byte the same. `scripts/timing.py` in the
  repository reproduces the timings.
- **Routes left out by the automatic probe.** `crevice paths` now says how
  many routes the automatic probe left out and which `--probe-radius` shows
  them, and lists them in `*_path_left_out.csv`. See
  [Curved and branched pathways](../tools/paths.md).
- **macOS and Windows** are tested automatically, parallel workers use the
  start method those systems need, and text files are UTF-8 everywhere.
- **[Limitations](../getting-started/limitations.md)**: one page with the
  caveats that apply across the tools.
- **Fixes.** The fingerprint's nearest lining residue no longer changes between
  runs when two residues are equally close; `--help` no longer fails on
  consoles that cannot print symbols such as ≤; `region-prepare` handles files
  on another Windows drive.

## 0.3.1 (16 October 2026)

- **Automatic probe for `crevice paths`.** `--probe-radius auto` (the default)
  tries the probes of the enclosure ladder (0.5–3.0 Å) in parallel and keeps
  the smallest probe that gives the most stable set of routes, per side with
  `--axis`. The choice and every candidate are printed and recorded in
  `*_path_probes.csv`; a number such as `--probe-radius 0.8` gives the fixed
  probe exactly as before. See [Curved and branched pathways](../tools/paths.md).
- **Fixes.** `crevice view` on a data-only trajectory directory explains how to
  write a scene; the `publish` summary counts the files actually written.
- **Documentation** describes the 0.3 defaults on every tool page and tutorial.

## 0.3.0 (15 October 2026)

**Commands write fewer files by default; no measurement changes.**

- **Compact default outputs.** `publish`, `cast`, `analyze`,
  `residue-evidence`, `hydration`, `trajectory`, `cavity-trajectory` and
  `region-trajectory` write the data, the key figures and one scene each for
  PyMOL, VMD and ChimeraX. A 1GRM `publish` writes 40 files instead of 96,
  with identical numbers. See [Outputs](../getting-started/outputs.md).
- **Water analyses are opt-in** in those commands (`--outputs default,hydration`
  or `--all`), except in `hydration` itself and with `--water-membership`. The
  typed residue interactions still run by default; `--skip-hydration` no
  longer removes them (use `--skip-interactions`).
- **`publish` extras are opt-in**: the cavity and tunnel searches, the residue
  network, the annotated radius figure, input copies and alias scenes.
- **Choosing outputs.** `--outputs LIST`, `--outputs help`, `--all` and
  `--dry-run` on those commands; `--legacy-outputs` (deprecated) writes the
  exact 0.2 file set during the 0.3 series. See
  [Upgrading from 0.2 to 0.3](../getting-started/upgrading-0.3.md).
- **Settings files.** `--print-config` and `--config FILE` (JSON) on every
  command, settings validated before any input is read, and a `run` record
  (version, command line, settings and their sources, input hashes, output
  plan) in each manifest. Python: {mod}`crevice.config`, {mod}`crevice.outputs`
  and {mod}`crevice.static_workflow`.
- **Curved and branched pathways.** `crevice paths` finds the widest routes
  from a seed, residues or a region to bulk solvent without an assumed axis,
  with junctions, lining residues and per-branch scenes. See
  [Curved and branched pathways](../tools/paths.md).
- **Cavity tracking.** `crevice track-cavities` gives cavities persistent
  identities across trajectory frames and records births, deaths, splits and
  merges. See [Cavity tracking](../tools/cavity-tracking.md).
- **Documentation** updated throughout for the new defaults, with a GLUT1
  tutorial for paths and tracking.

## 0.2.0 (14 October 2026)

- **Interactive 3D views.** `crevice view OUTDIR` writes one self-contained,
  offline HTML file with the protein, cast segments, lining residues, centre
  line and member waters as layers with checkboxes, and {func}`crevice.view`
  shows the same scene in Jupyter (new extra `crevice[view]`). The surfaces
  are the native display surfaces. See [Interactive 3D views](../tools/view.md).
- **Pore fingerprints.** `crevice fingerprint`, `publish --fingerprint` and
  {mod}`crevice.fingerprint` put the radius, Wimley–White lining
  hydrophobicity, segment chemistry, water along the path (trajectories) and a
  HOLE-style geometric conductance estimate on one coordinate along a channel.
  See [Pore fingerprints](../tools/fingerprint.md).
- **Faster, with identical results.** Channel profiles, the automatic
  enclosure-probe ladder and the side-exit search are several times faster,
  with byte-identical outputs. `cavity-trajectory` and `region-trajectory` use
  up to four worker processes by default.
- **Testing.** `slow`, `native` and `realdata` test markers, a fast subset
  (`pytest -m "not slow"`), parallel runs with pytest-xdist (`-n auto`) and a
  fast pull-request CI job.

## 0.1.2 (13 October 2026)

- Figures default to 200 dpi everywhere (use `--dpi 400` for print).
- Progress on standard error for long runs, `-q/--quiet`, and `--debug` for
  full tracebacks; expected errors print as one `crevice: error:` line with a
  hint.
- Clearer messages when a download fails.

## 0.1.1 (7 October 2026)

- Example data with `crevice fetch-example`.
- Channel casts split into ENTRY, LUMEN and EXIT segments, with lining
  residues per segment, and side-exit legs cast with `--lateral-exits`.
- An automatic enclosure probe for `profile` and every command that builds a
  channel.
- Atomic radius sets (`--radii`) throughout, recorded in every output.
- AlphaFold DB identifiers as structure input.
- CSV-first outputs; the reorganised documentation site.

## 0.1.0

The first public release, with:

- reading PDB, mmCIF and GRO files, downloading from the RCSB PDB and
  AlphaFold DB with provenance and cache checks, and reading MD trajectories
  through MDAnalysis;
- channel radius profiles, 3D cavity casts, cavity and tunnel searches,
  lining residues and residue interaction networks;
- the residues that form a measured cavity wall and their partners, with a
  choice of which residues are drawn as sticks (`residue-evidence
  --stick-residues`);
- channel profiles and cavity statistics over trajectories, and named,
  versioned regions;
- residue hydration, water density, typed interactions and water inside
  cavities frame by frame (`--water-membership`);
- the one-command `publish` bundle, including a clear fallback when no channel
  resolves;
- display smoothing (`--smooth X`) that never changes measurements;
- PyMOL, VMD and ChimeraX scenes, and this documentation site.
