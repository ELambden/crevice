# Changelog

All notable changes to CREVICE are recorded here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and the project uses
[Semantic Versioning](https://semver.org/spec/v2.0.0.html) (see the version
policy in [CONTRIBUTING.md](CONTRIBUTING.md#versioning-and-releases)).

Entries describe software behaviour. Passing tests are software and synthetic
checks, not real-system validation or functional inference. No bundled
benchmark is curated, so numbers produced by CREVICE are not validated
biological results.

## [Unreleased]

## [0.6.1] - 2026-12-09

### Added

- Profiles: the **global widest route** (`crevice.global_route`). One centre
  per slice joined by straight steps cannot follow a wider route that swings
  well off the axis or turns sideways between slices, so the profile's
  minimum can understate a channel's bottleneck. After the profile, CREVICE
  now finds the widest route through the same lumen in 3D: grid points
  enclosed by the protein at the largest ladder probe that fits there (tested
  in a square holding every atom, not a search window), within 15 Å of the
  profile's centres, between the profile's end planes, centred in the widest
  passage. It is recorded in `metadata["global_route"]` with its continuous
  bottleneck, `wider` (more than 0.05 Å wider than the profile's minimum
  radius) and `tube_limited` (a wider route within 20 Å). The profile's own
  samples do not change. On by default for single structures (`pore_profile`,
  `crevice profile`, `crevice report`, `crevice report --analyze`), with
  `--no-global-route` to skip it; `profile` writes `<stem>_global_route.csv`
  (and `.pdb` with `--pdb`), `report --analyze` writes
  `<prefix>_global_route.csv`, and `report` keeps the route in its profile
  JSON. Trajectory runs compute it only with `crevice trajectory
  --global-route` (`profile_kwargs={"global_route": True}`), adding route
  columns to the frames table. It usually takes two to three times as long as
  the profile itself and needs the compiled kernels.

### Changed

- The residue network around a channel or cavity is now called the
  **allosteric network** throughout the documentation, command help, figure
  titles and record text. Its two kinds of contact are named: **direct
  contacts** join the channel or cavity to the residues that line it or form
  its bottleneck (edge classes `region_*`), and **network contacts** join one
  residue to another. Figure labels changed with it: the network summary's
  axis is "Network contacts (degree: ...)", the chord legend's red class is
  "Direct contact (channel/cavity)", and the connectivity plot's first column
  is "Direct". Command names, options, Python names, file names and table
  columns are unchanged. The network is a map of candidate routes by which
  residues could act on the pore; contacts are geometric and do not by
  themselves show allosteric coupling.

## [0.6.0] - 2026-11-24

### Documentation

- Corrected the OmpF trajectory timing note of 0.5.3: of the 68 refused frames,
  53 had too little clearance at the fixed `--origin` and 15 a capped end (it
  said all 68 had a capped end).
- The OmpF benchmark notes now cover the whole 200 ns production (two
  continuous 100 ns parts); the ion-permeation example's excerpt (50-60 ns)
  is unchanged.

### Changed

- Profiles (automatic enclosure probe): the reported centres follow the
  widest route through the channel. Where a pore splits around a wall feature
  into a narrow side lobe and a wider branch that rejoin a little further
  along the axis, the old in-plane test (the straight line between the two
  clearance maxima must keep 90 % of the lower one's clearance) could keep the
  centre in the narrow lobe, and the profile then reported a constriction
  that the channel does not have. Such a maximum is now kept as a second
  candidate, and each sample uses the candidate on the widest route between
  the mouths (the route whose narrowest step is widest, recursively on each
  side of it). The mouths, the lateral-branch rule and maxima that lie in one
  lumen are unchanged. On the HOLE benchmark only MthK (1LNQ, `simple.rad`)
  changes: it is now resolved with `--lateral-exits`, the route leaving the
  occluded axis sideways. On OmpF simulation frames, two profiles that had
  followed a narrower branch now follow the widest route found on an exact
  0.2 Å clearance grid (minimum radius 1.35 → 2.41 Å and 0.76 → 2.01 Å).
- Permeation: an unresolved crossing (the whole extent crossed between two
  saved frames, listed but never counted) is now listed only if the step's
  straight path passes the middle of the extent inside the lumen. Jumps over
  the extent elsewhere in the box, mostly bulk water displaced by about half
  a box whose nearest image is ambiguous, were listed against every pore;
  they are now neither counted nor listed. Event counts, currents, n(t), pf
  and pd are unchanged. `unresolved_crossings`, the events CSV and the
  warning can be smaller. The independent reference counter in `benchmarks/`
  applies the same rule.
- Casts: the Python `crevice.void_cast` and `static-suite`
  (`--cast-min-radius`, `cast_min_radius`) now default to a minimum clearance
  of 0 Å, like `report`: every point outside the atoms belongs to the cast.
  The previous 0.4 Å default left out space narrower than a 0.4 Å probe (the
  1GRM lumen on a 0.5 Å grid: 195.5 Å³ at 0.4 Å, 347.1 Å³ at 0 Å). Pass
  `min_radius=0.4` (`--cast-min-radius 0.4`) for the earlier casts.
- `report` prints its summary line as `report files=N out_dir=... profile=...`
  (it was `publish files=...`, the 0.3 command name).
- numba is now a required dependency, so every install gets the compiled
  channel-profile kernels (several times faster than the NumPy path, identical
  results). The `fast` extra is kept, empty, so `pip install "crevice[fast]"`
  still works. `CREVICE_DISABLE_NUMBA=1`, or a numba that cannot be imported,
  still falls back to the NumPy code; CI runs the full suite on that path too.

## [0.5.3] - 2026-11-16

### Documentation

- Trajectory timing of the channel profile against HOLE on a 1001-frame OmpF
  porin simulation (one pore, one core each): CREVICE 986 s with 933 frames
  resolved (the other 68 were refused by default: 53 with too little clearance
  at the fixed origin, 15 with a capped end), HOLE through
  mdahole2 1187 s (`benchmarks/README.md`, "Trajectory timing").

### Changed

- Channel profiles without numba (the NumPy path) are about 10 % faster: the
  blocked-edge test of each plane runs one step direction at a time. Profiles
  and refusals are byte-identical to 0.5.2 on both paths.

### Fixed

- `benchmarks/timing_trajectory.py` without `--frames` now lifts the
  trajectory commands' 500-frame guard instead of failing on longer
  trajectories.
- `scripts/check_chimerax.py` on a timeout stops the virtual display with
  SIGTERM before SIGKILL, so no stale `/tmp/.X<n>-lock` is left behind.

## [0.5.2] - 2026-11-10

### Fixed

- **Permeation: no crossings from a side flipped at the half-box point.** The
  water between a membrane and its periodic image lies above one copy of the
  channel and below the next. A molecule that passed the middle of that layer
  between two saved frames had its remembered side switched to the far copy,
  so dipping into the nearer mouth and returning was counted as a complete
  crossing (or listed as `outside_lumen`). Each remembered side now keeps the
  periodic copy it refers to, counted along the box vector most aligned with
  the axis, in both conventions. Fast water saved every 100 ps is affected
  most, and extents that reach far into the bulk (such as
  `--membrane-planes`): on 20 ns of an AQP4 monomer with the membrane-plane
  extent, 15 of 29 complete crossings and 1,253 of 1,255 `outside_lumen`
  transits were such artefacts. A cylinder deep in the pore was unaffected
  (the 100 ns AQP4 counts are unchanged; only `outside_lumen` drops from 32
  to 10), and so were the OmpF ion counts. The reference counter of the
  benchmarks follows the same rule.

### Added

- Two example datasets for permeation, fetched with `crevice fetch --example`:
  `aqp4-excerpt` (200 consecutive frames of an AQP4 monomer with the waters
  near its pore, 10 MB) and `ompf-excerpt` (100 frames of the OmpF trimer in
  1 M KCl under an applied field, with every ion and the run's `.mdp`, 7 MB).
  For channels within the kept region, their permeation results equal those
  of the full simulations over the same frames.
- Example pages: water permeation through AQP4 (pd, pf, density and free
  energy) and ion permeation through OmpF (current and conductance per pore,
  membrane-referenced extent, field read from the `.mdp`).
- `ExampleDataset.base_url`: each dataset downloads from the release that
  introduced it.

## [0.5.1] - 2026-11-09

### Fixed

- `crevice report` prints the number of files it wrote including those in
  subfolders (`regions/`) and the HTML view of `--all`, which is written
  after the measurement; 4PYP printed `files=28` for 29 files.
- `crevice view --show/--hide entry` (or `exit`, `lining`) on a bundle with no
  layer of that kind changes nothing and says so on standard error, instead of
  stopping with "no layer 'entry'"; `CreviceView.toggle` accepts such a group
  too. A name that is neither a layer nor a group still raises `KeyError`.
- The profile error for a channel capped at both ends reads "lower and upper
  ends are capped".
- Point clearances (`SpatialIndex.nearest_surface`, `nearest_surface_values`)
  no longer take SciPy's KD-tree distance as a candidate value; the tree only
  bounds the atom search. Its compiled distance can differ in the last bits
  between builds, so the NumPy path disagreed with the `fast` (numba) kernels
  by an ulp on macOS arm64. Results on Linux x86-64 are unchanged.
- The benchmark scripts' machine record works on Windows (no
  `os.getloadavg`).
- The `profile_timeseries` docstring example no longer passes the
  `search_radius=0` removed in 0.5.0, and the wheel smoke test
  (`scripts/check_wheel.py`) no longer passes `--search-radius 0`.

### Documentation

- Cast volumes name the settings they depend on: the 0.5.0 entry's 1GRM cast
  (344.7 Å³) uses 101 samples with 0.25 Å sections and cast grid, and
  `report --cast-spacing 0.25` alone gives 335.4 Å³; Python `void_cast` keeps
  its 0.4 Å default clearance (1GRM at 0.5 Å: 195.5 Å³, or 347.1 Å³ with
  `min_radius=0.0` as in `report`).
- The benchmark notes quote TWIK-1's filter as CREVICE's 0.51 Å minimum, as
  the documentation does.

## [0.5.0] - 2026-11-08

### Changed

- **A capped channel end is placed where the widest route to bulk leaves the
  lumen** (`--lateral-exits`; Python `lateral_exits=True`). From the slices
  beyond the seed and the channel's narrowest slice, a lateral-exit search
  looks for a route to bulk clearly wider (by 0.1 Å or 10 %) than the rest of
  the axial path, the end's own exit included; the end moves to the slice with
  the widest such route (mouth reason `lateral_branch`, decision recorded in
  `exits.<end>.lateral_branch`, the traced mouth in `traced_mouth`). With the
  default per-slice probe, TWIK-1 (3UKM) now ends in the chamber under the cap
  and reports its two side portals (2.20 and 2.17 Å) instead of one 1.09 Å
  route through the cap. Open ends and through channels are unchanged.
- **An end that already lies in bulk solvent is open**: a capped end whose last
  sample is inside the rolling bulk-probe envelope is no longer refused, with
  or without `--lateral-exits` (`exits.<end>.type` `"bulk"`, or
  `metadata.ends_in_bulk`).
- **The automatic enclosure probe of channel profiles is now chosen per slice**
  (`crevice profile`, `report`, `profile --fingerprint`, `trajectory`; Python
  `pore_profile(..., enclosure_radius=None)`). Each slice uses the smallest
  probe of a 0.30-3.00 Å ladder at which its lumen is enclosed; neighbouring
  slices join when the straight segment between their centres clears the
  smaller of their probes. One probe for the whole channel cannot be both
  smaller than a narrow filter and larger than the gaps in a leaky wall: KcsA
  (1K4C, Bondi radii) was unresolved at every probe and now resolves over its
  whole transmembrane pore, with the 0.747 Å filter minimum that HOLE reports.
  Each slice's probe is reported (`metadata.enclosure_probes_A`,
  `enclosure_probe_range_A`). The measured radii are unchanged in definition.
- Slice centres follow the lumen: each slice climbs from the previous slice's
  centre, and keeps the higher of that top and the top climbed from the slice's
  best grid point only when the straight line between them keeps 90 % of the
  lower top's clearance (one lumen). A profile can no longer detour through a
  pocket in the wall or a neighbouring passage.
- A channel's extent no longer depends on the sample count: the mouths come
  from the discovery trace, and a resampled slice in a thin open slab is
  measured and flagged (`metadata.unenclosed_samples`).
- A slice too narrow for the section grid is re-gridded locally (up to eight
  times finer), so constrictions down to just above the smallest probe
  (0.32 Å with 0.25 Å sections, 0.34 Å with 0.5 Å) are followed wherever the
  samples fall. A slice whose lumen is wide uses a search square twice or four
  times `--search-radius`.
- Profiles end at the outermost atom surfaces along the axis at the latest.
  Mouths beyond them, which only probe-inflated spheres enclosed, no longer
  occur.
- `trajectory` repeats the per-slice choice in every frame (axis and seed of
  the first frame are kept). `metadata.enclosure_probe.mode` is `adaptive`
  (or `explicit` for a fixed probe), with per-frame counts in
  `metadata.enclosure_probe.frames`; each frame's `enclosure_probe.source` is
  `per_plane`, `fixed` or `none`.
- A fixed `--enclosure-radius` now runs the same slice-by-slice tracer with
  that one probe in every slice (`metadata.enclosure_mode = "fixed"`).
- Channel profiles are several times faster. Enclosure is tested in one
  window per slice, and the best grid node of a section is found by an exact
  coarse-to-fine search; results are unchanged. With the new `fast` extra the
  slice graph and its flood fill run as compiled numba kernels (identical
  results): on one core, 0.25 Å sections, gramicidin 1.1 → 0.5 s, KcsA
  3.3 → 0.8 s, OmpF 17.3 → 1.5 s, GLIC 30.6 → 3.0 s.
- The channel cast of `report` sweeps each slice with its own probe (at least
  one cast grid spacing), and a cast slice that leaks at its neighbours' probe
  takes the next larger one. Cast volumes change accordingly (gramicidin A,
  1GRM, 101 samples with 0.25 Å sections and cast grid: 292.4 to 344.7 Å³).
- `--sensitivity` for a per-slice profile varies the section grid only.
- **Permeation events follow the compartment rule by default**
  (`trajectory --permeation`; Python `analyze_permeation(convention=
  "compartment")`). A molecule remembers the bulk side it last occupied; its
  arrival on the other side through the channel's axial extent is an event,
  attributed to the channel when it was in the lumen in at least one saved
  frame of the passage. Leaving the lumen sideways no longer forgets the side.
  This is the rule of GROMACS computational electrophysiology and of a
  complete transport from one reservoir to the other. Passages that never
  entered the lumen are listed with status `outside_lumen` (not counted) and
  counted per channel and species as `transits_outside_lumen`; event
  `entry_frame` is the first frame of the passage within the extent. Counts
  are no longer cut by a lateral radius slightly narrower than the pore (3D
  Brownian test: 1.00 of the membrane transits instead of 0.001 with a radius
  1 Å inside the pore wall). The previous rule (uninterrupted stay in the
  lumen) is `--permeation-convention strict`.
- **Rate, q0 and pd intervals account for correlated events**: the exact
  Poisson (Garwood) interval is widened by the dispersion index of the event
  counts in 10 time blocks (`--event-blocks`), with the index floored at 1, so
  independent events keep the Garwood interval. The current gets a primary
  `interval_pA` (and `conductance_interval_pS`) from the block variance of the
  net charge when it exceeds the Poisson variance. Single-file water: 95 %
  coverage of pd went from 0.86 to 0.95. The dispersion indices are reported
  (`event_dispersion`, `water.event_dispersion_index`,
  `ion_current_total.dispersion_index`); the plain Garwood intervals are kept
  as `*_garwood_interval_*`, and the earlier `poisson` and `block_bootstrap`
  current records are unchanged.
- **Residue networks use the heavy-atom centre distance everywhere.** The
  Python functions (`build_residue_network`, `build_cavity_network`,
  `analyze_trajectory`) and the networks inside `report` and `report --analyze`
  defaulted to the van der Waals surface gap, so the same 4.5 Å cutoff meant
  about 8 Å between carbon centres there and 4.5 Å in `residues --network` and
  `trajectory`. The surface gap is still available (`distance_metric="surface"`,
  `--contact-metric surface`). Both metrics now come from one exact KD-tree
  search (the surface metric is about ten times faster; edges, distances and
  labels on 1GRM, 4PYP, 3UKM and 1AF6 are unchanged), and every edge records
  its closest atom serials, centre distance, surface gap and sequence
  separation.
- **One salt-bridge definition.** The `salt_bridge_candidate` network label now
  uses the charged sites of the typed interactions
  (`interaction_chemistry.CHARGED_SITES`, 4.0 Å): HSP/HIP and CYM count and the
  neutral LYN, ASH and GLH no longer do. Networks record
  `interaction_rules = "contact_v3_formal_charge_sites_4A"`.
- `persistent_network` pools contacts per residue pair, as `crevice trajectory`
  (`ResidueDynamics`) does: a changing interaction label no longer splits one
  persistent contact into two weaker ones. The pooled edge takes the most
  frequent label and records `contact_type_fractions`.

### Added

- Optional `fast` extra (`pip install "crevice[fast]"`): numba kernels for
  channel profiles (`crevice._kernels`). `CREVICE_DISABLE_NUMBA=1` forces the
  NumPy code, which gives the same results.
- Status lines on standard error: what each analysis is doing and what it
  found (`crevice: pore radius found in 3.7 s: minimum 0.747 A ...`; for
  `trajectory`, the mean of the frame minima with its blocking standard error
  when the frames allow one). They are also written to batch logs; `--quiet`
  or `CREVICE_PROGRESS=0` turns them off.
- Faster lateral exits: with the `fast` extra the lateral-exit search of
  capped channel ends, its distinct-exit selection and the bulk envelope run
  as compiled kernels, and one bulk envelope per end is shared by every exit
  probe. The search itself is 4-10x faster (an AQP4 frame's profile about
  1 s); results are byte-identical to the NumPy path and to the previous code.
- `benchmarks/nongeom/md_channel_analysis.py`: optional `point_offset_A` per
  pore, an optional switch-off of the box-wide `no_radius` variant, sensitivity
  variants that keep only summaries and events (a four-pore tetramer run needs
  1.5 GB instead of over 20 GB) and a complete-event identity column.
- Permeation extent that follows the membrane: `--membrane-planes "name P"`
  (Python: `CylinderChannel(..., membrane="name P")`) takes, in every frame,
  the mean lower and upper planes of the selected lipid atoms as the axial
  extent, after the protein fit and as nearest images about each pore, so an
  event is a passage from one side of the bilayer to the other however the
  membrane moves. The planes are recorded in the summary. On a 100 ns OmpF
  trimer run (1 M KCl, applied field) it counts the same 643 K+ and 398 Cl-
  crossings as a transcription of Gapsys and Kopec's ion permeation analyzer,
  1040 of them identical (the other two are that analyzer's large-jump rule).
- Permeation position traces and axial profile: every molecule with a counted
  event is followed along the channel axis from the bulk frame before each
  passage to the bulk frame after it (`STEM_permeation_positions.csv` and
  `.png`; at most `--max-traces` molecules per channel and species, 200 by
  default), and the lumen density in 0.5 A bins gives, for runs without an
  applied field or voltage, the free energy along the axis by Boltzmann
  inversion relative to the mouths, in kT with a block interval and in
  kcal/mol with `--temperature` (`STEM_permeation_profile.csv` and `.png`;
  `axial_density.free_energy` in the summary). Ideas from Gapsys and Kopec's
  ion permeation analyzer.
- Permeation occupancy distribution (`occupancy.frame_fraction_by_count`):
  the fraction of frames with 0, 1, 2, ... molecules in the lumen.

### Removed

- The single-probe automatic choice of 0.4 (one probe for the whole channel,
  chosen over a 0.5–3.0 Å ladder) and its per-frame fallback in `trajectory`
  (`--probe-fallback`, Python `probe_fallback`). Install CREVICE 0.4.1 to
  reproduce 0.4 profiles.
- The fixed-axis clearance scan (`--search-radius 0`, Python
  `search_radius=0`) and its `--padding` option (settings key `padding`):
  profiles always follow a connected, enclosed channel.
- The automatic-probe sensitivity benchmark (`benchmarks/probe_sensitivity.py`),
  which tested the removed single-probe rule.
- **The grid tunnel search** (`crevice cavities --tunnels`, the 0.3 name
  `crevice tunnels`, `crevice.find_tunnels`, `rank_tunnels`, `cluster_tunnels`,
  `tunnel_profile`, the `crevice.tunnels` module and the `Tunnel` model). It
  duplicated `crevice paths`, which finds curved, branched widest routes from
  a seed or region to bulk solvent and is the engine compared with CAVER.
  `crevice cavities --tunnels` and `crevice tunnels` now stop with an error
  that names `crevice paths`. With it went everything that only served it:
  the `tunnels` choice of `trajectory --analysis` and `report --analyze
  --analysis` (Python `analyze_trajectory(analyses=...)`, whose
  `tunnel_kwargs` is gone), the `tunnels` token of `report --outputs`, the
  `report --skip-tunnels`, `report --suite --tunnel-spacing/--skip-tunnels`
  and `report --analyze --tunnel-*/--max-tunnels/--start` options, the
  writers `write_tunnels_json/_csv/_pdb` and `write_tunnel_points_csv`, the
  `PREFIX_tunnels.*`/`PREFIX_tunnel_points.csv` files of `report --all`, the
  tunnel columns of the `report --suite` summary (`tunnel_count`,
  `top_tunnel_*`), the `tunnel_count` column of `trajectory`'s
  `*_frames.csv` and frame statistics, and the empty `tunnels` list of each
  `trajectory` JSON frame. Settings files written by 0.4 still load; their
  tunnel keys are ignored. The old search is in CREVICE 0.4.1
  (`pip install crevice==0.4.1`).
- **`crevice report` no longer runs the separate grid cavity search** (the
  `cavities` token of `report --outputs`, part of `report --all`, and
  `report --skip-cavities`; Python `include_cavities` of
  `write_static_publication_bundle` and `compute_static_workflow`, and
  `StaticWorkflowResult.cavities`). The bundle's measured volume is its
  rolling-probe or channel cast; the grid search is a different definition
  (probe-centre points of fully enclosed spaces on a 2 Å grid) and stays
  available, unchanged, as `crevice cavities`, `report --analyze --analysis
  cavities`, `report --suite`/`--benchmark` and `trajectory --analysis
  cavities`. `report --all` writes four files fewer (`PREFIX_cavities.csv`,
  `.json`, `.pdb`, `PREFIX_cavity_summary.png`), and the unresolved-profile
  `fallback_analyses` record has no `cavities` entry. Settings files of
  0.4 `report` runs still load (`skip_cavities` is ignored). CREVICE 0.4.1
  keeps the old bundle.
- Unused internal helpers and constants (no output changes):
  `trajectory.align_frame` (use `align_frame_report`, which returns the same
  fitted frame with the fit diagnostics), `uncertainty.SAMPLING_FIELDS`,
  `cast_segments.SEGMENT_TYPES` and `figures.CREVICE_LIGHT`.

### Fixed

- The permeation collective coordinate n(t) no longer adds whole-extent jumps
  of molecules outside the lumen (bulk water displaced by about half a box
  between two saved frames, an ambiguous nearest image); such steps are still
  listed as unresolved crossings. In AQP4 runs this lowered pf by 5-19 %.

- Benchmarks: the independent reference counter of
  `benchmarks/nongeom/md_channel_analysis.py` takes the minimum-image step when
  checking for crossings over the whole extent (ions crossing the periodic face
  in the bulk were flagged as unresolved) and lists the outside-lumen transits
  of every molecule that entered the axial extent. CREVICE's counts are
  unchanged and now match the reference event by event on the OmpF trimer.

- The shared clearance cache of profile sections could drop values a request
  still needed when it was cleared at its size limit (a `KeyError` on large
  search windows).

### Documentation

- The 3UKM worked examples (the report bundle, the interactive view and the
  pore fingerprint) use the default per-slice probe instead of a fixed
  0.55 A probe, now that the default finds both side portals: the lumen cast
  includes the wide upper vestibule (5801 A3 with 156 lining residues; the
  0.55 A bundle split it into a 1679 A3 entry and a 551 A3 lumen), the exit
  legs are 725 and 637 A3, the view file is 5.3 MB and the fingerprint lumen
  41.4 A (29.7 pS in 150 mM KCl). The page keeps the fixed-probe profile as a
  comparison.
- Every worked example was rerun with the per-slice enclosure probe and its
  outputs, tables and figures regenerated (ChimeraX renders checked
  headless). 1OED is rewritten without the probe ladder; the NMR ensemble resolves all five models. The site was checked
  against every command's `--help` and defaults, the benchmark summary against
  the result tables, and the README alias names corrected.

## [0.4.1] - 2026-10-24

### Fixed

- `crevice trajectory --cavities` and `--region` (Python:
  `analyze_cavity_trajectory`) no longer keep every frame's residue contact
  networks in memory until the run ends. Each frame's contacts are added to
  the residue dynamics, in time order, as soon as that frame and all earlier
  ones have finished, and are then released; with several workers at most
  four frames per worker are in flight. Peak memory on a 1000-frame GLUT1
  membrane simulation (0.7 Å grid, one worker) fell from 7.3 GB to 0.57 GB,
  and now grows by about 0.2 MB per frame instead of about 7 MB. Output files
  are unchanged, for any number of workers.
- In the Python result of `analyze_cavity_trajectory`, each frame record no
  longer holds the boundary record's residue network (`boundary["network"]`),
  which no output uses; pass `retain_networks=True` to keep it.
  `boundary["residues"]` is a read-only sequence that returns the same rows
  as before.
- `--sensitivity` for `crevice trajectory --cavities` and `--region` now keeps
  the run's non-protein obstacles (`--obstacle-selection`, or the obstacle
  selection of a region definition) in every rerun. In 0.4.0 the reruns,
  including the baseline in the sensitivity table, measured a protein-only
  region, so for a region with ions, lipids or ligands as obstacles the
  baseline did not match the run's own volumes (GLUT1 landmark region, 101
  frames: 803.45 Å³ against 770.19 Å³). The main results were not affected.
- Two tests failed on Python 3.10 and 3.11, the lower-bound dependency job
  and Windows: a comparison with a stored 0.3.3 manifest required exact
  equality, which older NumPy versions miss in the last digit, and a Windows
  check looked for the output folder with backslashes in the recorded
  command line, which CREVICE writes with `/`. Test changes only.

## [0.4.0] - 2026-10-22

### Added

- Permeation analysis: `crevice trajectory --permeation SPECIES` (Python:
  `crevice.permeation.analyze_permeation`) follows water molecules, ions or
  any selected species through a channel. It reports every complete crossing
  (molecule, entry and exit frames and times, direction, transit time),
  counts per direction, net flux, occupancy and dwell times, per channel and
  per pore; water osmotic (pf, collective-diffusion model) and diffusive (pd)
  permeabilities with intervals; and the ion current with Poisson and
  block-bootstrap intervals. The conductance is reported only when a voltage
  is given (`--voltage`) or derived from an applied field (`--efield`,
  `--efield-from` an `.mdp` or `.tpr`); otherwise it is stated to be
  undefined. The channel is the measured per-frame profile, an explicit
  extent (`--channel-extent`, `--channel-radius`, `--permeation-pore` for
  several pores) or a region map (`--permeation-region`). Martini water beads
  (four waters per bead) and `ION` residues are supported and coarse-grained
  input is flagged. `--permeation-only` skips the structural analysis. New
  files: `*_permeation.json`, `*_permeation_events.csv`,
  `*_permeation_visits.csv`, `*_permeation_frames.csv` and the figure
  `*_permeation.png` (a key figure). See the Permeation and conductance tool
  page.
- MDAnalysis objects as input: `load_structure`, `load_structure_report`,
  `load_trajectory`, `load_trajectory_report`, `inspect_trajectory`,
  `analyze_hydration_trajectory`, `trajectory_residue_interactions`,
  `fingerprint_trajectory`, `track_cavities` and the cavity-trajectory
  obstacle and water sources accept an MDAnalysis `Universe` or `AtomGroup`
  in place of the topology path. Static loaders read the current frame;
  trajectory loaders iterate the trajectory and return the Universe to its
  frame. An `AtomGroup` is the selection. Results are identical to the path
  route on the same files; reader reports add `input_object`.
- Correlation-aware uncertainty on every per-frame trajectory summary: each
  statistics record (cavity and regional volumes, residue areas and
  occupancies, water and interaction counts, paired region differences) gains
  a `sampling_uncertainty` block with the effective sample size from the
  integrated autocorrelation time (Sokal automatic window), the
  Flyvbjerg–Petersen blocking standard error (automatic level after Jonsson
  2018) and a moving-block bootstrap interval of the mean, each with the block
  size used. The summary CSV tables gain the matching columns at the end;
  existing columns and values are unchanged. `trajectory --distribution-csv`
  rows gain the same per-position fields.
- `crevice trajectory` writes `OUTPUT_frame_statistics.json` and `.csv`:
  per-frame radius, bottleneck position and count summaries with the
  uncertainty fields above (`crevice.uncertainty.trajectory_frame_statistics`).
- `--sensitivity` (opt-in) on `profile`, `cavities --cast`, `report`,
  `trajectory --cavities` and `trajectory --region`: reruns the headline numbers
  with one definition changed at a time (margin ±1 Å where it applies,
  neighbouring probe-ladder radii, grid 0.25/0.5 Å) and writes
  `PREFIX_sensitivity.csv`/`.json` with the spread and its cost. Trajectory
  commands rerun `--sensitivity-frames` (default 10) evenly spaced frames.
- Grid-resolution warning: `report` (channel profile minimum radius) and
  `paths` (narrowest route bottleneck) warn when that measured clearance is
  below two grid spacings, recommending at most 0.35 Å for narrow channels,
  and record `grid_resolution` in the manifest (paths: in the paths JSON
  settings). Casts and per-frame regions measure no narrowest width, so they
  record the check as not assessed and do not warn. Defaults and results are
  unchanged.
- Cast selection diagnostics: `cavities --cast` records
  `selection_stability` in the cast metadata and prints a warning when the
  reported volume can jump with the grid spacing or offset: a region dropped
  by `--max-cavities` is at least 80 % of a kept one (`near_tie`), or a kept
  region's cores would be joined to others through a neck within about one
  grid tolerance of the probe radius (`grid_sensitive_grouping`). Nothing is
  changed; rerun at a finer `--spacing`. The guide for uncertainty and grid
  resolution now quantifies how cast volumes change with spacing.
- `--hetero-polymer include|exclude` on every command that reads a structure
  (Python: `hetero_polymer=` in `load_structure`, `load_structure_report`,
  `load_trajectory` and `load_trajectory_report`) chooses whether polymer
  residues deposited as HETATM count as protein (see Changed). With
  `exclude`, `cavities --cast` warns when such residues were left out of the
  walls by `--selection protein` (`polymer_hetero_residues_excluded` in the
  atom-selection record).
- `benchmarks/timing_trajectory.py`: run time, CPU time and peak memory of
  whole trajectory runs (CREVICE channel profile and region volume at several
  grid spacings, HOLE on every frame through mdahole2, MDpocket), one process
  per run, median of repeats, frames per second; a system is described by a
  small JSON file, so any trajectory can be timed with one command.
- `benchmarks/`: a reproducible benchmark suite with curated input lists
  (PDB entry, assembly, atoms removed, axis or seed provenance and the reason
  for each entry) and scripts that fetch the inputs, run CREVICE and each
  comparator with matched atoms, radii and axis, and write one CSV per
  comparison plus summary tables: channel profiles against HOLE (11 channel
  structures), the geometric conductance estimate against measured
  single-channel conductances, enzyme tunnels against CAVER, pocket volumes
  against pyKVFinder and POVME, a trajectory pocket volume against MDpocket,
  the sensitivity of the automatic enclosure probe, and run times. Comparators
  are installed by a script, not vendored. Summary in the documentation page
  "Benchmarks against other tools". These are software comparisons on curated
  inputs, not biological validation.

### Changed

- Channel profile radii are measured at the exact top of each slice's
  clearance hill. Before, the centre of each slice moved from its best grid
  point by one step per halving (four halvings) and could stop short of the
  local maximum (on 1GRM by up to about 0.03 Å), so radii shifted slightly
  with the grid spacing, the number of samples and where grid points fell.
  The centre now climbs until no move improves the clearance (to 0.0001 Å),
  follows ridges between two atoms at any angle, and ends at the point
  equidistant from three atom surfaces that surround it. It still climbs the
  hill that holds the best grid point and does not jump to another hill of
  the slice. Radii, minimum radius and continuous bottleneck increase
  slightly: the 1GRM reference minimum radius (`report`, 0.25 Å grid, 101
  samples) is 1.3372 Å instead of 1.3302 Å, and the quick-start
  `crevice profile 1GRM` gives 1.337 Å instead of 1.324 Å. Results built on
  the profile change with it: the fingerprint conductance estimate (1GRM in
  1 M KCl: 367 instead of 363 pS), hydration regions that follow the
  profile, and lateral exit legs, which start at the capped mouth's centre,
  with their entry and exit cast segments (3UKM: exit 2 is 391.1 Å³ instead
  of 593.5 Å³). Channel casts are unchanged. On the benchmark channels the
  per-plane agreement with HOLE, which also maximises in-plane, improves
  (RMSD 0.002–0.009 Å instead of 0.004–0.016 Å with `simple.rad`), and for
  aquaporin-1 (1J4N) the automatic probe now ties a short capped fragment
  with the through channel and reports the fragment (`benchmarks/README.md`).
  `metadata.section_refinement` records the method and its
  settings; `--refinement-steps` (default 4) is now the minimum number of
  step halvings, and 0 still keeps the grid-point centres. See "Slice
  centres" on the profile tool page.
- `crevice profile` also tries the window-bridged sections when the
  resampled slices join up only through a path narrower than the path found
  at discovery by more than one grid spacing, and keeps the wider path. With
  the converged centres, a pocket in the wall next to a slice where the lumen
  touches the search window could otherwise be joined instead of the lumen
  (4HFI at some sample counts: a 5 Å sideways detour, minimum radius 1.84 Å
  instead of 2.59 Å). Profiles that join up through the lumen are unchanged.
- Residues deposited as HETATM but part of a polymer chain (D-amino acids,
  selenomethionine, phosphorylated and other modified residues, caps such as
  ACE) are now protein for PDB-format files, as they already were for mmCIF
  files read with Gemmi. A HETATM residue counts as polymer when the file
  lists it in MODRES, or when it is peptide-bonded (its N or C within 1.75 Å
  of a C or N of another residue of the same chain) into a run of residues
  that contains an ATOM record or whose names all appear in the chain's
  SEQRES. Waters, ions and other ligands stay heteroatoms. The same rule
  applies to the built-in mmCIF reader, to mmCIF files without `_entity`
  types, and to MDAnalysis input, where peptide-bonded residues outside the
  MDAnalysis `protein` selection join it. The input report lists the
  residues included (`polymer_hetatm_residues`, `hetero_definition:
  group_pdb_except_polymer`) and the command prints a note. Results for PDB
  files with such residues change; for 1GRM the PDB file now gives the same
  272 protein heavy atoms as the mmCIF file (154 before), so `cavities --cast
  1GRM.pdb` gives 257.000 Å³ like the mmCIF file (181.875 Å³ before) and
  `profile 1GRM.pdb --exclude-hetero` resolves the channel. mmCIF results
  read with Gemmi are unchanged. `--hetero-polymer exclude` restores the
  0.3 behaviour.
- Every `plot_*` function returns the `matplotlib.figure.Figure` instead of
  the output path, and the path is optional (omit it to get the figure only).
  Saved images are byte-identical to 0.3.3.
- The command line has nine commands instead of 25: `fetch`, `profile`,
  `cavities`, `paths`, `residues`, `report`, `trajectory`, `region` and
  `view`. Related analyses are modes of one command: `fetch --example NAME`,
  `profile --fingerprint`, `cavities --cast`, `cavities --tunnels`,
  `residues --network`, `residues --evidence`, `residues --features`,
  `report` (the former `publish`), `report --analyze`, `report --suite`,
  `report --benchmark`, `trajectory --cavities`, `trajectory --region
  DEFINITION`, `trajectory --water`, `trajectory --track`, and
  `region init|prepare|compare`. Each mode keeps the options and defaults of
  the command it replaces and writes byte-identical outputs; only the
  recorded command line differs. `crevice --help` lists the nine commands and
  `crevice COMMAND --MODE --help` the options of one mode. See
  `docs/getting-started/upgrading-0.4.md` for the full mapping.
- Settings files (`--print-config`/`--config`) and `crevice.config.settings`
  accept the 0.4 spelling of a command (`"report"`, `"cavities --cast"`) as
  well as the 0.3 name, which is still what settings files and manifests
  record. No settings key was renamed.
- Output folders are portable between machines and operating systems. Paths
  recorded in manifests, run records, scene and metadata JSON, region and
  comparison records and suite and benchmark summaries are written relative to
  the file that records them, with `/` separators on every platform (before:
  absolute paths in the writing system's form). Inputs outside the output
  folder keep an absolute path with `/` separators next to their SHA-256; the
  command line, input arguments and settings are recorded as typed. `crevice
  view`, `region-compare`, `hydration --cavity-results` and the Python API
  resolve the paths against the recording file and still read 0.3.x folders
  with absolute paths. `crevice.config.run` returns absolute file paths. Only
  path strings change; every number and every other output is unchanged. See
  "Recorded paths" in the outputs documentation.
- Generated viewer scripts (PyMOL `.pml`, VMD `.vmd`/`.tcl`, ChimeraX `.cxc`
  and loader `.py`, the `profile --pymol` and `report` sphere scenes, path
  scenes) no longer contain any absolute path of the machine that wrote them.
  Each data file is named relative to the script's folder (normally just its
  file name) and is looked for next to the script, then in the working
  directory; when neither has it the script stops with an error naming the
  file (before: the writing machine's absolute path was tried last). A folder
  therefore keeps working when moved, renamed or copied to another machine.
  An input outside the output folder (`profile --pymol` on a structure
  elsewhere) is named by a relative path such as `../inputs/prot.pdb` (by
  its file name alone when the two share no folder below the root). The
  PyMOL sphere scenes write their rendered PNG next to the script. Only the
  script text changes; every number and every other output is unchanged.

### Deprecated

- The 0.3 command names (`publish`, `cast`, `tunnels`, `network`,
  `residue-evidence`, `features`, `fingerprint`, `analyze`, `static-suite`,
  `benchmark`, `cavity-trajectory`, `region-trajectory`, `hydration`,
  `track-cavities`, `region-init`, `region-prepare`, `region-compare`,
  `fetch-example`) still work as aliases that run the same code and print a
  one-line note on standard error. They will be removed in 1.0.

### Removed

- `--legacy-outputs` (deprecated in 0.3) and the Python `outputs="legacy"`
  value, which reproduced the CREVICE 0.2 file set. Use `--all`
  (`outputs="all"`) or `--outputs`. A 0.3 settings file that records
  `legacy_outputs: false` still loads; `true` is refused with a message.

### Fixed

- `crevice profile` no longer depends on the number of samples when the lumen
  just touches the edge of the sideways search window in a slab thinner than
  the sample step. Such slabs broke the resampled path, so a channel could
  resolve at 81 samples and fail at 101 or 187 ("Channel continuity failed").
  When the resampled slices would otherwise not join up, a slice that touches
  the window edge is now accepted if it is enclosed in a window twice as wide;
  a real gap in the wall still breaks the channel. Profiles that resolved
  before are unchanged. New metadata: `window_bridged_samples` and
  `window_bridging`.
- `crevice trajectory` (and `crevice.trajectory.analyze_trajectory`,
  `profile_timeseries`, and the `--permeation` channel taken from the
  per-frame profiles) no longer stops the whole run when a fixed `--origin`
  has too little clearance in one frame, for example because an atom has
  moved onto it. That frame is recorded as unresolved, with the reason in
  `profile_status`/`profile_reason` and the clearance at the origin in the
  frame's `enclosure_probe` record, and the run continues; with automatic
  probe choice the per-frame fallback is tried first. A warning gives the
  number of such frames and their indices, also stored in the trajectory
  metadata as `origin_clearance`. Frames that resolve are unchanged. An
  origin without clearance on the first (reference) frame is recorded the
  same way as a reference frame whose channel does not resolve: no axis or
  probe can be fixed, so no frame is profiled, the outputs are written and
  the command exits 0 with a warning (`origin_clearance` then lists the
  reference frame with `reference_frame: true`); a profile-defined
  `--permeation` channel then stops with the same "no channel profile was
  resolved" error as for an unresolved reference channel.
  `--profile-errors raise` still stops at the first such frame, the
  reference frame included. `crevice profile` and `crevice report` still
  treat an origin without clearance as an input error. The new
  `crevice.sections.OriginClearanceError` (a `ValueError`) and
  `crevice.trajectory.OriginClearanceWarning` identify the case.

### Known limitations

- `crevice trajectory --cavities` and `--region` keep every frame's atoms and
  per-frame record in memory until the run ends, so peak memory grows with
  the frame count: about 7 MB per frame (7.5 GB for 1000 frames) on a GLUT1
  membrane simulation, whatever the grid spacing. Analyse long trajectories
  in frame ranges.
- Trajectory channel-profile timings against HOLE are not in the benchmark
  results yet; they follow with a channel simulation.

## [0.3.3] - 2026-10-19

### Fixed

- `crevice view` (and `crevice.view`) opens an output directory written on
  another operating system, for example a Windows bundle copied to Linux or
  macOS. Manifests record absolute paths in the writing system's form; when
  those paths do not exist, the file is found by name in the bundle directory,
  and that name is now read with either path separator. Previously such a
  bundle opened with no layers. Output files are unchanged.
- Two tests failed on Windows because they compared paths containing
  backslashes as raw text or as a regular expression; they now pass there, and
  Linux runs exercise the same case.

## [0.3.2] - 2026-10-19

### Added

- `crevice paths --probe-radius auto` lists the routes it leaves out: every
  route found at a candidate probe that is distinct (distinct-route rule)
  from all routes of the chosen result on its side, with its width, the
  probes that found it, the probe to rerun with, its mouth, end type, length,
  bottleneck and lining residues (from the lattice route). They are recorded
  in `settings.probe_selection.left_out_routes` and in a new
  `*_path_left_out.csv` (automatic probe only; header only when none), and
  the command prints how many were left out and which `--probe-radius`
  reports the widest. The chosen probe, the branches and every existing
  CSV, figure and scene file are unchanged (the JSON only gains the new
  keys); a fixed probe writes nothing new.
- macOS and Windows are tested automatically: the fast test suite runs on
  both, on Python 3.10 and 3.13, for every pull request and every change to
  the main branch. Support for these platforms is new; publishing a release
  does not wait for these jobs.
- A [Limitations](docs/getting-started/limitations.md) page collects the
  caveats that apply across the tools (geometry is not validated biology,
  chosen axes, atomic radii and atoms without radii, missing hydrogens in
  static structures, grid, probe and margin dependence, the automatic probe
  rules, the order-of-magnitude conductance estimate, unresolved profiles and
  explicit waters), and the tool pages link to it. The hydration,
  residue-evidence and publish pages note that directional hydrogen bonds
  need explicit hydrogens.

### Fixed

- Fingerprint `nearest_lining_residue`: when two lining residues are equally
  close to a sample (symmetric walls, for example 1GRM), the first in residue
  order is reported. Before, the choice could change between runs.
- Worker processes (`--workers` in `paths`, `cavity-trajectory`,
  `region-trajectory` and `track-cavities`) are started with `spawn` on macOS
  and Windows instead of `fork`, which is unsafe on macOS; Linux still forks.
  Results do not depend on the start method (checked by tests that force
  `spawn` on Linux).
- Text files are read and written as UTF-8 with Unix line endings on every
  platform. Before, Windows used its locale encoding, which cannot encode
  symbols such as ≤ and would misread UTF-8 radius and settings files.
- `crevice --help` and messages no longer fail with `UnicodeEncodeError`
  when output goes to a stream that cannot encode symbols such as ≤ (for
  example redirected output on Windows); such characters are escaped.
- `region-prepare` records the absolute path of a trajectory or topology on
  another drive than the output directory (Windows), instead of failing to
  build a relative path; relative paths are written with `/` separators.

### Performance

- Faster without changing any result: every output file is byte for byte the
  same as in 0.3.1, apart from the run-time fields that `crevice paths` records
  about itself (`settings.probe_selection` `search_s` and `timing_s`). Measured
  on one core (median of three runs): `region-trajectory` 1.8× faster (20
  GLUT1 frames, 90 → 50 s), `paths` 1.6× on a GLUT1 membrane frame
  (124 → 77 s) and 1.2× on 3UKM, `publish` 1.3–1.4×, `profile --lateral-exits`
  on 3UKM 1.25× (90 → 72 s). `cavity-trajectory` in rolling mode is unchanged.
  The changes: reference-region clearances are computed only where they are
  used, and the obstacle padding bound uses an exact pruned search; the lateral
  exit search computes segment clearances in batches per lattice block; the
  `paths` route search runs on plain Python lists and decides overlapping routes
  with an exact early test; OpenDX maps format each distinct value once.
- `scripts/timing.py` times a fixed set of commands (`publish` and `profile` on
  1GRM and 3UKM, `region-trajectory`, `cavity-trajectory` and `paths` on a GLUT1
  trajectory, `paths` on 3UKM). It writes wall time, CPU time, peak memory, the
  CREVICE version, the CPU count and the settings to a CSV; `--quick` runs a
  subset (see CONTRIBUTING).

## [0.3.1] - 2026-10-16

### Changed

- `crevice paths --probe-radius auto` (the default; Python
  `probe_radius="auto"`): the probe is chosen per structure, and per side with
  `--axis`. The probes of `profile`'s enclosure ladder (0.5–3.0 Å) are
  searched on one shared clearance field, bulk and exposure computation, from
  one start; probes at or above the widest route width found at the smallest
  probe are pruned (no route can exist there); the route sets are grouped
  (same routes under the distinct-route rule, widths within max(0.05 Å, 2 %))
  and the smallest probe of the set found at the most probes is used. A narrow
  filter (3UKM) gets 0.5 Å, a wide vestibule a larger probe that leaves out
  narrow side routes seen only at small probes. Candidates run in parallel
  (`--workers`, default up to 4; results do not depend on it). The choice, the
  reason and every candidate are recorded in `settings.probe_selection` and
  `*_path_probes.csv`, branches and `*_paths.csv` carry their probe, and the
  command prints the choice. A number (`--probe-radius 0.8`) gives exactly the
  fixed-probe result. `--min-enclosure` is not varied with the probe.

### Fixed

- `crevice view` on a data-only trajectory run directory (the 0.3 default)
  now explains that there is no scene to view and how to write one
  (`--outputs default,hydration` or `--all`), instead of a generic error.
- The `publish` summary line counts the files actually written to the
  output directory.

### Documentation

- The documentation site describes the 0.3 defaults throughout: a "New in
  0.3" note and paths/cavity-tracking cards on the landing page, default
  outputs, `--outputs`/`--all`/`--dry-run` and settings files in Basic usage,
  a per-command table of default and `--all` outputs in the Outputs guide,
  updated "What you get" sections on every tool page, and tutorials re-run
  where their output files changed. The `paths` tool page, method note and
  GLUT1 paths tutorial describe the automatic probe.

## [0.3.0] - 2026-10-15

**Breaking change to default outputs; no numerical change.**

### Changed

- Compact default outputs. `publish`, `cast`, `analyze`, `residue-evidence`,
  `hydration`, `trajectory`, `cavity-trajectory` and `region-trajectory` now
  write the manifest, the data (JSON, CSV, NPZ and the measured DX maps), the
  key figures and one scene set each for PyMOL, VMD and ChimeraX. Before/after
  file counts: 1GRM `publish` (samples 101, 0.25 Å grids) 96 -> 40, 4PYP 86 -> 29;
  synthetic cases: `cast` 72 -> 28, `analyze` 42 -> 10, `residue-evidence`
  72 -> 32, `cavity-trajectory` 86 -> 27, `region-trajectory` 80 -> 28,
  `trajectory` 79 -> 15. Every measurement is unchanged.
- The water analyses (water contacts and occupancy, solvent-accessible area,
  water bridges, water density, hydration scenes) are opt-in in those commands
  (`--outputs default,hydration` or `--all`), except `hydration` itself and
  `cavity-trajectory`/`region-trajectory --water-membership`. The typed
  residue–residue interactions (hydrogen bonds, salt-bridge and aromatic
  candidates, residue conformations) still run by default, now separately
  from the water analyses (`crevice.residue_interactions`); their numbers are
  identical to 0.2 (checked on the GLUT1 region trajectory, 1GRM and 4PYP),
  and water bridges and residue–water hydrogen bonds are reported only with
  hydration. `--skip-hydration` alone no longer removes them; add
  `--skip-interactions`. A default-on interaction run that cannot be measured
  (for example an MD input without a periodic box) is recorded as not completed
  instead of failing the command.
- `publish` no longer runs the separate cavity search, tunnel search and
  residue network by default (`--outputs default,cavities,tunnels,network`),
  and the annotated radius figure, the input copy and dummy-atom PDBs, the
  `*_pore_cast.*`/`*_pore_spheres.pml` aliases and `cast`'s `*_end_view.*`
  scenes are opt-in (`figures`, `structures`, `extra-views`).
- The bundle writers keep their Python signatures; called without the new
  `outputs=` argument they still write the complete 0.2 bundle.

### Added

- `crevice paths` and `crevice.paths.find_paths`: curved, branched pathways
  from a start (`--seed X,Y,Z`, `--seed-residues`, or the landmark anchor of
  a `--region` definition) to bulk solvent, without an assumed axis. A
  maximin (widest, then shortest) lattice search ends each route at its
  mouth: the first node in the rolling-probe bulk (6 Å, as `cast` and lateral
  exits) or an exposed node (at least 7 of 26 straight lattice rays reach
  bulk before an atom). Distinct routes follow the lateral-exit separation
  rules, measured beyond the routes' junction; kept routes form a tree with
  junctions and segments. With `--axis` each side of the start is searched
  separately (half-spaces) and a side without a route is recorded as
  unresolved. Centre lines are relaxed toward the clearance maximum without
  narrowing below the lattice bottleneck, and the free-sphere radius is
  measured exactly every 0.25 Å. Each branch reports length, bottleneck
  radius, position and arc length, lining residues (the fingerprint lining
  shell), mouth and end type. Outputs: `*_paths.json`, `*_paths.csv`,
  `*_path_points.csv`, `*_path_lining.csv`, `*_path_junctions.csv`, a
  radius-against-arc-length figure with junctions marked, and PyMOL/ChimeraX/
  VMD scenes with one object per branch (generated, not run in every viewer);
  `--html` writes an interactive view with one layer per branch
  (`crevice.paths.paths_view`). `--trajectory`/`--frames` analyse chosen MD
  frames. Opt-in; no existing command changes.
- `crevice track-cavities` and `crevice.tracking`: persistent cavity
  identities across trajectory frames. Every rolling-probe cavity component
  (optionally within `--radius` of `--centre` or a region's landmark anchor)
  is measured on one aligned, fixed lattice; components of consecutive
  measured frames are linked by voxel Jaccard index (`--link-jaccard`, 0.2)
  or containment (`--link-containment`, 0.5), continued one-to-one in
  decreasing-overlap order, and births, deaths, splits and merges are
  recorded. Outputs: event, per-identity time series (volume, centroid,
  lining residues), lifetime and per-frame CSV tables, a JSON summary and a
  volume/lifetime figure with events marked. Memory is bounded (previous
  frame only, chunked reading); `--workers` runs frames in parallel.
- Documentation: tool pages, method notes, CLI pages and API entries for
  both, and a GLUT1 tutorial (curved paths and cavity tracking).
- `--outputs LIST` (file kinds `key-figures`, `figures`, `pymol`, `vmd`,
  `chimerax`, `viewers`, `scenes`, `viewer-html`, `structures`, `extra-views`;
  analyses `hydration`, `interactions`, `cavities`, `tunnels`, `network`,
  `fingerprint`; `default`, `none`; `--outputs help`), `--all` and `--dry-run`
  on the bundle commands. The resolved plan is printed before the work (on a
  terminal or with `CREVICE_PROGRESS=1`; always with `--dry-run`) and recorded
  in the manifest. `--all` keeps every guard and records skipped prerequisites
  (no invented profile). The defaults are defined in one table,
  `crevice.outputs.COMMANDS`.
- Typed run settings shared by the CLI and Python (`crevice.config`:
  `RunSettings` with `input`, `geometry`, `radii`, `outputs`, `display`,
  `trajectory`, `hydration` and `method` sections, `settings()`, `run()`),
  validated before any input is read. `--print-config` and `--config FILE`
  (JSON) on every command. Bundle manifests gain a `run` record: version,
  command line, effective settings and their sources, units, input SHA-256 and
  the output plan.
- `crevice.static_workflow`: `compute_static_workflow` / `compute_rolling_cast`
  measure without writing; `export_static_workflow` / `export_rolling_cast`
  write. `write_static_publication_bundle` and `write_rolling_probe_bundle`
  are now thin wrappers; their files are byte-identical to 0.2.

### Deprecated

- `--legacy-outputs` reproduces the 0.2 file set exactly (tested on every
  synthetic case). It is a transition aid for the 0.3 series, prints a
  deprecation warning and will be removed in a later minor release. See
  `docs/getting-started/upgrading-0.3.md` ("Upgrading from 0.2 to 0.3") for
  the migration.

- Documentation: the site presents 0.2.0 as one release. New tool page for
  interactive views (`crevice view`), method notes for the pore fingerprint
  definitions and the interactive view surfaces, performance tips, progress,
  `--quiet` and `--debug` in Basic usage, the `view` extra and parallel tests
  (`pytest -n auto`) in Installation, cross-links between `profile`,
  `fingerprint`, `publish --fingerprint` and `view`, and a changelog page
  covering 0.1.1 to 0.2.0. No code or output changes.

## [0.2.0] - 2026-10-14

### Added

- Interactive 3D views. `crevice.view(OUTDIR)` (or in-memory results:
  `frame`, `cast`, `segments`, `profile`, `lining`, `waters`) returns a
  `CreviceView` with the protein cartoon, the ENTRY/LUMEN/EXIT (or single)
  cast surfaces, hidden lining-residue sticks, a hidden profile centre line
  and, for `region-trajectory --water-membership` outputs, the member waters
  of a chosen saved frame; each is a layer with a checkbox. `.show()` displays
  it in Jupyter through py3Dmol (new optional extra `crevice[view]`),
  `.toggle(name)` changes layers and `.save_html(path)` writes one
  self-contained HTML file. New command `crevice view OUTDIR [-o FILE]
  [--open] [--show LAYER] [--hide LAYER] [--snapshot N] [--cdn]`. Surfaces are
  the 0.5 isosurfaces of the display fields already written for the native
  viewers, so they match the PyMOL/VMD/ChimeraX display surfaces. HTML is
  written only on request; no analysis command writes it.
- The 3Dmol.js 2.5.5 build (BSD-3-Clause) is vendored in
  `crevice/_viewer_assets/` with its licence; HTML viewers inline it (about
  0.54 MB) and work offline, or load it from a CDN with `--cdn`.
- Test markers `slow`, `native` and `realdata` (assigned in
  `tests/conftest.py`), a fast suite (`pytest -m "not slow"`), pytest-xdist
  in the `test` extra, and a fast pull-request CI job. The full suite stays
  the release gate.
- `crevice fingerprint` and `crevice.fingerprint`: a pore fingerprint along
  one path coordinate *s* (Å) of a resolved channel. It combines the radius,
  a lining-hydrophobicity profile (Wimley–White whole-residue octanol scale,
  sign reversed so that positive means hydrophobic, Gaussian kernel along *s*
  with σ set by `--hydrophobicity-bandwidth`, default 3 Å), lining chemistry
  per ENTRY/LUMEN/EXIT segment, the exit legs and, with `--trajectory`, the
  radius spread over frames and the water-oxygen count, density and occupancy
  along a fixed reference path. It also reports a HOLE-style geometric
  conductance estimate *G* = 1/(ρ ∫ ds/πr²), with bulk resistivity
  `--electrolyte` (default 150 mM KCl, 0.532 Ω m) or `--resistivity`, plus
  the access-resistance and HOLE-corrected values. The conductance is labelled
  as an order-of-magnitude estimate, not a measurement. The command writes
  `PREFIX_fingerprint.csv`, `.json` and `.png` (plus `_frames.csv` for
  trajectories). `publish --fingerprint` writes the same files inside the
  bundle. Existing outputs and measurements are unchanged.

### Changed

- Faster channel profiles, with bit-identical results. The section-plane
  free-node and edge tests, point and segment atom clearances and the
  lateral-exit lattice search are now evaluated in batched NumPy/KD-tree
  operations that perform the same floating-point operations in the same
  order as before; enclosed sections are labelled with SciPy connected
  components whenever every edge test is symmetric (otherwise the previous
  flood fill runs). The automatic enclosure-probe ladder shares the
  probe-independent frame data (spatial index, projected atoms, memoised
  clearances) between its probes. On the recorded benchmarks (single
  thread, shared machine) `crevice profile` with the automatic probe took
  1GRM 9.9 s → about 2.3 s, 3UKM `--lateral-exits` 140 s → about 40-50 s and
  1OED 98 s → about 18 s; canonical `publish` runs and every output file are
  byte-identical to 0.1.2.
- `cavity-trajectory` and `region-trajectory` now use several worker
  processes by default (`--workers` omitted: min(4, available CPUs,
  frames), reduced when the available memory is short). Results do not
  depend on the worker count; the bundle records the count used
  (`settings.workers`). The fixed regional grid is built once before the
  workers start, and element inference is memoised per topology.
- New `SpatialIndex.nearest_surface_values` and
  `SpatialIndex.segment_clearances` batch queries (values identical to the
  scalar methods).

## [0.1.2] - 2026-10-13

### Changed

- Default figure resolution is now 200 dpi for every command and Python
  writer (it was 400 dpi for `profile`, `residues`, `cavities`, `network`,
  `trajectory`, `publish`, `analyze` and `static-suite`, and 240-300 dpi
  elsewhere): runs are quicker and files smaller. Use `--dpi 400` (Python
  `dpi=400`) for print or publication figures. The PyMOL `cmd.png` call in
  generated profile scripts records the same DPI as metadata only; the fixed
  3200x2400 `crevice_render` helpers are unchanged. Measurements are unchanged.
- Failed downloads now say what failed and why: `fetch-example` names the file,
  its URL and, for HTTP 404, that the asset is probably not attached to the
  GitHub release (suggesting `--base-url` or `--source-dir`); structure and
  AlphaFold DB fetches ask you to check the identifier on HTTP 404 and suggest
  a local file or `--offline` on network errors.
- Errors print as one `crevice: error: ...` line (no longer quoted for unknown
  example names), followed for common cases by a `crevice: hint: ...` line;
  when no through-channel resolves, the hint suggests `--axis`/`--origin`,
  `--lateral-exits`, `--enclosure-radius`, or `cast`/`cavities` for spaces
  that are not channels. An unresolved `publish` or `trajectory` run prints the
  same advice as a note on standard error. Ctrl-C exits with status 130.
- The periodic `cavity frames completed=...` and `hydration frames
  completed=...` lines on standard output are replaced by the progress
  display below.

### Added

- Progress on standard error for long runs: the frames of `trajectory`,
  `cavity-trajectory`, `region-trajectory` and `hydration --trajectory`, and
  the automatic enclosure-probe ladder. It is shown only while standard error
  is a terminal, never in files or pipes unless `CREVICE_PROGRESS=1` (plain
  lines every 10%); `-q/--quiet` or `CREVICE_PROGRESS=0` turns it off. Built in
  (`crevice.progress`), no new dependency; worker processes never print.
- `--debug` (or `CREVICE_DEBUG=1`) on every command prints the full traceback
  of an error.
- Documentation, citation and package metadata point to
  <https://crevice.readthedocs.io> and the Zenodo concept DOI
  [10.5281/zenodo.23215587](https://doi.org/10.5281/zenodo.23215587); the
  README has DOI, PyPI, documentation and test badges.

## [0.1.1] - 2026-10-07

### Added

- Example data: `crevice fetch-example NAME` / `crevice.examples.fetch_example` download
  hash-verified, cached example datasets. `glut1-excerpt` is a 21-frame all-atom
  excerpt (0–100 ns, every 5 ns) of a GLUT1 N45Q/E329Q/N411Q membrane simulation
  (CHARMM36, GROMACS 2021.5; Tris omitted), licensed CC-BY-4.0, with a ready-made
  region definition. A new tutorial walks through a region trajectory with water
  membership on it.
- Channel casts are split into ENTRY, LUMEN and EXIT segments
  (`crevice.cast_segments`). The LUMEN is the existing axial cast between the
  mouths (unchanged `total_volume`, `*_volume.dx`, profile); each ENTRY/EXIT is
  the space-filling, probe-swept vestibule beyond a mouth out to the
  bulk-solvent boundary set by `--exit-bulk-radius` (an outer boundary, not a
  width limit): one per open axial mouth, one per lateral exit leg at a capped
  mouth. Labels: with one capped end, its legs are EXITs and the open end is
  the ENTRY; otherwise the axis start is the ENTRY. `publish --entry-end
  start|end` (Python `entry_end`) overrides; the labels are geometric, not a
  transport direction. Segment volumes are reported separately:
  `metadata.cast_segments` and `segments_total_volume_A3` in the cast JSON and
  manifest, `profile_status.cast_segment_volumes_A3`, `*_cast_segments.csv`,
  `*_<segment>_cast.dx`. Not applied to rolling-probe casts or the
  unresolved-profile fallback (no axis or mouths).
- Lining residues per segment: residues with any atom centre within
  `--lining-cutoff` (default 3.3 Å) of the segment's grid points, in
  `*_lining_residues.csv`, as `lumen_lining`/`lining_segments` columns of
  `*_residue_contacts.csv` and `*_network_nodes.csv`, and as hidden-by-default
  stick objects `crevice_<segment>_lining` plus selections
  `crevice_<segment>_lining_sel` (PyMOL), representations toggled by
  `crevice_lining` (PyMOL, VMD) and ChimeraX named selections. No labels.

### Changed

- Documentation site reorganised into Home, Installation, Basic usage,
  Analysis tools (grouped by task), Tutorials, command-line reference, API
  reference, Citing and Changelog, rewritten in a plainer, friendlier voice,
  with one "Interpreting results" note per tool and tutorial. New Furo theme
  colours from CREVICE's cast palette, a logo, and card thumbnails on the home,
  tools and tutorials pages. The releasing, documentation and contributing
  pages are no longer part of the site (contributor and documentation-build
  notes are in `CONTRIBUTING.md`).
- Command-line reference: an index of commands grouped by task, one compact
  page per command generated from the parser, and shared option families
  (structure input, atomic radii, figures, channel-profile and hydration
  settings) documented once. sphinx-argparse is no longer a documentation
  dependency.
- API reference grouped by topic; its summary tables now show the linked
  name of each function or class (the name column was empty because MyST
  parsed autosummary's reStructuredText name cells as Markdown).
- `crevice profile`, `cavities` and `tunnels` help text and the
  `crevice.channels`, `crevice.cavities` and `crevice.tunnels` module
  summaries now describe CREVICE's own methods instead of naming other
  programs. Behaviour is unchanged.

- Viewer scenes of a channel cast draw each segment as its own object with its
  own colour: `crevice_entry_N` yellow `#f0d43a`, `crevice_lumen` teal,
  `crevice_exit_N` rust `#c2410c` (PyMOL objects, VMD molecules, ChimeraX
  models). Lateral exit legs are therefore no longer joined to the channel
  surface in the channel colour. The display continuation (`--cast-extension`)
  is dropped at an end that has a segment. `scripts/check_pymol.py` accepts the
  segmented scenes.

- Lateral exit legs (`--lateral-exits`) are cast: each leg gets a probe-swept
  cast of kind `lateral_exit` (`crevice.channel_exits.lateral_exit_casts`),
  bounded by the capped mouth plane and by bulk solvent, drawn in the viewer
  scenes so the widening towards each portal is visible (as separate EXIT
  segment objects, see below). Leg volumes are reported separately (`metadata.lateral_exit_casts`
  in the cast JSON and manifest, `lateral_exit_<end>_<leg>` rows in
  `*_void_cast.csv`, `profile_status.lateral_exit_cast_volumes_A3`,
  `*_exit_casts.dx`); the axial channel volume and profile are unchanged.
- `--mouth-guides` and `--exit-centre-lines` (and
  `crevice.presentation.display_guides`) opt back in to mouth rings, profile
  mouth bands and exit-leg centre lines.

- AlphaFold DB identifiers (`AF-P02920-F1`, `AF-P02920-F1-model_v6` or the
  download file name) are accepted wherever a structure is, and by `fetch`.
  Models come from AlphaFold DB (the latest version, looked up through its API,
  unless one is given), are cached under their AlphaFold DB name with
  provenance, and are checked against `_entry.id` or the `DBREF` UniProt
  accession. Input reports flag AlphaFold files as predicted models whose
  B-factor column is pLDDT. New worked example: an AlphaFold DB model.
- `crevice.radii.write_radius_template` writes an editable CSV radius file
  starting from the default set, and `RadiusSet.has_radius`
  tells whether a set gives an atom a radius.
- Flat CSV copies of the nested summary statistics that were JSON only:
  `*_cavity_statistics_summary.csv` (`cavity-trajectory`,
  `region-trajectory`), `*_water_membership_summary.csv` and
  `*_water_membership_strata.csv` (`--water-membership`),
  `*_hydration_summary.csv` (`hydration`) and `comparison_summary.csv`
  (`region-compare`). Each has one row per interval statistic (volume, each
  residue's metric, each contact or shared-water pair, each count series):
  `quantity` (JSON path), `item` (residue or pair), frame counts, mean, SD,
  median, 2.5/97.5% quantiles, extremes, half means, statistical
  inefficiency, effective frames, interval status/method/level and the
  pointwise and simultaneous mean bounds, plus one `value` row per
  correlation. Python: `crevice.io.summary_statistics_rows` and
  `write_summary_statistics_csv`. The JSON files are unchanged.

- Atomic radius sets throughout: every command that measures geometry takes
  `--radii {default,bondi,hole,charmm_like,PATH}` and every Python analysis
  that uses atomic radii takes `radii=` (a preset, a radius file or a
  `RadiusSet`; `None` = the set in effect, by default `DEFAULT_RADII`). Radius
  files may be JSON, CSV or HOLE `.rad` (`VDWR` records read with HOLE's
  column layout and first-match wildcard rules); JSON/CSV files may set
  `ion_radii`. One context mechanism (`crevice.radii.use_radii`) carries the
  set to every nested analysis and, explicitly, to `cavity-trajectory` worker
  processes.
- **Every output records its radius set**, default runs included: `radii`
  (name, source, file SHA-256, citation, table hash, overrides, ion radii) in
  result metadata, manifests and JSON outputs, the settings of
  `cavity-trajectory` statistics and trajectory hydration, and beside every
  CSV (`residues` without `--json` writes `<stem>_provenance.json`).
  `crevice.radii.radius_set_from_provenance`, `same_radius_set` and
  `reconcile_recorded_radii` rebuild and compare recorded sets.
- **Region definitions store their radius set** (schema version 2, `radii`).
  `region-prepare` writes it; `region-trajectory` and
  `hydration --cavity-results` measure with the recorded set; a different
  `--radii`, or `region-compare` of runs with different sets, is an error
  unless `--allow-radii-mismatch` is given (recorded as `radii_check`).
  Schema version 1 definitions still load and are read as the default set.
- **Per-frame enclosure-probe fallback in `trajectory`** (Python
  `analyze_trajectory(probe_fallback=...)`, CLI
  `--probe-fallback/--no-probe-fallback`). When the probe pinned on the
  reference frame does not resolve a frame, that frame is retried with the
  automatic choice made on it (same axis and origin). On by default for the
  automatic probe, off for an explicit probe. Each frame records
  `enclosure_probe` (source `pinned`/`fallback`/`none`, probe); the frames CSV
  gains `enclosure_probe_source`; `metadata.enclosure_probe.fallback` counts
  and lists fallback frames; profile distributions pool fallback frames and
  count them.
- Force-field ion names are recognised when a file has no element column,
  by residue and atom name together: CHARMM36 `SOD` (Na), `POT` (K), `CLA`
  (Cl), `CAL` (Ca), `MG`, `LIT`, `CES`, `ZN2`/`ZN`, `BAR`, `RUB`, `CD2`/`CD`;
  GROMACS/AMBER `NA`, `K`, `CL`, `CA`, `ZN`, `Na+`, `K+`, `Cl-` and others
  (`crevice.radii.ION_NAME_ELEMENTS`, sources in the inputs guide). Explicit
  element columns still win.
- Docs: new method page "Atomic radii"; ion-name table in the inputs guide;
  `--radii` in the tool pages.

- Automatic enclosure probe for `profile` and every command that builds a
  profile (`--enclosure-radius auto`, now the default; Python
  `enclosure_radius=None`). CREVICE resolves the channel at each probe of a
  0.5–3.0 Å ladder, groups the results into channels, and uses the smallest
  probe of the channel that resolves at the most probes (at least two). The
  choice, every probe tried and the reason are recorded in
  `metadata.enclosure_probe_selection` and the publish manifest
  (`profile_status.enclosure_probe`); if no channel resolves at two probes the
  profile is unresolved and the error lists the probes and reasons. An
  explicit number behaves exactly as before. `static-suite`, `benchmark` and
  `trajectory` use it too (see Changed); `cast` keeps its 0.8 Å rolling
  probe.
- `--lateral-exits` reports every distinct exit leg of a capped end
  (`metadata.exits[end].legs`, `leg_count`), for example both C2-related
  portals of TWIK-1, instead of breaking the tie. Exits are ranked by their
  width beyond the mouth sample's inscribed sphere, then by route length, and
  are distinct when their exit points are more than twice the bulk-probe
  radius apart and their routes, away from the start, stay more than one bulk
  radius apart. The first leg can therefore differ from the single leg
  reported before (the mouth no longer ties every route). All legs are drawn
  in the scenes.
- The two profile radius plots draw each lateral exit leg as a bluish-green
  dash-dot continuation beyond its mouth, against path length along the leg.

- `profile`/`publish`/`analyze` `--lateral-exits` (Python `lateral_exits=True`):
  opt-in support for capped channels. An end whose straight axial exit is
  blocked is accepted only if a widest free path to bulk (rolling-probe
  definition, `--exit-bulk-radius`, `--exit-spacing`) exists. The exit leg is
  reported separately (`metadata.exits`, `path_type`,
  `path_bottleneck_radius_A`, manifest `profile_status.path_type`) and drawn
  as a blue centre-line tube in the viewer scenes. Without the option all
  outputs are unchanged.

### Changed

- Channel-mouth guides are off by default: no orange rings in the PyMOL, VMD
  and ChimeraX scenes and no orange mouth bands or lines on profile plots.
  Mouth positions remain in the profile JSON, scene JSON and manifests.
- Exit legs are drawn as casts by default; the thin blue centre-line tubes need
  `--exit-centre-lines`.
- Non-channel casts (cavity, rolling-probe and dominant-region casts and the
  unresolved-profile fallback) are violet (`#a855f7`) in every viewer, and the
  width-profile lines of `cavity-trajectory` use the same violet; resolved
  channel casts stay teal. `scripts/check_pymol.py` and `scripts/check_vmd.py`
  accept either cast colour.

- Atoms that get no radius from the radius set in force (no
  `RESNAME:ATOMNAME`, atom-name, ion, HOLE or element entry) are now excluded
  when a PDB or mmCIF file is loaded, with an `UnrecognisedElementWarning` that
  explains how to supply radii (`--radii FILE`, `radii=`), and are recorded in
  the input report per element and per `RESNAME:ATOMNAME`. Previously such
  atoms (for example Gd) were kept with the 1.70 Å default. MD selections
  containing them now stop with the same explanation and a selection hint;
  hydration environments and obstacle selections drop them with a warning.
  `load_structure`/`load_structure_report` take `radii=`. Structures whose
  atoms all have radii, including every bundled benchmark, are unaffected.
- Deuterium (`D`) is treated as hydrogen: the hydrogen radius (unless a set
  lists `D`), removed by the default hydrogen filter and by the alignment fit
  selection. Previously it was a 1.70 Å heavy atom.
- **Recognised ion residues get CHARMM36 radii by default.** The default
  radius set (`crevice.radii.DEFAULT_RADII`, preset `default`) is the standard
  element table plus, for recognised monatomic ion residues only (residue
  *and* atom name in the ion table, e.g. `SOD`/`SOD`, `CLA`/`CLA`, `ZN2`/`ZN`,
  GROMACS or crystallographic `NA`/`NA`, `ZN`/`ZN`, `CA`/`CA`), the CHARMM36
  Lennard-Jones Rmin/2 from `toppar_water_ions.str` (`crevice.radii.ION_RADII`:
  Li 1.2975, Na 1.41075, Mg 1.185, K 1.76375, Ca 1.367, Rb 1.90, Cs 2.10, Ba
  1.89, Zn 1.09, Cd 1.357, Cl 2.27 Å). Every other atom, including C-alpha
  `CA` and metals inside other residues, keeps its element radius; Cu, F, Br, I
  ions keep theirs. Results change only where ion residues are obstacles or
  SASA environment atoms (for example GLUT1 region trajectories with
  `obstacle_selection: not resname TIP3`). The `bondi` preset now means the
  element table for every atom (ions as neutral atoms, the previous default);
  `charmm_like` gains the ion radii. Default outputs now record `radii`, so
  default manifests and JSON files are no longer byte-identical to earlier
  versions; numerical data are unchanged for structures without ion residues.

- Network chord diagrams (`network --chord-png`, `publish`, `static-suite`)
  put their edge-class legend in its own band below the whole circle,
  residue names included, so it can no longer overlap a residue name (it
  overlapped the lowest names of larger networks such as 4PYP). The figure is
  slightly taller; the circle, nodes, edges and labels are unchanged.
- `profile` always writes its per-sample table, as `<stem>.csv` beside the
  `-o` JSON (like `cavities`, `tunnels` and `network`); `--csv PATH` now only
  chooses a different path. Before, the CSV was written only with `--csv`.
- **`static-suite`, `benchmark` and `trajectory` choose the enclosure probe
  automatically by default** (`--enclosure-radius auto`; Python
  `enclosure_radius=None` for `run_static_benchmark_suite`); before, they
  used a fixed 0.8 Å. A number, for example `--enclosure-radius 0.8`, keeps
  the previous behaviour. `static-suite` and `benchmark` choose per system and
  record `enclosure_radius_A` and `enclosure_probe_mode` in their CSVs
  (`benchmark` also `enclosure_probe_reason`; `static-suite` system summaries
  the full `enclosure_probe` record). `trajectory` chooses **once**, on the
  reference frame, and passes that probe explicitly for every frame (no
  per-frame re-selection), as `analyze_trajectory` already did; the choice and
  reason are printed and recorded in `metadata.enclosure_probe` of the output
  JSON (also new in the Python result) and in a new `enclosure_radius_A`
  column of `<stem>_frames.csv`. `cavity-trajectory` and `region-trajectory`
  build no channel profile and are unchanged. `cast --probe-radius` stays
  0.8 Å: it defines the cast volume itself rather than the channel wall, so
  it is not chosen automatically (explained in the `cast` help and page).
- `static-suite` sensitivity rows keep each system's enclosure probe
  (`enclosure_radius_A` column) and a measurement probe that does not pass
  the channel now gives a `status: unresolved` row with its reason instead of
  failing the whole system. With the default probes (0, 1.0, 1.4 Å) the 1.4 Å
  row of 1GRM is unresolved (narrowest radius about 1.33 Å), and 1GRM now
  completes.
- **The `hole` radius preset is now HOLE's own `simple.rad`** (HOLE 2.3.1;
  AMBER united-atom radii of Weiner et al. 1984: C 1.85, O 1.65, S 2.00,
  N 1.75, H 1.00, P 2.10 Å, matched by atom name, unmatched atoms an error).
  It was previously the standard table with only hydrogen set to 1.00 Å.
- **Element inference for ion names (GRO and other files without elements).**
  CHARMM `SOD` was read as S (1.80 Å) and is now Na (radius: see the CHARMM36
  ion radii above); `POT` P → K,
  `CAL` C → Ca, `CES` C → Cs, `BAR` B → Ba, `LIT`/`RUB` unknown → Li/Rb,
  `CD` in residue `CD2` C → Cd, and GROMACS `RB`/`CS` are now Rb/Cs. `CLA`,
  `NA`, `K`, `MG`, `ZN` and `CA` ions were already correct. Analyses that
  include such ions as obstacles or SASA environment atoms (for example GLUT1
  region trajectories with `obstacle_selection: not resname TIP3`) can change.
- `crevice.radii.custom_radii_set` validates keys and radii and accepts
  `base=`; `atom_vdw_radius` takes an optional `radii` argument.

- **Outputs are CSV first; no HTML, no cast preview, no tunnel figure.**
  Every tabular dataset is now written as CSV with units in the column names
  (`_A` = Å, `_A2` = Å², `_A3` = Å³, `_ps`, `_degrees`). New tables:
  `*_void_cast.csv`, `*_cavities.csv`, `*_tunnels.csv`,
  `*_tunnel_points.csv`, `*_network_nodes.csv`, `*_network_edges.csv`,
  `*_connectivity.csv`/`_groups.csv`, `*_features.csv`, trajectory
  `<stem>_frames.csv`/`<stem>_profiles.csv`, `*_hydration_frames.csv`,
  `*_hydration_region_frames.csv`, `*_residue_conformation_frames.csv`,
  `*_interaction_edge_frames.csv`, `*_cavity_section_frames.csv`,
  `*_cavity_residue_frames.csv`, `*_residue_evidence_partners.csv`,
  `--network-json` `<stem>_residues.csv`, `*_review_landmarks.csv`,
  `paired_observations.csv` and `benchmark` `<stem>.csv`. The single-analysis
  commands (`cavities`, `tunnels`, `network`, `features`, `trajectory`) write
  their CSV beside the `-o` JSON. JSON remains for manifests, provenance, full
  structured records read by other commands and viewer scene definitions (see
  "Data files" in the outputs guide). Numbers are unchanged (1GRM publish:
  minimum radius 1.3301888073 Å, cast 292.40625 Å³).
- Removed from default outputs: `*_analysis.html`, region-review
  `index.html` and `*_analysis_report_data.json` (their values are in the
  CSV/JSON files); `*_cast_preview.png` (`cast` and the `publish` fallback;
  the viewer scenes are the quality view of a cast); `*_tunnel_summary.png`
  (`publish`, `static-suite`, `analyze --png`); and duplicate JSON copies of
  CSV tables (`publish`/`static-suite` `*_residue_contacts.json`, `analyze`
  `*_residues.json` and `*_features.json`, `*_hydration_mobility.json`,
  `*_profile_sensitivity.json`).
- Figures: the residue-contact figure has a legend naming the contact roles
  its colours encode (bottleneck, bottleneck-nearby, lining, nearby, with
  their gap definitions) and an explained influence-score axis. The network
  summary now ranks residues by residue-residue contacts, stacked by contact
  class with a legend, on an axis that states the rule, for example "Residue
  contacts (degree: residues with atom-centre distance ≤ 4.5 Å)"; the region
  pseudo-node is no longer a bar. Network chord edges are now coloured by the
  interaction names the network actually writes (previously every residue
  edge fell through to grey) and the legend lists only drawn classes.
- JSON unit text uses Å (`water oxygens per Å³`; membership `units`), and the
  CLI help strings of the edited options use Å.

- Default enclosure probe: automatic instead of a fixed 0.8 Å (see Added).
  Profiles that resolved at 0.8 Å can change where the automatic rule picks a
  different probe: the 1GRM quick-start command (`crevice profile 1GRM.pdb`,
  81 samples, 0.5 Å sections) now uses 0.75 Å and reports a minimum of 1.324 Å
  instead of 1.328 Å; the canonical 1GRM settings (0.25 Å sections, 101
  samples) still choose 0.8 Å and are unchanged. Pass `--enclosure-radius 0.8`
  to reproduce earlier results.
- `metadata.exits[end]` of a lateral (capped) end now holds a `legs` list;
  per-leg fields (points, radii, bottleneck, exit point, length, vertices)
  moved into the legs. Scene JSON `exit_paths` entries gain a `leg` rank.
- The profile radius plots no longer draw a marker at every sample (line and
  fill only; the bottleneck dot stays). The grey exterior-clearance line is
  not drawn at a capped end.
- Section discovery (`SectionGeometry.sections`) is vectorised with NumPy
  using the same arithmetic; results are identical and large search grids are
  10–20 times faster.

  **Migration.** Rename columns when reading older CSVs: profile `x,y,z,
  radius, raw_clearance, axis_position` → `x_A, y_A, z_A, radius_A,
  raw_clearance_A, axis_position_A`; residue contacts `min_distance,
  mean_distance` → `min_distance_A, mean_distance_A`; `--distribution-csv`
  `coordinate, mean_radius, ...` → `coordinate_A, mean_radius_A, ...`;
  `static-suite` summary and sensitivity columns gain `_A`/`_A3`. Read
  residue contacts from `*_residue_contacts.csv` instead of the JSON copy.
  `tunnels --png`/`--dpi` and `--annotate` on `tunnels` were removed, and
  `crevice.plot_tunnel_summary` and `crevice.plot_void_cast` no longer exist;
  plot `*_tunnels.csv` or open the viewer scenes. `region-prepare` prints the
  review scene and landmark table instead of `index.html`, and its result has
  `review_landmarks_csv` instead of `review_html`.
- A profile whose resampling loses continuity now names the first axial
  position that could not be reached and mentions wall openings wider than the
  enclosure probe.


- Tunnels: each path point's `t` (JSON `axis_position`) is now the cumulative
  path length in Å from the tunnel start, like explicit-path profiles, instead
  of the step number; the step number remains the point `index`. This applies
  to `crevice tunnels`, the tunnels in `analyze`, `publish`, `static-suite` and
  `trajectory`, and `crevice.find_tunnels`/`tunnel_profile`. Every other tunnel
  field is unchanged (checked on 1GRM: identical apart from this field; PDB
  output byte-identical). `profile_distribution` still pools only axial
  profiles and now says why it refuses a path profile.
  (`crevice.analysis.find_tunnels`, the underlying grid search, still returns
  step numbers.)
- Python benchmark helpers (`benchmark_path`, `fetch_benchmark_structure`,
  `fetch_benchmark_record`, `fetch_all_benchmark_structures`) now default to
  mmCIF (`extension="cif"`), like `fetch_structure` and the `--format` default
  of `fetch`, `benchmark` and `static-suite`. Pass `extension="pdb"` for a
  PDB-format cache.


### Fixed

- `crevice.analysis.find_tunnels` (the grid engine behind
  `crevice.find_tunnels`) now also reports each tunnel point's `t` as the
  cumulative path length in Å rather than the step number.
- CLI help: `--samples` now says it is a minimum (connected profiles add
  points to keep axial steps ≤ 0.75 Å); profile options state Å units.

- `profile`: where a plane holds both the lumen and a small enclosed pocket in
  the wall that ties with it, the path now follows the widest connected route
  (largest bottleneck) instead of section discovery order. Previously the
  reported minimum radius could depend on the sample count and section
  spacing: on 1GRM some settings, including the quick-start defaults, gave
  0.84–0.87 Å from a one-point wall pocket instead of about 1.33 Å. Profiles
  that did not pass through such a pocket are unchanged.
- Element inference: an explicit element column that holds any real
  periodic-table symbol is now kept as written. Previously a two-letter element
  missing from the radius table was cut to its first letter, so mercury (`HG`)
  became hydrogen and was removed by the hydrogen filter, and `CD`/`GD` became
  carbon/`G`. Without an element column, ligand atoms such as `CAB` or heme `NA`
  are no longer read as calcium or sodium; `CA`/`NA`/`CO`/`NI` mean a metal
  only for a single-atom residue of the same name. Radii were added for further
  elements from Bondi (1964) (for example Hg, Cd, Ag, Au, Pt, Pd, Pb, Tl, Si,
  As, noble gases) and Mantina et al. (2009) (for example Al, Rb, Cs, Sr, Ba);
  existing radii are unchanged. Elements with no tabulated radius keep their
  symbol, use 1.70 Å, and are listed in the input report
  (`unsupported_radius_elements`, `radius_note`) with a warning. Results change
  only for structures containing these elements or, without element columns,
  such atom names.
- Accession identity check: a fetch of an extended accession such as
  `pdb_00001grm` was compared with the file's `_entry.id` after upper-casing
  only, so it failed against the classic `1GRM` that RCSB files state (a strict
  download raised an error). Classic and extended forms of the same entry now
  match, and a cache entry without provenance records the extended ID in its
  normalised lower-case form.
- `crevice trajectory --inspect` no longer requires `-o/--output`; it prints to
  the terminal. Analysis runs without `-o` now stop with a clear error.
- Static hydration (used by `analyze`, `cast`, `publish`, `residue-evidence`):
  a focus residue that is present but has no non-HETATM heavy atom stopped the
  run with "Hydration focus contains unknown protein residue identities" (for
  example `crevice analyze 1GRM.pdb --axis auto`, whose D-amino acids and
  modified ends are HETATM in the PDB file). Such residues are now listed in the
  hydration JSON as `settings.untyped_focus_residues` with a reason and are not
  measured; identities absent from the structure are still an error.
- Figures: length units in the profile, landmark, cavity-summary and
  tunnel-summary plots (axis labels, value call-outs, mouth labels and the PNG
  `Description` metadata) read "Å"/"Å³" instead of "A"/"A^3".
- Built-in structure readers: a residue deposited only with alternate
  locations other than `A`/`1` (for example only `B` and `C`) was dropped
  entirely. PDB and built-in mmCIF input now keep blank locations plus the
  first alternate location of each residue, the rule the Gemmi reader already
  used. The bundled PDB and cached mmCIF inputs load identically.
- Built-in mmCIF reader: `chain_ids`/`--chain-ids` was ignored and author chain
  IDs were always used. It now honours the option (default `label`, as for
  the Gemmi reader), falling back per row to the other column when one is
  null. With `--parser builtin`, ligands can therefore get their own chain ID
  (for example BNG in 4PYP moves from chain A to B, matching Gemmi). Reports
  now include `chain_id_namespace` and `zero_occupancy_policy`.
- Rolling-probe cast metadata: `enclosure_definition` described the
  dominant-mode use of `enclosure_fraction` even for `selection_mode="all"`,
  where it is a hard crop of the probe centres. The text now states the rule
  that was applied for the mode used (or that the test was not applied when the
  fraction is 0), and `enclosure_required_rays` is recorded. Cast geometry is
  unchanged.

## [0.1.0]

Initial public release.

### Added

- Structure intake: PDB and mmCIF with model and chain selection; the
  entity-aware Gemmi mmCIF loader when `crevice[structures]` is installed, with
  a built-in parser as fallback; GRO snapshots and MD trajectories through
  MDAnalysis, with atom-selection, frame-range and periodic-boundary reports.
- RCSB download by accession (`fetch`, or any structure argument), with
  format validation, atomic caching, SHA-256 provenance sidecars and
  cache verification.
- Geometry: connected HOLE-like channel radius profiles with continuous
  atom-clearance checks (`profile`); HOLLOW-like void casts and rolling-probe
  cavity casts with dominant-region selection and optional seeding (`cast`);
  enclosed-cavity detection (`cavities`); CAVER-like widest-path tunnel search
  (`tunnels`).
- Residues: profile-lining annotation (`residues`), channel/cavity-aware
  residue interaction networks (`network`), and measured-boundary residue
  attribution with nonlocal contact partners (`residue-evidence`), including
  `--stick-residues all|top:N|IDS|@FILE` to choose the residues drawn as
  sticks.
- Trajectories: aligned through-channel profile distributions with
  batch-means mean intervals (`trajectory`); all-frame cavity volumes,
  sectional widths, changing boundary residues, contacts and motion
  (`cavity-trajectory`); physical-obstacle selections and lattice-phase
  controls.
- Named regions: versioned, hashed region definitions with landmark proposals,
  review overlays and paired comparisons (`region-init`, `region-prepare`,
  `region-trajectory`, `region-compare`).
- Hydration: explicit residue-water contacts, geometric solvent-accessible
  area, occupancy, sampled persistence, aligned water density maps, typed
  interaction candidates and conformation histories (`hydration`, and standard
  in the workflow commands).
- Instantaneous-cavity water membership (`--water-membership` on
  `cavity-trajectory` and `region-trajectory`), paired per frame with the
  fixed-reference water count.
- `publish`: a complete static-structure bundle; when no unique through-profile
  resolves it writes a rolling-probe cast, records the unresolved status and
  still completes the requested cavity, tunnel and network analyses.
- `--smooth X` constrained display smoothing (default 0.4 Å) for `cast` and
  `publish` surfaces; measured grids, volumes and profiles are unaffected.
- Exports: JSON, CSV, PDB and OpenDX data, publication figures, and PyMOL, VMD
  and ChimeraX scene scripts sharing one viewer structure.
- Documentation site (Sphinx) with a page per tool and method notes.

### Known limitations

- Benchmark entries are not curated; axes and regions are chosen by the
  analysis or the user.
- Channel profiles require a passage that is monotone along a proposed
  direction with two open ends; branched or folded paths are not profiled.
- Trajectory mean intervals are approximate and assume stationary,
  representative sampling.
- The networks written by `publish` and `analyze` use the low-level network
  defaults (surface gap, heteroatoms excluded), which differ from
  `crevice network`.
- `region-compare` does not compare instantaneous-cavity water membership.
