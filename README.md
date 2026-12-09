# CREVICE

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23215587.svg)](https://doi.org/10.5281/zenodo.23215587)
[![PyPI](https://img.shields.io/pypi/v/crevice.svg)](https://pypi.org/project/crevice/)
[![Documentation](https://readthedocs.org/projects/crevice/badge/?version=latest)](https://crevice.readthedocs.io)
[![Tests](https://github.com/ELambden/crevice/actions/workflows/tests.yml/badge.svg)](https://github.com/ELambden/crevice/actions/workflows/tests.yml)

**Cavity and Residue Environment Visualisation, Interaction and Connectivity
Evaluation**

CREVICE is a Python package and command-line tool for measuring pores,
channels, cavities and routes to bulk solvent in protein structures and molecular dynamics
(MD) trajectories, and for describing the residues and water that surround
them. It combines ideas from HOLE, HOLLOW, CAVER and 3V in one workflow and
writes numerical tables, figures and matching PyMOL, VMD and ChimeraX scenes.

With CREVICE you can:

- measure **through-channel radius profiles** with continuous atom-clearance
  checks and an automatically proposed or user-supplied axis;
- fill **pockets, cavities and channels** with atom-clear probe spheres and
  export the measured binary map and a smoothed display surface;
- search for **enclosed cavities** on a clearance grid and trace **curved,
  branched routes** from a site to bulk solvent;
- identify the **residues that form a measured boundary**, their nonlocal
  contact partners and the allosteric network around a channel or cavity
  (direct contacts with it, and the network contacts that link the rest of the
  protein to them);
- follow a cavity through an **MD trajectory**: aligned per-frame volumes,
  sectional widths, changing boundary residues and contacts, with approximate
  uncertainty on means;
- measure **hydration**: explicit water contacts, solvent-accessible area,
  water density, typed interactions and water inside the instantaneous cavity;
- define, version and compare **named regions** over identical frames.

Every analysis runs from the `crevice` command or from Python.

## Installation

CREVICE needs Python 3.10 or newer.

```bash
python -m pip install crevice
```

NumPy, SciPy, MDAnalysis, Matplotlib, scikit-image and numba (compiled
kernels for channel profiles) are installed automatically. Optional extras add libraries used by specific features:

| Extra | Adds | Used for | Without it |
| --- | --- | --- | --- |
| `structures` | Gemmi | entity-aware mmCIF reading | built-in mmCIF parser |
| `hydration` | MDTraj | DSSP secondary structure in hydration reports | DSSP reported as unavailable |
| `networks` | NetworkX | weighted residue paths (`crevice.connectivity`) | those functions raise an error naming the extra |
| `ml` | scikit-learn | PCA in `crevice.ml.reduce_dimensions` | column truncation, which is not PCA |
| `science` | all of the above | the complete optional feature set | |
| `test` | pytest and the optional libraries the tests use | running the test suite | |

For example: `python -m pip install "crevice[science]"`.

PyMOL, VMD and ChimeraX are separate programs and are not installed by pip.
CREVICE writes scene scripts for them.

## Quick start

Structures can be given as a local file (PDB, mmCIF or GRO), an RCSB
accession or an AlphaFold DB identifier (for example `AF-P02920-F1`); remote
entries are downloaded once and cached with a provenance record.

```bash
# Radius profile of the gramicidin A channel (table also written as 1GRM_profile.csv)
crevice profile 1GRM --axis auto -o 1GRM_profile.json --png 1GRM_profile_radius.png

# 3D cast of the dominant interior cavity of GLUT1, with viewer scenes
crevice cavities --cast 4PYP --out-dir 4PYP_cast

# One structure: profile, cast, lining residues, typed residue interactions,
# key figures and PyMOL/VMD/ChimeraX scenes (--all adds the
# network, hydration, every figure and an HTML view; --dry-run shows the plan)
crevice report 1GRM --out-dir results/1GRM --prefix 1GRM
```

The same profile from Python:

```python
from crevice import annotate_residues, load_structure, pore_profile

frame = load_structure(".crevice/pdb/1GRM.cif")  # cached by the command above, or any local file
profile = pore_profile(frame, axis="auto", samples=81)
contacts = annotate_residues(frame, profile.points)

print(profile.min_radius, profile.bottleneck.nearest_residue)
for contact in contacts[:5]:
    print(contact.residue, contact.role, round(contact.min_distance, 2))
```

Python functions return result objects and do not write files; writers such as
`crevice.write_profile_json` and plots such as `crevice.plot_profile_radius`
are called separately.

## Tools

| Command | Question it answers |
| --- | --- |
| `profile` | How wide is a through-channel along its axis? (`--fingerprint`: lining chemistry, water and a geometric conductance estimate along it) |
| `cavities` | Are there enclosed grid voids? (`--cast`: what 3D space does a pocket, cavity or channel occupy?) |
| `paths` | Which curved or branched widest routes lead from a seed, residues or region to bulk? |
| `residues` | Which residues line a sampled profile? (`--network`: which residues touch each other and the channel? `--evidence`: which residues form a measured cavity boundary, and which residues contact them? `--features`: descriptors) |
| `report` | A complete static-structure bundle in one run (`--analyze`: selected analyses; `--suite`, `--benchmark`: batch runs) |
| `trajectory` | How do through-channel profiles and contacts vary across frames? (`--cavities`: a cavity's volume, widths and boundary residues over an MD run; `--region DEFINITION`: a named, versioned region; `--water`: where are explicit waters, and how exposed are residues?; `--track`: cavity identities, births and deaths) |
| `region` | `init`, `prepare`, `compare`: define, check and compare named regions |
| `fetch`, `view` | Downloads and example datasets; an interactive 3D HTML view |

Run `crevice <command> --help` for every option (`crevice cavities --cast --help` for one mode). The
CREVICE 0.3 command names (`cast`, `publish`, `cavity-trajectory` ...) still work as deprecated aliases;
see [Upgrading to 0.4](docs/getting-started/upgrading-0.4.md).

A trajectory example (GRO/XTC or any format MDAnalysis reads):

```bash
crevice trajectory --cavities system.gro run.xtc \
  --reference-volume-dx pocket_volume.dx --geometry-mode reference-region \
  --probe-radius 1.4 --region-margin 2 --spacing 0.2 --axis 0,0,1 \
  --max-frames 1100 --workers 4 --out-dir trajectory-results --prefix system
```

The reference map must be a measured binary map (`*_volume.dx` from `cavities --cast` or
`report`) in the first frame's coordinates. `--max-frames` is a guard against
loading too many frames by accident, not a stride.

## Outputs

Workflow commands write a directory with a `*_manifest.json` that lists every
file, the input provenance and the parser that ran. Typical outputs are:

- CSV tables for every dataset you would analyse (profiles, cast regions,
  residues, cavities, paths, networks, per-frame trajectory and hydration
  series, statistics), with units in the column names (`radius_A`,
  `volume_A3`, `time_ps`); JSON only for manifests, provenance, full
  structured records read by other commands and viewer scene definitions;
- a measured binary OpenDX map (`*_volume.dx`), from which every volume, radius
  and residue attribution is computed, and separate smoothed display maps and
  meshes (`--smooth X`, default 0.4 Å, changes the picture only);
- figures (radius profiles, residue contacts with a contact-role legend,
  network summaries and chords, trajectory distributions; 200 dpi by default,
  `--dpi 400` for print), clean by default (`--annotate` adds titles and labels);
- PyMOL (`.pml`), VMD (`.vmd`/`.tcl`) and ChimeraX (`.cxc`) scenes that share
  one viewer PDB, with `crevice_render` / `*_render.cxc` for high-resolution
  images. Keep the whole output directory together. HTML is written only
  when you ask for an interactive view (`report --all`, `paths --html` or
  `crevice view`).

Unresolved, unavailable and zero are kept distinct: a method that cannot give
a defensible answer records its status and reason instead of a number.

## Scope and interpretation

CREVICE measures geometry. Please read its results with these limits in mind:

- **Geometric output is not biological validation.** A cavity, path, volume,
  radius or residue ranking is a measurement under stated settings (grid
  spacing, probe radii, atom selection, alignment). None of the bundled
  benchmark entries is curated, and CREVICE does not decide which space is
  biologically relevant.
- **Results depend on parameters.** Check sensitivity to grid spacing, probe
  radius and region definition before interpreting a number, and report the
  settings with it. Requested grids are never coarsened silently.
- **Unresolved is not closed.** If no unique two-ended channel is found, the
  profile is reported as unresolved; that does not show the protein is closed.
  Missing water in a static structure is not evidence of a dry pocket.
- **Contacts and correlations are associations.** Allosteric networks, motion
  correlations and hydration statistics identify candidates for follow-up,
  not causal pathways or residues that control transport.
- **Trajectory uncertainty is approximate.** Mean intervals assume stationary,
  representative sampling and exclude force-field, grid and probe errors.
  Frame-range bands describe fluctuations, not confidence in the mean.
- **Viewer scenes should be inspected.** A generated scene is not checked just
  because CREVICE wrote it; open it in the viewer before relying on it.

Each command's documentation page states its method, assumptions, parameters,
outputs, testing status and known limitations.

## Documentation

The full documentation (installation, quick start, one page per tool, method
notes, CLI and Python API reference) is at <https://crevice.readthedocs.io>.
Its sources are in [`docs/`](docs/index.md); to build them locally:

```bash
python -m pip install . -r docs/requirements.txt
python -m sphinx -b html docs docs/_build/html
```

## Contributing

Contributions, bug reports and careful reports of results that look wrong are
welcome. See [CONTRIBUTING.md](CONTRIBUTING.md) and the
[code of conduct](CODE_OF_CONDUCT.md). To run the tests:

```bash
python -m pip install -e ".[test]"
python -m pytest -q -rs tests
```

## Citing CREVICE

A paper is in preparation:

> Lambden, E., Findlay, H. and Booth, P. J. *CREVICE: Analysis and
> Visualisation of Protein Cavities, Channels, and Residue Interaction
> Networks.* In preparation.

Until it is published, please cite the software using
[CITATION.cff](CITATION.cff) and give the version you used. Please also cite
the methods and tools your analysis relies on (for example HOLE, HOLLOW, CAVER,
3V and MDAnalysis).

## Licence

CREVICE is released under the [MIT licence](LICENSE).
