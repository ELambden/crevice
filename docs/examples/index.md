# Tutorials

These tutorials work through real, public structures from download to
figures. Each one shows the commands, what they print and the files and
pictures you get, so you can follow along or simply read. The structures are
downloaded from the RCSB PDB or AlphaFold DB the first time you run a command.

::::{container} crevice-cards

:::{container} crevice-card
![](images/1grm_cast_chimerax.png)

**[1GRM: pore radius profile and channel cast](1grm-profile-cast.md)**

Measure the gramicidin A channel, then write a bundle with its 3D cast and allosteric network. *About 1 min.*
:::

:::{container} crevice-card crevice-exit
![](images/3ukm_cast_exits_chimerax.png)

**[3UKM: a capped channel with side exits](3ukm-lateral-exits.md)**

Follow the TWIK-1 pore out through its side portals, with the default and a fixed enclosure probe. *A few minutes.*
:::

:::{container} crevice-card
![](images/1oed_profile.png)

**[1OED: a wide pore with gaps in its wall](1oed-pore-domain.md)**

See how the per-slice enclosure probe copes with a leaky pore domain. *About 2 min.*
:::

:::{container} crevice-card crevice-violet
![](images/4pyp_residue_context_chimerax.png)

**[4PYP: a cavity and the residues around it](4pyp-cavity-residues.md)**

Cast the inward-open GLUT1 cavity and find the residues that form its wall. *About 2 min.*
:::

:::{container} crevice-card crevice-entry
![](images/1grm_profile_annotated.png)

**[Atomic radii and figure text](custom-radii-annotate.md)**

Compare radius sets, use your own radius file, and add labels to figures. *Under 1 min.*
:::

:::{container} crevice-card crevice-exit
![](images/1grm_nmr_profiles.png)

**[A first trajectory: the 1GRM NMR ensemble](trajectory-nmr-ensemble.md)**

Profile a channel in every frame and summarise it, from the command line and Python. *Under 1 min.*
:::

:::{container} crevice-card crevice-violet
**[An AlphaFold DB model](alphafold-model.md)**

Fetch a predicted structure by its identifier and cast its interior. *Under 1 min.*
:::

:::{container} crevice-card
![](images/glut1_excerpt_volume_waters.png)

**[A membrane MD trajectory: water in the GLUT1 sugar site](glut1-trajectory.md)**

Download a short excerpt of a GLUT1 membrane simulation, measure a named region in every frame, and count the waters inside it. *About 2 min, plus an 11.8 MB download.*
:::

:::{container} crevice-card crevice-entry
![](images/3ukm_interactive_view_thumb.png)

**[Explore results interactively](explore-interactively.md)**

Turn any output directory into a 3D view with layer checkboxes, in Jupyter or as one offline HTML file. *Under 1 min.*
:::

:::{container} crevice-card
![](images/1grm_fingerprint.png)

**[Pore fingerprints: 1GRM, 3UKM and GLUT1](pore-fingerprint.md)**

Radius, lining hydrophobicity, chemistry, water and a geometric conductance estimate along a channel. *About 10 min.*
:::

:::{container} crevice-card crevice-violet
![](images/glut1_f10_paths.png)

**[Curved paths and cavity tracking in GLUT1](glut1-paths-tracking.md)**

Trace the widest routes from the sugar site to the solvent on either side, and follow the site's cavity through every frame. *A few minutes, using the GLUT1 excerpt.*
:::

:::{container} crevice-card
![](images/aqp4_permeation_positions.png)

**[Water through an aquaporin: AQP4 permeation](aqp4-water-permeation.md)**

Count water molecules crossing the AQP4 pore in a 20 ns membrane simulation, and derive pd, pf and the free-energy profile along the pore. *A few seconds, plus a 10 MB download.*
:::

:::{container} crevice-card
![](images/ompf_permeation.png)

**[Ions through a porin: OmpF current and conductance](ompf-ion-permeation.md)**

Count K⁺ and Cl⁻ crossing the three OmpF pores under an applied field, with the membrane as the reference, and turn the counts into a current and conductance per pore. *A few seconds, plus a 7 MB download.*
:::

::::

Every command and Python block was run and the numbers were copied from that
run. Viewer images were rendered in the viewer named in the caption. The pages aren't executed when the documentation is
built, so your numbers may differ slightly with a newer version or different
settings, and that's part of the lesson: the settings are part of the result.
Times are rough guides, for one CPU core of a desktop computer.


## Running all the tutorials yourself

From a checkout of the source repository, with CREVICE installed:

```bash
bash examples/run_worked_examples.sh results/worked-examples
```

The script downloads the structures into `results/worked-examples/.crevice/pdb`
and runs every command of these pages in its own subdirectory, writing each
command's output to `commands.log`. It needs network access for the
downloads, about 15 minutes and about 50 MB of disk space.

## Examples with known answers

The `examples/` directory of the source repository also contains scripts that
use mathematical atom walls with known answers rather than proteins, so they
need no downloads:

| Script | What it shows |
| --- | --- |
| `examples/geometry_demo.py` | a synthetic channel analysed as a short trajectory: profile distribution, void cast and viewer bundle, with a manifest of parameters and file hashes |
| `examples/connectivity_validation.py` | continuous-path connectivity across grid spacings and offsets on synthetic walls (a 48-case sweep with JSON and figures) |

```bash
python examples/geometry_demo.py --output results/geometry-demo
python examples/connectivity_validation.py --output results/connectivity-check
```

```{toctree}
:hidden:

1grm-profile-cast
3ukm-lateral-exits
1oed-pore-domain
4pyp-cavity-residues
custom-radii-annotate
trajectory-nmr-ensemble
alphafold-model
glut1-trajectory
explore-interactively
pore-fingerprint
glut1-paths-tracking
aqp4-water-permeation
ompf-ion-permeation
```
