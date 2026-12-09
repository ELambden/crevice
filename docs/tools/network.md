# Allosteric networks

`crevice residues --network` builds the allosteric network of a channel or
cavity: a map of the residues that touch the channel and of the contacts that
link them to the rest of the protein. It keeps two kinds of contact apart:

- **Direct contacts** join the channel to the residues that line it or form its
  bottleneck. These residues act on the pore directly.
- **Network contacts** join one residue to another. Through them, residues away
  from the pore reach the direct-contact residues, so they can govern the pore
  and what passes through it indirectly.

It can also trace the shortest routes through the network contacts outwards from
the direct-contact residues.

## Quick start

```bash
crevice residues --network 1GRM -o 1GRM_network.json --png 1GRM_network.png --chord-png 1GRM_chord.png
```

```python
from crevice import (annotate_residues, build_cavity_network, load_structure,
                     network_metrics, pore_profile)

frame = load_structure(".crevice/pdb/1GRM.cif")
profile = pore_profile(frame, axis="auto")
contacts = annotate_residues(frame, profile.points)
network = build_cavity_network(frame, profile, contacts=contacts, include_hetero=True)
print(network_metrics(network)["density"])
```

The Python functions leave heteroatoms out, so pass `include_hetero=True` as
above to match the command.

## How it works

- **Nodes** are residues. With `--region profile` (the default) the channel is
  added as a node too. This needs a resolved profile; `--region none` leaves
  the channel out and gives the network contacts only.
- **Direct contacts** link the channel node to the residues that line it or
  form its bottleneck, as found by [`residues`](residues.md). Their edge class
  is `region_` followed by the residue's role (`region_lining`,
  `region_bottleneck`, ...).
- **Network contacts** join residues within `--cutoff` (4.5 Å). The command
  measures the closest heavy-atom centres by default
  (`--contact-metric center`); `surface` measures the gap between atom
  surfaces instead.
- **Network contact labels** sort contacts into simple classes by distance and
  residue type: `salt_bridge_candidate` (formally charged side-chain atoms within
  4.0 Å, the same definition as the typed interactions; protonation comes from
  residue names, so HSP/HIP and CYM count and LYN, ASH and GLH don't),
  `oppositely_charged_residue_contact`, `hydrophobic_residue_contact`,
  `polar_residue_contact` and `distance_contact`. They don't assign hydrogen
  bonds or energies; for typed chemical interactions, see
  [Hydration](hydration.md).
- **Paths.** `--connectivity-json` and `--connectivity-png` find weighted
  paths through the network contacts outwards from the direct-contact residues
  (needs the `networks` extra). A residue's `hops_to_lining` is the number of
  network contacts on its shortest route to a direct-contact residue (0 for the
  direct-contact residues themselves).
  `--remove-residue` repeats the search without a residue, and
  `--residue-groups groups.json` lets you summarise by helix or strand.

In Python, the region you pass to {func}`crevice.build_cavity_network`
decides which points residues are measured against: a profile gives
its path points, a cast {class}`~crevice.models.VoidComponent` its sample
points, and a {class}`~crevice.models.Cavity` only its centre.

## Options you'll use most

| Option | Default | What it does |
|---|---|---|
| `--cutoff` | 4.5 Å | contact distance |
| `--contact-metric` | `center` | `center` (heavy-atom centres) or `surface` (gap between atom surfaces) |
| `--region` | `profile` | add the channel as a node with its direct contacts, or `none` |
| `--png`, `--chord-png` | none | contact bar chart and chord diagram |
| `--connectivity-json`, `--connectivity-png` | none | paths from the direct-contact residues |

All options are listed under [`crevice residues --network`](../reference/cli/residues.md).

## What you get

- **`-o network.json`** with **`network_nodes.csv`** and
  **`network_edges.csv`** beside it: every residue with its position, group and
  number of contacts, and every contact with its class, distance and closest
  atoms. Direct contacts are the edges whose class starts with `region_`; all
  other edges are network contacts.
- **`--png`**: the 20 residues with most network contacts, with bars split by
  contact class (purple salt-bridge candidate, orange oppositely charged, green
  hydrophobic, teal polar, grey other). Direct contacts aren't counted here.
- **`--chord-png`**: a chord diagram of the 24 most-connected nodes, with the
  channel in red and residues in blue; direct contacts are red and network
  contacts are coloured by class.
- **`--connectivity-json`/`--connectivity-png`**: the paths as tables, and a
  figure placing residues in columns by how many network contacts away from
  the direct-contact residues they are.

:::{admonition} Interpreting results
:class: crevice-interpret

A contact means two residues are close in this one structure; it doesn't show
that the interaction is stable or favourable (follow it over a
[trajectory](trajectory.md) for that). The allosteric network maps the routes
by which residues could act on the pore; a route or a high centrality is a
candidate for follow-up (dynamics, mutation, experiment), not evidence that
an allosteric signal travels along it. One practical catch:
allosteric networks written by `report` (on request, with
`--outputs default,network` or `--all`) and `report --analyze` use the Python defaults (surface
gap, no heteroatoms), not the `crevice residues --network` defaults, so compare networks
only when they were built the same way. Each network records its settings in
`metadata`.
:::
