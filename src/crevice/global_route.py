"""Global widest route through a channel's lumen (the comprehensive check of an axial profile).

The axial profile (:mod:`crevice.adaptive_channel`) keeps one centre per plane, which is how HOLE and CREVICE
report a channel. A lumen can hold a wider route that runs off the axis or sideways between planes, which one
centre per plane cannot follow. This module finds the widest route through the same lumen in 3D and reports it
next to the axial profile, without changing it.

Definition (``GLOBAL_ROUTE_DEFINITION``):

- **Lumen domain.** On each of the axial profile's planes, a grid node belongs to the lumen when, at the largest
  enclosure-ladder probe below its clearance (at which it is free), its free component, with the profile's own
  grid graph, does not reach the rim of a square that holds every atom's in-plane disk: it is enclosed by the
  atoms, not by a search window. These are the nodes the profile's own sections are made of. Kept: the nodes within ``GLOBAL_ROUTE_TUBE_A`` (15 Å) of the axial
  profile's centre in their plane, in the part 26-connected, across planes, to those centres. The tube only keeps
  the route in this channel where several channels share a vestibule (the three pores of a porin trimer);
  ``tube_limited`` reports whether a wider route exists within 20 Å, which would mean the tube set the result.
- **Bottleneck.** The largest clearance ``b`` at which domain nodes of clearance at least ``b`` connect the first
  and last planes (the profile's mouths). Planes where the profile's own lumen is not enclosed (thin open slabs,
  ``unenclosed_samples``) are skipped: the route ends at the outermost enclosed planes and steps across inner
  slabs.
- **Route.** Within that spanning set, the path between the end planes of least
  ``sum(step / (clearance - b + 0.1 Å)**2)``: centred in the widest route. Its points are grid nodes; their
  clearances and the clearances of the straight segments between them are exact.

The route is computed by :func:`crevice.pore_profile` with ``global_route=True`` (the default for single
structures) and recorded in ``profile.metadata["global_route"]``; ``wider`` says whether its continuous bottleneck
(every point of the route, and every segment between its points, at least that clear) exceeds the axial profile's
minimum radius by more than ``GLOBAL_ROUTE_MARGIN_A``: then the axial profile understates the channel's bottleneck.
"""

from __future__ import annotations

import math

from . import _kernels
from .geometry import add, scale

#: The global route counts as wider than the axial profile when its continuous bottleneck radius exceeds the axial
#: profile's minimum radius by more than this, Å.
GLOBAL_ROUTE_MARGIN_A = 0.05
#: Largest number of grid nodes per side of a domain plane (the square must hold every atom's in-plane disk).
GLOBAL_ROUTE_MAX_NODES = 1201
#: Domain nodes are kept down to this far below the axial profile's continuous bottleneck clearance, Å.
GLOBAL_ROUTE_FLOOR_BELOW_A = 0.5
#: Largest distance (Å) of a route point from the axial profile's centre in its plane. It identifies the channel
#: where lumens of several channels join (a shared vestibule) without limiting what counts as enclosed; see
#: ``tube_limited``.
GLOBAL_ROUTE_TUBE_A = 15.0
#: ``tube_limited`` is set when a wider route exists within this many times ``GLOBAL_ROUTE_TUBE_A``.
GLOBAL_ROUTE_TUBE_CHECK = 4.0 / 3.0
#: Softening of the centring cost ``step / (clearance - b + this)**2``, Å.
GLOBAL_ROUTE_CENTRING_A = 0.1
GLOBAL_ROUTE_DEFINITION = (
    "lumen domain: on each axial-profile plane where the profile's lumen is enclosed, the grid nodes that, at the "
    "largest ladder probe below their clearance, cannot reach the rim of a square holding every atom's in-plane disk "
    "through the profile's grid graph (eight neighbours, a step free when its segment clears the probe), within 15 A "
    "of the profile's centre in their plane and 26-connected across planes to those centres; "
    "bottleneck: the largest clearance at which domain nodes at least that clear connect the first and last planes; "
    "route: the path between the end planes through that set of least sum(step / (clearance - bottleneck + 0.1 A)^2)"
)


def _domain(tracer, ts, floor):
    """Per-plane lumen-domain nodes: ``[(ii, jj, clearance), ...]`` and the square record."""
    import numpy as np

    spatial = tracer.state.spatial
    if spatial._xyz is not None:
        xyz, radii = spatial._xyz, spatial._radius_array
    else:
        xyz = np.asarray([a.coord for a in spatial.atoms], dtype=float)
        radii = np.asarray([spatial._radii[a] for a in spatial.atoms], dtype=float)
    cells = getattr(spatial, "_exit_cells", None)
    if cells is None:
        cells = spatial._exit_cells = _kernels.atom_cells(xyz, radii)
    ds = tracer.spacing
    ladder = np.asarray(tracer.ladder, dtype=float)
    reach = max((max(abs(x), abs(y)) + r for x, y, _, r in tracer.climber.projected), default=0.0)
    half = reach + ladder[-1] + 2 * ds
    h = min(int(math.ceil(half / ds)), (GLOBAL_ROUTE_MAX_NODES - 1) // 2)
    usable = [q for q in ladder if q < floor]
    floor_probe = usable[-1] if usable else float(ladder[0])
    floor = max(floor, floor_probe + 1e-9)
    u, v = np.asarray(tracer.u, dtype=float), np.asarray(tracer.v, dtype=float)
    state = tracer.state
    planes = []
    for t in ts:
        base = np.asarray(add(tracer.origin, scale(tracer.direction, t)), dtype=float)
        planes.append(
            _kernels.lumen_domain_plane(
                state.px,
                state.py,
                state.pz,
                state.pr,
                float(t),
                h,
                float(ds),
                float(ladder[-1]),
                float(floor_probe),
                float(floor),
                ladder,
                base,
                u,
                v,
                cells,
                float(radii.max()),
            )
        )
    record = {
        "square_half_width_A": h * ds,
        "square_capped": bool(half > h * ds),
        "node_floor_A": floor,
    }
    return planes, h, record


def global_route(tracer, path, probe_radius, axial_bottleneck):
    """The global widest route of the lumen around an axial profile (``GLOBAL_ROUTE_DEFINITION``).

    Parameters
    ----------
    tracer : object
        The profile's tracer (``crevice.adaptive_channel._Tracer``: axis frame, grid, ladder, atoms).
    path : sequence of crevice.adaptive_channel.Lumen
        The axial profile's samples (their planes are the route's planes; their centres seed the domain).
    probe_radius : float
        Measurement probe, Å, subtracted from reported radii.
    axial_bottleneck : float
        The axial profile's continuous bottleneck clearance (smallest segment clearance), Å.

    Returns
    -------
    dict
        The ``global_route`` metadata record: ``status`` (``"computed"`` or ``"not_computed: <reason>"``) and,
        when computed, ``grid_bottleneck_radius_A``, ``bottleneck_radius_A`` (smallest point radius),
        ``continuous_bottleneck_radius_A`` (smallest segment radius), ``axial_min_radius_A``,
        ``axial_continuous_bottleneck_radius_A``, ``wider`` and ``wider_by_A`` (against the axial minimum radius),
        ``tube_limited``, ``largest_offset_from_axial_A`` and ``points`` (position, axial coordinate,
        arc length, radius, clearance, nearest atom serial and residue).
    """
    import numpy as np
    from scipy import ndimage
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import dijkstra

    record = {
        "definition": GLOBAL_ROUTE_DEFINITION,
        "margin_A": GLOBAL_ROUTE_MARGIN_A,
        "grid_spacing_A": tracer.spacing,
        "planes": len(path),
        "axial_continuous_bottleneck_radius_A": axial_bottleneck - probe_radius,
        "axial_min_radius_A": max(
            0.0, min(tracer.state.spatial.nearest_surface(l.center)[0] for l in path) - probe_radius
        ),
    }

    def finish(status):
        record["status"] = status
        return record

    if not _kernels.HAVE_NUMBA:
        return finish("not_computed: needs the compiled kernels (numba)")
    # Planes where the profile's own lumen is not enclosed (thin open slabs, ``unenclosed_samples``) hold no
    # lumen: they are skipped, so the route ends at the outermost enclosed planes and steps across inner slabs.
    record["skipped_unenclosed_planes"] = sum(not lumen.enclosed for lumen in path)
    path = [lumen for lumen in path if lumen.enclosed]
    if len(path) < 2:
        return finish("not_computed: fewer than two enclosed planes")
    ts = [lumen.t for lumen in path]
    planes, h, square = _domain(tracer, ts, axial_bottleneck - GLOBAL_ROUTE_FLOOR_BELOW_A)
    record.update(square)
    ds = tracer.spacing
    counts = [len(p[0]) for p in planes]
    record["domain_nodes"] = int(sum(counts))
    if not all(counts):
        return finish("not_computed: a plane has no lumen domain")
    ks = np.concatenate([np.full(c, k, dtype=np.int64) for k, c in enumerate(counts)])
    ii = np.concatenate([p[0] for p in planes])
    jj = np.concatenate([p[1] for p in planes])
    cl = np.concatenate([p[2] for p in planes])
    # In-plane grid coordinates of the axial centres; the tube about them.
    centre_ij = np.array(
        [
            (
                (np.asarray(l.center) - np.asarray(add(tracer.origin, scale(tracer.direction, l.t)))) @ tracer.u / ds,
                (np.asarray(l.center) - np.asarray(add(tracer.origin, scale(tracer.direction, l.t)))) @ tracer.v / ds,
            )
            for l in path
        ]
    )
    record["tube_radius_A"] = GLOBAL_ROUTE_TUBE_A
    off = np.hypot(ii - centre_ij[ks, 0], jj - centre_ij[ks, 1]) * ds
    cube = np.ones((3, 3, 3), dtype=bool)

    def grid(radius):
        """Dense clearances (-inf outside) of the domain within ``radius`` of the axial centres, in the components
        holding the centres, cropped; with the offset of index (0, 0). None when a plane has no such node."""
        inside = off <= radius
        k_, i_, j_, c_ = ks[inside], ii[inside], jj[inside], cl[inside]
        if not all(np.bincount(k_, minlength=len(path))):
            return None
        a, b = i_.min(), j_.min()
        shape = (len(path), int(i_.max() - a + 1), int(j_.max() - b + 1))
        dense = np.full(shape, -np.inf)
        dense[k_, i_ - a, j_ - b] = c_
        labels, _ = ndimage.label(np.isfinite(dense), structure=cube)
        # The domain node nearest each axial centre (within one grid diagonal) seeds the kept components.
        seeds = set()
        for k in range(len(path)):
            on = k_ == k
            d2 = (i_[on] - centre_ij[k, 0]) ** 2 + (j_[on] - centre_ij[k, 1]) ** 2
            best = int(np.argmin(d2))
            if d2[best] <= 2.0:
                seeds.add(int(labels[k, i_[on][best] - a, j_[on][best] - b]))
        if not seeds:
            return None
        dense[~np.isin(labels, sorted(seeds))] = -np.inf
        rows, cols = np.nonzero(np.isfinite(dense).any(axis=0))
        dense = dense[:, rows.min() : rows.max() + 1, cols.min() : cols.max() + 1]
        return dense, int(a + rows.min()), int(b + cols.min())

    def spanning(dense, threshold):
        lab, _ = ndimage.label(dense >= threshold, structure=cube)
        both = np.intersect1d(np.unique(lab[0]), np.unique(lab[-1]))
        return both[both > 0], lab

    found = grid(GLOBAL_ROUTE_TUBE_A)
    if found is None:
        return finish("not_computed: the axial centres lie outside the lumen domain within the tube")
    clearance, i0, j0 = found
    values = np.unique(clearance[np.isfinite(clearance)])
    if not len(spanning(clearance, values[0])[0]):
        return finish("not_computed: the lumen domain does not connect the end planes")
    lo, hi = 0, len(values) - 1
    while lo < hi:
        mid = (lo + hi + 1) // 2
        if len(spanning(clearance, values[mid])[0]):
            lo = mid
        else:
            hi = mid - 1
    b = float(values[lo])
    ids, lab = spanning(clearance, b)
    member = np.isin(lab, ids)
    # Does a wider route exist in a tube a third wider? Then the tube, not the lumen, set the bottleneck.
    outer = grid(GLOBAL_ROUTE_TUBE_A * GLOBAL_ROUTE_TUBE_CHECK)
    record["tube_check_radius_A"] = GLOBAL_ROUTE_TUBE_A * GLOBAL_ROUTE_TUBE_CHECK
    record["tube_limited"] = bool(outer is not None and len(spanning(outer[0], np.nextafter(b, np.inf))[0]))
    # Centred path through the spanning set: Dijkstra over 26-neighbour steps.
    nodes = np.argwhere(member)
    order = np.full(member.shape, -1, dtype=np.int64)
    order[tuple(nodes.T)] = np.arange(len(nodes))
    gaps = np.diff(np.asarray(ts, dtype=float))  # axial step from each plane to the next
    soft = np.maximum(clearance[tuple(nodes.T)] - b, 0.0) + GLOBAL_ROUTE_CENTRING_A
    rows, cols, weights = [], [], []
    for dk in (0, 1):
        for di in (-1, 0, 1):
            for dj in (-1, 0, 1):
                if (dk, di, dj) <= (0, 0, 0):
                    continue
                target = nodes + np.array([dk, di, dj])
                ok = (
                    (target[:, 0] < member.shape[0])
                    & (target[:, 1] >= 0)
                    & (target[:, 1] < member.shape[1])
                    & (target[:, 2] >= 0)
                    & (target[:, 2] < member.shape[2])
                )
                src = np.nonzero(ok)[0]
                dst = order[tuple(target[src].T)]
                good = dst >= 0
                src, dst = src[good], dst[good]
                axial = gaps[nodes[src, 0]] if dk else np.zeros(len(src))
                step = np.sqrt(axial**2 + (di * ds) ** 2 + (dj * ds) ** 2)
                rows.append(src)
                cols.append(dst)
                weights.append(step / np.minimum(soft[src], soft[dst]) ** 2)
    graph = coo_matrix(
        (np.concatenate(weights), (np.concatenate(rows), np.concatenate(cols))), shape=(len(nodes), len(nodes))
    ).tocsr()
    sources = np.nonzero(nodes[:, 0] == 0)[0]
    targets = np.nonzero(nodes[:, 0] == member.shape[0] - 1)[0]
    dist, pred, _ = dijkstra(graph, directed=False, indices=sources, min_only=True, return_predecessors=True)
    end = int(targets[np.argmin(dist[targets])])
    if not math.isfinite(dist[end]):
        return finish("not_computed: no route through the spanning set")
    chain = [end]
    while pred[chain[-1]] >= 0:
        chain.append(int(pred[chain[-1]]))
    chain.reverse()
    spatial = tracer.state.spatial
    points, previous, arc = [], None, 0.0
    for node in chain:
        k, a, c = (int(x) for x in nodes[node])
        position = add(
            add(tracer.origin, scale(tracer.direction, ts[k])),
            add(scale(tracer.u, (a + i0) * ds), scale(tracer.v, (c + j0) * ds)),
        )
        raw, nearest = spatial.nearest_surface(position)
        if previous is not None:
            arc += math.dist(previous, position)
        points.append(
            {
                "position": tuple(position),
                "t_A": ts[k],
                "arc_A": arc,
                "radius_A": max(0.0, raw - probe_radius),
                "clearance_A": raw,
                "nearest_serial": nearest.serial,
                "residue": nearest.residue_key.label,
            }
        )
        previous = position
    segments = [tracer.state.segment_clearance(p["position"], q["position"]) for p, q in zip(points, points[1:])]
    continuous = min(segments) - probe_radius
    axial = record["axial_min_radius_A"]
    centres = np.asarray([lumen.center for lumen in path], dtype=float)
    offsets = []
    for p in points:
        k = min(range(len(ts)), key=lambda m: abs(ts[m] - p["t_A"]))
        offsets.append(float(np.linalg.norm(np.asarray(p["position"]) - centres[k])))
    record.update(
        {
            "grid_bottleneck_radius_A": b - probe_radius,
            "bottleneck_radius_A": min(p["clearance_A"] for p in points) - probe_radius,
            "continuous_bottleneck_radius_A": continuous,
            "wider": bool(continuous > axial + GLOBAL_ROUTE_MARGIN_A),
            "wider_by_A": continuous - axial,
            "largest_offset_from_axial_A": max(offsets),
            "length_A": arc,
            "points": points,
        }
    )
    return finish("computed")
