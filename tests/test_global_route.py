"""Synthetic contracts for the global widest route (:mod:`crevice.global_route`).

Software/synthetic tests only; they say nothing about any real channel. The fixtures are solid 2 Å carbon
lattices with tubes carved out of them:

- ``bent``: a wide shaft up the z axis to z = 0, an L-shaped wide tunnel in the plane z = 0 (along y to y = 8,
  then along x to x = 8), a wide shaft up from (8, 8, 0), and a narrow tube continuing up the axis from z = 0. The
  wide route turns a corner within one plane, which one centre per plane joined by straight steps cannot follow.
- ``straight``: one wide tube along z.
"""
import math

import pytest

from crevice import Atom, StructureFrame, pore_profile
from crevice import _kernels
from crevice.spatial import SpatialIndex


def _segment_distance(p, a, b):
    v = [b[i] - a[i] for i in range(3)]
    w = [p[i] - a[i] for i in range(3)]
    s = max(0.0, min(1.0, sum(x * y for x, y in zip(v, w)) / sum(x * x for x in v)))
    return math.dist(p, [a[i] + s * v[i] for i in range(3)])


def _carved(tubes, ranges):
    coords = [
        (2.0 * i, 2.0 * j, 2.0 * k)
        for i in range(*ranges[0])
        for j in range(*ranges[1])
        for k in range(*ranges[2])
        if all(_segment_distance((2.0 * i, 2.0 * j, 2.0 * k), a, b) >= r for a, b, r in tubes)
    ]
    return StructureFrame(tuple(Atom(n, "C", "ALA", "A", n, *p, "C") for n, p in enumerate(coords, 1)))


def _bent():
    wide, narrow = 4.4, 2.1
    tubes = [
        ((0, 0, -13), (0, 0, 0), wide),
        ((0, 0, 0), (0, 8, 0), wide),
        ((0, 8, 0), (8, 8, 0), wide),
        ((8, 8, 0), (8, 8, 13), wide),
        ((0, 0, 0), (0, 0, 13), narrow),
    ]
    return _carved(tubes, ((-5, 10), (-5, 10), (-5, 6)))


def _straight():
    return _carved([((0, 0, -13), (0, 0, 13), 4.4)], ((-5, 6), (-5, 6), (-5, 6)))


@pytest.fixture(scope="module")
def bent():
    frame = _bent()
    kwargs = dict(axis="z", origin=(0.0, 0.0, -5.0), section_spacing=0.25, samples=41)
    return frame, pore_profile(frame, **kwargs), pore_profile(frame, global_route=False, **kwargs)


def test_the_global_route_takes_the_wide_bent_route(bent):
    frame, profile, _ = bent
    route = profile.metadata["global_route"]
    assert route["status"] == "computed"
    wide = SpatialIndex(frame.atoms).nearest_surface((8.0, 8.0, 5.0))[0]
    # Every point and every segment of the route is nearly as clear as the wide shafts (within the grid).
    assert route["continuous_bottleneck_radius_A"] == pytest.approx(wide, abs=0.25)
    # ``wider`` compares it with the axial profile's minimum radius (the axial result on this fixture depends on
    # the sample count, so only the consistency of the flag is asserted).
    assert route["axial_min_radius_A"] == pytest.approx(profile.min_radius)
    assert route["wider"] == (route["continuous_bottleneck_radius_A"] > profile.min_radius + route["margin_A"])
    # Above the tunnel the route runs up the offset shaft, not up the narrow tube on the axis.
    above = [p["position"] for p in route["points"] if p["position"][2] > 3.0]
    assert above and all(math.hypot(x - 8.0, y - 8.0) < 1.5 for x, y, _ in above)
    assert not route["tube_limited"]


def test_the_global_route_does_not_change_the_axial_profile(bent):
    _, profile, axial = bent
    assert "global_route" not in axial.metadata
    assert [p.position for p in profile.points] == [p.position for p in axial.points]
    assert [p.radius for p in profile.points] == [p.radius for p in axial.points]


def test_route_points_carry_exact_clearances_and_arc_lengths(bent):
    frame, profile, _ = bent
    index = SpatialIndex(frame.atoms)
    points = profile.metadata["global_route"]["points"]
    for p in points[:: max(1, len(points) // 10)]:
        assert p["clearance_A"] == index.nearest_surface(p["position"])[0]
        assert p["radius_A"] == max(0.0, p["clearance_A"])
    arcs = [p["arc_A"] for p in points]
    assert arcs[0] == 0.0 and all(b > a for a, b in zip(arcs, arcs[1:]))
    # The route spans the axial profile's planes, end to end.
    assert points[0]["t_A"] == profile.points[0].t and points[-1]["t_A"] == profile.points[-1].t


def test_a_straight_tube_has_no_wider_route():
    profile = pore_profile(_straight(), axis="z", origin=(0.0, 0.0, 0.0), section_spacing=0.25, samples=41)
    route = profile.metadata["global_route"]
    assert route["status"] == "computed"
    assert not route["wider"]
    assert route["continuous_bottleneck_radius_A"] == pytest.approx(profile.min_radius, abs=0.1)
    assert route["largest_offset_from_axial_A"] < 1.0


def test_without_compiled_kernels_the_route_is_recorded_as_not_computed(monkeypatch):
    monkeypatch.setattr(_kernels, "HAVE_NUMBA", False)
    profile = pore_profile(_straight(), axis="z", origin=(0.0, 0.0, 0.0), section_spacing=0.5, samples=21)
    assert profile.metadata["global_route"]["status"].startswith("not_computed")
