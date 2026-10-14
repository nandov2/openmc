"""Sanity checks for geometry.py (no transport; OpenMC runs live in checks.py)."""

import dataclasses
import xml.etree.ElementTree as ET

import numpy as np
import pytest

from generomak.checks import check_layer_order
from generomak.geometry import (Ring, analytic_volumes, build_geometry,
                                miller_rz, offset_distances,
                                revolved_polygon_volume)
from generomak.materials import make_materials
from generomak.params import GeneromakParams, PFCoil


@pytest.fixture(scope="module")
def default():
    p = GeneromakParams()
    return p, build_geometry(p, make_materials(p))


def fast_params(**changes):
    """Coarse polygons (16 vertices) for tests that rebuild the geometry."""
    return GeneromakParams(n_boundary_points=16, **changes)


def test_miller_shape():
    p = GeneromakParams(delta=0.4)
    assert miller_rz(p, 1.0, 0.0) == pytest.approx((p.R0 + p.a, 0.0))
    assert miller_rz(p, 1.0, np.pi) == pytest.approx((p.R0 - p.a, 0.0))
    # Top of the plasma: shifted inboard by delta * a, height kappa * a
    assert miller_rz(p, 1.0, np.pi / 2) == pytest.approx(
        (p.R0 - p.delta * p.a, p.kappa * p.a))


def test_offset_distances_hit_midplane_values():
    d = offset_distances(np.array([0.0, np.pi / 2, np.pi]), 10.0, 30.0)
    assert d == pytest.approx([30.0, 20.0, 10.0])


def test_pappus_matches_ring_volume():
    ring = Ring(r=200.0, z=0.0, dr=40.0, dz=100.0)
    square = np.array([[180, -50], [220, -50], [220, 50], [180, 50]], float)
    assert revolved_polygon_volume(square) == pytest.approx(ring.volume)


def test_pappus_approaches_torus_volume():
    # Fine circular polygon -> 2 pi^2 R r^2
    t = np.linspace(0, 2 * np.pi, 4000, endpoint=False)
    circle = np.column_stack([300 + 100 * np.cos(t), 100 * np.sin(t)])
    assert revolved_polygon_volume(circle) == pytest.approx(
        2 * np.pi**2 * 300 * 100**2, rel=1e-5)


def perpendicular_thickness(inner, outer, k):
    """Distances from vertex k of `outer` to the lines through the two
    edges of `inner` that meet at vertex k. Polygon.offset moves each vertex
    so that both distances equal the requested offset exactly."""
    pts = inner.points
    p = outer.points[k]
    distances = []
    for a, b in ((pts[k - 1], pts[k]), (pts[k], pts[(k + 1) % len(pts)])):
        edge = b - a
        cross = edge[0] * (p - a)[1] - edge[1] * (p - a)[0]
        distances.append(abs(cross) / np.linalg.norm(edge))
    return distances


def test_layer_thickness_is_exact(default):
    # Perpendicular thickness at both midplanes equals the layer table.
    p, build = default
    n = p.n_boundary_points
    for i, layer in enumerate(p.layers):
        inner, outer = build.boundaries[i], build.boundaries[i + 1]
        assert perpendicular_thickness(inner, outer, n // 2) == pytest.approx(
            [layer.t_inboard] * 2, abs=1e-9)
        assert perpendicular_thickness(inner, outer, 0) == pytest.approx(
            [layer.t_outboard] * 2, abs=1e-9)


def test_midplane_positions_close_to_layer_table(default):
    # Measured along R, a polygon corner moves t / cos(phi/2) per layer (phi =
    # turning angle at the vertex), so positions drift slightly from the
    # cumulative sum: ~0.15 cm over the whole build at 64 vertices.
    p, build = default
    n = p.n_boundary_points
    r_in, r_out = p.R0 - p.a, p.R0 + p.a
    for layer, poly in zip(p.layers, build.boundaries[1:]):
        r_in -= layer.t_inboard
        r_out += layer.t_outboard
        assert poly.points[n // 2, 0] == pytest.approx(r_in, abs=0.25)
        assert poly.points[0, 0] == pytest.approx(r_out, abs=0.25)


def test_layer_order(default):
    p, build = default
    assert check_layer_order(build, p) == []


def test_all_volumes_positive(default):
    p, build = default
    assert all(v > 0 for v in analytic_volumes(build, p).values())


def test_thickness_change_propagates_outward():
    # +10 cm outboard blanket: the blanket gets 10 cm thicker, every other
    # layer keeps its thickness (so all outer layers move out), and the
    # inboard side does not move at all.
    p = fast_params()
    layers = tuple(dataclasses.replace(l, t_outboard=l.t_outboard + 10.0)
                   if l.name == "blanket" else l for l in p.layers)
    p2 = dataclasses.replace(p, layers=layers)
    b1 = build_geometry(p, make_materials(p))
    b2 = build_geometry(p2, make_materials(p2))
    n = p.n_boundary_points
    for i, layer in enumerate(p2.layers):
        t = perpendicular_thickness(b2.boundaries[i], b2.boundaries[i + 1], 0)
        assert t == pytest.approx([layer.t_outboard] * 2, abs=1e-9)
    i_blanket = 1 + [l.name for l in p.layers].index("blanket")
    assert (b2.boundaries[-1].points[0, 0]
            > b1.boundaries[-1].points[0, 0] + 10.0)
    for k in range(len(b1.boundaries)):
        # Inboard: thickness exactly unchanged. The position may move by a
        # hair (<0.05 cm with these coarse 16-vertex polygons), because
        # vertices next to the inboard midplane get a small
        # share of the outboard change (cosine blend), which alters the
        # corner angle that Polygon.offset uses.
        if k > 0:
            t = perpendicular_thickness(b2.boundaries[k - 1],
                                        b2.boundaries[k], n // 2)
            assert t == pytest.approx([p.layers[k - 1].t_inboard] * 2,
                                      abs=1e-9)
        assert b2.boundaries[k].points[n // 2, 0] == pytest.approx(
            b1.boundaries[k].points[n // 2, 0], abs=0.05)
        # Outboard: boundaries inside the blanket are identical.
        if k < i_blanket:
            assert b2.boundaries[k].points[0, 0] == pytest.approx(
                b1.boundaries[k].points[0, 0], abs=1e-9)


def test_coil_inside_tf_shell_raises():
    p = fast_params(pf_coils=(PFCoil("bad", 450.0, 0.0, 20.0, 20.0),))
    with pytest.raises(ValueError, match="overlaps the TF shell"):
        build_geometry(p, make_materials(p))


def test_overlapping_coils_raise():
    coils = (PFCoil("a", 150.0, 420.0, 40.0, 40.0),
             PFCoil("b", 160.0, 430.0, 40.0, 40.0))
    p = fast_params(pf_coils=coils)
    with pytest.raises(ValueError, match="overlap"):
        build_geometry(p, make_materials(p))


def test_no_coincident_surfaces_after_export(default, tmp_path):
    # Regression: mirrored PF coils used to export two identical ZCylinders,
    # which trapped particles bouncing between them. merge_surfaces=True in
    # build_geometry must leave every exported surface unique.
    _, build = default
    build.geometry.export_to_xml(tmp_path / "geometry.xml")
    surfaces = ET.parse(tmp_path / "geometry.xml").getroot().iter("surface")
    keys = [(s.get("type"), s.get("coeffs")) for s in surfaces]
    assert len(keys) == len(set(keys))
