"""Sanity checks for params.py: derived values and input validation."""

import dataclasses

import pytest

from generomak.params import Q_DT_MEV, GeneromakParams, Layer


def test_defaults_construct():
    p = GeneromakParams()
    assert p.a == pytest.approx(330.0 / 2.92)
    assert p.kappa > 1  # tall plasma, not the baseline's inverted 0.57


def test_dt_q_value():
    # D + T -> He4 + n releases 17.59 MeV (computed from AME masses)
    assert Q_DT_MEV == pytest.approx(17.59, abs=0.01)


def test_neutron_rate_uses_full_q():
    p = GeneromakParams(P_fus_MW=500.0)
    joule_per_mev = 1.602176634e-13
    assert p.neutron_rate == pytest.approx(500e6 / (17.589 * joule_per_mev),
                                           rel=1e-3)
    # S is linear in P_fus
    p2 = dataclasses.replace(p, P_fus_MW=1000.0)
    assert p2.neutron_rate == pytest.approx(2 * p.neutron_rate)


def test_thickness_change_propagates_to_cs():
    # Thickening the inboard blanket by 10 cm must pull the CS in by 10 cm.
    p = GeneromakParams()
    layers = tuple(
        dataclasses.replace(l, t_inboard=l.t_inboard + 10.0)
        if l.name == "blanket" else l
        for l in p.layers)
    p2 = dataclasses.replace(p, layers=layers)
    assert p2.inboard_build == pytest.approx(p.inboard_build + 10.0)
    assert p2.cs_outer_radius == pytest.approx(p.cs_outer_radius - 10.0)
    assert p2.cs_inner_radius == pytest.approx(p.cs_inner_radius - 10.0)


def test_central_temperature():
    p = GeneromakParams(Ti_keV=10.0, alpha_T=1.5)
    assert p.T0_keV == pytest.approx(25.0)


def test_frozen():
    p = GeneromakParams()
    with pytest.raises(dataclasses.FrozenInstanceError):
        p.R0 = 400.0


@pytest.mark.parametrize("bad", [
    dict(R0=-1.0),
    dict(A=1.0),
    dict(kappa=0.0),
    dict(delta=1.0),
    dict(n_boundary_points=63),
    dict(P_fus_MW=0.0),
    dict(Ti_keV=0.1),
    dict(Ti_keV=60.0),           # T0 = 120 keV > Bosch-Hale range
    dict(alpha_n=-0.5),
    dict(li6_enrichment_pct=101.0),
    dict(cs_thickness=0.0),
    dict(cs_gap=-1.0),
    dict(cs_thickness=500.0),    # bore radius would be negative
    dict(R0=200.0),              # inboard build no longer fits in R0 - a
])
def test_invalid_inputs_raise(bad):
    with pytest.raises(ValueError):
        GeneromakParams(**bad)


def test_non_positive_thickness_raises():
    with pytest.raises(ValueError, match="non-positive"):
        GeneromakParams(layers=(Layer("first_wall", "tungsten", 0.0, 0.2),))


def test_duplicate_layer_names_raise():
    layer = Layer("first_wall", "tungsten", 0.2, 0.2)
    with pytest.raises(ValueError, match="unique"):
        GeneromakParams(layers=(layer, layer))
