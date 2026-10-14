"""Sanity checks for source.py (no sampling; that is in checks.py)."""

import numpy as np
import pytest

from generomak.geometry import miller_rz
from generomak.params import GeneromakParams
from generomak.source import (E0_NEUTRON_EV, M_RAT_DT, build_source,
                              emission_density, rho_of_rz, sigma_v_dt)


@pytest.fixture(scope="module")
def default():
    p = GeneromakParams()
    return p, build_source(p)


@pytest.mark.parametrize("T_keV, expected", [(10.0, 1.136e-16),
                                             (20.0, 4.330e-16)])
def test_bosch_hale_reactivity(T_keV, expected):
    # Tabulated D-T values, Bosch & Hale (1992) Table VIII [cm^3/s]
    assert sigma_v_dt(T_keV) == pytest.approx(expected, rel=2e-3)


def test_rho_round_trip():
    # Points placed on Miller surface rho must map back to that rho.
    p = GeneromakParams()
    rng = np.random.default_rng(0)
    rho = rng.uniform(0.01, 1.2, 1000)
    theta = rng.uniform(0, 2 * np.pi, 1000)
    r, z = miller_rz(p, rho, theta)
    assert rho_of_rz(p, r, z) == pytest.approx(rho, rel=1e-4)


def test_emission_zero_outside_and_peaked_on_axis():
    p = GeneromakParams()
    # Just outside the plasma: the rho = 1.01 surface, all the way around.
    r_out, z_out = miller_rz(p, 1.01, np.linspace(0, 2 * np.pi, 50))
    assert np.all(emission_density(p, r_out, z_out) == 0)
    on_axis = emission_density(p, p.R0, 0.0)
    halfway = emission_density(p, p.R0 + 0.5 * p.a, 0.0)
    assert on_axis > halfway > 0


def test_mesh_strengths_follow_plasma(default):
    p, plasma = default
    strengths = plasma.source.space.strengths
    assert strengths.size == plasma.density.size
    assert np.all(strengths >= 0)
    # Mesh corners lie outside the D-shape: no emission there.
    assert plasma.density[0, 0] == 0 and plasma.density[-1, -1] == 0


def test_temperatures(default):
    p, plasma = default
    # Exact volume average of the built profile is close to the input <T>
    # (params uses the cylindrical approximation T0 = <T> (1 + alpha_T)).
    assert plasma.volume_avg_T_keV == pytest.approx(p.Ti_keV, rel=0.02)
    # Burning is concentrated in the hot core: <T>_burn lies between <T> and T0
    assert p.Ti_keV < plasma.burn_T_keV < p.T0_keV


def test_muir_energy_spectrum(default):
    _, plasma = default
    energy = plasma.source.energy
    assert energy.mean_value == pytest.approx(E0_NEUTRON_EV)
    # Brysk/Muir width: sigma = sqrt(2 e0 kT / m_rat), i.e. ~ sqrt(T)
    assert energy.std_dev == pytest.approx(
        np.sqrt(2 * E0_NEUTRON_EV * plasma.burn_T_keV * 1e3 / M_RAT_DT))
    assert M_RAT_DT == pytest.approx(5.03, abs=0.01)
