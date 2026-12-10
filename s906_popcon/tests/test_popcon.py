"""Verification tests for s906_popcon.py.  Run:  python -m pytest -v tests/"""
import dataclasses
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import s906_popcon as pc  # noqa: E402

# ---------------------------------------------------------------------------------------------
# 1. DT reactivity vs published Bosch-Hale values.
# Source: T.A. Heltemes, G.A. Moses, J.F. Santarius, "Analysis of an Improved Fusion Reaction Rate
# Model for Use in Fusion Plasma Simulations", UWFDM-1268 (Univ. Wisconsin, 2005), Table 6,
# "Reaction Rate Data based on the equations developed by Bosch and Hale" [cm^3/s], 3 significant figures.
BOSCH_HALE_DT = [(1, 6.86e-21), (2, 2.98e-19), (5, 1.37e-17), (10, 1.14e-16),
                 (20, 4.33e-16), (50, 8.65e-16), (100, 8.45e-16)]


@pytest.mark.parametrize("T_keV, sv_cm3", BOSCH_HALE_DT)
def test_dt_reactivity_matches_bosch_hale_table(T_keV, sv_cm3):
    sv = pc.sigmav_dt(np.array(T_keV, float)) * 1e6        # m^3/s -> cm^3/s
    # table is rounded to 3 sig. figs -> max rounding error 0.5 %/value; allow 0.6 %
    assert sv == pytest.approx(sv_cm3, rel=6e-3)


# ---------------------------------------------------------------------------------------------
# 2. Bremsstrahlung vs a hand calculation.
# Flat profiles, n_e = 1e20 m^-3, T = 10 keV, Zeff = 1.5, V = 10 m^3, no impurity table, no synch:
#   p_br = 5.35e-37 * Zeff * n_e^2 * sqrt(T)            [W/m^3, T in keV]
#        = 5.35e-37 * 1.5 * 1e40 * 3.16228 = 25 377.3 W/m^3
#   P_br = p_br * V = 0.253773 MW
# Relativistic factor (Stott 2005 eq.13 form used by CFSPOPCON), T = 10 keV, Zeff = 1.5:
#   (1 + 2*10/511) * (1 + (2/1.5)*(1 - 1/(1 + 10/511))) = 1.039139 * 1.025592 = 1.065732
HAND = dict(P_br=0.253773, x_rel=1.065732)


def _flat_device(**kw):
    base = dict(alpha_n=0.0, alpha_T=0.0, Zeff=1.5, impurity="none", f_dil=1.0, V=10.0,
                include_synch=False)
    base.update(kw)
    return pc.Device(**base)


def test_bremsstrahlung_hand_calc_nonrelativistic():
    d = _flat_device(rel_brems=False)
    f = pc.compute(d, np.array([1.0]), np.array([10.0]))
    assert f["P_brems"][0] == pytest.approx(HAND["P_br"], rel=1e-5)


def test_bremsstrahlung_hand_calc_relativistic():
    d = _flat_device(rel_brems=True)
    f = pc.compute(d, np.array([1.0]), np.array([10.0]))
    assert f["P_brems"][0] == pytest.approx(HAND["P_br"] * HAND["x_rel"], rel=1e-5)


def test_bremsstrahlung_profile_integral_analytic():
    # n = n0(1-r^2), T = T0(1-r^2): <n^2 sqrt(T)> = n0^2 sqrt(T0) * int (1-x)^2.5 dx (x = r^2)
    #                                                = n0^2 sqrt(T0) / 3.5,  with n0 = 2<n>, T0 = 2<T>
    d = _flat_device(alpha_n=1.0, alpha_T=1.0, rel_brems=False)
    f = pc.compute(d, np.array([1.0]), np.array([10.0]), n_rho=4001)
    expect = 5.35e-37 * 1.5 * (2e20) ** 2 * np.sqrt(20.0) / 3.5 * 10.0 / 1e6
    assert f["P_brems"][0] == pytest.approx(expect, rel=1e-4)


# ---------------------------------------------------------------------------------------------
# 3. Power balance closes to 1e-6 (relative) everywhere on a grid, for every option combination
#    that changes the balance.
GRID = np.meshgrid(np.linspace(0.5, 14, 25), np.linspace(1, 20, 25))


@pytest.mark.parametrize("scaling", ["ipb98y2", "iter89p", "iter97l", "iter97l_lim"])
@pytest.mark.parametrize("subtract_rad", [False, True])
@pytest.mark.parametrize("tauHe_ratio", [0.0, 5.0])
def test_power_balance_closes(scaling, subtract_rad, tauHe_ratio):
    d = pc.Device(scaling=scaling, subtract_rad=subtract_rad, tauHe_ratio=tauHe_ratio)
    f = pc.compute(d, *GRID)
    lhs = f["Palpha"] + f["Pohm"] + f["Paux"]                              # heating in
    rhs = f["P_tau"] + (f["Prad"] if subtract_rad else 0.0)                # losses out
    assert np.max(np.abs(lhs - rhs) / np.abs(rhs)) < 1e-6
    # tau_E consistency: W = tau_E * P_tau and tau_E equals the scaling evaluated at P_tau
    assert np.allclose(f["W"], f["tauE"] * f["P_tau"], rtol=1e-12)
    n_scal = f["nbar20"] if d.n_scaling == "line" else GRID[0]
    C, x = pc.tau_coeff(d, n_scal)
    assert np.allclose(f["tauE"], C * f["P_tau"] ** -x, rtol=1e-10)


@pytest.mark.parametrize("tauHe_ratio", [0.0, 5.0])
def test_quasineutrality_and_zeff_with_impurity_and_he(tauHe_ratio):
    d = pc.Device(tauHe_ratio=tauHe_ratio)
    f = pc.compute(d, np.array([4.75]), np.array([3.44]))
    assert f["qn_check"][0] == pytest.approx(1.0, abs=1e-12)          # n_e = n_DT + Z n_imp + 2 n_He
    assert f["Zeff_check"][0] == pytest.approx(d.Zeff, rel=1e-10)     # Zeff input is reproduced
    assert (f["f_He"][0] > 0) == (tauHe_ratio > 0)


# ---------------------------------------------------------------------------------------------
# 4. Small analytic checks used elsewhere
def test_line_average_factor():
    assert pc.line_avg_factor(0.0) == pytest.approx(1.0)
    assert pc.line_avg_factor(1.0) == pytest.approx(4.0 / 3.0)     # (2/3 n0) / (n0/2)


def test_published_geometry_reproduces_volume():
    eps, V, S, q95, ka, A = pc.geometry(pc.Device())
    assert V == 10.0 and S == 36.0
    assert ka == pytest.approx(10.0 / (2 * np.pi**2 * 1.32 * 0.47**2))


def test_he_ash_fixed_point_converged():
    f = pc.compute(pc.Device(tauHe_ratio=5.0), *GRID)
    assert np.max(f["he_resid"]) < 1e-6
