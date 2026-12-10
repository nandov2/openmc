#!/usr/bin/env python3
"""
Generate CFSPOPCON input.yaml files for Ignitor from the SAME Device values that s906_popcon.py uses,
so numbers are never typed twice. Every place where CFSPOPCON cannot take the identical input is
printed and must be listed in DIFFERENCES.md.

Run with the CFSPOPCON venv (needs xarray for the Kr charge state):
    ~/venvs/popcon/Scripts/python.exe tools/make_cfspopcon_case.py
"""
import json
import math
import os
import sys

import numpy as np
import xarray as xr
import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
import s906_popcon as pc  # noqa: E402

RADAS_DIR = os.path.expanduser("~/src/cfspopcon/radas_dir")
OUT = os.path.join(ROOT, "cfspopcon_ignitor")

d = pc.Device()                      # Ignitor reference defaults (PARAMS.md)
nd, Td = pc.design_point(d)          # claimed point, volume averages

# ---- geometry: CFSPOPCON V = 2 pi R^3 eps^2 kappa_A (pi - (pi - 8/3) eps)  (geometry/analytical.py)
eps = d.a / d.R
kappa_A = d.V / (2 * math.pi * d.R**3 * eps**2 * (math.pi - (math.pi - 8 / 3) * eps))
print(f"kappa_A chosen so CFSPOPCON V = {d.V} m^3: {kappa_A:.4f}  (s906_popcon.py derives V/(2 pi^2 R a^2) = "
      f"{pc.kappa_areal(d):.4f}; comparison runs pass --kappa_a {kappa_A:.4f})")

# ---- Kr concentration giving Zeff = d.Zeff at the claimed point, with CFSPOPCON's own rule:
#      Zeff = 1 + c Zbar (Zbar - 1), Zbar = coronal <Z>(<n_e>, <T_e>) from radas (impurity_charge_state.py)
kr = xr.open_dataset(os.path.join(RADAS_DIR, "output", "krypton.nc"))
Zbar = float(kr["coronal_mean_charge_state"].interp(dim_electron_temp=Td * 1e3,
                                                     dim_electron_density=nd * 1e20))
c_Kr = (d.Zeff - 1) / (Zbar * (Zbar - 1))
print(f"Kr: coronal <Z>({nd:.2f}e20, {Td:.3f} keV) = {Zbar:.3f} -> c_Kr = {c_Kr:.4e} for Zeff = {d.Zeff}")

ALGORITHMS = [
    "read_atomic_data", "set_up_impurity_concentration_array",
    "calc_separatrix_elongation_from_areal_elongation", "calc_separatrix_triangularity_from_triangularity95",
    "calc_minor_radius_from_inverse_aspect_ratio", "calc_vertical_minor_radius_from_elongation_and_minor_radius",
    "calc_plasma_volume", "calc_plasma_surface_area", "calc_f_shaping_for_qstar", "calc_q_star_from_plasma_current",
    "calc_average_ion_mass", "calc_average_ion_temp_from_temperature_ratio",
    "calc_zeff_and_dilution_due_to_impurities", "calc_plasma_stored_energy",
    "read_confinement_scalings", "solve_energy_confinement_scaling_for_input_power",
    "calc_beta_toroidal", "calc_beta_poloidal", "calc_beta_total", "calc_beta_normalized",
    # analytic profiles with PRESCRIBED peaking (no Angioni density-peaking scaling)
    "calc_peak_electron_temp", "calc_peak_ion_temp", "define_radial_grid", "calc_analytic_profiles",
    "calc_intrinsic_radiated_power_from_core",
    "calc_inductive_plasma_current", "calc_Spitzer_loop_resistivity", "calc_resistivity_trapped_enhancement",
    "calc_neoclassical_loop_resistivity", "calc_loop_voltage", "calc_ohmic_power",
    "calc_fusion_power", "calc_auxiliary_power", "calc_fusion_gain",
    "calc_power_crossing_separatrix", "calc_LH_transition_threshold_power", "calc_ratio_P_LH",
    "calc_greenwald_density_limit", "calc_greenwald_fraction", "calc_f_rad_core",
]

SCALING_NAME = {"ipb98y2": "ITER98y2", "iter89p": "ITER89P", "iter97l": "ITER97L"}


def case_inputs(scaling, radiation):
    inp = dict(
        algorithms=ALGORITHMS,
        grid=dict(
            average_electron_density=dict(min=5.0, max=140.0, num=40, spacing="linear"),   # 1e19 m^-3
            average_electron_temp=dict(min=1.0, max=20.0, num=40, spacing="linear"),      # keV
        ),
        plots={"Ignitor": "CASE_DIR/plot_popcon.yaml"},
        major_radius=d.R,
        magnetic_field_on_axis=d.B,
        inverse_aspect_ratio=eps,
        areal_elongation=kappa_A,
        elongation_ratio_sep_to_areal=d.kappa / kappa_A,
        triangularity_psi95=d.delta,             # s906_popcon.py's edge delta; ratio 1 -> same value at separatrix
        triangularity_ratio_sep_to_psi95=1.0,
        plasma_current=d.Ip * 1e6,
        fraction_of_external_power_coupled=1.0,  # s906_popcon.py has no coupling efficiency
        fusion_reaction="DTFusionBoschHale",
        heavier_fuel_species_fraction=0.5,       # A_eff = 2.5
        electron_density_peaking=1 + d.alpha_n,  # (1-rho^2)^(p-1): p = 1 + alpha
        ion_density_peaking=1 + d.alpha_n,
        temperature_peaking=1 + d.alpha_T,
        ion_to_electron_temp_ratio=1.0,
        confinement_threshold_scalar=1.0,
        confinement_time_scalar=d.H,
        energy_confinement_scaling=SCALING_NAME[scaling],
        radiated_power_scalar=1.0,
        radas_dir="WORKING_DIR/radas_dir",       # run popcon from ~/src/cfspopcon (where radas_dir lives)
        bootstrap_fraction=d.f_bs,
        reference_ne_tau=0.5e17,
    )
    if radiation == "brems":
        # Inherent: P_rad = brems(Zeff) + synchrotron. Pure DT (Zeff = 1) needs a zero-concentration species.
        inp["radiated_power_method"] = "Inherent"
        inp["intrinsic_impurity_concentration"] = {"Krypton": 0.0}
    else:
        inp["radiated_power_method"] = "Radas"
        inp["intrinsic_impurity_concentration"] = {"Krypton": float(c_Kr)}
    return inp


PLOT = dict(
    type="popcon", figsize=[8, 6], show_dpi=150, legend_loc="upper right",
    coords=dict(x=dict(dimension="average_electron_temp", label="$<T_e>$ [keV]", units="keV"),
                y=dict(dimension="average_electron_density", label="$<n_e>$ [$10^{20} m^{-3}$]", units="n20")),
    contour=dict(
        Q=dict(label="$Q$", levels=[1.0, 5.0, 10.0, 20.0], color="tab:red", format="1.2g"),
        P_auxiliary_launched=dict(label="$P_{aux}$", levels=[0.5, 5.0, 10.0, 18.0], color="tab:gray", format="1.2g"),
        P_fusion=dict(label="$P_{fus}$", levels=[25.0, 50.0, 100.0, 200.0, 400.0], color="tab:purple", format="1.3g"),
        ratio_of_P_SOL_to_P_LH=dict(label="$P_{SOL}/P_{LH}$", levels=[1.0], color="tab:blue", format="1.2g"),
        greenwald_fraction=dict(label="$f_{GW}$", levels=[1.0], color="tab:green", format="1.2g"),
        normalized_beta=dict(label=r"$\beta_N$", levels=[2.8], color="tab:brown", format="1.2g"),
    ),
)

cases = {}
for scaling in ("ipb98y2", "iter97l"):
    for radiation in ("brems", "kr"):
        name = f"{radiation}_{scaling}"
        path = os.path.join(OUT, name)
        os.makedirs(path, exist_ok=True)
        with open(os.path.join(path, "input.yaml"), "w") as fh:
            fh.write(f"# GENERATED by tools/make_cfspopcon_case.py from s906_popcon.Device defaults -- do not edit by hand\n")
            yaml.safe_dump(case_inputs(scaling, radiation), fh, sort_keys=False)
        with open(os.path.join(path, "plot_popcon.yaml"), "w") as fh:
            yaml.safe_dump(PLOT, fh, sort_keys=False)
        cases[name] = path
print("wrote:", ", ".join(cases))

# matching s906_popcon.py settings for each case (used by compare.py)
match = dict(kappa_a=kappa_A, c_Kr=c_Kr, Zbar_Kr_claimed=Zbar)
with open(os.path.join(OUT, "matching_inputs.json"), "w") as fh:
    json.dump(match, fh, indent=2)
print("wrote matching_inputs.json:", match)
