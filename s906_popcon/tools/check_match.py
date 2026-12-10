#!/usr/bin/env python3
"""Step 5 check: s906_popcon.py (conventions matched to CFSPOPCON) vs each CFSPOPCON Ignitor case at the claimed point.
Run with the CFSPOPCON venv:  ~/venvs/popcon/Scripts/python.exe tools/check_match.py"""
import json
import os
import sys

import numpy as np
import xarray as xr

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
import s906_popcon as pc  # noqa: E402

MATCH = os.path.join(ROOT, "configs", "cfspopcon_match.json")
m = json.load(open(os.path.join(ROOT, "cfspopcon_ignitor", "matching_inputs.json")))
CASE_KW = {
    "brems": dict(impurity="none", Zeff=1.0, f_dil=1.0),
    "kr": dict(impurity="Kr", Lz_table="data/Kr_coronal_openadas.csv", c_imp_fixed=m["c_Kr"]),
}
# (s906_popcon.py key, CFSPOPCON variable, transform of CFSPOPCON value)
PAIRS = [("W", "plasma_stored_energy"), ("tauE", "energy_confinement_time"), ("P_tau", "P_in"),
         ("Pfus", "P_fusion"), ("Palpha", "P_alpha"), ("Pohm", "P_ohmic"), ("Prad", "P_radiation"),
         ("Paux", "P_auxiliary_launched"), ("Q", "Q"), ("betaN", "normalized_beta"),
         ("fG", "greenwald_fraction"), ("P_LH", "P_LH_thresh"), ("Zeff_check", "z_effective")]


def at_point(ds, var, n19, T):
    v = ds[var]
    sel = {k: val for k, val in (("dim_average_electron_density", n19), ("dim_average_electron_temp", T)) if k in v.dims}
    return float(v.interp(**sel).values) if sel else float(v.values)


def check(case, n20=None, T=None, verbose=True):
    rad, scaling = case.split("_", 1)
    d = pc.load_device(MATCH, scaling=scaling, **CASE_KW[rad])
    if n20 is None:
        n20, T = pc.design_point(d)
    mine = {k: float(np.ravel(v)[0]) for k, v in pc.compute(d, np.array([n20]), np.array([T])).items()}
    mine["Paux"] = max(mine["Paux"], 0.0)          # CFSPOPCON clips P_aux at 0
    ds = xr.open_dataset(os.path.join(ROOT, "cfspopcon_ignitor", case, "output", "dataset.nc"))
    rows = []
    for k, var in PAIRS:
        c = at_point(ds, var, n20 * 10, T)
        diff = 100 * (mine[k] - c) / c if abs(c) > 1e-9 else float("nan")
        rows.append((k, mine[k], c, diff))
    if verbose:
        print(f"\n=== {case} at <n>={n20:.3f}e20, <T>={T:.4f} keV")
        for k, a, b, dd in rows:
            print(f"  {k:10s} s906_popcon.py={a:11.5g}  CFSPOPCON={b:11.5g}  diff={dd:8.3f} %")
    return rows


if __name__ == "__main__":
    worst = {}
    for case in ("brems_ipb98y2", "kr_ipb98y2", "brems_iter97l", "kr_iter97l"):
        for k, a, b, dd in check(case):
            if np.isfinite(dd):
                worst[k] = max(worst.get(k, 0), abs(dd))
    print("\nworst |diff| over the 4 cases [%]:", {k: round(v, 3) for k, v in worst.items()})
