#!/usr/bin/env python3
"""
Step 6: s906_popcon.py vs CFSPOPCON 9.0.0 for the 4 Ignitor cases in cfspopcon_ignitor/.

For each case, three models on the SAME (n, T) grid as the CFSPOPCON run (40 x 40):
  cfs      CFSPOPCON dataset.nc
  matched  s906_popcon.py with configs/cfspopcon_match.json (every convention switched to CFSPOPCON's)
  default  s906_popcon.py with its own conventions (same device inputs)

P_aux: CFSPOPCON clips P_aux at 0 (DIFFERENCES.md #19), so the P_aux = 0 contour is drawn from the
unclipped P_aux* = P_in - P_alpha - P_ohmic for CFSPOPCON (coupling efficiency 1, radiation not subtracted).

Outputs (results/step6/):
  overlay_<case>.png        contours from the three models on one axis
  points.csv                level B / B' point values at 5 fixed (n, T) points
  contour_shift.csv         level C shift in T at fixed n, per contour branch
  attribution.csv           default -> matched, one convention switch at a time, at the claimed point
  summary.md                tables of the above against the pre-registered bands (DIFFERENCES.md section 0)

Run with the CFSPOPCON venv:  ~/venvs/popcon/Scripts/python.exe tools/compare.py
"""
import csv
import json
import os
import sys

import numpy as np
import xarray as xr

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
import s906_popcon as pc  # noqa: E402

OUT = os.path.join(ROOT, "results", "step6")
MATCH = os.path.join(ROOT, "configs", "cfspopcon_match.json")
CASES = ("brems_ipb98y2", "kr_ipb98y2", "brems_iter97l", "kr_iter97l")
m = json.load(open(os.path.join(ROOT, "cfspopcon_ignitor", "matching_inputs.json")))
CASE_KW = {
    "brems": dict(impurity="none", Zeff=1.0, f_dil=1.0),
    "kr": dict(impurity="Kr", Lz_table="data/Kr_coronal_openadas.csv", c_imp_fixed=m["c_Kr"]),
}
# Fixed comparison points (<n> [1e20], <T> [keV]). The first is Ignitor's claimed point; the others are
# chosen to cover the grid (low n / high T, mid, high n / low T). Chosen by the AI tool, not sourced.
POINTS = [("claimed", None, None), ("P2", 2.5, 6.0), ("P3", 4.0, 8.0), ("P4", 6.0, 5.0), ("P5", 9.0, 3.0)]
# (s906_popcon.py key, CFSPOPCON variable)
QTY = [("W", "plasma_stored_energy"), ("tauE", "energy_confinement_time"), ("P_tau", "P_in"),
       ("Pfus", "P_fusion"), ("Pohm", "P_ohmic"), ("Prad", "P_radiation"), ("Paux", "Paux_unclipped"),
       ("Q", "Q"), ("betaN", "normalized_beta"), ("fG", "greenwald_fraction"), ("P_LH", "P_LH_thresh")]
BAND_B = 5.0          # % (DIFFERENCES.md section 0, level B)
BAND_BP_ABS = 1.0     # MW (level B')
BAND_C_ABS, BAND_C_REL = 0.3, 5.0   # keV, % (level C)
# Contours compared at level C: (key, level)
CONTOURS = [("Paux", 0.0), ("Q", 5.0), ("Q", 10.0), ("Pfus", 100.0)]
# Convention switches in configs/cfspopcon_match.json, grouped as in DIFFERENCES.md
SWITCHES = [
    ("n_scaling=volume (#1)", dict(n_scaling="volume")),
    ("kappa_97l=areal (#2)", dict(kappa_97l="areal")),
    ("ohmic_T=avg (#3)", dict(ohmic_T="avg")),
    ("synch_Ks=cfspopcon (#4)", dict(synch_Ks="cfspopcon")),
    ("W_model=product (#10)", dict(W_model="product")),
    ("geometry kappa_a/S/A_pol (#11-13)", dict(kappa_a=m["kappa_a"], S=33.893, A_pol=1.2743116071014968)),
    ("limits_convention=cfspopcon (#14-15)", dict(limits_convention="cfspopcon")),
    ("beta_model=cfspopcon (#16)", dict(beta_model="cfspopcon")),
]


def cfs_fields(ds):
    """CFSPOPCON fields as (n, T) arrays, n in 1e20, plus the unclipped P_aux."""
    n20 = ds["dim_average_electron_density"].values / 10
    T = ds["dim_average_electron_temp"].values
    dims = ("dim_average_electron_density", "dim_average_electron_temp")
    f = {}
    for key, var in QTY + [("Palpha", "P_alpha"), ("P_in", "P_in")]:
        if var == "Paux_unclipped":
            continue
        v = ds[var]
        if v.ndim == 1:
            v = v.broadcast_like(ds["P_in"])
        f[key] = v.transpose(*dims).values.astype(float)
    f["Paux"] = f["P_tau"] - f["Palpha"] - f["Pohm"]
    f["Q"] = f["Pfus"] / (np.maximum(f["Paux"], 0) + f["Pohm"])
    return n20, T, f


def device(case, which, **extra):
    rad, scaling = case.split("_", 1)
    if which == "matched":
        return pc.load_device(MATCH, scaling=scaling, **CASE_KW[rad], **extra)
    return pc.load_device(None, scaling=scaling, **CASE_KW[rad], **extra)


def popcon_fields(d, n20, T):
    N, TT = np.meshgrid(n20, T, indexing="ij")
    return pc.compute(d, N, TT)


def crossings(Tax, col, level):
    """T values where col(T) crosses level, ascending, by linear interpolation."""
    out = []
    for i in range(len(Tax) - 1):
        a, b = col[i] - level, col[i + 1] - level
        if np.isfinite(a) and np.isfinite(b) and a * b < 0:
            out.append(Tax[i] + (Tax[i + 1] - Tax[i]) * a / (a - b))
    return out


def masked(f, key):
    v = f[key]
    if key == "Q":
        return np.where(f["Paux"] > 0, v, np.nan)
    return v


def point_values(f_src, n20, T, n, t):
    """Bilinear interpolation of each field at (n, t)."""
    from scipy.interpolate import RegularGridInterpolator
    return {k: float(RegularGridInterpolator((n20, T), np.asarray(v, float))((n, t)))
            for k, v in f_src.items() if np.ndim(v) == 2}


def plot_overlay(case, n20, T, models, nd, Td, fname):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    style ={"cfs": ("-", 2.0), "matched": ("--", 1.4), "default": (":", 1.6)}
    labels = {"cfs": "CFSPOPCON 9.0.0", "matched": "s906_popcon.py, CFSPOPCON conventions",
              "default": "s906_popcon.py, own conventions"}
    colors = {("Paux", 0.0): pc.COL["ign"], ("Q", 5.0): pc.COL["q"], ("Q", 10.0): pc.COL["beta"],
              ("Pfus", 100.0): pc.COL["ink2"]}
    names = {("Paux", 0.0): "P_aux = 0", ("Q", 5.0): "Q = 5", ("Q", 10.0): "Q = 10", ("Pfus", 100.0): "P_fus = 100 MW"}
    fig, ax = plt.subplots(figsize=(8.5, 6))
    for mname, fc_ in (("cfs", pc.COL["ign"]), ("default", pc.COL["paux"])):
        pa = models[mname]["Paux"]
        if np.nanmin(pa) < 0:
            ax.contourf(n20, T, pa.T, levels=[np.nanmin(pa) - 1, 0], colors=[fc_], alpha=0.10)
    for mname, f in models.items():
        ls, lw = style[mname]
        for key, lvl in CONTOURS:
            fld = masked(f, key)
            if np.nanmin(fld) < lvl < np.nanmax(fld):
                ax.contour(n20, T, fld.T, levels=[lvl], colors=colors[(key, lvl)], linestyles=ls, linewidths=lw)
    ax.plot(nd, Td, marker="*", ms=14, mfc="#eda100", mec=pc.COL["ink"], ls="none")
    h = [Line2D([], [], color=c, lw=2, label=names[k]) for k, c in colors.items()]
    h += [Line2D([], [], color=pc.COL["ink"], ls=style[k][0], lw=style[k][1], label=labels[k]) for k in style]
    h += [Line2D([], [], marker="*", ms=11, mfc="#eda100", mec=pc.COL["ink"], ls="none", label="claimed point")]
    h += [Patch(facecolor=pc.COL["ign"], alpha=0.25, label="P_aux < 0, CFSPOPCON"),
          Patch(facecolor=pc.COL["paux"], alpha=0.25, label="P_aux < 0, s906_popcon.py own conventions")]
    ax.text(0.99, 0.01, "dashed (matched) lies on top of solid (CFSPOPCON) wherever it is not visible",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=7, color=pc.COL["ink2"])
    ax.legend(handles=h, loc="upper left", bbox_to_anchor=(1.01, 1), fontsize=8, frameon=False)
    ax.set_xlabel(r"$\langle n_e \rangle$ [$10^{20}$ m$^{-3}$]")
    ax.set_ylabel(r"$\langle T \rangle$ [keV]")
    ax.set_title(f"Ignitor, case {case}: CFSPOPCON vs s906_popcon.py (same 40x40 grid)", fontsize=10)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.tight_layout()
    fig.savefig(fname, dpi=150)
    plt.close(fig)


def main():
    os.makedirs(OUT, exist_ok=True)
    point_rows, shift_rows, attr_rows = [], [], []
    for case in CASES:
        ds = xr.open_dataset(os.path.join(ROOT, "cfspopcon_ignitor", case, "output", "dataset.nc"))
        n20, T, fc = cfs_fields(ds)
        dm, dd = device(case, "matched"), device(case, "default")
        nd, Td = pc.design_point(dm)
        models = {"cfs": fc, "matched": popcon_fields(dm, n20, T), "default": popcon_fields(dd, n20, T)}
        plot_overlay(case, n20, T, models, nd, Td, os.path.join(OUT, f"overlay_{case}.png"))

        # level B / B' / D: point values
        for pname, pn, pt in POINTS:
            n, t = (nd, Td) if pn is None else (pn, pt)
            ref = {k: float(v) for k, v in point_values({k: fc[k] for k, _ in QTY}, n20, T, n, t).items()}
            for which, d in (("matched", dm), ("default", dd)):
                mine = {k: float(np.ravel(v)[0]) for k, v in pc.compute(d, np.array([n]), np.array([t])).items()}
                for k, _ in QTY:
                    c, a = ref[k], mine[k]
                    rel = 100 * (a - c) / c if abs(c) > 1e-9 else float("nan")
                    if k == "Paux":
                        ok = abs(a - c) <= max(BAND_BP_ABS, abs(c) * BAND_B / 100)
                    elif k == "Q" and (a > 1e3 or c > 1e3):
                        ok = None
                    else:
                        ok = abs(rel) <= BAND_B
                    point_rows.append(dict(case=case, point=pname, n20=round(n, 4), T_keV=round(t, 4), model=which,
                                           qty=k, popcon=a, cfspopcon=c, diff_abs=a - c, diff_pct=rel,
                                           within_band="" if which == "default" else ok))

        # level C: contour shift at fixed n
        for key, lvl in CONTOURS:
            for i, n in enumerate(n20):
                xc = crossings(T, masked(fc, key)[i], lvl)
                for which in ("matched", "default"):
                    xm = crossings(T, masked(models[which], key)[i], lvl)
                    for b in range(max(len(xc), len(xm))):
                        tc = xc[b] if b < len(xc) else float("nan")
                        tm = xm[b] if b < len(xm) else float("nan")
                        dT = tm - tc
                        ok = (abs(dT) <= max(BAND_C_ABS, BAND_C_REL / 100 * tc)) if np.isfinite(dT) else False
                        shift_rows.append(dict(case=case, contour=f"{key}={lvl:g}", branch=b, n20=round(n, 4),
                                               model=which, T_cfspopcon=tc, T_popcon=tm, dT=dT,
                                               within_band="" if which == "default" else ok))

        # level D attribution: default -> matched, one switch at a time (both "alone" and cumulative)
        base = {k: float(np.ravel(v)[0]) for k, v in pc.compute(dd, np.array([nd]), np.array([Td])).items()}
        cum = {}
        for label, sw in SWITCHES:
            cum.update(sw)
            alone = {k: float(np.ravel(v)[0]) for k, v in
                     pc.compute(device(case, "default", **sw), np.array([nd]), np.array([Td])).items()}
            cumul = {k: float(np.ravel(v)[0]) for k, v in
                     pc.compute(device(case, "default", **cum), np.array([nd]), np.array([Td])).items()}
            for k in ("Paux", "W", "tauE", "Pohm", "fG", "betaN", "P_LH"):
                attr_rows.append(dict(case=case, switch=label, qty=k, default=base[k],
                                      alone=alone[k], delta_alone=alone[k] - base[k],
                                      cumulative=cumul[k]))

    write_csv(os.path.join(OUT, "points.csv"), point_rows)
    write_csv(os.path.join(OUT, "contour_shift.csv"), shift_rows)
    write_csv(os.path.join(OUT, "attribution.csv"), attr_rows)
    write_summary(point_rows, shift_rows, attr_rows)
    print("wrote", OUT)


def write_csv(path, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def fmt(x, p=3):
    if x is None or (isinstance(x, float) and not np.isfinite(x)):
        return "—"
    return f"{x:.{p}g}"


def write_summary(points, shifts, attr):
    L = ["# Step 6 summary: s906_popcon.py vs CFSPOPCON 9.0.0 (Ignitor)",
         "", "Generated by tools/compare.py. Numbers only. Bands: DIFFERENCES.md section 0.", ""]

    # B / B': matched, worst over points
    L += ["## Level B/B′: matched conventions, worst |diff| over the 5 points", "",
          "| case | " + " | ".join(k for k, _ in QTY) + " |", "|---|" + "---|" * len(QTY)]
    for case in CASES:
        cells = []
        for k, _ in QTY:
            rows = [r for r in points if r["case"] == case and r["model"] == "matched" and r["qty"] == k]
            if k == "Paux":
                w = max(abs(r["diff_abs"]) for r in rows)
                cells.append(f"{w:.2f} MW")
            else:
                vals = [abs(r["diff_pct"]) for r in rows if np.isfinite(r["diff_pct"]) and r["within_band"] is not None]
                cells.append(f"{max(vals):.2f} %" if vals else "—")
        L.append(f"| {case} | " + " | ".join(cells) + " |")
    nfail = sum(1 for r in points if r["model"] == "matched" and r["within_band"] is False)
    ntot = sum(1 for r in points if r["model"] == "matched" and r["within_band"] in (True, False))
    L += ["", f"Matched point comparisons outside band: **{nfail} / {ntot}**.", ""]
    fails = [r for r in points if r["model"] == "matched" and r["within_band"] is False]
    if fails:
        L += ["| case | point | qty | s906_popcon.py | CFSPOPCON | diff |", "|---|---|---|---|---|---|"]
        for r in fails:
            L.append(f"| {r['case']} | {r['point']} | {r['qty']} | {fmt(r['popcon'],4)} | {fmt(r['cfspopcon'],4)} | "
                     f"{fmt(r['diff_abs'],3)} ({fmt(r['diff_pct'],3)} %) |")
        L.append("")

    # D: claimed point, default vs CFSPOPCON
    L += ["## Level D: claimed point, s906_popcon.py with its OWN conventions vs CFSPOPCON", "",
          "| case | qty | s906_popcon.py default | CFSPOPCON | s906_popcon.py matched |", "|---|---|---|---|---|"]
    for case in CASES:
        for k, _ in QTY:
            rd = next(r for r in points if r["case"] == case and r["point"] == "claimed" and r["model"] == "default" and r["qty"] == k)
            rm = next(r for r in points if r["case"] == case and r["point"] == "claimed" and r["model"] == "matched" and r["qty"] == k)
            L.append(f"| {case} | {k} | {fmt(rd['popcon'],4)} | {fmt(rd['cfspopcon'],4)} | {fmt(rm['popcon'],4)} |")
    L.append("")

    # C: contour shifts
    L += ["## Level C: contour shift in ⟨T⟩ at fixed ⟨n⟩ (same 40×40 grid)", "",
          "Branch 0 = lowest-T crossing at that n, branch 1 = next. Which side is ignited differs by scaling: "
          "see the shaded regions in overlay_<case>.png.",
          "`missing` = n columns where only one model has that crossing.", "",
          "| case | contour | branch | model | n columns | max |ΔT| keV | median |ΔT| keV | outside band | missing |",
          "|---|---|---|---|---|---|---|---|---|"]
    for case in CASES:
        for key, lvl in CONTOURS:
            c = f"{key}={lvl:g}"
            for b in (0, 1):
                for which in ("matched", "default"):
                    rows = [r for r in shifts if r["case"] == case and r["contour"] == c and r["branch"] == b and r["model"] == which]
                    if not rows:
                        continue
                    both = [abs(r["dT"]) for r in rows if np.isfinite(r["dT"])]
                    miss = sum(1 for r in rows if not np.isfinite(r["dT"]))
                    out = sum(1 for r in rows if r["within_band"] is False and np.isfinite(r["dT"])) if which == "matched" else "—"
                    L.append(f"| {case} | {c} | {b} | {which} | {len(rows)} | {fmt(max(both) if both else float('nan'))} | "
                             f"{fmt(float(np.median(both)) if both else float('nan'))} | {out} | {miss} |")
    L.append("")

    # attribution
    L += ["## Attribution at the claimed point: one convention switched (default → CFSPOPCON's)", "",
          "ΔP_aux [MW] when ONLY that switch is applied to s906_popcon.py defaults; last row per case = all switches.", "",
          "| switch | " + " | ".join(CASES) + " |", "|---|" + "---|" * len(CASES)]
    for label, _ in SWITCHES:
        cells = [fmt(next(r["delta_alone"] for r in attr if r["case"] == c and r["switch"] == label and r["qty"] == "Paux"), 3)
                 for c in CASES]
        L.append(f"| {label} | " + " | ".join(cells) + " |")
    cells = []
    for c in CASES:
        rows = [r for r in attr if r["case"] == c and r["qty"] == "Paux"]
        cells.append(f"{fmt(rows[0]['default'],4)} → {fmt(rows[-1]['cumulative'],4)}")
    L.append("| P_aux default → all switches | " + " | ".join(cells) + " |")
    L.append("")
    with open(os.path.join(OUT, "summary.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
