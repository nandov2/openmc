#!/usr/bin/env python3
"""
Step 7: one-at-a-time sensitivity of the Ignitor POPCON (s906_popcon.py).

Two convention sets:
  own      s906_popcon.py defaults (Mo impurity, line-averaged n, profile W, ...)
  matched  configs/cfspopcon_match.json + Kr stand-in; reproduces CFSPOPCON to < 3 % (results/step6/summary.md),
           so it is used as a fast proxy for CFSPOPCON (one CFSPOPCON run takes 4-8 min)
crossed with the 4 confinement scalings.

Metrics per variant:
  Paux_claim   P_aux at the claimed point [MW], unclipped (< 0 = over-ignited)
  Q_claim      P_fus / (max(P_aux, 0) + P_ohm) at the claimed point
  H_ign        confinement multiplier at which P_aux = 0 at the claimed point (bisection)
  ign_ok_pct   % of the (n, T) grid that is ignited (P_aux <= 0) AND inside f_G, beta_N, f_rad limits
  op_ok_pct    % of the grid with 0 < P_aux <= P_aux,max AND inside the same limits
  Pfus_max_ok  largest P_fus [MW] over ignited-or-operable, in-limit grid points
  Hacc_claim   P_SOL / P_LH at the claimed point (H-mode access; only meaningful for ipb98y2)

Outputs (results/step7/): sensitivity.csv, summary.md, tornado_<conv>_<scaling>.png, H_scan.png,
                          popcon_<conv>_<scaling>.png (full POPCON plots of the 8 baselines)

Run:  ~/venvs/popcon/Scripts/python.exe tools/sensitivity.py
"""
import csv
import json
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
import s906_popcon as pc  # noqa: E402

OUT = os.path.join(ROOT, "results", "step7")
MATCH = os.path.join(ROOT, "configs", "cfspopcon_match.json")
m = json.load(open(os.path.join(ROOT, "cfspopcon_ignitor", "matching_inputs.json")))
SCALINGS = ("ipb98y2", "iter89p", "iter97l", "iter97l_lim")
CONV = {
    "own": (None, {}),
    "matched": (MATCH, dict(impurity="Kr", Lz_table="data/Kr_coronal_openadas.csv", c_imp_fixed=m["c_Kr"])),
}
# One-at-a-time variations. (label, group, overrides). Ranges: sourced alternatives where they exist
# (PARAMS.md), otherwise round numbers chosen by the AI tool and marked "chosen".
VARIANTS = [
    ("H = 0.8 (chosen)", "confinement", dict(H=0.8)),
    ("H = 1.2 (chosen)", "confinement", dict(H=1.2)),
    ("Zeff = 1.0 (pure)", "impurity", dict(Zeff=1.0)),
    ("Zeff = 1.6 (BJP04 ceiling)", "impurity", dict(Zeff=1.6)),
    ("impurity none, f_dil = 1", "impurity", dict(impurity="none", Zeff=1.0, f_dil=1.0, c_imp_fixed=0.0)),
    ("He ash tauHe*/tauE = 5 (FIRE value)", "impurity", dict(tauHe_ratio=5.0)),
    ("alpha_n = 0.5 (chosen)", "profiles", dict(alpha_n=0.5)),
    ("alpha_n = 1.5 (chosen)", "profiles", dict(alpha_n=1.5)),
    ("alpha_T = 1.5 (chosen)", "profiles", dict(alpha_T=1.5)),
    ("alpha_T = 3.0 (chosen)", "profiles", dict(alpha_T=3.0)),
    ("T0 = 10.5 keV (Ti0, EPS08)", "claimed point", dict(T0_design=10.5)),
    ("T0 = 11.5 keV (Te0, EPS08)", "claimed point", dict(T0_design=11.5)),
    ("n0 = 10.0e20 (BJP04)", "claimed point", dict(n0_design=10.0)),
    ("kappa = 1.77 (FEC b = 0.83)", "geometry", dict(kappa=1.77)),
    ("Ip = 9 MA (X-point config max)", "geometry", dict(Ip=9.0)),
    ("B = 12 T (chosen)", "geometry", dict(B=12.0)),
    ("A_eff = 2.0 (pure D, chosen)", "geometry", dict(A_eff=2.0)),
    ("subtract_rad = true", "convention", dict(subtract_rad=True)),
    ("n in scaling: volume avg", "convention", dict(n_scaling="volume")),
    ("n in scaling: line avg", "convention", dict(n_scaling="line")),
    ("W = product of averages", "convention", dict(W_model="product")),
    ("W = profile integral", "convention", dict(W_model="profile")),
    ("ohmic eta(<T>)", "convention", dict(ohmic_T="avg")),
    ("ohmic relaxed profile", "convention", dict(ohmic_T="profile")),
    ("neo resistivity x1.5 (chosen)", "ohmic", dict(neo_factor=1.5)),
    ("Spitzer only (no trapped)", "ohmic", dict(ohmic_model="spitzer")),
    ("no synchrotron", "radiation", dict(include_synch=False)),
]
GRID = dict(nmin=0.5, nmax=14.0, Tmin=1.0, Tmax=20.0, N=120)


def dev(conv, scaling, **ov):
    cfg, kw = CONV[conv]
    kw = dict(kw)
    kw.update(ov)
    return pc.load_device(cfg, scaling=scaling, **kw)


def at_claim(d):
    nd, Td = pc.design_point(d)
    return {k: float(np.ravel(v)[0]) for k, v in pc.compute(d, np.array([nd]), np.array([Td])).items()}


def H_ign(d, lo=0.05, hi=20.0):
    """H giving P_aux = 0 at the claimed point. P_aux falls monotonically with H."""
    from dataclasses import replace
    f = lambda H: at_claim(replace(d, H=H))["Paux"]
    if f(lo) < 0:
        return lo
    if f(hi) > 0:
        return float("inf")
    for _ in range(50):
        mid = np.sqrt(lo * hi)
        lo, hi = (mid, hi) if f(mid) > 0 else (lo, mid)
    return float(np.sqrt(lo * hi))


def grid_metrics(d):
    n20, T = np.meshgrid(np.linspace(GRID["nmin"], GRID["nmax"], GRID["N"]),
                         np.linspace(GRID["Tmin"], GRID["Tmax"], GRID["N"]))
    f = pc.compute(d, n20, T)
    lim = np.ones_like(T, bool)
    if d.fG_max > 0:
        lim &= f["fG"] <= d.fG_max
    if d.betaN_max > 0:
        lim &= f["betaN"] <= d.betaN_max
    if d.f_rad_max > 0:
        lim &= f["f_rad"] <= d.f_rad_max
    ign = (f["Paux"] <= 0) & lim
    op = (f["Paux"] > 0) & (f["Paux"] <= d.Paux_max) & lim
    ok = ign | op
    return dict(ign_ok_pct=100 * ign.mean(), op_ok_pct=100 * op.mean(),
                Pfus_max_ok=float(f["Pfus"][ok].max()) if ok.any() else 0.0)


def row(conv, scaling, label, group, d):
    p = at_claim(d)
    r = dict(conv=conv, scaling=scaling, variant=label, group=group,
             Paux_claim=p["Paux"], Q_claim=p["Q"], Pfus_claim=p["Pfus"], W_claim=p["W"], tauE_claim=p["tauE"],
             Pohm_claim=p["Pohm"], Prad_claim=p["Prad"], H_ign=H_ign(d), Hacc_claim=p["H_access"])
    r.update(grid_metrics(d))
    return r


def tornado(rows, conv, scaling, fname):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    base = next(r for r in rows if r["conv"] == conv and r["scaling"] == scaling and r["variant"] == "baseline")
    vs = [r for r in rows if r["conv"] == conv and r["scaling"] == scaling and r["variant"] != "baseline"]
    vs = [r for r in vs if abs(r["Paux_claim"] - base["Paux_claim"]) > 1e-6]
    vs.sort(key=lambda r: abs(r["Paux_claim"] - base["Paux_claim"]))
    fig, ax = plt.subplots(figsize=(8, 0.32 * len(vs) + 1.6))
    y = np.arange(len(vs))
    dv = [r["Paux_claim"] - base["Paux_claim"] for r in vs]
    ax.barh(y, dv, left=base["Paux_claim"], color=[pc.COL["paux"] if v > 0 else pc.COL["q"] for v in dv], height=0.7)
    ax.axvline(base["Paux_claim"], color=pc.COL["ink"], lw=1)
    ax.axvline(0, color=pc.COL["ign"], lw=1.5, ls="--")
    ax.axvline(18, color=pc.COL["paux_max"], lw=1.2, ls=":")
    ax.set_yticks(y)
    ax.set_yticklabels([r["variant"] for r in vs], fontsize=7.5)
    ax.set_xlabel("P_aux needed at the claimed point [MW]  (< 0: over-ignited)")
    ax.set_title(f"Ignitor, {conv} conventions, {scaling}: baseline P_aux = {base['Paux_claim']:.1f} MW\n"
                 f"green dashed: ignition (P_aux = 0); yellow dotted: installed ICRH 18 MW", fontsize=9)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.tight_layout()
    fig.savefig(fname, dpi=150)
    plt.close(fig)


def H_scan(fname):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from dataclasses import replace
    Hs = np.linspace(0.5, 1.5, 41)
    cols = [pc.COL["q"], pc.COL["beta"], pc.COL["paux"], pc.COL["greenwald"]]
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.5), sharey=True)
    for ax, conv in zip(axs, CONV):
        for c, s in zip(cols, SCALINGS):
            d = dev(conv, s)
            ax.plot(Hs, [at_claim(replace(d, H=H))["Paux"] for H in Hs], color=c, lw=1.8, label=s)
        ax.axhline(0, color=pc.COL["ign"], ls="--", lw=1.2)
        ax.axhline(18, color=pc.COL["paux_max"], ls=":", lw=1.2)
        ax.axhline(8, color=pc.COL["paux_max"], ls="-.", lw=1.0)
        ax.axvline(1, color=pc.COL["ink2"], lw=0.6)
        ax.set_title(f"{conv} conventions", fontsize=10)
        ax.set_xlabel("H (confinement multiplier)")
        ax.set_ylim(-60, 160)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    axs[0].set_ylabel("P_aux at the claimed point [MW]")
    axs[1].legend(fontsize=8, frameon=False, loc="upper right",
                  title="0: ignition; 18 MW: ICRH installed; 8 MW: delivered", title_fontsize=7)
    fig.tight_layout()
    fig.savefig(fname, dpi=150)
    plt.close(fig)


def main():
    os.makedirs(OUT, exist_ok=True)
    rows = []
    for conv in CONV:
        for s in SCALINGS:
            rows.append(row(conv, s, "baseline", "baseline", dev(conv, s)))
            for label, group, ov in VARIANTS:
                rows.append(row(conv, s, label, group, dev(conv, s, **ov)))
            # full POPCON figure of the baseline
            cfg, kw = CONV[conv]
            args = (["--config", cfg] if cfg else []) + ["--scaling", s]
            for k, v in kw.items():
                args += [f"--{k}", str(v)]
            args += ["--out", os.path.join(OUT, f"popcon_{conv}_{s}")]
            pc.main(args)
            tornado(rows, conv, s, os.path.join(OUT, f"tornado_{conv}_{s}.png"))
    H_scan(os.path.join(OUT, "H_scan.png"))
    with open(os.path.join(OUT, "sensitivity.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    write_summary(rows)
    print("wrote", OUT)


def g(x, p=3):
    return "∞" if x == float("inf") else f"{x:.{p}g}"


def write_summary(rows):
    L = ["# Step 7 summary: one-at-a-time sensitivity (s906_popcon.py)", "",
         "Generated by tools/sensitivity.py. Claimed point: n0 = 9.5e20, T0 = 11 keV (peak values held fixed).",
         "`matched` = CFSPOPCON conventions + Kr (proxy for CFSPOPCON, < 3 % at 220 points, results/step6).",
         "Ranges marked 'chosen' have no source; the others are sourced alternatives (PARAMS.md).", "",
         "## Baselines", "",
         "| conv | scaling | P_aux claim [MW] | Q claim | H for ignition | τE [s] | P_SOL/P_LH | ignited & in-limit [% grid] | operable ≤18 MW [% grid] | max P_fus in-limit [MW] |",
         "|---|---|---|---|---|---|---|---|---|---|"]
    for r in rows:
        if r["variant"] == "baseline":
            L.append(f"| {r['conv']} | {r['scaling']} | {r['Paux_claim']:.1f} | {g(r['Q_claim'])} | {g(r['H_ign'])} | "
                     f"{r['tauE_claim']:.3f} | {r['Hacc_claim']:.2f} | {r['ign_ok_pct']:.1f} | {r['op_ok_pct']:.1f} | "
                     f"{r['Pfus_max_ok']:.0f} |")
    for conv in CONV:
        for s in SCALINGS:
            base = next(r for r in rows if r["conv"] == conv and r["scaling"] == s and r["variant"] == "baseline")
            L += ["", f"## {conv} / {s}  (baseline P_aux = {base['Paux_claim']:.1f} MW, H_ign = {g(base['H_ign'])})", "",
                  "| variant | group | P_aux claim | ΔP_aux | Q claim | H for ignition | ignited & in-limit % | operable % |",
                  "|---|---|---|---|---|---|---|---|"]
            for r in rows:
                if r["conv"] == conv and r["scaling"] == s and r["variant"] != "baseline":
                    L.append(f"| {r['variant']} | {r['group']} | {r['Paux_claim']:.1f} | {r['Paux_claim'] - base['Paux_claim']:+.1f} | "
                             f"{g(r['Q_claim'])} | {g(r['H_ign'])} | {r['ign_ok_pct']:.1f} | {r['op_ok_pct']:.1f} |")
    with open(os.path.join(OUT, "summary.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
