#!/usr/bin/env python3
"""
Step 8: Ignitor claims (PARAMS.md section A) vs s906_popcon.py and CFSPOPCON.

Tables (results/step8/claim_check.md, .csv):
  A  claimed plasma state at ignition vs model values at the claimed point (scaling-independent quantities)
  B  per-scaling power balance at the claimed point: tau_E, P_aux needed, H for ignition, Q, P_SOL/P_LH
  C  9 MA H-mode claim ("Q >= 10, relatively broad", IGN-FEC p.2): Q >= 10 window under IPB98(y,2)
  D  engineering/time-scale numbers (flat-top vs tau_E and a resistive time estimate)

Every claimed value carries its PARAMS.md source key. No interpretation is written here.

Run:  ~/venvs/popcon/Scripts/python.exe tools/claim_check.py
"""
import csv
import json
import os
import sys
from dataclasses import replace

import numpy as np
import xarray as xr

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "tools"))
import s906_popcon as pc  # noqa: E402
from sensitivity import H_ign, at_claim, dev, SCALINGS  # noqa: E402

OUT = os.path.join(ROOT, "results", "step8")
CFS = {s: os.path.join(ROOT, "cfspopcon_ignitor", f"kr_{s}", "output", "dataset.nc") for s in ("ipb98y2", "iter97l")}


def cfs_at(path, n20, T):
    ds = xr.open_dataset(path)
    sel = dict(dim_average_electron_density=n20 * 10, dim_average_electron_temp=T)

    def g(var):
        v = ds[var]
        s = {k: x for k, x in sel.items() if k in v.dims}
        return float(v.interp(**s).values) if s else float(v.values)
    out = {k: g(v) for k, v in dict(W="plasma_stored_energy", Pfus="P_fusion", Palpha="P_alpha", Pohm="P_ohmic",
                                        Prad="P_radiation", tauE="energy_confinement_time", P_in="P_in",
                                        beta_t="beta_toroidal", beta_p="beta_poloidal", betaN="normalized_beta",
                                        q_star="q_star", Hacc="ratio_of_P_SOL_to_P_LH", P_LH="P_LH_thresh",
                                        Zeff="z_effective").items()}
    out["Paux"] = out["P_in"] - out["Palpha"] - out["Pohm"]
    return out


def betas(d, p):
    """beta_t, beta_p from the stored energy (<p> = W / 1.5 V); B_p from I_p over the ellipse perimeter."""
    _, V, *_ = pc.geometry(d)
    pav = p["W"] * 1e6 / (1.5 * V)
    L = 2 * np.pi * d.a * np.sqrt((1 + d.kappa**2) / 2)
    Bp = pc.MU0 * d.Ip * 1e6 / L
    return 2 * pc.MU0 * pav / d.B**2, 2 * pc.MU0 * pav / Bp**2


def table_A():
    own, mat = dev("own", "iter97l"), dev("matched", "iter97l")
    po, pm = at_claim(own), at_claim(mat)
    nd, Td = pc.design_point(own)
    pc_ = cfs_at(CFS["iter97l"], nd, Td)
    bto, bpo = betas(own, po)
    btm, bpm = betas(mat, pm)
    q95 = pc.geometry(own)[3]
    # (quantity, claimed, source, own, matched, cfspopcon, unit)
    rows = [
        ("W", 11.9, "BJP04 T.II; EPS08 T.I", po["W"], pm["W"], pc_["W"], "MJ"),
        ("P_alpha", 19.2, "BJP04 T.II; EPS08 T.I", po["Palpha"], pm["Palpha"], pc_["Palpha"], "MW"),
        ("P_fus", 96.0, "DERIVED 5 x P_alpha (no paper states it)", po["Pfus"], pm["Pfus"], pc_["Pfus"], "MW"),
        ("P_OH", 10.5, "BJP04 T.II (EPS08: 11.2)", po["Pohm"], pm["Pohm"], pc_["Pohm"], "MW"),
        ("P_rad total", 6.0, "BJP04 T.II", po["Prad"], pm["Prad"], pc_["Prad"], "MW"),
        ("P_brems", 3.9, "EPS08 T.I", po["P_brems"], pm["P_brems"], float("nan"), "MW"),
        ("tau_E = W/P_alpha", 0.62, "BJP04 T.II (11.9/19.2)", po["W"] / po["Palpha"], pm["W"] / pm["Palpha"],
         pc_["W"] / pc_["Palpha"], "s"),
        ("tau_E = W/(P_alpha+P_OH)", 0.39, "DERIVED from BJP04 T.II", po["W"] / (po["Palpha"] + po["Pohm"]),
         pm["W"] / (pm["Palpha"] + pm["Pohm"]), pc_["W"] / (pc_["Palpha"] + pc_["Pohm"]), "s"),
        ("beta_T", 1.2, "BJP04 T.II; EPS08 T.I", 100 * bto, 100 * btm, 100 * pc_["beta_t"], "%"),
        ("beta_p", 0.20, "BJP04 T.II; EPS08 T.I", bpo, bpm, pc_["beta_p"], "—"),
        ("q edge", 3.5, "BJP04 T.II (q_psi formula used here)", q95, q95, pc_["q_star"], "—"),
        ("Z_eff", 1.2, "BJP04 T.II (input, not a prediction)", po["Zeff_check"], pm["Zeff_check"], pc_["Zeff"], "—"),
        ("f_G (n̄/n_G)", float("nan"), "not stated", po["fG"], pm["fG"], float("nan"), "—"),
        ("beta_N", float("nan"), "not stated", po["betaN"], pm["betaN"], pc_["betaN"], "%·m·T/MA"),
    ]
    return rows, (nd, Td)


def table_B():
    rows = []
    for conv in ("own", "matched"):
        for s in SCALINGS:
            d = dev(conv, s)
            p = at_claim(d)
            # tau_E the scaling gives if the plasma were exactly self-heated: P = P_alpha + P_OH
            C, x = pc.tau_coeff(d, p["nbar20"] if d.n_scaling == "line" else pc.design_point(d)[0])
            tau_selfheat = C * (p["Palpha"] + p["Pohm"]) ** -x
            rows.append(dict(source=f"s906_popcon.py {conv}", scaling=s, tauE_at_Pselfheat=tau_selfheat,
                             tauE_needed=p["W"] / (p["Palpha"] + p["Pohm"]), Paux=p["Paux"], H_ign=H_ign(d),
                             Q=p["Q"], Hacc=p["H_access"], P_LH=p["P_LH"]))
    nd, Td = pc.design_point(pc.Device())
    for s, path in CFS.items():
        c = cfs_at(path, nd, Td)
        rows.append(dict(source="CFSPOPCON 9.0.0 (Kr)", scaling=s, tauE_at_Pselfheat=float("nan"),
                         tauE_needed=c["W"] / (c["Palpha"] + c["Pohm"]), Paux=c["Paux"], H_ign=float("nan"),
                         Q=c["Pfus"] / (max(c["Paux"], 0) + c["Pohm"]), Hacc=c["Hacc"], P_LH=c["P_LH"]))
    return rows


def table_C():
    """9 MA H-mode: IPB98(y,2), same geometry (ASSUMPTION: the X-point shape is not modelled)."""
    out = []
    n20, T = np.meshgrid(np.linspace(0.5, 14, 160), np.linspace(1, 20, 160))
    for conv in ("own", "matched"):
        d = dev(conv, "ipb98y2", Ip=9.0)
        f = pc.compute(d, n20, T)
        lim = (f["fG"] <= d.fG_max) & (f["betaN"] <= d.betaN_max) & (f["f_rad"] <= d.f_rad_max)
        hm = f["H_access"] >= 1
        for pmax in (18.0, 8.0, 5.0):
            okQ = lim & hm & (f["Paux"] > 0) & (f["Paux"] <= pmax) & (f["Q"] >= 10)
            ign = lim & hm & (f["Paux"] <= 0)
            pa = np.where(okQ, f["Paux"], np.nan)
            out.append(dict(conv=conv, Paux_max=pmax, Q10_cells_pct=100 * okQ.mean(), ignited_Hmode_pct=100 * ign.mean(),
                            Q10_n_range=(f"{n20[okQ].min():.2f}–{n20[okQ].max():.2f}" if okQ.any() else "none"),
                            Q10_T_range=(f"{T[okQ].min():.1f}–{T[okQ].max():.1f}" if okQ.any() else "none"),
                            Q10_min_Paux=float(np.nanmin(pa)) if okQ.any() else float("nan"),
                            Q10_Pfus_range=(f"{f['Pfus'][okQ].min():.0f}–{f['Pfus'][okQ].max():.0f}" if okQ.any() else "none")))
        nd, Td = pc.design_point(d)
        p = at_claim(d)
        out.append(dict(conv=conv, Paux_max="P_LH at claimed n", Q10_cells_pct=float("nan"), ignited_Hmode_pct=float("nan"),
                        Q10_n_range=f"P_LH = {p['P_LH']:.1f} MW (claim 15–17 MW, BJP04 p.1789)",
                        Q10_T_range="", Q10_min_Paux=float("nan"), Q10_Pfus_range=""))
    return out


def table_D(nd, Td):
    d = pc.Device()
    p = at_claim(d)
    eps, V, S, q95, ka, A_pol = pc.geometry(d)
    eta = 2.8e-8 * d.Zeff * 0.9 * pc.trapped_enhancement(eps) / Td**1.5          # eta_neo(<T>)
    tau_R = pc.MU0 * d.a**2 * d.kappa / eta                                        # ASSUMPTION: crude L/R estimate
    return [("flat-top (BJP04 T.I, '4+4 s')", 4.0, "s"),
            ("claimed tau_E (BJP04 T.II)", 0.62, "s"),
            ("flat-top / claimed tau_E", 4.0 / 0.62, "—"),
            ("model tau_E, own/iter97l", at_claim(dev("own", "iter97l"))["tauE"], "s"),
            ("flat-top / model tau_E (own/iter97l)", 4.0 / at_claim(dev("own", "iter97l"))["tauE"], "—"),
            ("resistive time mu0 a^2 kappa / eta_neo(<T>)  [crude estimate]", tau_R, "s"),
            ("flat-top / resistive time", 4.0 / tau_R, "—"),
            ("P_fus / S (neutron+alpha wall load proxy)", p["Pfus"] / S, "MW/m²")]


def g(x, p=3):
    if isinstance(x, str):
        return x
    if x is None or not np.isfinite(x):
        return "—" if x != float("inf") else "∞"
    return f"{x:.{p}g}"


def main():
    os.makedirs(OUT, exist_ok=True)
    A, (nd, Td) = table_A()
    B, C, D = table_B(), table_C(), table_D(nd, Td)
    L = ["# Step 8: Ignitor claim check (numbers only)", "",
         f"Generated by tools/claim_check.py. Claimed point: n0 = 9.5e20, T0 = 11 keV → ⟨n⟩ = {nd:.3f}e20, ⟨T⟩ = {Td:.3f} keV.",
         "Sources: PARAMS.md keys. `own` = s906_popcon.py defaults (Mo); `matched` = CFSPOPCON conventions + Kr; "
         "CFSPOPCON = kr_iter97l / kr_ipb98y2 datasets.", "",
         "## A. Plasma state at ignition (scaling-independent; ITER97-L runs used for the CFSPOPCON column)", "",
         "| quantity | claimed | source | s906_popcon.py own | own / claim | s906_popcon.py matched | CFSPOPCON | CFSPOPCON / claim | unit |",
         "|---|---|---|---|---|---|---|---|---|"]
    for q, c, src, o, mm, cf, u in A:
        L.append(f"| {q} | {g(c)} | {src} | {g(o)} | {g(o / c if np.isfinite(c) else float('nan'))} | {g(mm)} | {g(cf)} | "
                 f"{g(cf / c if np.isfinite(c) else float('nan'))} | {u} |")
    L += ["", "## B. Power balance at the claimed point, by scaling", "",
          "Claim: ignition with ohmic heating only, P_ICRH = 0 (BJP04 abstract; EPS08 T.I). Confinement basis of the claim: "
          "JETTO calibrated to τE ≈ ITER97-L (BJP04 p.1789).", "",
          "| model | scaling | τE from scaling at P = P_α+P_OH [s] | τE needed W/(P_α+P_OH) [s] | P_aux needed [MW] | H for ignition | Q | P_SOL/P_LH |",
          "|---|---|---|---|---|---|---|---|"]
    for r in B:
        L.append(f"| {r['source']} | {r['scaling']} | {g(r['tauE_at_Pselfheat'])} | {g(r['tauE_needed'])} | {g(r['Paux'])} | "
                 f"{g(r['H_ign'])} | {g(r['Q'])} | {g(r['Hacc'])} |")
    L += ["", "## C. 9 MA double-X-point H-mode: 'Q ≥ 10 … relatively broad' (IGN-FEC p.2)", "",
          "IPB98(y,2), I_p = 9 MA, otherwise the 11 MA limiter geometry (ASSUMPTION: X-point shape not modelled). "
          "Cells: % of a 160×160 grid (⟨n⟩ 0.5–14e20, ⟨T⟩ 1–20 keV) inside f_G, β_N, f_rad limits AND P_SOL ≥ P_LH.", "",
          "| conv | P_aux,max [MW] | Q≥10 & 0<P_aux≤max [% grid] | ignited H-mode [% grid] | ⟨n⟩ range | ⟨T⟩ range | min P_aux for Q≥10 | P_fus range [MW] |",
          "|---|---|---|---|---|---|---|---|"]
    for r in C:
        L.append(f"| {r['conv']} | {r['Paux_max']} | {g(r['Q10_cells_pct'])} | {g(r['ignited_Hmode_pct'])} | {r['Q10_n_range']} | "
                 f"{r['Q10_T_range']} | {g(r['Q10_min_Paux'])} | {r['Q10_Pfus_range']} |")
    L += ["", "## D. Time scales and loads (own conventions, claimed point)", "", "| quantity | value | unit |", "|---|---|---|"]
    for q, v, u in D:
        L.append(f"| {q} | {g(v)} | {u} |")
    with open(os.path.join(OUT, "claim_check.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(L) + "\n")
    with open(os.path.join(OUT, "claim_check_A.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["quantity", "claimed", "source", "own", "matched", "cfspopcon", "unit"])
        w.writerows(A)
    with open(os.path.join(OUT, "claim_check_B.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(B[0]))
        w.writeheader()
        w.writerows(B)
    print(open(os.path.join(OUT, "claim_check.md"), encoding="utf-8").read())


if __name__ == "__main__":
    main()
