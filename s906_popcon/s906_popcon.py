#!/usr/bin/env python3
"""
0-D tokamak POPCON (22.S906 project, gen-AI tool). Default device: Ignitor (sources in PARAMS.md).

Axes: volume-averaged n_e [1e20 m^-3] vs volume-averaged T [keV] (Ti = Te).
Profiles: n = n0 (1-rho^2)^alpha_n, T = T0 (1-rho^2)^alpha_T, integrated over rho with dV = V 2 rho drho.

Steady-state power balance with tau_E = C * P_tau^-x (closed form, no iteration):
    P_tau = (W / C)^(1/(1-x)),   tau_E = W / P_tau
    subtract_rad = False (default):  P_tau = P_alpha + P_ohm + P_aux
    subtract_rad = True:             P_tau = P_alpha + P_ohm + P_aux - P_rad
=>  P_aux = P_tau (+ P_rad) - P_alpha - P_ohm          (P_aux < 0: over-ignited, not a steady state)
    Q     = P_fus / (P_aux + P_ohm)                     (FIRE/Meade definition; P_aux clipped at 0)

Usage:
    python s906_popcon.py                                   # Ignitor reference case
    python s906_popcon.py --scaling iter97l --out out/ign97
    python s906_popcon.py --config configs/cfspopcon_match.json --impurity none
"""
import argparse
import functools
import json
import math
import os
from dataclasses import dataclass, asdict, fields
import numpy as np

_trapz = getattr(np, "trapezoid", None) or np.trapz
HERE = os.path.dirname(os.path.abspath(__file__))

E_ALPHA = 3.52e6 * 1.602e-19  # J (1/5 of 17.6 MeV, same split as CFSPOPCON fusion_data.py)
E_FUS = 17.6e6 * 1.602e-19    # J
KEV = 1.602e-16               # J
MU0 = 4e-7 * np.pi
H_MODE_SCALINGS = {"ipb98y2"}


@dataclass
class Device:
    # Sources: see PARAMS.md. BJP04 = Bombarda et al., Braz. J. Phys. 34(4B) 1786 (2004).
    R: float = 1.32        # major radius [m]                 BJP04 Table I
    a: float = 0.47        # minor radius [m]                 BJP04 Table I
    kappa: float = 1.83    # edge/separatrix elongation b/a   BJP04 Table I (user-confirmed over 1.77)
    delta: float = 0.4     # edge triangularity               BJP04 Table I
    kappa_a: float = 0.0   # areal elongation V/(2 pi^2 R a^2), used by IPB98(y,2); 0 -> derived from V
    V: float = 10.0        # plasma volume [m^3]              BJP04 Table I; 0 -> 2 pi^2 R a^2 kappa_a
    S: float = 36.0        # plasma surface [m^2]             BJP04 Table I; 0 -> ellipse approximation
    B: float = 13.0        # on-axis toroidal field [T]       BJP04 Table I
    Ip: float = 11.0       # plasma current [MA]              BJP04 Table I
    f_bs: float = 0.078    # bootstrap fraction 0.86/11 MA    Coppi et al. EPS 2008 P-1.113 Table I
    A_eff: float = 2.5     # average ion mass [amu], 50/50 DT UNVERIFIED (assumption)
    Zeff: float = 1.2      #                                  BJP04 Table II
    # Impurity: Mo (TZM tiles, Coppi et al. FEC FT/P5-27 p.4). Concentration is set from Zeff by
    # quasineutrality; Lz and <Z> from OpenADAS 1989 Mo data (Abels-van Maanen 1985) processed by
    # radas into a coronal table (tools/extract_radas_table.py). "none" -> f_dil + Zeff brems.
    impurity: str = "Mo"
    Lz_table: str = "data/Mo_coronal_openadas89.csv"
    f_dil: float = 0.9     # fuel-ion fraction n_DT / n_e; ONLY used when impurity="none"   UNVERIFIED
    # He ash: n_He = (fusion rate) * tauHe_ratio * tau_E, flat profile. 0 = off.
    # FIRE used 5 (PPPL-3582 Table I); no Ignitor source found -> off by default.
    tauHe_ratio: float = 0.0
    # If > 0: fixed impurity concentration n_imp/n_e (Zeff then follows), instead of deriving it from Zeff.
    # CFSPOPCON takes concentrations as input, so the comparison runs use this.
    c_imp_fixed: float = 0.0
    # Stored energy: "profile" = 1.5 <(n_e + n_i) T> (volume integral of the profiles);
    # "product" = 1.5 (<n_e> + <n_i>) <T>, what CFSPOPCON plasma_stored_energy.py does.
    W_model: str = "profile"
    # Cross-section area for the ohmic loop voltage. 0 -> V/(2 pi R) (consistent with V). CFSPOPCON uses
    # pi a^2 kappa_A (resistive_heating.py calc_loop_voltage), which is NOT consistent with its own V formula.
    A_pol: float = 0.0
    # Limit formulas: "line" = Greenwald and Martin P_LH on line-averaged n, no mass correction;
    # "cfspopcon" = volume-averaged n, Martin x (2 / A_eff), Ryter 2014 low-density branch (threshold_power.py).
    limits_convention: str = "line"
    # beta_N: "W" = toroidal beta from the stored energy W; "cfspopcon" = total beta 1/(1/b_t + 1/b_p) with
    # b = 2 mu0 <n_e>(<Te>+<Ti>)/B^2 (beta.py, Freidberg eq. 11.58 as cited there).
    beta_model: str = "W"
    # Profiles read from BJP04 Fig. 1 at ignition (n0/<n> = 2.0, nbar/<n> = 1.32) and the W = 11.9 MJ
    # cross-check (p0/<p> = 4.16 -> alpha_T = 2.2). PARAMS.md section H; user-confirmed.
    alpha_n: float = 1.0
    alpha_T: float = 2.2
    H: float = 1.0         # confinement multiplier
    scaling: str = "ipb98y2"   # ipb98y2 | iter89p | iter97l | iter97l_lim
    # Density fed to tau_E scalings: "line" (definition of the databases) or "volume" (what CFSPOPCON does).
    n_scaling: str = "line"
    # ITER97-L elongation: "sep" (Kaye 1997 App. B #20, boundary) or "areal" (what CFSPOPCON uses).
    kappa_97l: str = "sep"
    # Ohmic: "wesson_neo" = Spitzer x Zeff x 0.9 x trapped-particle enhancement (Wesson, Tokamaks, p.801,
    # as implemented in CFSPOPCON resistive_heating.py, method 3); "spitzer" = Spitzer x Zeff only.
    ohmic_model: str = "wesson_neo"
    ohmic_T: str = "profile"   # "profile": relaxed current, 1/<1/eta(T(rho))>; "avg": eta(<T>) (CFSPOPCON)
    neo_factor: float = 1.0    # extra multiplier on resistivity (sensitivity knob)
    rel_brems: bool = True     # relativistic correction, Stott 2005 eq. 13 as in CFSPOPCON bremsstrahlung.py
    include_synch: bool = True
    Rw: float = 0.8            # synchrotron wall reflectivity UNVERIFIED (CFSPOPCON code value)
    synch_Ks: str = "own"      # "own": profile factor from alpha_n/alpha_T; "cfspopcon": fixed alpha_n=0.5, alpha_T=1
    # Power in tau_E. False (default): radiation NOT subtracted -- ITER L-mode DB definition (Kaye 1997,
    # App. B #68-69) and the only option in CFSPOPCON. True: "Freidberg" convention, for sensitivity runs.
    subtract_rad: bool = False
    # Limits: provenance tiers in PARAMS.md section D. 0 switches a limit off.
    betaN_max: float = 2.8     # [% m T / MA] Troyon 1984 (secondary sources only)          Tier 2
    q95_min: float = 2.0       # student-chosen; ITER-FEAT design rule is q95 = 3            Tier 3
    fG_max: float = 1.0        # Greenwald, line-averaged n (Greenwald 1988; ITER-FEAT rule) Tier 2
    Paux_max: float = 18.0     # [MW] installed ICRH "<18 MW", BJP04 Table I                 Tier 1
    f_rad_max: float = 0.9     # P_rad / P_in, student-chosen                                Tier 3
    Psol_R_max: float = 0.0    # [MW/m] divertor metric; off (Ignitor 11 MA config is limited)
    # Claimed ignition point (Coppi et al., EPS 2008 P-1.113, Table I): ne0 = 9.5e20 m^-3;
    # Te0, Ti0 = 11.5, 10.5 keV -> 11.0 keV for this Ti = Te model (DERIVED: mean of the two).
    n0_design: float = 9.5     # [1e20 m^-3] peak density
    T0_design: float = 11.0    # [keV] peak temperature


# --------------------------------------------------------------------------- physics kernels
def sigmav_dt(T):
    """Bosch-Hale DT reactivity [m^3/s]; T in keV (valid 0.2-100 keV)."""
    T = np.clip(T, 0.2, 100.0)
    BG, mrc2 = 34.3827, 1124656.0
    C1, C2, C3, C4, C5, C6, C7 = (1.17302e-9, 1.51361e-2, 7.51886e-2,
                                  4.60643e-3, 1.35e-2, -1.0675e-4, 1.366e-5)
    th = T / (1 - T * (C2 + T * (C4 + T * C6)) / (1 + T * (C3 + T * (C5 + T * C7))))
    xi = (BG**2 / (4 * th)) ** (1 / 3)
    return C1 * th * np.sqrt(xi / (mrc2 * T**3)) * np.exp(-3 * xi) * 1e-6


def brems_density(ne, Te, zeff, relativistic=True):
    """Bremsstrahlung power density [W/m^3]; ne [m^-3], Te [keV]. 5.35e-37 Zeff ne^2 sqrt(Te) x relativistic factor."""
    Te = np.clip(Te, 0.01, None)
    x = 1.0
    if relativistic:
        Tm = 511.0
        x = (1 + 2 * Te / Tm) * (1 + (2 / zeff) * (1 - 1 / (1 + Te / Tm)))
    return 5.35e-37 * zeff * ne**2 * np.sqrt(Te) * x


def trapped_enhancement(eps):
    """Neoclassical resistivity enhancement, CFSPOPCON method 3 (Wesson, Tokamaks)."""
    return 0.609 / (0.609 - 0.785 * eps**0.5 + 0.269 * eps)


def kappa_areal(d):
    """Areal elongation: given, else V/(2 pi^2 R a^2), else falls back to kappa."""
    if d.kappa_a > 0:
        return d.kappa_a
    if d.V > 0:
        return d.V / (2 * np.pi**2 * d.R * d.a**2)
    return d.kappa


def geometry(d):
    eps = d.a / d.R
    ka = kappa_areal(d)
    V = d.V if d.V > 0 else 2 * np.pi**2 * d.R * d.a**2 * ka
    S = d.S if d.S > 0 else 4 * np.pi**2 * d.R * d.a * np.sqrt((1 + d.kappa**2) / 2)
    A_pol = d.A_pol if d.A_pol > 0 else V / (2 * np.pi * d.R)   # poloidal cross-section area [m^2]
    # ITER guideline q95 formula; whether it wants kappa95/delta95 or separatrix values is
    # UNVERIFIED -- we pass the edge values from BJP04.
    q95 = (5 * d.a**2 * d.B / (d.R * d.Ip)
           * (1 + d.kappa**2 * (1 + 2 * d.delta**2 - 1.2 * d.delta**3)) / 2
           * (1.17 - 0.65 * eps) / (1 - eps**2) ** 2)
    return eps, V, S, q95, ka, A_pol


def line_avg_factor(aN):
    """n_bar / <n> for n = n0 (1-rho^2)^aN: line average over the midplane chord vs volume average."""
    line = np.sqrt(np.pi) * math.gamma(aN + 1) / (2 * math.gamma(aN + 1.5))   # int_0^1 (1-x^2)^aN dx
    return line * (1 + aN)


def tau_coeff(d, n20_scal):
    """tau_E = C * P^-x  (tau [s], P [MW]); returns C, x. n20_scal: density per d.n_scaling [1e20 m^-3]."""
    eps = d.a / d.R
    n19 = n20_scal * 10
    if d.scaling == "ipb98y2":
        # kappa here is the areal elongation kappa_a (ITER Physics Basis 1999 definition)
        C = (0.0562 * d.H * d.Ip**0.93 * d.B**0.15 * n19**0.41 * d.A_eff**0.19
             * d.R**1.97 * eps**0.58 * kappa_areal(d)**0.78)
        return C, 0.69
    if d.scaling == "iter89p":
        C = (0.048 * d.H * d.Ip**0.85 * d.R**1.2 * d.a**0.3 * d.kappa**0.5
             * n20_scal**0.1 * d.B**0.2 * d.A_eff**0.5)
        return C, 0.50
    # ITER97-L: Kaye et al., ITER L-mode confinement database, PPPL-3266 (1997) / NF 37 1303,
    # Table 14. kappa = boundary (separatrix) elongation, n = central line average [1e19],
    # P = P_L,th: heating power, radiation NOT subtracted.
    k97 = d.kappa if d.kappa_97l == "sep" else kappa_areal(d)
    if d.scaling == "iter97l":
        C = (0.023 * d.H * d.Ip**0.96 * d.B**0.03 * k97**0.64 * d.R**1.83
             * (d.R / d.a)**0.06 * n19**0.40 * d.A_eff**0.20)
        return C, 0.73
    if d.scaling == "iter97l_lim":   # same table, "Limiter Only" column
        C = (0.044 * d.H * d.Ip**0.95 * d.B**0.05 * k97**0.75 * d.R**1.68
             * (d.R / d.a)**-0.22 * n19**0.30 * d.A_eff**-0.01)
        return C, 0.74
    raise ValueError(d.scaling)


def synchrotron_density(d, ne, Te):
    """Synchrotron power density [W/m^3]. Stott 2005 eq. 15 as implemented in CFSPOPCON 9.0.0
    synchrotron.py (applied locally in rho). Original paper not read -> form UNVERIFIED."""
    ne20 = np.clip(ne / 1e20, 1e-6, None)     # profiles reach 0 at rho = 1; avoid 0 * inf there
    Te = np.clip(Te, 1e-3, None)
    aN, aT = (d.alpha_n, d.alpha_T) if d.synch_Ks == "own" else (0.5, 1.0)
    gT = 2.0
    rhoa = 6.04e3 * d.a * ne20 / d.B
    Ks = ((aN + 3.87 * aT + 1.46) ** -0.79 * (1.98 + aN) ** 1.36 * gT**2.14
          * (gT**1.53 + 1.87 * aT - 0.16) ** -1.33)
    Gs = 0.93 * (1 + 0.85 * np.exp(-0.82 * d.R / d.a))
    Phi = (6.86e-5 * d.kappa**-0.21 * (16 + Te) ** 2.61
           * ((rhoa / (1 - d.Rw)) ** 0.41 + 0.12 * Te) ** -1.51 * Ks * Gs)
    return 6.25e-3 * ne20 * Te * d.B**2 * Phi * 1e6      # MW/m^3 -> W/m^3


@functools.lru_cache(maxsize=4)
def _load_table(path):
    with open(path) as fh:
        lines = [ln for ln in fh if ln.strip() and not ln.startswith("#")]
    cols = lines[0].strip().split(",")
    tab = np.array([[float(x) for x in ln.split(",")] for ln in lines[1:]])
    col = {c: tab[:, k] for k, c in enumerate(cols)}
    return np.log(col["Te_keV"]), np.log(col["Lz_Wm3"]), col["Zbar"]


def impurity_rates(d, Tloc):
    """Coronal <Z>(Te) and Lz(Te) [W m^3], log-log interpolated, clamped at the table ends."""
    path = d.Lz_table if os.path.isabs(d.Lz_table) else os.path.join(HERE, d.Lz_table)
    lnT, lnLz, Zbar = _load_table(path)
    x = np.log(np.clip(Tloc, 1e-3, None))
    return np.interp(x, lnT, Zbar), np.exp(np.interp(x, lnT, lnLz))


# --------------------------------------------------------------------------- 0-D model
def compute(d, n20, T, n_rho=64, he_iters=25):
    """n20, T: arrays of volume-averaged n_e [1e20 m^-3] and T [keV] (same shape). Returns dict of fields."""
    n20, T = np.asarray(n20, float), np.asarray(T, float)
    eps, V, S, q95, ka, A_pol = geometry(d)
    ne = n20 * 1e20
    aN, aT = d.alpha_n, d.alpha_T
    rho = np.linspace(0, 1, n_rho).reshape((-1,) + (1,) * n20.ndim)
    r1 = rho.ravel()
    nloc = (ne * (1 + aN))[None] * (1 - rho**2) ** aN
    Tloc = (T * (1 + aT))[None] * (1 - rho**2) ** aT
    vavg = lambda prof: _trapz(prof * 2 * rho, r1, axis=0)     # volume average over rho
    nbar20 = n20 * line_avg_factor(aN)
    n20_scal = nbar20 if d.n_scaling == "line" else n20

    if d.impurity.lower() == "none":
        Zbar = np.zeros_like(Tloc)
        Lz = np.zeros_like(Tloc)
        dZ_avg = None
    else:
        Zbar, Lz = impurity_rates(d, Tloc)
        dZ_avg = vavg(nloc * (Zbar**2 - Zbar)) / vavg(nloc)   # <Zbar^2 - Zbar>_ne

    sv = sigmav_dt(Tloc)
    C, x = tau_coeff(d, n20_scal)
    f_He = np.zeros_like(T)
    he_resid = np.zeros_like(T)
    for it in range(he_iters if d.tauHe_ratio > 0 else 1):
        if it > 0:   # damped fixed-point update from the previous iterate, BEFORE composition -> consistent output
            rate = Pfus * 1e6 / (E_FUS * V)                                 # reactions / m^3 / s
            f_new = np.clip(rate * d.tauHe_ratio * tauE / ne, 0, 0.2)
            he_resid = np.abs(f_new - f_He)
            f_He = 0.5 * f_He + 0.5 * f_new
        if dZ_avg is None:
            c_imp = np.zeros_like(T)
            f_fuel = np.broadcast_to(d.f_dil - 2 * f_He, T.shape)[None]
        else:
            if d.c_imp_fixed > 0:
                c_imp = np.full_like(T, d.c_imp_fixed)
            else:
                c_imp = np.clip((d.Zeff - 1 - 2 * f_He) / dZ_avg, 0, None)    # Zeff budget after He
            f_fuel = 1 - c_imp[None] * Zbar - 2 * f_He[None]
        f_ion = f_fuel + c_imp[None] + f_He[None]
        pf = (f_fuel / 2 * nloc) ** 2 * sv * E_FUS                          # W/m^3
        Pfus = vavg(pf) * V / 1e6
        if d.W_model == "profile":
            W = 1.5 * vavg((1 + f_ion) * nloc * Tloc) * KEV * V / 1e6        # MJ
        else:   # product of volume averages
            W = 1.5 * vavg((1 + f_ion) * nloc) * T * KEV * V / 1e6
        P_tau = (W / C) ** (1 / (1 - x))
        tauE = W / P_tau
    Palpha = Pfus * E_ALPHA / E_FUS
    Zeff_comp = vavg(nloc * (f_fuel + c_imp[None] * Zbar**2 + 4 * f_He[None])) / vavg(nloc)
    zeff_ohm = Zeff_comp if (d.c_imp_fixed > 0 and dZ_avg is not None) else d.Zeff   # Zeff used in Spitzer

    # ohmic: Spitzer x Zeff x neoclassical enhancement; relaxed current (profile) or eta(<T>)
    T_ohm = np.clip(Tloc, 0.05, None)
    enh = 0.9 * trapped_enhancement(eps) if d.ohmic_model == "wesson_neo" else 1.0
    eta_loc = d.neo_factor * 2.8e-8 * zeff_ohm * enh / T_ohm**1.5           # Ohm m
    eta = (1 / vavg(1 / eta_loc) if d.ohmic_T == "profile"
           else d.neo_factor * 2.8e-8 * zeff_ohm * enh / np.clip(T, 0.05, None) ** 1.5)
    I_ind = d.Ip * 1e6 * (1 - d.f_bs)
    Pohm = eta * I_ind**2 * 2 * np.pi * d.R / A_pol / 1e6               # MW

    zb = 1.0 if dZ_avg is not None else d.Zeff     # impurity brems is inside the ADAS Lz (as in CFSPOPCON)
    P_brems = vavg(brems_density(nloc, Tloc, zb, d.rel_brems)) * V / 1e6
    P_line = vavg(c_imp[None] * nloc**2 * Lz) * V / 1e6
    P_synch = vavg(synchrotron_density(d, nloc, Tloc)) * V / 1e6 if d.include_synch else np.zeros_like(T)
    Prad = P_brems + P_line + P_synch

    Paux = P_tau + (Prad if d.subtract_rad else 0) - Palpha - Pohm
    P_in = Palpha + Pohm + np.maximum(Paux, 0)
    Q = Pfus / (np.maximum(Paux, 0) + Pohm)

    nG = d.Ip / (np.pi * d.a**2)
    if d.beta_model == "W":
        betaN = 100 * (2 * MU0 * (W * 1e6 / (1.5 * V)) / d.B**2) * d.a * d.B / d.Ip
    else:
        nT = ne * 2 * T * KEV                                            # <n_e>(<Te> + <Ti>), Ti = Te
        b_t = 2 * MU0 * nT / d.B**2
        b_p = 2 * MU0 * nT / (MU0 * d.Ip * 1e6 / (2 * np.pi * d.a)) ** 2
        betaN = 100 / (1 / b_t + 1 / b_p) * d.a * d.B / d.Ip
    martin = lambda n20_: 0.0488 * n20_**0.717 * d.B**0.803 * S**0.941      # Martin 2008, MW
    if d.limits_convention == "line":
        n_lim = nbar20
        P_LH = martin(nbar20)
    else:
        n_lim = n20
        n_min19 = 0.7 * d.Ip**0.34 * d.B**0.62 * d.a**-0.95 * (d.R / d.a) ** 0.4    # Ryter 2014 eq. 3
        n19 = n20 * 10
        P_LH = np.where(n19 < n_min19, martin(n_min19 / 10) * (n_min19 / n19) ** 2, martin(n20)) * 2.0 / d.A_eff
    Psol = P_in - Prad
    return dict(Pfus=Pfus, Palpha=Palpha, Prad=Prad, P_brems=P_brems, P_line=P_line, P_synch=P_synch,
                Pohm=Pohm, W=W, tauE=tauE, P_tau=P_tau, Paux=Paux, P_in=P_in, Q=Q,
                fG=n_lim / nG, betaN=betaN, P_LH=P_LH, Psol=Psol, Psol_R=Psol / d.R,
                f_rad=Prad / P_in, H_access=Psol / P_LH, c_imp=c_imp, f_He=f_He, he_resid=he_resid,
                f_fuel=vavg(nloc * f_fuel) / vavg(nloc), nbar20=nbar20,
                # diagnostics: n_e-weighted quasineutrality sum (=1) and reconstructed Zeff
                qn_check=vavg(nloc * (f_fuel + c_imp[None] * Zbar + 2 * f_He[None])) / vavg(nloc),
                Zeff_check=Zeff_comp,
                q95=q95, V=V, S=S, kappa_a=ka)


def design_point(d):
    return d.n0_design / (1 + d.alpha_n), d.T0_design / (1 + d.alpha_T)


# --------------------------------------------------------------------------- plotting
# Reference categorical palette (dataviz skill, references/palette.md), fixed slot order.
COL = dict(q="#2a78d6", paux="#eb6834", ign="#1baf7a", paux_max="#eda100", frad="#e87ba4",
           hmode="#008300", beta="#6250d6", greenwald="#e34948", ink="#0b0b0b", ink2="#52514e")


def plot(d, n20, T, f, fname="popcon.png"):
    import warnings
    warnings.filterwarnings("ignore", message=".*masked element.*")   # NaN-masked contour fields
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch

    fig, ax = plt.subplots(figsize=(9, 6.5))
    handles = []

    # infeasible regions: each limit its own hatch + edge colour, so identity is never colour-only
    limits = [(f["fG"], d.fG_max, "greenwald", "\\\\\\", "Greenwald  n̄/n_G > %.2g" % d.fG_max),
              (f["betaN"], d.betaN_max, "beta", "///", "β_N > %.2g" % d.betaN_max),
              (f["Paux"], d.Paux_max, "paux_max", "...", "P_aux > %.3g MW" % d.Paux_max),
              (f["f_rad"], d.f_rad_max, "frad", "xx", "P_rad/P_in > %.2g" % d.f_rad_max),
              (f["Psol_R"], d.Psol_R_max, "paux", "--", "P_sol/R > %.3g MW/m" % d.Psol_R_max)]
    for fld, lvl, c, hatch, lab in limits:
        if lvl <= 0 or not np.nanmax(fld) > lvl:
            continue
        cs = ax.contourf(n20, T, np.where(fld > lvl, 1.0, 0.0), levels=[0.5, 1.5], colors="none", hatches=[hatch])
        for coll in getattr(cs, "collections", [cs]):
            coll.set_edgecolor(COL[c]); coll.set_linewidth(0)
        ax.contour(n20, T, fld, levels=[lvl], colors=COL[c], linewidths=1.5)
        handles.append(Patch(facecolor="none", edgecolor=COL[c], hatch=hatch, label=lab))

    # over-ignited (P_aux < 0) and H-mode-inaccessible regions: light fills, no hatch
    ax.contourf(n20, T, f["Paux"], levels=[np.nanmin(f["Paux"]) - 1, 0], colors=[COL["ign"]], alpha=0.10)
    handles.append(Patch(facecolor=COL["ign"], alpha=0.25, label="P_aux < 0 (over-ignited, no steady state)"))
    if d.scaling in H_MODE_SCALINGS:
        ax.contourf(n20, T, f["H_access"], levels=[0, 1], colors=[COL["ink2"]], alpha=0.10)
        handles.append(Patch(facecolor=COL["ink2"], alpha=0.25, label="P_sol < P_LH (H-mode scaling invalid)"))

    # P_fus (recessive), Q and P_aux contours
    cs = ax.contour(n20, T, f["Pfus"], levels=[25, 50, 100, 200, 400, 800], colors=COL["ink2"], linewidths=0.6)
    ax.clabel(cs, fmt="%g MW", fontsize=7, inline_spacing=2)
    handles.append(Line2D([], [], color=COL["ink2"], lw=0.6, label="P_fus [MW]"))
    qmask = np.where(f["Paux"] > 0, f["Q"], np.nan)
    cs = ax.contour(n20, T, qmask, levels=[1, 5, 10, 20], colors=COL["q"], linewidths=1.2)
    ax.clabel(cs, fmt="Q=%g", fontsize=7)
    handles.append(Line2D([], [], color=COL["q"], lw=1.2, label="Q = P_fus/(P_aux+P_ohm)"))
    cs = ax.contour(n20, T, f["Paux"], levels=[5, 10], colors=COL["paux"], linewidths=0.9, linestyles="--")
    ax.clabel(cs, fmt="P_aux=%g", fontsize=7)
    handles.append(Line2D([], [], color=COL["paux"], lw=0.9, ls="--", label="P_aux [MW]"))

    # P_aux = 0 split into thermally stable (dP_aux/dT > 0) and unstable branches
    dPdT = np.gradient(f["Paux"], axis=0)
    for stable, ls, lab in [(True, "-", "thermally stable"), (False, ":", "thermally unstable")]:
        ax.contour(n20, T, np.where((dPdT > 0) == stable, f["Paux"], np.nan), levels=[0],
                   colors=COL["ign"], linewidths=2.2, linestyles=ls)
        handles.append(Line2D([], [], color=COL["ign"], lw=2.2, ls=ls, label=f"P_aux = 0, self-sustained by α + ohmic ({lab})"))

    nd, Td = design_point(d)
    ax.plot(nd, Td, marker="*", ms=15, mfc="#eda100", mec=COL["ink"], ls="none")
    handles.append(Line2D([], [], marker="*", ms=12, mfc="#eda100", mec=COL["ink"], ls="none",
                          label=f"claimed point (n0={d.n0_design}, T0={d.T0_design} keV)"))

    ax.set_xlabel(r"$\langle n_e \rangle$ [$10^{20}$ m$^{-3}$]", color=COL["ink"])
    ax.set_ylabel(r"$\langle T \rangle$ [keV]", color=COL["ink"])
    q_warn = "  (below q95_min!)" if f["q95"] < d.q95_min else ""
    ax.set_title(f"Ignitor POPCON  B={d.B} T, Ip={d.Ip} MA, {d.scaling}, H={d.H}, impurity={d.impurity}"
                 f"\nq95={f['q95']:.2f}{q_warn},  α_n={d.alpha_n}, α_T={d.alpha_T}, "
                 f"subtract_rad={d.subtract_rad}", fontsize=10, color=COL["ink"])
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.tick_params(colors=COL["ink2"])
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.01, 1.0), fontsize=7.5, frameon=False)
    fig.tight_layout()
    fig.savefig(fname, dpi=150)
    plt.close(fig)


# --------------------------------------------------------------------------- CLI
def _parse_bool(s):
    v = s.strip().lower()
    if v in ("1", "true", "yes", "y", "on"):
        return True
    if v in ("0", "false", "no", "n", "off"):
        return False
    raise argparse.ArgumentTypeError(f"expected true/false, got {s!r}")


def load_device(config_path=None, **overrides):
    """Device from defaults <- JSON config <- keyword overrides."""
    vals = asdict(Device())
    if config_path:
        with open(config_path) as fh:
            cfg = {k: v for k, v in json.load(fh).items() if not k.startswith("_")}
        unknown = set(cfg) - set(vals)
        if unknown:
            raise KeyError(f"unknown config keys: {sorted(unknown)}")
        vals.update(cfg)
    vals.update({k: v for k, v in overrides.items() if v is not None})
    return Device(**vals)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", help="JSON file of Device fields (CLI flags override it)")
    for fld in fields(Device):
        t = _parse_bool if fld.type in (bool, "bool") else type(fld.default)
        ap.add_argument(f"--{fld.name}", type=t, default=None)
    ap.add_argument("--nmin", type=float, default=0.5)
    ap.add_argument("--nmax", type=float, default=14.0)
    ap.add_argument("--Tmin", type=float, default=1.0)
    ap.add_argument("--Tmax", type=float, default=20.0)
    ap.add_argument("--N", type=int, default=120)
    ap.add_argument("--out", default="popcon", help="output prefix for .png/.npz")
    args = vars(ap.parse_args(argv))
    grid = {k: args.pop(k) for k in ("nmin", "nmax", "Tmin", "Tmax", "N")}
    out = args.pop("out")
    d = load_device(args.pop("config"), **args)

    n20, T = np.meshgrid(np.linspace(grid["nmin"], grid["nmax"], grid["N"]),
                         np.linspace(grid["Tmin"], grid["Tmax"], grid["N"]))
    f = compute(d, n20, T)
    os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
    np.savez(out + ".npz", n20=n20, T=T, device=json.dumps(asdict(d)),
             **{k: v for k, v in f.items() if np.ndim(v) == 2})
    plot(d, n20, T, f, out + ".png")

    print(f"V={f['V']:.2f} m^3  S={f['S']:.1f} m^2  kappa_a={f['kappa_a']:.3f}  q95={f['q95']:.2f}  "
          f"nG={d.Ip/(np.pi*d.a**2):.1f}e20  nbar/<n>={line_avg_factor(d.alpha_n):.3f}")
    nd, Td = design_point(d)
    p = {k: float(np.ravel(v)[0]) for k, v in compute(d, np.array([nd]), np.array([Td])).items()}
    print(f"Claimed point n0={d.n0_design}e20, T0={d.T0_design} keV -> <n>={nd:.2f}e20, <T>={Td:.2f} keV:")
    print(f"  impurity={d.impurity}: c_imp={p['c_imp']:.2e}, f_He={p['f_He']:.3f}, <f_fuel>={p['f_fuel']:.4f}")
    print(f"  Pfus={p['Pfus']:.1f} MW, Palpha={p['Palpha']:.1f}, Pohm={p['Pohm']:.2f}, W={p['W']:.2f} MJ, "
          f"tauE={p['tauE']:.3f} s, Paux={p['Paux']:.1f} MW, Q={p['Q']:.1f}")
    print(f"  Prad={p['Prad']:.2f} (brems {p['P_brems']:.2f}, line {p['P_line']:.2f}, synch {p['P_synch']:.2f}) MW, "
          f"f_rad={p['f_rad']:.2f}, betaN={p['betaN']:.2f}, fG={p['fG']:.2f}, Psol/P_LH={p['H_access']:.2f}")
    print(f"wrote {out}.png, {out}.npz")


if __name__ == "__main__":
    main()
