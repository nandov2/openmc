# PARAMS.md — device parameter sheet (step 1)

Status legend: **SOURCED** = value read directly from the cited table/page (text extracted
from the PDF, checked by Claude) — still needs YOUR confirmation before use.
**DERIVED** = computed from sourced values (formula given). **UNVERIFIED** = no source found;
placeholder only. **CONFLICT** = sources disagree; you must pick.

Nothing here is confirmed by you yet. Mark the `Confirmed` column when you have checked it.

## References (PDFs were downloaded and text-extracted; paths are in LOG.md)

| Key | Citation | Access |
|---|---|---|
| IGN-BJP04 | F. Bombarda et al., "Ignitor: Physics and Progress Towards Ignition", *Braz. J. Phys.* **34**(4B), 1786–1791 (2004). https://www.redalyc.org/pdf/464/46434850.pdf | open, read |
| IGN-EPS08 | B. Coppi et al., "Novel Developments for Fusion Research and the Ignitor Approach", 35th EPS Conf. Plasma Phys., ECA 32D, P-1.113 (2008). https://lac913.epfl.ch/epsppd3/2008/pdf/P1_113.pdf | open, read |
| IGN-FEC | B. Coppi et al., "Highlights of the Physics and Technology for the Ignitor Experiment", IAEA FEC paper FT/P5-27 (year not printed in the PDF — EPS07 ref [8] cites an FT/P5-27 at Chengdu 2006). https://staff.polito.it/roberto.zanino/ep/titles/cp31.pdf | open, read |
| IGN-NF01 | B. Coppi et al., *Nucl. Fusion* **41**(9), 1253 (2001) — the primary Ignitor design paper, cited by IGN-EPS08 ref [1] | **paywalled, NOT read** |
| FIRE-3582 | D.M. Meade et al., "Physics Regimes in the Fusion Ignition Research Experiment (FIRE)", PPPL-3582 (June 2001), Tables I & II. https://bp-pub.pppl.gov/pub_report/2001/PPPL-3582.pdf | open, read |
| FIRE-JPFRS | D. Meade et al., "FIRE, Exploring the Frontiers of Burning Plasma Science", *J. Plasma Fusion Res. SERIES* **5**, 143–148 (2002), Table 1. https://www.jspf.or.jp/JPFRS/PDF/Vol5/jpfrs2002_05-143.pdf | open, **scanned/OCR — digits less reliable** |
| FIRE-EPS03 | D.M. Meade et al., "Advanced Tokamak Regimes in FIRE", EPS 2003, O-3.5A. https://fire.pppl.gov/eps03_meade_O3.5A.pdf | open, read (AT mode, not the H-mode reference) |
| FIRE-APS00 | Meade, FIRE APS-DPP poster, Oct 2000. https://fire.pppl.gov/FIRE_APS_Poster_Oct00f.pdf | open; describes the **older R = 2.0 m baseline**, not FIRE* |
| VUL-FED12 | G.M. Olynyk et al., "Vulcan: A steady-state tokamak for reactor-relevant plasma–material interaction science", *Fusion Eng. Des.* **87** (2012) | **paywalled, NOT read** |

---

## A. Ignitor (reference "extended first wall"/limiter configuration, 13 T / 11 MA)

| Param | Value | Status | Source | Confirmed |
|---|---|---|---|---|
| R | 1.32 m | SOURCED | IGN-BJP04 Table I; IGN-FEC p.1 | ☐ |
| a | 0.47 m | SOURCED | IGN-BJP04 Table I | ☐ |
| b (half-height) | 0.86 m (BJP04) vs **0.83 m** (FEC) | **CONFLICT** | IGN-BJP04 Table I vs IGN-FEC p.1 | ☐ |
| κ | 1.83 | SOURCED | IGN-BJP04 Table I (= b/a with b = 0.86). With b = 0.83, κ = 1.77. Which flux surface κ refers to is not stated → assume separatrix/edge | ☐ |
| δ | 0.4 | SOURCED | IGN-BJP04 Table I; IGN-FEC p.1 | ☐ |
| B0 | 13 T (max, "excluding the paramagnetic contribution") | SOURCED | IGN-BJP04 Table I; IGN-FEC p.1 | ☐ |
| Ip | 11 MA (limiter); 9 MA max for double-X-point/H-mode config | SOURCED | IGN-BJP04 Table I & p.1789; IGN-FEC p.1 | ☐ |
| V | 10 m³ | SOURCED | IGN-BJP04 Table I (s906_popcon.py formula gives 10.53 m³) | ☐ |
| S | 36 m² | SOURCED | IGN-BJP04 Table I | ☐ |
| q (edge) | 3.5; q0 = 1.1 | SOURCED | IGN-BJP04 Table II; IGN-EPS08 Table I (s906_popcon.py q95 formula gives 3.14) | ☐ |
| A_eff | 2.5 (50:50 DT) | UNVERIFIED — standard assumption, no source states it. JETTO runs in BJP04 Fig. 2 vary T/D | — | ☐ |
| Zeff | 1.2 at ignition; "should not be higher than about 1.6" | SOURCED | IGN-BJP04 Table II & p.1787; IGN-EPS08 Table I | ☐ |
| Wall material | Mo (molybdenum) tiles | UNVERIFIED — from memory, not found in the papers read | — | ☐ |
| Te0, Ti0 at ignition | 11.5, 10.5 keV | SOURCED | IGN-BJP04 Table II; IGN-EPS08 Table I | ☐ |
| ne0 at ignition | 1×10²¹ m⁻³ (BJP04) vs 9.5×10²⁰ (EPS08) | SOURCED (two runs) | IGN-BJP04 Table II; IGN-EPS08 Table I | ☐ |
| p0 | 3.3 MPa (EPS08); "3–3.5 MPa" | SOURCED | IGN-EPS08 Table I; IGN-FEC p.1 | ☐ |
| Pα at ignition | 19.2 MW | SOURCED | IGN-BJP04 Table II; IGN-EPS08 Table I | ☐ |
| P_fus at ignition | ≈ 96 MW | DERIVED = 5 × Pα (17.6/3.5 = 5.03). **No paper read states P_fus directly** | — | ☐ |
| W | 11.9 MJ | SOURCED | IGN-BJP04 Table II; IGN-EPS08 Table I | ☐ |
| P_OH at ignition | 10.5 MW (BJP04) vs 11.2 MW (EPS08) | SOURCED (two runs) | as above | ☐ |
| P_rad / P_brem | 6 MW total rad (BJP04); 3.9 MW brems (EPS08) | SOURCED | as above | ☐ |
| τE claimed | 0.62 s | SOURCED | IGN-BJP04 Table II. **Note: 11.9/19.2 = 0.620 → τE = W/Pα, i.e. P_OH not counted.** W/(Pα+P_OH) = 0.39 s | ☐ |
| β_p, β_T | 0.20, 1.2 % | SOURCED | IGN-BJP04 Table II; IGN-EPS08 Table I | ☐ |
| Ignition claim | "ignition ... with ohmic heating only"; P_ICRF = 0 at ignition | SOURCED | IGN-BJP04 abstract & p.1788–9; IGN-EPS08 Table I (P_ICRH = 0) | ☐ |
| Q claim (H-mode, 9 MA) | "Q ≥ 10 ... relatively broad"; n0/⟨n⟩ ≈ 1.5 gives "Q considerably larger than 10" | SOURCED | IGN-FEC p.2 | ☐ |
| Confinement basis of claim | JETTO, Bohm–gyroBohm χe calibrated so τE ≈ **ITER97-L** scaling | SOURCED | IGN-BJP04 p.1789 | ☐ |
| P_LH (9 MA, 13 T, X-point) | 15–17 MW (their scaling ref [15]) | SOURCED | IGN-BJP04 p.1789 | ☐ |
| Pressure peaking | p0/⟨p⟩ = 2.7 critical for sawtooth onset | SOURCED | IGN-FEC p.3 | ☐ |
| ICRH installed | < 18 MW (Table I); 8 MW delivered (limiter) / 5 MW (X-point) in later analysis; "about 6 MW" from 2 modules | SOURCED | IGN-BJP04 Table I; IGN-FEC p.4 | ☐ |
| Flat-top / pulse | "4+4 s" (pulse length); limited by TF magnet heating | SOURCED | IGN-BJP04 Table I & p.1787 | ☐ |
| β_N limit | — | **UNVERIFIED** — no stated limit found. s906_popcon.py uses 2.8 | — | ☐ |
| Greenwald limit | — | **UNVERIFIED** — none stated. n̄_GW = Ip/(πa²) = 15.9×10²⁰ m⁻³ (DERIVED) | — | ☐ |
| q95 min | — | not stated as a limit; q ≈ 3.5 is the design value | — | ☐ |
| Psol/R limit | — | **UNVERIFIED** — no divertor in reference config; s906_popcon.py's 15 MW/m has no source | — | ☐ |

## B. FIRE* (2001 reference design, H-mode, Q = 10)

**Note:** FIRE had several design points. FIRE-3582 Table I lists Baseline (R = 2.0, 10 T, 6.44 MA),
Base Hi-B (12 T, 7.7 MA), **FIRE*** (R = 2.14, 10 T, 7.7 MA) and FIRE B/W. Everything below is FIRE*.

| Param | Value | Status | Source | Confirmed |
|---|---|---|---|---|
| R, a | 2.14 m, 0.595 m | SOURCED | FIRE-3582 Table II; FIRE-JPFRS Table 1 & p.144 | ☐ |
| κx, κa | 2.0, **1.81** (3582) vs 2.0, **1.77** (JPFRS, OCR "1;77") | **CONFLICT** | FIRE-3582 Table II vs FIRE-JPFRS Table 1 | ☐ |
| δx, δ95 | 0.7, 0.4 (3582) vs 0.7, ≈0.4–0.55 (JPFRS) | SOURCED / minor conflict | as above | ☐ |
| B0 | 10 T | SOURCED | FIRE-3582 Tables I–II | ☐ |
| Ip | 7.7 MA | SOURCED | FIRE-3582 Tables I–II | ☐ |
| q95 | > 3 | SOURCED | FIRE-3582 Table II | ☐ |
| A_eff | 2.5 | UNVERIFIED — DT 50:50 assumed | — | ☐ |
| Zeff | 1.4 (3 % Be + He ash with τHe* = 5 τE) | SOURCED | FIRE-3582 Table II & p.3 | ☐ |
| He ash model | τHe*/τE = 5, self-consistent | SOURCED | FIRE-3582 Table I footnote, p.3 | ☐ |
| Impurity | 3 % Be, no high-Z | SOURCED | FIRE-3582 p.3 | ☐ |
| Confinement | IPB98(y,2), **H98 = 1.1** | SOURCED | FIRE-3582 Table II | ☐ |
| Density peaking | n(0)/⟨n⟩ = 1.2 (1.5 as optimistic case) | SOURCED | FIRE-3582 Table I footnote; FIRE-JPFRS Fig. 3 | ☐ |
| n/n_GW | ≈ 0.7 (Table I); 0.67 (TSC run) | SOURCED | FIRE-3582 Table I footnote, p.3 | ☐ |
| Q | 10, **defined as P_fus/(P_aux + P_OH)** | SOURCED | FIRE-3582 Table II | ☐ |
| P_fus | 150 MW | SOURCED | FIRE-3582 Table I; FIRE-JPFRS p.144 | ☐ |
| Flat-top | 20 s (at 10 T) | SOURCED | FIRE-3582 Table I; FIRE-JPFRS p.144 | ☐ |
| τE | 1.04 s | SOURCED (OCR) | FIRE-JPFRS Table 1 — check the scan by eye | ☐ |
| β_N | 1.81 (operating value, not a limit) | SOURCED | FIRE-3582 Table II | ☐ |
| P_loss/P_LH | 1.3 | SOURCED | FIRE-3582 Table II | ☐ |
| P_aux installed | 20 MW ICRF (4 ports); 30 MW "maximum" in the 2000 poster | SOURCED (other design contexts) | FIRE-EPS03 p.2 (AT-mode section); FIRE-APS00 (R = 2.0 baseline) | ☐ |
| V, S | — | **UNVERIFIED** — no FIRE* volume found; will compute from geometry | — | ☐ |
| Psol/R | 20 MW/m quoted for **FIRE-AT** (6.5 T) mode | SOURCED but different scenario | FIRE-EPS03 Table I | ☐ |
| Divertor/wall limits | first-wall heat flux < 1 MW/m² incl. peaking 2; outboard divertor particle power < 28 MW | SOURCED (AT context) | FIRE-EPS03 p.3 | ☐ |

## C. Vulcan — recommendation: do not use for this assignment

Not read (paywalled): VUL-FED12. From secondary sources only (all UNVERIFIED):
R0 = 1.2 m, B0 = 7 T, Ip = 1.7 MA, n_e ≈ 4×10²⁰ m⁻³, Te ≈ 2.8 keV, T_wall > 800 K. The 2009 APS
abstract (https://meetings-archive.aps.org/dpp/2009/gp8/6/) says it operates "in H and limited D".

Vulcan is a steady-state **plasma–material-interaction** device, not a DT burning-plasma design.
It makes no P_fus/Q/ignition claim, so the assignment's "claim check" would have nothing to test.
A POPCON would mostly show P_sol/R and steady-state current-drive limits instead.

---

## D. Limits — provenance tiers (Ignitor selected 2026-10-13)

Every limit stays a CLI flag (`--betaN_max`, `--q95_min`, `--fG_max`, `--Paux_max`, `--Psol_R_max`),
so changing a value later is just a flag change. The tiers record **why** each number is there:

- **Tier 1, device-stated:** the Ignitor papers themselves give the value. This is the strongest basis for a claim check.
- **Tier 2, generic literature:** an empirical or theoretical limit from a cited paper or design rule, not specific to Ignitor.
- **Tier 3, student-chosen:** no source; it is your engineering judgement, and the report should say so.

| Limit | Code default | Tier | Source / status | Alternatives worth scanning |
|---|---|---|---|---|
| P_aux,max | 18 MW (changed from 25) | 1 | BJP04 Table I: ICRH "<18 MW" | 8 MW delivered (limiter) per IGN-FEC p.4 |
| Ip, configuration | 11 MA limiter; 9 MA max with double X-point | 1 | BJP04 p.1789; IGN-FEC p.1 | — |
| Pulse / flat-top | "4+4 s", limited by TF magnet heating | 1 | BJP04 Table I, p.1787 | not used as a POPCON contour yet |
| Zeff ceiling | ≈ 1.6 | 1 | BJP04 p.1787 ("should not be higher than about 1.6") | for the Zeff scan |
| n/n_GW ≤ 1 | 1.0 | 2 | Greenwald et al., *Nucl. Fusion* 28, 2199 (1988), abstract only: n̄ = κ·J̄ (line-averaged). ITER-FEAT design rule "n_e ≤ n_GW" (Campbell, 42nd APS-DPP 2000, "Physics Design Rules" slide) | Ignitor's reference point is at n̄/n_GW ≈ 0.5 |
| β_N,max | 2.8 | 2 | Troyon et al., *PPCF* 26, 209 (1984). **Original not read**; the value 2.8 is confirmed only through secondary sources. ITER-FEAT design rule: β_N ≤ 2.5 (Campbell 2000) | 2.5 (ITER rule) |
| q95,min | 2.0 | **3** | No source. ITER-FEAT design rule is q95 = 3 (Campbell 2000), a design target rather than a hard limit | 3.0 |
| f_rad,max = P_rad/P_in | 0.9 | **3** | User choice 2026-10-14. CFSPOPCON SPARC example sets only `minimum_core_radiated_fraction: 0.0` (no maximum) | — |
| P_sol/R,max | 15 MW/m → **off** (user decision) | **3** | No source. It is a divertor metric, and Ignitor's 11 MA reference config is limited (no divertor) | turn off for the limiter case; or replace with a first-wall-load metric P_sol/S (needs a source) |
| P_LH | Martin 2008 scaling (computed, not yet plotted) | 2 | Martin et al., *J. Phys. Conf. Ser.* 123, 012033 (2008), **not read** | ITER-FEAT rule P_thr = 2.84 M⁻¹ B^0.82 n^0.58 R a^0.81 (Campbell 2000); Ignitor quotes 15–17 MW (BJP04 p.1789) |

**Not read directly:** Troyon 1984, Greenwald 1988 (only the abstract), Martin 2008, and ITER Physics Basis 1999.
Pull these through MIT Libraries before citing them in the report.

### User decisions 2026-10-13
- β_N,max = **2.8** (Troyon, Tier 2). q95,min = **2.0** (Tier 3, student-chosen). P_sol/R **dropped** (`--Psol_R_max 0` = off; Ignitor is limited).
- κ = **1.83** (BJP04 Table I). Claimed point ne0 = **9.5×10²⁰ m⁻³** (IGN-EPS08 Table I).
- T0 for the Ti = Te model = 11.0 keV = mean of Te0 = 11.5 and Ti0 = 10.5 (DERIVED, my choice; flag `--T0_design`).
- Impurity radiation: include it. Species **Mo**, SOURCED: "The entire inner surface of the plasma chamber is protected by TZM
  (Molybdenum) tiles" (IGN-FEC p.4). BJP04 also mentions "Molybdenum tiles" (pp. 1789–1790).

## F. Confinement scalings available in s906_popcon.py

| `--scaling` | Formula source | κ used | n used | P definition |
|---|---|---|---|---|
| `ipb98y2` | ITER Physics Basis 1999 (not read); coefficient/exponents also on the Campbell 2000 slide | κ_a | n̄ (line avg) | as coded: P_cond = P_heat − P_rad if `subtract_rad` |
| `iter89p` | Yushmanov et al., NF 30, 1999 (1990) (not read) | κ (b/a) | n̄ | same |
| `iter97l` | **Kaye et al., PPPL-3266 (1997) = NF 37, 1303, Table 14** (read) | κ boundary/separatrix (App. B #20) | n̄, central line avg (App. B #42) | P_L,th: **radiation NOT subtracted** (p.~32, App. B #69) |
| `iter97l_lim` | same Table 14, "Limiter Only" column | same | same | same |

Ignitor's own claim calibrates χe so that τE ≈ ITER97-L (BJP04 p.1789). The "Limiter Only" fit is the closest match to the 11 MA limiter configuration.

## G. Radiation convention in τE (decided 2026-10-13)

- Default `--subtract_rad false`: P in τE = C·P^−x is P_α + P_OH + P_aux, with radiation **not** subtracted.
- **Source:** Kaye 1997, App. B #68–69, and p.~32: "Radiation losses are not subtracted from either PL or PLTH".
  CFSPOPCON 9.0.0 only implements this convention (docstring in `solve_for_input_power.py`).
- Applied to every scaling, not only ITER97-L. Reasons:
  - It is CFSPOPCON's only option, so the comparison needs it.
  - I have no primary source showing that IPB98(y,2) or ITER89-P subtract radiation.
- `--subtract_rad true` is kept for sensitivity runs.
- Consequence: impurity radiation then changes P_aux only through fuel dilution. It still enters P_SOL.

## H. Profiles — APPLIED (user-confirmed 2026-10-14): alpha_n = 1.0, alpha_T = 2.2

**Source:** BJP04 Fig. 1, right panels: JETTO, 13 T / 11 MA ohmic ignition discharge, Coppi–Mazzucato–Gruber transport model.
Values were read by eye from a 400 dpi render (`scratchpad/refs_pdf/bjp_fig1_right.png`) at t ≈ 4.6 s, the end of the run.

| Read from figure | Value | Implied parabolic exponent |
|---|---|---|
| Ne(0) | ≈ 9.45×10²⁰ | — |
| line-avg Ne | ≈ 6.25×10²⁰ | n̄/⟨n⟩ = 1.32, which gives α_n = 1.0 (formula 1.333) |
| vol-avg Ne | ≈ 4.72×10²⁰ | n0/⟨n⟩ = 2.00 (the figure's own "peaking factor" ≈ 2.0), which gives α_n = 1.0 |
| Te(0), Ti(0) | ≈ 12.8, 11.2 keV (rising steeply) | — |
| ⟨Te⟩ ≈ ⟨Ti⟩ | ≈ 3.7 keV | T0/⟨T⟩ ≈ 3.0–3.5, which gives α_T ≈ 2.0–2.5 |

**Cross-check against Table II:** with W = 11.9 MJ, V = 10 m³ and p0 = 3.3 MPa, p0/⟨p⟩ = 4.16.
That gives α_n + α_T ≈ 3.2. With α_n = 1.0 this means **α_T ≈ 2.2**, which agrees with the figure.

Applied as the defaults. Check: the model now gives W = 11.92 MJ, Palpha = 19.9 MW and Pfus = 100 MW at the claimed point (paper: 11.9 MJ, 19.2 MW, ~96 MW).

## E. Geometry decisions (implemented 2026-10-13)

- V = 10 m³ and S = 36 m² are taken from BJP04 Table I instead of the ellipse formulas, which gave 10.53 and 36.1. Setting `--V 0 --S 0` restores the formulas.
- `kappa` (1.83) is the edge elongation b/a. It is used in the q95 formula and in the S formula when S is not given.
- `kappa_a` is the areal elongation used by IPB98(y,2). By default it is derived as V/(2π²Ra²) = **1.737**; `--kappa_a` overrides it. That κ_a is the elongation IPB98 expects comes from the standard ITER Physics Basis 1999 definition, which I have **not read directly**.
- The ohmic current density now uses the cross-section area V/(2πR) instead of πa²κ.
- Still open: whether the q95 formula expects κ95/δ95 or separatrix values. I will check against CFSPOPCON's implementation in step 5.

---

## Open questions for you (I cannot resolve these from sources)

1. ~~Which device?~~ **Ignitor** (user decision, 2026-10-13).
2. Ignitor κ: 1.83 (b = 0.86, BJP04) or 1.77 (b = 0.83, FEC)?
3. Ignitor ne0: 1.0×10²¹ (BJP04) or 9.5×10²⁰ (EPS08) for the claimed point?
4. Can you get Coppi et al. *Nucl. Fusion* 41, 1253 (2001) through MIT Libraries? It is the real reference design paper, and I have not read it.
5. FIRE* κa: 1.81 (PPPL-3582) or 1.77 (JPFRS scan)?
6. Limits: see section D. Still to decide: β_N,max 2.8 (Troyon) or 2.5 (ITER rule)? q95,min 2 or 3? Drop P_sol/R for the limiter case?

## I. Parameters added in step 3 (2026-10-14)

| Param | Value | Status | Source |
|---|---|---|---|
| f_bs (bootstrap fraction) | 0.078 = 0.86 MA / 11 MA | SOURCED | IGN-EPS08 Table I (I_bs = 0.86 MA) |
| tauHe_ratio (τHe*/τE) | 0 (off) | UNVERIFIED for Ignitor | FIRE used 5 (FIRE-3582 Table I). Use 5 in the sensitivity scan only |
| Rw (synchrotron wall reflectivity) | 0.8 | UNVERIFIED | CFSPOPCON code value. Its docstring says 0.9 |
| ohmic model | Spitzer 2.8e-8 T^-1.5 × Zeff × 0.9 × trapped enhancement 0.609/(0.609 − 0.785√ε + 0.269ε) | SOURCED via CFSPOPCON | CFSPOPCON resistive_heating.py, which cites Wesson, *Tokamaks* (4th ed.) p.801. Book not read |
| relativistic brems factor | (1 + 2T/511)(1 + (2/Z)(1 − 1/(1 + T/511))) | SOURCED via CFSPOPCON | Stott 2005 eq. 13 (paper not read) |
| synchrotron | Stott 2005 eq. 15 form | SOURCED via CFSPOPCON | paper not read |
| DT reactivity test values | 6.86e-21 … 8.45e-16 cm³/s at 1–100 keV | SOURCED | Heltemes, Moses, Santarius, UWFDM-1268 (2005), Table 6 |
