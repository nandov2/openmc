# DIFFERENCES.md — s906_popcon.py vs CFSPOPCON 9.0.0

CFSPOPCON source: ~/src/cfspopcon, commit 16f56db (v9.0.0), installed in ~/venvs/popcon.
File paths below are relative to `cfspopcon/` inside site-packages.

## 0. Acceptance thresholds — PRE-REGISTERED 2026-10-14, before any comparison run

These are proposals made by the AI tool. **The student owns them.** Edit them now, before step 6 runs,
not afterwards. A comparison "agrees" when it stays inside the band; otherwise the difference is reported
with its cause.

| Level | What is compared | Agreement band | Why this band |
|---|---|---|---|
| A. Kernel | Same formula, same inputs: ⟨σv⟩, bremsstrahlung, volume integral, τE from a scaling at given P | ≤ 0.5 % | Only rounding and quadrature should differ |
| B. Point values | P_fus, W, τE, P_rad, P_OH at the 5 fixed (n, T) points, with conventions matched (`configs/cfspopcon_match.json`) | ≤ 5 % | Profile discretisation and solver differences |
| B'. P_aux | Same points | ≤ 5 % **or** ≤ 1 MW absolute, whichever is larger | P_aux crosses zero, so a relative error is undefined near ignition |
| C. Contours | P_aux = 0, Q = 5/10, P_fus = 100 MW: shift in ⟨T⟩ at fixed ⟨n⟩ | ≤ 0.3 keV or ≤ 5 % | Grid spacing ~0.16 keV in s906_popcon.py |
| D. Unmatched conventions | Default s906_popcon.py vs CFSPOPCON (each with its own conventions) | no band; reported as a finding | These measure modelling choices, not tool error |

## 1. Convention differences found so far (each one is a switch in s906_popcon.py)

| # | Quantity | CFSPOPCON 9.0.0 | s906_popcon.py default | s906_popcon.py switch to match | Evidence |
|---|---|---|---|---|---|
| 1 | Density in τE scalings | volume-averaged ⟨n_e⟩ (`energy_confinement_time.py`, `average_electron_density`) | line-averaged n̄ (database definition, Kaye 1997 App. B #42) | `n_scaling: volume` | read source |
| 2 | ITER97-L elongation | areal κ_a (`energy_confinement_scalings.yaml`, `areal_elongation_alpha: 0.64`) | separatrix κ (Kaye 1997 App. B #20) | `kappa_97l: areal` | read source; 3 % in τE for Ignitor |
| 3 | Ohmic T | η(⟨Te⟩), volume average (`resistive_heating.py`) | relaxed-current profile 1/⟨1/η(T(ρ))⟩ | `ohmic_T: avg` | P_OH 6.50 vs 8.65 MW at the claimed point |
| 4 | Synchrotron profile factor | hard-coded α_n = 0.5, α_T = 1 (`synchrotron.py`) | uses the run's α_n, α_T | `synch_Ks: cfspopcon` | read source |
| 5 | Synchrotron wall reflectivity | code: `Rw = 0.8`; docstring says 90 % | 0.8 (UNVERIFIED) | `Rw` | internal inconsistency in CFSPOPCON |
| 6 | Radiation in P for τE | never subtracted (only option) | not subtracted | `subtract_rad: false` | docstring of `solve_for_input_power.py` |
| 7 | Impurity species | no Mo in `AtomicSpecies` enum | Mo (OpenADAS 1989 via radas) | stand-in: `impurity: Kr`, `Lz_table: data/Kr_coronal_openadas.csv` | enum listing |
| 8 | Hydrogenic bremsstrahlung | Zeff = 1 plus impurity Lz (`intrinsic_radiated_power_from_core.py`) | same | — | read source |
| 9 | Bootstrap current in ohmic | subtracted from I_p; normally computed by `calc_bootstrap_fraction` | subtracted (`f_bs` = 0.078, EPS08) | — (the CFSPOPCON case is given `bootstrap_fraction: 0.078` and skips the calculation) | read source |
| 10 | **Stored energy** | 1.5 (⟨n_e⟩ + ⟨n_i⟩+Σ⟨n_z⟩)·⟨T⟩·V, a product of averages (`plasma_stored_energy.py`) | 1.5⟨(n_e + n_i)T⟩V, the profile integral | `W_model: product` | read source. **W is 34 % lower in CFSPOPCON for α_n = 1, α_T = 2.2** (factor (1+α_n)(1+α_T)/(1+α_n+α_T) = 1.524). It reports 7.85 MJ at the claimed point against Ignitor's stated 11.9 MJ |
| 11 | Volume formula | V = 2πR³ε²κ_A(π − (π − 8/3)ε) (Sauter, δ = 1 assumed; `geometry/analytical.py`) | V given (10 m³, BJP04 Table I) | CFSPOPCON input `areal_elongation = 1.8362` chosen so V = 10 m³; s906_popcon.py runs pass `kappa_a = 1.8362` | κ_A then differs from s906_popcon.py's own V/(2π²Ra²) = 1.737 (IPB98 κ_A^0.78: 4.4 % in τE) |
| 12 | Surface area | 2πR²εκ_A(π + 2 − (π − 2)ε) = 33.89 m² | 36 m² (BJP04 Table I) | `S: 33.893` | affects P_LH only (S^0.941) |
| 13 | Ohmic cross-section | πa²κ_A in the loop voltage (`calc_loop_voltage`) — inconsistent with its own V formula | V/(2πR) | `A_pol: 1.2743` | 5.7 % in P_OH |
| 14 | Greenwald fraction | ⟨n_e⟩ (volume average) / n_G (`greenwald_density.py`) | n̄ (line average) / n_G, as Greenwald defines it | `limits_convention: cfspopcon` | f_G 33 % lower in CFSPOPCON for α_n = 1 |
| 15 | L-H threshold | Martin 2008 on ⟨n_e⟩, × 2/A_eff (mass correction), plus Ryter 2014 low-density branch (`threshold_power.py`) | Martin 2008 on n̄, no mass correction, no low-density branch | `limits_convention: cfspopcon` | P_LH 25.8 vs 39.6 MW at the claimed point |
| 16 | β_N | total β = 1/(1/β_t + 1/β_p), β = 2μ0⟨n_e⟩(⟨Te⟩+⟨Ti⟩)/B², with no dilution and products of averages (`beta.py`) | toroidal β from W | `beta_model: cfspopcon` | β_N 0.38 vs 0.66 at the claimed point. The CFSPOPCON unit is %·m·T/MA |
| 17 | α energy | 17.6/5 = 3.52 MeV | was 3.5 MeV, **changed to 3.52** to match (it is also the physical value) | — | 0.57 % in P_α |
| 18 | Radial grid | 50 points, last point nudged inside ρ = 1 (`define_radial_grid`); `n_points_for_confined_region_profiles` cannot be set from input.yaml (no default units → RuntimeError) | 64 uniform points including ρ = 1 | — | ~0.04 % in W |
| 19 | Over-ignited points | P_aux clipped to 0 (`calc_auxiliary_power`), no flag. The radiated fraction can exceed 1 (2.65 at the claimed point) | P_aux kept negative and shaded "over-ignited" | compare with P_aux clipped at 0 | a CFSPOPCON user cannot see how far a point is over-ignited |
| 20 | Impurity charge state | ⟨Z⟩ evaluated once at (⟨n_e⟩, ⟨T_e⟩) → constant dilution in ρ | ⟨Z⟩(T(ρ)) locally → f_fuel(ρ) | — (not switchable) | Kr case only |
| 21 | Impurity Lz | radas Lz(n_e(ρ), T_e(ρ)), interpolated in both variables | Lz(T_e) table at fixed n_e = 6.25e20 | — (not switchable) | Kr Lz varies ≤ 1.23× over 1e19–1e21 m⁻³ |
| 22 | Input concentration vs Zeff | impurity concentration is the input; Zeff follows | Zeff is the input; concentration follows | `c_imp_fixed: 2.0032e-4` (Kr; gives Zeff = 1.2 at the claimed point by CFSPOPCON's own rule) | — |

## 1b. Inputs that are identical by construction
`tools/make_cfspopcon_case.py` writes every CFSPOPCON `input.yaml` from `s906_popcon.Device()`:
R, a (via ε), κ (via the sep/areal ratio), δ, B, I_p, f_bs, A_eff (heavier fraction 0.5), Ti = Te, H,
profile peaking (1 + α), and the impurity concentration. Coupling efficiency is set to 1 because s906_popcon.py has none.

## 1c. Matched-convention check at the claimed point (pure DT, IPB98(y,2)) — 2026-10-14
`s906_popcon.py --config configs/cfspopcon_match.json --impurity none --Zeff 1 --f_dil 1` vs `cfspopcon_ignitor/brems_ipb98y2`:

| | W | τE | P_in | P_fus | P_α | P_OH | P_rad | Q | β_N | f_G | P_LH | f_rad |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| diff % | −0.04 | −0.03 | −0.23 | −0.11 | −0.10 | −0.01 | −0.09 | −0.14 | −0.01 | 0.00 | +0.01 | +0.10 |

All are within the level-B band (5 %), and all but P_in within the level-A band (0.5 %).

## 2. CFSPOPCON defects / inconsistencies found (not edited, not reported upstream)

- `mavrin_coronal.py`: uses `impurity_species.value` (an `auto()` enum index: He = 4, C = 8, Ar = 12) as Z, and
  swaps T_e and n_e inside the function. A "helium" run reproduces the beryllium coefficients evaluated as
  Lz(n_e)·T_e² to 4 significant figures (scratchpad test). The default `Radas` method is unaffected.
- `synchrotron.py`: the docstring says 90 % wall reflectivity, the code uses 0.8.
- `calc_loop_voltage` uses an elliptical cross-section πa²κ_A that is inconsistent with `calc_plasma_volume`.
- `n_points_for_confined_region_profiles` is a documented algorithm input but cannot be set from input.yaml.

## 3. Things CFSPOPCON cannot take identically (documented, not adjusted)
- **Molybdenum**: absent from `AtomicSpecies`. Comparison uses Kr (closest available; see LOG session 4) in both tools.
- **Separatrix κ in ITER97-L**: CFSPOPCON always uses κ_A. s906_popcon.py's default follows the source definition.
- **Published V and S together**: CFSPOPCON derives V and S from one κ_A, so only V = 10 m³ can be matched; S becomes 33.89 m².
