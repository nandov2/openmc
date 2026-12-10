# Generomak: a parameterized OpenMC model of a D-T tokamak power plant

MIT 22.S906 (Fusion Engineering), Neutronics Project, part 1. An ARC-like
tokamak modelled in OpenMC as a 2D (R, Z) cross-section revolved about the
machine axis. It contains every required subsystem: plasma, first wall,
vacuum vessel, blanket, TF, CS and PF magnets. It runs a realistic D-T
neutron source and reports the required tally, the average neutron flux
spectrum in the first wall, in n/cm²/s.

Every number in the model comes from one parameter set (`params.py`).
Changing an input such as a layer thickness, κ, δ, P_fus, Ti or the Li-6
enrichment updates the geometry, source, volumes, normalization and plots
consistently.

![Geometry](figures/geometry_rz.png)

## Quick start

The model runs under WSL (Ubuntu) in the conda environment `openmc`
(OpenMC 0.15.3-dev). Run commands from the folder that contains
`generomak/`.

```bash
export OPENMC_CROSS_SECTIONS=~/nuclear_data_fusion/fendl-3.2/fendl-3.2-hdf5/cross_sections.xml
PY=~/miniconda3/envs/openmc/bin/python

$PY -m pytest generomak/tests                 # 59 tests, ~1 min
$PY -m generomak.checks geometry              # plot, layer order, overlaps, volumes
$PY -m generomak.checks source                # source sampling checks
$PY -m generomak.checks convergence           # relative error vs particle count
$PY -m generomak.run --particles 25000 --batches 20 --tbr --out outputs/run_fendl

# Heating needs ENDF/B-VIII.1 (see Known issues)
$PY -m generomak.run --particles 5000 --batches 20 --tbr --heating \
    --cross-sections ~/nuclear_data_fusion/endfb-viii.1/endfb-viii.1-hdf5/cross_sections.xml \
    --out outputs/run_endf
```

Nuclear data is never hard-coded. It comes from `--cross-sections` or the
`OPENMC_CROSS_SECTIONS` environment variable. Both required libraries,
FENDL-3.2 and ENDF/B-VIII.1, are installed under `~/nuclear_data_fusion/`.

## Code layout

| Module | Role |
|---|---|
| `params.py` | Frozen dataclass of all inputs (lengths in cm), derived values as properties, validation (`ValueError`) |
| `materials.py` | Material factory with cited compositions; nuclear-data configuration; photon-data guard |
| `geometry.py` | Miller plasma boundary, offset layers, CS and PF coils, exact (Pappus) volumes |
| `source.py` | Bosch-Hale reactivity, profiles, flux-surface label, mesh source, Muir energy spectrum |
| `tallies.py` | Tally definitions, normalization to physical units, acceptance criteria, sanity checks |
| `build.py` | Assembles the `openmc.Model` |
| `run.py` | Command line: run, report, save CSV and plots (`--postprocess` re-reads a run) |
| `checks.py` | Verification that runs OpenMC (overlaps, volumes, source sampling, convergence) |
| `plots.py` | Geometry, source-check and spectrum figures; CLI to overlay saved spectra |
| `tests/` | 59 pytest checks |

## Model

### Geometry (`geometry.py`)
- **Plasma boundary.** The Miller shape (Miller et al., Phys. Plasmas 5,
  973, 1998) is R = R0 + a cos(θ + arcsin(δ) sin θ), Z = κ a sin θ. It
  is built as a 64-vertex `openmc.model.Polygon` in the RZ basis, where each
  edge becomes a cone, cylinder or plane surface of revolution.
- **Layers.** Each layer is the previous boundary offset outward with
  `Polygon.offset`. Each vertex gets its own distance, blending from
  `t_inboard` to `t_outboard` as (1 + cos θ)/2. The thickness
  perpendicular to the wall is exact; it is checked to 10⁻⁹ cm at both
  midplanes. Changing one thickness moves everything outside it.
- **Coils.** The CS is an annulus inside the TF inboard leg. The PF coils
  are rectangular rings. Both are made of `ZCylinder` and `ZPlane`
  surfaces and are checked for overlaps with the TF shell.
- **Volumes.** Pappus's theorem (V = 2π R_centroid A) is exact for the
  polygonal cells OpenMC tracks. These volumes normalize the flux.

Default radial build (cm, inboard / outboard), ARC-style:

| Layer | Material | In | Out |
|---|---|---|---|
| scrape-off layer | void | 2 | 5 |
| first wall | tungsten | 0.2 | 0.2 |
| VV inner wall | Inconel-718 | 1 | 1 |
| VV cooling channel | FLiBe | 2 | 2 |
| multiplier | beryllium | 1 | 1 |
| VV outer wall | Inconel-718 | 3 | 3 |
| blanket | FLiBe | 50 | 80 |
| blanket tank | Inconel-718 | 3 | 3 |
| shield | TiH₂ | 25 | 30 |
| TF gap | void | 2 | 5 |
| TF coil | magnet smear | 45 | 45 |

The plasma is R0 = 330 cm, a = 113 cm, κ = 1.84, δ = 0.3, P_fus = 525 MW.
The 50 cm inboard blanket is the minimum from Sorbom et al. 2015 (Eq. 8).
The other thicknesses are placeholders (see Assumptions).

### Materials (`materials.py`)
Compositions and densities come from PNNL-15870 Rev. 1 (the compendium
material number is cited in the code):
- Inconel-718 (#156), SS316L (#301), W (#331), Be (#24), Cu (#102), TiH₂ (#327).
- FLiBe is Li₂BeF₄. Its density is 2413 − 0.4884 T kg/m³ (Romatoski & Hu
  2017), giving 1.973 g/cm³ at 900 K. Lithium is enriched to
  `li6_enrichment_pct`, default 90% Li-6 as in ARC.
- The magnets are a smear of 50% SS316L, 30% Cu and 20% void.

### Source (`source.py`)
- **Space.** Emission is proportional to n²⟨σv⟩(T), with n and T both
  shaped as (1 − ρ²)^α (α_n = 0.5, α_T = 1.0). ⟨σv⟩ is the Bosch-Hale fit
  (Nucl. Fusion 32, 611, 1992).
  - ρ is the label of self-similar Miller flux surfaces.
  - The emission is evaluated on a 2 cm (R, Z) `CylindricalMesh` and
    sampled with `openmc.stats.MeshSpatial`.
  - T0 = ⟨T⟩(1 + α_T) = 28 keV for ⟨T⟩ = 14 keV.
- **Energy.** The Muir Gaussian (`openmc.stats.muir`, Brysk 1973), with
  mean 14.08 MeV and kT equal to the burn-weighted temperature (21.9 keV),
  giving σ = 350 keV (FWHM 825 keV). The width scales as √T.
- **Angle.** Isotropic.

### Tallies and normalization (`tallies.py`)
OpenMC's `flux` score is track length per source neutron (cm). The physical
flux is

    φ [n/cm²/s] = tally / V_fw × S,    S = P_fus / Q_DT = 1.863e20 n/s

with Q_DT = 17.589 MeV, computed from atomic masses, and V_fw = 4.256e5 cm³
from Pappus. Dividing by 14.1 MeV instead would overstate S by 25%.
The spectrum uses VITAMIN-J-175 groups (`--groups CCFE-709` for finer
bins). Optional tallies: TBR (`H3-production`) and nuclear heating, both
per cell and for the whole model.

## Verification

| Check | How | Result |
|---|---|---|
| Overlaps | `openmc --geometry-debug`, 10,000 neutrons born uniformly over the whole domain | none; no lost or stuck particles; every cell checked ≥ 10 times |
| Layer order | OpenMC point search along both midplanes | all 11 layers in table order |
| Volumes | stochastic (2×10⁷ samples) vs Pappus | all 19 cells within 3σ (first wall: 4.2550e5 ± 1.5% vs 4.2563e5) |
| Source energy | 10⁵ OpenMC samples | mean 14.0816 MeV (+1.4σ from 14.08); σ 350.5 vs 350.3 keV |
| Source space | OpenMC samples vs independent rejection sampler (KS test) | R, Z, ρ all consistent; 0 neutrons born outside the plasma |
| Source angle | mean direction, ⟨u_z²⟩ | 0 and 0.3325 (isotropic: 1/3) |
| Statistics | errors vs N at 20 batches | 1/√N; 5×10⁵ neutrons: total 0.21%, 14 MeV group 0.28%, worst of the groups carrying 95% of the flux 3.6% |
| Spectrum sanity | automated | E·φ(E) peak at 14.0 MeV; 22% of flux above 10 MeV; 60% below 1 MeV |

![Source check](figures/source_check.png)

## Results (default parameters)

| Quantity | FENDL-3.2 (5×10⁵ n) | ENDF/B-VIII.1 (10⁵ n) |
|---|---|---|
| First-wall flux [n/cm²/s] | 6.359e14 ± 0.21% | 6.224e14 ± 0.57% |
| TBR | 1.074 ± 0.002 | 1.087 ± 0.004 |
| Tritium from VV cooling channel | 22% | 22% |
| Total nuclear heating | (not run, see Known issues) | 476.6 ± 0.8 MW |

![First-wall spectrum](figures/spectrum_comparison.png)

- **Spectrum shape.** It has a sharp 14 MeV uncollided peak, a hump near
  1 MeV from (n,n') and elastic scattering, and a slowing-down plateau that
  falls off below ~1 keV. There is no thermal peak: the 90% Li-6 FLiBe
  absorbs slow neutrons first.
- **Library comparison.** FENDL-3.2 and ENDF/B-VIII.1 agree to 2% in total
  first-wall flux and closely above ~100 eV. Below that the groups are
  poorly sampled and the error bars are large.
- **Enrichment matters.** In an earlier run with natural lithium and a
  40 cm inboard blanket, the first-wall flux was 38% higher (8.80e14) and
  the TBR was 0.98. With weakly absorbing lithium, more slowed-down
  neutrons scatter back into the wall. TBR rises with Li-6 enrichment but levels off
  near 1.1 (7.6% → 0.97, 30% → 1.06, 60% → 1.09, 90% → 1.10, at 40 cm
  inboard blanket).
- **TBR is just below the 1.1–1.3 range.** The thin 1 cm Be multiplier and
  the unchecked 2 cm VV channel are likely reasons. Sorbom 2015 reports
  ~26% of ARC's tritium from that channel, against our 22%. Missing ports
  and divertor would lower the TBR further.
- **Heating.** 477 MW total, against a neutron power of
  525 × 14.08/17.59 = 420 MW, gives an energy multiplication of 1.13,
  mostly from exothermic Li-6(n,t). The first wall takes 13.7 MW.

## Limitations
- **2D axisymmetric.** No ports, no divertor, no blanket segmentation or
  breeding/coolant channel detail. The TF coil set is one smeared
  toroidal shell, not discrete coils. Ports and divertor would lower the TBR
  and change the first-wall spectrum locally.
- **Flux surfaces and boundary.** Flux surfaces are self-similar Miller
  shapes (no Shafranov shift, constant κ and δ). The plasma boundary is a
  64-vertex polygon, at most ~0.13 cm from the smooth curve.
- **Layer thickness blend.** Thicknesses blend smoothly with a cosine
  between the inboard and outboard values; real builds change abruptly.
- **Source energy.** One Muir spectrum at the burn-weighted temperature for
  the whole plasma. No thermal shift of the mean (Ballabio 1998), and no
  beam or non-thermal components.
- **Thermal scattering.** No S(α,β) data (FENDL ships none); everything
  scatters as a free gas. This is acceptable for a fast spectrum.
- **Volume-averaged quantities.** The flux is averaged over the whole first
  wall, so poloidal variation (inboard vs. outboard) is not resolved.

## Assumptions to review
Search the code for `ASSUMPTION`. The main ones:
- **Radial build:** layer thicknesses other than the 50 cm inboard blanket,
  and the CS size and PF coil positions (placeholders that clear the TF
  shell).
- **Plasma:** ⟨T⟩ = 14 keV volume-averaged; profile exponents from the course
  POPCON script; E0 = 14.08 MeV.
- **Materials:** TiH₂ as the shield; FLiBe at 900 K; the magnet smear
  fractions.
- **Plasma shape:** R0, A, κ, δ and P_fus are ARC starting values to check
  against Sorbom et al. 2015.

## Known issues
- **FENDL-3.2 + photon transport crashes OpenMC 0.15.3-dev.** It segfaults
  in `sample_photon_reaction` (`physics.cpp:346`). FENDL's photon files have
  no atomic-relaxation data, and OpenMC then indexes an empty
  Compton-to-relaxation shell map. `build_model(heating=True)` checks for
  this and raises a clear error. Use ENDF/B-VIII.1 for heating.
- **Speed.** About 500–1,900 neutrons/s on 8 threads. Polygon cells have up
  to ~130 surfaces each. 5×10⁵ neutrons take 5–16 minutes.

## References
- Sorbom et al., "ARC: A compact, high-field, fusion nuclear science
  facility...", Fus. Eng. Des. 100 (2015) 378.
- Kuang et al., Fus. Eng. Des. 137 (2018) 221.
- Miller et al., Phys. Plasmas 5 (1998) 973. Plasma shape.
- Bosch & Hale, Nucl. Fusion 32 (1992) 611. D-T reactivity.
- Brysk, Plasma Phys. 15 (1973) 611. Muir/Gaussian neutron spectrum.
- Ballabio et al., Nucl. Fusion 38 (1998) 1723. Thermal shift of the
  neutron energy.
- McConn et al., PNNL-15870 Rev. 1 (2011). Material compositions.
- Romatoski & Hu, Ann. Nucl. Energy 109 (2017) 635. FLiBe density.
