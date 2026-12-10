"""Generomak, 22.S906 Neutronics Project: every requested deliverable.

Runs the Generomak model (package generomak/) at P_fus = 200 MW for the cases
the assignment asks for, and converts OpenMC's per-source-neutron tallies to
physical quantities:

  1c  first-wall neutron flux spectrum                         [n/cm^2/s]
  2a  helium production in the SS316 vacuum vessel             [appm/FPY]
  2b  NRT dpa in the W first wall, FLiBe vs Pb-17Li blanket    [dpa/FPY]
  2c  prompt nuclear heating of the TF coil, 100% SS316 vs
      50% SS316 + 50% Cu                                       [kW]
  2d  TBR for FLiBe vs Pb-17Li, where tritium is bred, and its
      dependence on the Li-6 enrichment

Usage, in WSL, from the folder that contains generomak/ and deliverables/:

    python -m deliverables.generomak_part2 run --stage main    --fendl F
    python -m deliverables.generomak_part2 run --stage heating --endf E
    python -m deliverables.generomak_part2 run --stage scan    --fendl F
    python -m deliverables.generomak_part2 report

(F, E = paths to the FENDL-3.2 and ENDF/B-VIII.1 cross_sections.xml;
deliverables/run_all.sh runs everything.)

Each run writes deliverables/runs/<case>/: OpenMC output plus result.json,
which holds physical results with 1-sigma statistical errors. `report` reads
every result.json and writes the tables and figures in deliverables/results/.

Nuclear data: FENDL-3.2 (the fusion reference library) for everything except
heating. Heating needs photon transport, which crashes this OpenMC build with
FENDL photon data (see generomak.materials.check_photon_data), so the TF
cases use ENDF/B-VIII.1.
"""

import argparse
import json
import shutil
import time
from dataclasses import asdict, dataclass, replace
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import openmc
from matplotlib.colors import LogNorm

from generomak import tallies
from generomak.build import GeneromakModel, build_model
from generomak.materials import configure_cross_sections
from generomak.params import JOULE_PER_MEV, GeneromakParams
from generomak.plots import (OPENMC_COLOR, REFERENCE_COLOR, plot_geometry,
                             plot_spectra)

HERE = Path(__file__).resolve().parent
RUNS = HERE / "runs"
RESULTS = HERE / "results"

# ---------------------------------------------------------------------------
# Assignment inputs and constants
# ---------------------------------------------------------------------------

P_FUS_MW = 200.0                    # assignment: 200 MW D-T fusion power
FPY_S = 365.25 * 24 * 3600          # one full-power year [s]

# NRT model (Norgett, Robinson, Torrens, Nucl. Eng. Des. 33 (1975) 50):
# displacements per PKA = 0.8 T_dam / (2 E_d). OpenMC's "damage-energy"
# score is the NJOY damage energy (MT 444, already Lindhard-partitioned),
# so summed over all PKAs it is the T_dam in the formula.
# E_d(W) = 90 eV: the ASTM E521 recommended displacement energy for W.
NRT_EFFICIENCY = 0.8
ED_TUNGSTEN_EV = 90.0

# Li-6 atom % values for the enrichment scan (first = natural lithium).
LI6_SCAN = (100.0 * openmc.data.NATURAL_ABUNDANCE["Li6"],
            20.0, 40.0, 60.0, 90.0, 100.0)

BREEDERS = {"flibe": "FLiBe", "pbli": "Pb-17Li"}
TF_LABELS = {"ss316l": "100% SS316", "ss316l_cu": "50% SS316 + 50% Cu",
             "magnet": "default smear (50% SS / 30% Cu / 20% void)"}
VV_WALLS = ("vv_inner_wall", "vv_outer_wall")

# Extra tally names (the generomak package defines the FW spectrum, TBR and
# heating tallies; these are specific to the assignment questions).
HE = "vv_he4_production"
DAMAGE = "fw_damage_energy"
T_NUCLIDE = "tritium_by_nuclide"
T_MESH = "tritium_mesh"
TF_PARTICLE = "tf_heating_by_particle"
TF_PARTICLES = ("neutron", "photon", "electron", "positron")
MESH_CM = 4.0  # R-Z resolution of the tritium-production map

# Variance reduction for the heating cases. The TF sits behind ~80 cm of
# breeder and shield, so few analog histories reach it. OpenMC's MAGIC
# method (Davis & Turner, Ann. Nucl. Energy 38 (2011) 1123) builds weight
# windows from the mesh flux of a preliminary run, updated every batch so
# the windows push particles progressively deeper. Weight windows split
# and roulette particles while preserving expected weight, so the tallies
# stay unbiased; only their variance changes.
WW_MESH_CM = 10.0
WW_PARTICLES, WW_BATCHES = 2_000, 20
WW_MAX_SPLITS = 200


@dataclass(frozen=True)
class Case:
    name: str
    blanket: str     # "flibe" or "pbli": fills every breeder-filled layer
    tf: str          # material key for the tf_coil layer
    li6_pct: float   # Li-6 atom % in the breeder's lithium
    library: str     # "fendl" or "endf"
    heating: bool    # photon transport + heating tallies
    detail: bool     # He, dpa and the tritium map (the two baseline cases)


def _cases() -> dict[str, list[Case]]:
    main = [Case(f"{b}_baseline", b, "magnet", 90.0, "fendl", False, True)
            for b in BREEDERS]
    heating = [Case(f"tf_{tf}", "flibe", tf, 90.0, "endf", True, False)
               for tf in ("ss316l", "ss316l_cu")]
    scan = [Case(f"scan_{b}_li6_{pct:.1f}", b, "magnet", pct, "fendl",
                 False, False) for b in BREEDERS for pct in LI6_SCAN]
    return {"main": main, "heating": heating, "scan": scan}


CASES = _cases()


def params_for(case: Case) -> GeneromakParams:
    """Generomak defaults, changed only where the assignment says so.

    - P_fus = 200 MW.
    - Both vacuum-vessel walls are SS316 (assignment 2a). ARC uses
      Inconel-718; the blanket tank stays Inconel-718.
      ASSUMPTION: SS316L composition (PNNL-15870 #301) stands in for SS316;
      the grades differ only in carbon (0.03 vs 0.08 wt%).
    - The first wall is already tungsten (assignment 2b).
    - Every FLiBe-filled layer (VV cooling channel and blanket) becomes the
      chosen breeder. ASSUMPTION: Pb-17Li simply replaces FLiBe in the same
      geometry, Be multiplier included, at the same Li-6 enrichment, so the
      comparison isolates the breeder material.
    - The TF coil takes the chosen material (assignment 2c).
    """
    base = GeneromakParams()
    layers = []
    for layer in base.layers:
        material = layer.material
        if material == "flibe":
            material = case.blanket
        if layer.name in VV_WALLS:
            material = "ss316l"
        if layer.name == "tf_coil":
            material = case.tf
        layers.append(replace(layer, material=material))
    return replace(base, P_fus_MW=P_FUS_MW, li6_enrichment_pct=case.li6_pct,
                   layers=tuple(layers))


# ---------------------------------------------------------------------------
# Tallies
# ---------------------------------------------------------------------------

def add_tallies(gm: GeneromakModel, case: Case) -> openmc.CylindricalMesh:
    """Append the assignment-specific tallies; return the tritium mesh
    (None if not tallied)."""
    cells = gm.build.cells
    new = []
    breeder_cells = [c for c in cells.values()
                     if c.fill is not None and c.fill.name == case.blanket]

    # Split of tritium production between Li-6(n,t) and Li-7(n,n't), per cell.
    by_nuclide = openmc.Tally(name=T_NUCLIDE)
    by_nuclide.filters = [openmc.CellFilter(breeder_cells)]
    by_nuclide.nuclides = ["Li6", "Li7"]
    by_nuclide.scores = ["H3-production"]
    new.append(by_nuclide)

    mesh = None
    if case.detail:
        # Helium: "He4-production" is the total alpha production (MT 207),
        # summed over every reaction that emits an alpha.
        he = openmc.Tally(name=HE)
        he.filters = [openmc.CellFilter([cells[n] for n in VV_WALLS])]
        he.scores = ["He4-production"]

        damage = openmc.Tally(name=DAMAGE)
        damage.filters = [openmc.CellFilter([cells["first_wall"]]),
                          openmc.ParticleFilter(["neutron"])]
        damage.scores = ["damage-energy"]

        # Where tritium is bred: an R-Z map (one full 2 pi phi bin).
        b = gm.build
        mesh = openmc.CylindricalMesh(
            r_grid=np.arange(0.0, b.r_max + MESH_CM, MESH_CM),
            z_grid=np.linspace(-b.z_max, b.z_max,
                               int(np.ceil(2 * b.z_max / MESH_CM)) + 1),
            name="tritium map")
        t_map = openmc.Tally(name=T_MESH)
        t_map.filters = [openmc.MeshFilter(mesh)]
        t_map.scores = ["H3-production"]
        new += [he, damage, t_map]

    if case.heating:
        # TF heating split by particle: neutron KERMA vs photon deposition.
        tf = openmc.Tally(name=TF_PARTICLE)
        tf.filters = [openmc.CellFilter([cells["tf_coil"]]),
                      openmc.ParticleFilter(list(TF_PARTICLES))]
        tf.scores = ["heating"]
        new.append(tf)

    gm.model.tallies.extend(new)
    return mesh


# ---------------------------------------------------------------------------
# Conversion to physical units
# ---------------------------------------------------------------------------

def atoms_in_cell(cell: openmc.Cell, volume_cm3: float) -> float:
    """Number of atoms in a material-filled cell (atom/b-cm * 1e24 * V)."""
    density = sum(cell.fill.get_nuclide_atom_densities().values())
    return density * 1e24 * volume_cm3


def _ms(mean, std) -> list[float]:
    return [float(mean), float(std)]


def _cell_names(sp: openmc.StatePoint, tally: openmc.Tally) -> list[str]:
    cells = sp.summary.geometry.get_all_cells()
    return [cells[i].name for i in tally.find_filter(openmc.CellFilter).bins]


def analyse(sp: openmc.StatePoint, gm: GeneromakModel, case: Case,
            p: GeneromakParams, mesh, out: Path) -> dict:
    S = p.neutron_rate
    res = {"case": asdict(case),
           "P_fus_MW": p.P_fus_MW,
           "neutron_rate_per_s": S,
           "histories": sp.n_particles * sp.n_batches}

    # 1c: first-wall spectrum (always tallied by generomak).
    spec = tallies.first_wall_spectrum(sp, p, gm.volumes["first_wall"])
    tallies.save_spectrum_csv(spec, out / "first_wall_spectrum.csv")
    res["fw_flux_n_cm2_s"] = _ms(spec.total, spec.total_std_dev)

    # 2d: TBR, per cell and per lithium isotope.
    res["tbr"] = _ms(*tallies.model_total(sp, tallies.TRITIUM))
    res["tbr_by_cell"] = {c: _ms(m, s) for c, (m, s) in
                          tallies.per_cell(sp, tallies.TRITIUM).items()
                          if m > 0}
    t = sp.get_tally(name=T_NUCLIDE)
    res["tbr_by_cell_nuclide"] = {
        cell: {nuc: _ms(t.mean[i, j, 0], t.std_dev[i, j, 0])
               for j, nuc in enumerate(t.nuclides)}
        for i, cell in enumerate(_cell_names(sp, t))}
    for nuc in ("Li6", "Li7"):
        parts = [v[nuc] for v in res["tbr_by_cell_nuclide"].values()]
        res[f"tbr_{nuc}"] = _ms(sum(m for m, _ in parts),
                                np.sqrt(sum(s**2 for _, s in parts)))

    if case.detail:
        # 2a: He appm = alphas made in one FPY / atoms in the cell * 1e6.
        he = {}
        made, made_var, atoms_total = 0.0, 0.0, 0.0
        for cell, (m, s) in tallies.per_cell(sp, HE).items():
            atoms = atoms_in_cell(gm.build.cells[cell], gm.volumes[cell])
            k = S * FPY_S / atoms * 1e6
            he[cell] = {"appm_per_fpy": _ms(m * k, s * k),
                        "volume_cm3": gm.volumes[cell], "atoms": atoms}
            made += m
            made_var += s**2
            atoms_total += atoms
        # Whole VV (both walls). Errors added in quadrature (treats the two
        # cells as independent; they are scored by the same histories, so
        # this is approximate, but the inner wall dominates).
        k = S * FPY_S / atoms_total * 1e6
        he["vv_total"] = {"appm_per_fpy": _ms(made * k, np.sqrt(made_var) * k),
                          "atoms": atoms_total}
        res["he_vv"] = he

        # 2b: NRT dpa in the tungsten first wall.
        (m, s), = tallies.per_cell(sp, DAMAGE).values()
        atoms = atoms_in_cell(gm.build.cells["first_wall"],
                              gm.volumes["first_wall"])
        k = NRT_EFFICIENCY / (2 * ED_TUNGSTEN_EV) * S * FPY_S / atoms
        res["fw_dpa_per_fpy"] = _ms(m * k, s * k)
        res["fw_damage_energy_eV_per_src"] = _ms(m, s)

        # Tritium map: tritons / cm^3 / s. OpenMC orders mesh bins r-fastest
        # (Fortran order of (nr, nphi, nz)).
        tm = sp.get_tally(name=T_MESH)
        shape = mesh.dimension
        vol = mesh.volumes
        mean = tm.mean.ravel().reshape(shape, order="F") / vol * S
        std = tm.std_dev.ravel().reshape(shape, order="F") / vol * S
        np.savez_compressed(
            out / "tritium_map.npz", r_grid=mesh.r_grid, z_grid=mesh.z_grid,
            density=mean[:, 0, :], std_dev=std[:, 0, :],
            **{f"boundary_{i}": b.points
               for i, b in enumerate(gm.build.boundaries)})

    if case.heating:
        to_w = tallies.ev_per_neutron_to_watts(p)
        total, total_sd = tallies.model_total(sp, tallies.HEATING)
        res["heating_total_MW"] = _ms(total * to_w / 1e6,
                                      total_sd * to_w / 1e6)
        res["heating_by_cell_MW"] = {
            c: _ms(m * to_w / 1e6, s * to_w / 1e6) for c, (m, s) in
            tallies.per_cell(sp, tallies.HEATING).items() if m > 0}
        tf = sp.get_tally(name=TF_PARTICLE)
        res["tf_heating_kW"] = [v * 1e3 for v in
                                res["heating_by_cell_MW"]["tf_coil"]]
        res["tf_heating_by_particle_kW"] = {
            part: _ms(tf.mean.ravel()[i] * to_w / 1e3,
                      tf.std_dev.ravel()[i] * to_w / 1e3)
            for i, part in enumerate(TF_PARTICLES)}
        # Gamma heating = photon + the electrons/positrons the photons make
        # (OpenMC deposits that energy under the e-/e+ particle type).
        gam = [res["tf_heating_by_particle_kW"][q]
               for q in TF_PARTICLES[1:]]
        res["tf_heating_gamma_kW"] = _ms(sum(m for m, _ in gam),
                                         np.sqrt(sum(s**2 for _, s in gam)))
        res["tf_volume_cm3"] = gm.volumes["tf_coil"]
        res["tf_density_g_cm3"] = (
            gm.build.cells["tf_coil"].fill.get_mass_density())
    return res


# ---------------------------------------------------------------------------
# Running
# ---------------------------------------------------------------------------

def generate_weight_windows(gm: GeneromakModel, workdir: Path) -> None:
    """Short MAGIC run (neutron and photon windows on a coarse R-Z mesh),
    then switch the model's settings to use the resulting windows."""
    settings = gm.model.settings
    production = settings.particles, settings.batches
    b = gm.build
    mesh = openmc.CylindricalMesh(
        r_grid=np.arange(0.0, b.r_max + WW_MESH_CM, WW_MESH_CM),
        z_grid=np.linspace(-b.z_max, b.z_max,
                           int(np.ceil(2 * b.z_max / WW_MESH_CM)) + 1),
        name="weight-window mesh")
    settings.weight_window_generators = [
        openmc.WeightWindowGenerator(mesh, particle_type=part,
                                     method="magic",
                                     max_realizations=WW_BATCHES,
                                     update_interval=1, on_the_fly=True)
        for part in ("neutron", "photon")]
    # Cap splitting per history in BOTH runs. OpenMC's default cap (1e7)
    # lets early, poorly converged windows split one history into millions
    # of particles, which exhausted memory in a first attempt.
    settings.max_history_splits = WW_MAX_SPLITS
    settings.particles, settings.batches = WW_PARTICLES, WW_BATCHES
    workdir.mkdir(parents=True)
    gm.model.run(cwd=workdir, output=False)

    settings.weight_window_generators = []
    # Load the windows as objects so their mesh is written into model.xml.
    settings.weight_windows = openmc.hdf5_to_wws(
        str(workdir / "weight_windows.h5"))
    settings.weight_windows_on = True
    settings.particles, settings.batches = production


def run_case(case: Case, xs: dict[str, str], particles: int, batches: int,
             seed: int) -> dict:
    configure_cross_sections(xs[case.library])
    p = params_for(case)
    gm = build_model(p, particles, batches, tbr=True, heating=case.heating,
                     seed=seed)
    mesh = add_tallies(gm, case)

    out = RUNS / case.name
    if out.exists():
        shutil.rmtree(out)  # never mix statepoints from different runs
    out.mkdir(parents=True)
    if case.detail:
        plot_geometry(gm.build, p, str(out / "geometry.png"))

    start = time.time()
    if case.heating:
        generate_weight_windows(gm, out / "ww_generation")
    statepoint = gm.model.run(cwd=out, output=False)
    elapsed = time.time() - start
    with openmc.StatePoint(statepoint) as sp:
        res = analyse(sp, gm, case, p, mesh, out)
    res["library"] = xs[case.library]
    res["runtime_s"] = elapsed
    (out / "result.json").write_text(json.dumps(res, indent=2, default=lambda o: o.item()))
    print(f"[{case.name}] {res['histories']:,} histories in {elapsed:.0f} s;"
          f" TBR {res['tbr'][0]:.4f} +/- {res['tbr'][1]:.4f}", flush=True)
    return res


# ---------------------------------------------------------------------------
# Report: tables and figures from the saved result.json files
# ---------------------------------------------------------------------------

def _load(name: str) -> dict | None:
    path = RUNS / name / "result.json"
    return json.loads(path.read_text()) if path.exists() else None


def _pm(ms, fmt=".3e", unit="") -> str:
    m, s = ms
    rel = f" ({s / m:.1%})" if m else ""
    return f"{m:{fmt}} ± {s:{fmt}}{unit}{rel}"


def _pretty_cell(name: str) -> str:
    return name.replace("_", " ")


def report() -> None:
    RESULTS.mkdir(exist_ok=True)
    base = {b: _load(f"{b}_baseline") for b in BREEDERS}
    heat = {tf: _load(f"tf_{tf}") for tf in ("ss316l", "ss316l_cu")}
    scan = {b: [r for pct in LI6_SCAN
                if (r := _load(f"scan_{b}_li6_{pct:.1f}"))]
            for b in BREEDERS}
    p = params_for(CASES["main"][0])

    lines = ["# Generomak Part 2: numerical results", "",
             "Generated by `generomak_part2.py report`. Errors are 1σ "
             "statistical (Monte Carlo) only.", "",
             "## Inputs", "",
             "| Quantity | Value |", "|---|---|",
             f"| D-T fusion power | {P_FUS_MW:.0f} MW |",
             f"| Neutron source rate S = P/Q_DT | {p.neutron_rate:.4e} n/s |",
             f"| Full-power year | {FPY_S:.4e} s |",
             f"| Li-6 enrichment (baseline) | 90 at% |",
             f"| W displacement energy E_d (NRT) | {ED_TUNGSTEN_EV:.0f} eV |",
             "| Vacuum vessel walls | SS316 (PNNL-15870 #301, 316L) |",
             "| First wall | W, 0.2 cm |",
             "| Libraries | FENDL-3.2 (flux, He, dpa, TBR); "
             "ENDF/B-VIII.1 (heating, photon transport) |", ""]

    # 1c / per-blanket main results
    if all(base.values()):
        lines += ["## 1c, 2a, 2b, 2d: baseline cases (FENDL-3.2)", "",
                  "| Quantity | FLiBe blanket | Pb-17Li blanket |",
                  "|---|---|---|"]
        rows = [
            ("Source histories", lambda r: f"{r['histories']:,}"),
            ("FW flux, total [n/cm²/s]",
             lambda r: _pm(r["fw_flux_n_cm2_s"])),
            ("He in VV, both walls [appm/FPY]",
             lambda r: _pm(r["he_vv"]["vv_total"]["appm_per_fpy"], ".2f")),
            ("He in VV inner wall (1 cm) [appm/FPY]",
             lambda r: _pm(r["he_vv"]["vv_inner_wall"]["appm_per_fpy"],
                           ".2f")),
            ("He in VV outer wall (3 cm) [appm/FPY]",
             lambda r: _pm(r["he_vv"]["vv_outer_wall"]["appm_per_fpy"],
                           ".2f")),
            ("W first wall damage [dpa/FPY]",
             lambda r: _pm(r["fw_dpa_per_fpy"], ".3f")),
            ("TBR", lambda r: _pm(r["tbr"], ".4f")),
            ("  from Li-6", lambda r: _pm(r["tbr_Li6"], ".4f")),
            ("  from Li-7", lambda r: _pm(r["tbr_Li7"], ".4f")),
        ]
        for label, f in rows:
            lines.append(f"| {label} | {f(base['flibe'])} | "
                         f"{f(base['pbli'])} |")
        lines += ["", "### Where tritium is bred (fraction of TBR, by cell)",
                  "", "| Cell | FLiBe | Pb-17Li |", "|---|---|---|"]
        cells = sorted(set(base["flibe"]["tbr_by_cell"])
                       | set(base["pbli"]["tbr_by_cell"]),
                       key=lambda c: -base["flibe"]["tbr_by_cell"]
                       .get(c, [0])[0])
        for c in cells:
            vals = []
            for b in BREEDERS:
                r = base[b]
                m = r["tbr_by_cell"].get(c, [0.0, 0.0])
                vals.append(f"{m[0]:.4f} ({m[0] / r['tbr'][0]:.1%})")
            lines.append(f"| {_pretty_cell(c)} | {vals[0]} | {vals[1]} |")
        lines.append("")

        plot_spectra({f"{BREEDERS[b]} blanket":
                      tallies.load_spectrum_csv(
                          RUNS / f"{b}_baseline" / "first_wall_spectrum.csv")
                      for b in BREEDERS},
                     str(RESULTS / "fw_flux_spectrum.png"),
                     f"Average neutron flux spectrum in the W first wall, "
                     f"P_fus = {P_FUS_MW:.0f} MW (FENDL-3.2)")
        for b in BREEDERS:
            shutil.copy(RUNS / f"{b}_baseline" / "first_wall_spectrum.csv",
                        RESULTS / f"fw_flux_spectrum_{b}.csv")
            shutil.copy(RUNS / f"{b}_baseline" / "geometry.png",
                        RESULTS / f"geometry_{b}.png")
        plot_tritium_maps()

    # 2c
    if all(heat.values()):
        lines += ["## 2c: TF prompt nuclear heating (ENDF/B-VIII.1, "
                  "neutron + photon transport, FLiBe blanket)", "",
                  "| Quantity | 100% SS316 | 50% SS316 + 50% Cu |",
                  "|---|---|---|"]
        rows = [
            ("Source histories", lambda r: f"{r['histories']:,}"),
            ("TF density [g/cm³]", lambda r: f"{r['tf_density_g_cm3']:.3f}"),
            ("TF heating, total [kW]",
             lambda r: _pm(r["tf_heating_kW"], ".2f")),
            ("  neutron [kW]", lambda r: _pm(
                r["tf_heating_by_particle_kW"]["neutron"], ".2f")),
            ("  gamma (photon + e±) [kW]",
             lambda r: _pm(r["tf_heating_gamma_kW"], ".2f")),
            ("TF mean heating density [mW/cm³]", lambda r: (
                f"{r['tf_heating_kW'][0] * 1e6 / r['tf_volume_cm3']:.3f}")),
            ("Total machine heating [MW]",
             lambda r: _pm(r["heating_total_MW"], ".1f")),
            ("TBR (ENDF/B-VIII.1 cross-check)",
             lambda r: _pm(r["tbr"], ".4f")),
        ]
        for label, f in rows:
            lines.append(f"| {label} | {f(heat['ss316l'])} | "
                         f"{f(heat['ss316l_cu'])} |")
        lines += ["", "Heating by cell [MW] (100% SS316 TF case):", "",
                  "| Cell | MW |", "|---|---|"]
        for c, ms in heat["ss316l"]["heating_by_cell_MW"].items():
            lines.append(f"| {_pretty_cell(c)} | {_pm(ms, '.4g')} |")
        lines.append("")
        plot_tf_heating(heat)

    # 2d scan
    if all(scan.values()):
        lines += ["## 2d: TBR vs Li-6 enrichment (FENDL-3.2)", "",
                  "| Li-6 [at%] | FLiBe TBR | (Li-6 / Li-7) | "
                  "Pb-17Li TBR | (Li-6 / Li-7) |", "|---|---|---|---|---|"]
        for rf, rp in zip(scan["flibe"], scan["pbli"]):
            lines.append(
                f"| {rf['case']['li6_pct']:.1f} | {_pm(rf['tbr'], '.4f')} | "
                f"{rf['tbr_Li6'][0]:.3f} / {rf['tbr_Li7'][0]:.3f} | "
                f"{_pm(rp['tbr'], '.4f')} | "
                f"{rp['tbr_Li6'][0]:.3f} / {rp['tbr_Li7'][0]:.3f} |")
        lines.append("")
        plot_li6_scan(scan)

    shutil.copy(HERE.parent / "generomak" / "figures" / "source_check.png",
                RESULTS / "source_check.png")
    summary = {"baseline": base, "tf_heating": heat, "li6_scan": scan}
    (RESULTS / "summary.json").write_text(json.dumps(summary, indent=2, default=lambda o: o.item()))
    (RESULTS / "summary.md").write_text("\n".join(lines) + "\n",
                                        encoding="utf-8")
    write_code_listing()
    print(f"wrote {RESULTS}")


def plot_tritium_maps() -> None:
    """R-Z map of tritium production density, and the outboard-midplane
    radial profile, for both breeders."""
    maps = {b: np.load(RUNS / f"{b}_baseline" / "tritium_map.npz")
            for b in BREEDERS}
    vmax = max(m["density"].max() for m in maps.values())
    norm = LogNorm(vmin=vmax * 1e-4, vmax=vmax)

    fig, axes = plt.subplots(1, 3, figsize=(17, 7),
                             gridspec_kw={"width_ratios": [1, 1, 1.3]})
    for ax, (b, m) in zip(axes[:2], maps.items()):
        d = np.where(m["density"] > 0, m["density"], np.nan)
        im = ax.pcolormesh(m["r_grid"], m["z_grid"], d.T, norm=norm,
                           cmap="Blues", shading="flat")
        for key in sorted(k for k in m.files if k.startswith("boundary_")):
            pts = np.vstack([m[key], m[key][:1]])
            ax.plot(pts[:, 0], pts[:, 1], color="0.35", lw=0.4)
        ax.set_aspect("equal")
        ax.set_xlim(150, 650)
        ax.set_ylim(-450, 450)
        ax.set_title(f"{BREEDERS[b]} blanket")
        ax.set_xlabel("R [cm]")
    axes[0].set_ylabel("Z [cm]")
    axes[1].tick_params(labelleft=False)
    fig.colorbar(im, ax=axes[:2], shrink=0.8,
                 label="Tritium production [tritons / cm³ / s]")

    ax = axes[2]
    for (b, m), color in zip(maps.items(), (OPENMC_COLOR, REFERENCE_COLOR)):
        z = m["z_grid"]
        k = np.searchsorted(z, 0.0) - 1  # z bin containing the midplane
        r = m["r_grid"]
        ax.stairs(m["density"][:, k], r, color=color, lw=2,
                  label=f"{BREEDERS[b]}")
        lo = m["density"][:, k] - m["std_dev"][:, k]
        hi = m["density"][:, k] + m["std_dev"][:, k]
        ax.stairs(hi, r, baseline=lo, fill=True, color=color, alpha=0.25)
    # Layer boundaries at the outboard midplane (vertex 0 = theta 0).
    m = maps["flibe"]
    for key in sorted(k for k in m.files if k.startswith("boundary_")):
        ax.axvline(m[key][0, 0], color="0.75", lw=0.6)
    ax.set_yscale("log")
    ax.set_ylim(vmax * 1e-6, vmax * 3)
    for label, (i, j) in {"VV + channel": (2, 6), "blanket": (6, 7),
                          "shield": (8, 9)}.items():
        r_mid = 0.5 * (m[f"boundary_{i}"][0, 0] + m[f"boundary_{j}"][0, 0])
        ax.text(r_mid, 0.02, label, transform=ax.get_xaxis_transform(),
                ha="center", va="bottom", fontsize=9, color="0.3")
    # From the plasma edge to the outside of the shield (boundary k is the
    # outer surface of layer k-1; layer 8 is the shield).
    ax.set_xlim(m["boundary_0"][0, 0] - 5, m["boundary_9"][0, 0] + 5)
    ax.set_xlabel("R [cm] (outboard midplane; gray lines = layer boundaries)")
    ax.set_ylabel("Tritium production [tritons / cm³ / s]")
    ax.set_title("Outboard-midplane profile")
    ax.grid(True, which="major", alpha=0.3)
    ax.legend(loc="upper right")
    fig.suptitle(f"Where tritium is bred, P_fus = {P_FUS_MW:.0f} MW, "
                 "90% Li-6 (FENDL-3.2)")
    fig.savefig(RESULTS / "tritium_production_map.png", dpi=150,
                bbox_inches="tight")
    plt.close(fig)


def plot_li6_scan(scan: dict[str, list[dict]]) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(13, 5), sharey=True)
    for ax, (b, runs) in zip(axes, scan.items()):
        x = [r["case"]["li6_pct"] for r in runs]
        for key, label, style in (("tbr", "total", "-o"),
                                  ("tbr_Li6", "Li-6(n,t)α", "--s"),
                                  ("tbr_Li7", "Li-7(n,n't)α", ":^")):
            y = np.array([r[key] for r in runs])
            ax.errorbar(x, y[:, 0], yerr=y[:, 1], fmt=style, ms=6,
                        color=OPENMC_COLOR if b == "flibe"
                        else REFERENCE_COLOR, lw=2, capsize=3, label=label)
        ax.axhline(1.0, color="0.5", lw=1)
        ax.set_title(f"{BREEDERS[b]} blanket")
        ax.set_xlabel("Li-6 enrichment [at% of Li]")
        ax.grid(True, alpha=0.3)
        ax.legend()
    axes[0].set_ylabel("Tritons per source neutron")
    fig.suptitle("TBR vs Li-6 enrichment (FENDL-3.2)")
    fig.tight_layout()
    fig.savefig(RESULTS / "tbr_vs_li6.png", dpi=150)
    plt.close(fig)


def plot_tf_heating(heat: dict[str, dict]) -> None:
    fig, ax = plt.subplots(figsize=(7, 5))
    labels = [TF_LABELS[k] for k in heat]
    x = np.arange(len(heat))
    bottom = np.zeros(len(heat))
    parts = (("neutron", OPENMC_COLOR, lambda r: r[
                 "tf_heating_by_particle_kW"]["neutron"]),
             ("gamma (photon + e±)", REFERENCE_COLOR,
              lambda r: r["tf_heating_gamma_kW"]))
    for part, color, get in parts:
        v = np.array([get(r) for r in heat.values()])
        ax.bar(x, v[:, 0], 0.5, bottom=bottom, yerr=v[:, 1], color=color,
               edgecolor="white", linewidth=2, capsize=4, label=part)
        bottom += v[:, 0]
    for xi, r in zip(x, heat.values()):
        m, s = r["tf_heating_kW"]
        ax.annotate(f"{m:.1f} ± {s:.1f} kW", (xi, bottom[xi] + s),
                    xytext=(0, 6), textcoords="offset points", ha="center")
    ax.set_xticks(x, labels)
    ax.set_ylabel("Prompt nuclear heating in TF [kW]")
    ax.set_ylim(0, bottom.max() * 1.25)
    ax.set_title(f"TF nuclear heat load, P_fus = {P_FUS_MW:.0f} MW "
                 "(ENDF/B-VIII.1)")
    ax.legend(loc="upper center", framealpha=1)
    ax.grid(True, axis="y", alpha=0.3)
    fig.tight_layout()
    fig.savefig(RESULTS / "tf_heating.png", dpi=150)
    plt.close(fig)


def write_code_listing() -> None:
    """All model source in one file, for the report appendix (3c)."""
    files = sorted((HERE.parent / "generomak").glob("*.py"))
    files.append(Path(__file__).resolve())
    parts = []
    for f in files:
        rel = f.relative_to(HERE.parent).as_posix()
        parts.append(f"# {'=' * 74}\n# FILE: {rel}\n# {'=' * 74}\n\n"
                     + f.read_text(encoding="utf-8"))
    (HERE / "generomak_code_listing.py.txt").write_text(
        "\n\n".join(parts), encoding="utf-8")


# ---------------------------------------------------------------------------
# Command line
# ---------------------------------------------------------------------------

DEFAULT_BUDGET = {"main": (20_000, 20), "heating": (8_000, 20),
                  "scan": (2_500, 12)}


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = parser.add_subparsers(dest="command", required=True)
    run = sub.add_parser("run", help="run OpenMC for one stage")
    run.add_argument("--stage", choices=list(CASES), required=True)
    run.add_argument("--case", help="run only the case with this name")
    run.add_argument("--fendl", help="FENDL-3.2 cross_sections.xml")
    run.add_argument("--endf", help="ENDF/B-VIII.1 cross_sections.xml")
    run.add_argument("--particles", type=int,
                     help="per batch (default depends on stage)")
    run.add_argument("--batches", type=int)
    run.add_argument("--seed", type=int, default=1)
    sub.add_parser("report", help="tables and figures from saved runs")
    args = parser.parse_args()

    if args.command == "report":
        report()
        return
    xs = {"fendl": args.fendl, "endf": args.endf}
    particles, batches = DEFAULT_BUDGET[args.stage]
    for case in CASES[args.stage]:
        if args.case and case.name != args.case:
            continue
        if not xs[case.library]:
            parser.error(f"case {case.name} needs --{case.library}")
        run_case(case, xs, args.particles or particles,
                 args.batches or batches, args.seed)


if __name__ == "__main__":
    main()
