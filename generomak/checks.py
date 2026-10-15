"""Verification checks that run OpenMC itself.

    python -m generomak.checks geometry [--out DIR]
    python -m generomak.checks source   [--out DIR] [--samples N]

Geometry phase:
  1. RZ plot colored by material (plots.plot_geometry).
  2. Layer order along the midplane, found with OpenMC's point search.
  3. Overlap check: transport with `openmc --geometry-debug`, which tests at
     every particle event whether the point is claimed by more than one cell.
  4. Volumes: OpenMC stochastic volume calculation vs exact Pappus volumes.

Source phase (samples drawn by OpenMC's own C++ sampler via openmc.lib):
  1. Energy: mean ~ e0 and width ~ Muir sigma.
  2. Space: R, Z and rho distributions match an independent Python
     rejection sampler of the same emission density (two-sample KS test);
     fraction of neutrons born outside the plasma.
  3. Angle: isotropic (mean direction ~ 0, <u_z^2> ~ 1/3).

Run phase:
    python -m generomak.checks convergence [--particles 1000,5000,25000]
  The same model at increasing particle counts. Relative errors should fall
  as 1/sqrt(N), so R * sqrt(N) and the figure of merit FOM = 1 / (R^2 T)
  should stay roughly constant; the largest run should meet the acceptance
  criteria in tallies.py.

Nuclear data comes from OPENMC_CROSS_SECTIONS (see materials.py).
"""

import argparse
import contextlib
import subprocess
import time
from pathlib import Path

import numpy as np
import openmc
import openmc.lib
from scipy.stats import ks_2samp

from . import tallies
from .build import build_model
from .geometry import Build, analytic_volumes, build_geometry, midplane_cells
from .materials import configure_cross_sections, make_materials
from .params import GeneromakParams
from .plots import plot_geometry, plot_source_check
from .source import (E0_NEUTRON_EV, M_RAT_DT, PlasmaSource, build_source,
                     emission_density, rho_of_rz, sigma_v_dt,
                     temperature_keV)


def _model(build: Build, materials, settings) -> openmc.Model:
    return openmc.Model(geometry=build.geometry,
                        materials=openmc.Materials(materials.values()),
                        settings=settings)


def check_layer_order(build: Build, p: GeneromakParams) -> list[str]:
    """Cell names met walking outward along the inboard and outboard midplane,
    sampled at the middle of each layer. Returns a list of mismatch messages
    (empty if the order matches the layer table)."""
    errors = []
    n = p.n_boundary_points
    for side, index in (("inboard", n // 2), ("outboard", 0)):
        radii = [poly.points[index, 0] for poly in build.boundaries]
        mids = 0.5 * (np.array(radii[:-1]) + np.array(radii[1:]))
        found = midplane_cells(build, mids)
        for layer, name in zip(p.layers, found):
            if layer.name != name:
                errors.append(f"{side}: expected {layer.name}, found {name}")
    return errors


def check_overlaps(build: Build, materials, workdir: Path,
                   particles: int = 2_000) -> tuple[bool, str]:
    """Run fixed-source transport with --geometry-debug.

    The source here is a debugging tool, not physics: 14.1 MeV neutrons born
    uniformly throughout the whole bounding cylinder (pdf ~ r makes it uniform
    per unit volume), so particle events land in every cell, including the
    coils and void. Returns (passed, tail of OpenMC's output).
    """
    settings = openmc.Settings()
    settings.run_mode = "fixed source"
    settings.particles = particles
    settings.batches = 5
    settings.source = openmc.IndependentSource(
        space=openmc.stats.CylindricalIndependent(
            r=openmc.stats.PowerLaw(0.0, build.r_max, 1),
            phi=openmc.stats.Uniform(0.0, 2 * np.pi),
            z=openmc.stats.Uniform(-build.z_max, build.z_max)),
        energy=openmc.stats.Discrete([14.1e6], [1.0]),
        angle=openmc.stats.Isotropic())
    workdir.mkdir(parents=True, exist_ok=True)
    _model(build, materials, settings).export_to_model_xml(workdir)
    result = subprocess.run(["openmc", "--geometry-debug"], cwd=workdir,
                            capture_output=True, text=True)
    output = result.stdout + result.stderr
    # OpenMC aborts with "Overlapping cells detected" on the first overlap.
    # Also fail on particles that get lost (a hole in the geometry) or hit
    # the event limit (stuck, e.g. bouncing between coincident surfaces).
    bad = ("overlapping cells detected", "was lost",
           "maximum number of events")
    passed = (result.returncode == 0
              and not any(b in output.lower() for b in bad))
    return passed, "\n".join(output.strip().splitlines()[-15:])


def stochastic_volumes(build: Build, materials, workdir: Path,
                       samples: int = 20_000_000) -> dict[str, tuple]:
    """OpenMC stochastic volume of every named cell except the outer void.
    Returns {name: (mean, std_dev)} in cm^3."""
    cells = [c for name, c in build.cells.items() if name != "void"]
    lower_left = (-build.r_max, -build.r_max, -build.z_max)
    upper_right = (build.r_max, build.r_max, build.z_max)
    settings = openmc.Settings()
    settings.volume_calculations = [
        openmc.VolumeCalculation(cells, samples, lower_left, upper_right)]
    workdir.mkdir(parents=True, exist_ok=True)
    model = _model(build, materials, settings)
    model.calculate_volumes(cwd=workdir, output=False, apply_volumes=False)
    result = openmc.VolumeCalculation.from_hdf5(workdir / "volume_1.h5")
    return {c.name: (result.volumes[c.id].n, result.volumes[c.id].s)
            for c in cells}


def run_geometry_checks(p: GeneromakParams, out: Path,
                        volume_samples: int, debug_particles: int) -> bool:
    """Run all geometry checks, print a report, return True if all pass."""
    configure_cross_sections()
    materials = make_materials(p)
    build = build_geometry(p, materials)
    out.mkdir(parents=True, exist_ok=True)
    ok = True

    plot_geometry(build, p, str(out / "geometry_rz.png"))
    print(f"[plot] wrote {out / 'geometry_rz.png'}")

    errors = check_layer_order(build, p)
    print(f"[layer order] {'PASS' if not errors else 'FAIL'}")
    for e in errors:
        print("   ", e)
    ok &= not errors

    passed, tail = check_overlaps(build, materials, out / "overlap_debug",
                                  debug_particles)
    print(f"[overlaps] {'PASS' if passed else 'FAIL'} "
          f"({debug_particles * 5} particles, --geometry-debug)")
    print("    " + tail.replace("\n", "\n    "))
    ok &= passed

    exact = analytic_volumes(build, p)
    stochastic = stochastic_volumes(build, materials, out / "volumes",
                                    volume_samples)
    print(f"[volumes] {volume_samples:.1e} samples; "
          "flag if |stochastic - Pappus| > 3 sigma")
    print(f"    {'cell':18s}{'Pappus [cm3]':>14s}{'stochastic':>14s}"
          f"{'rel.err':>9s}{'z':>7s}")
    for name, v_exact in exact.items():
        mean, sigma = stochastic[name]
        z = (mean - v_exact) / sigma if sigma > 0 else float("inf")
        flag = "" if abs(z) <= 3 else "  <-- check"
        ok &= abs(z) <= 3
        print(f"    {name:18s}{v_exact:14.4e}{mean:14.4e}"
              f"{sigma / mean:9.2%}{z:7.2f}{flag}")
    return ok


# ---------------------------------------------------------------------------
# Source checks
# ---------------------------------------------------------------------------

def sample_source_sites(build: Build, materials, plasma: PlasmaSource,
                        n: int, workdir: Path, seed: int = 1):
    """Draw n source neutrons with OpenMC's own sampler (openmc.lib), i.e.
    exactly the code path a transport run uses. Returns positions (n, 3) [cm],
    directions (n, 3) and energies (n,) [eV]."""
    settings = openmc.Settings()
    settings.run_mode = "fixed source"
    settings.particles = n
    settings.batches = 1
    settings.source = plasma.source
    workdir.mkdir(parents=True, exist_ok=True)
    _model(build, materials, settings).export_to_model_xml(workdir)
    with contextlib.chdir(workdir):  # openmc.lib reads model.xml from cwd
        openmc.lib.init(output=False)
        sites = openmc.lib.sample_external_source(n, prn_seed=seed)
        openmc.lib.finalize()
    positions = np.array([s.r for s in sites])
    directions = np.array([s.u for s in sites])
    energies = np.array([s.E for s in sites])
    return positions, directions, energies


def rejection_sample(p: GeneromakParams, n: int, rng: np.random.Generator):
    """Independent reference sampler (pure Python, no OpenMC mesh).

    Propose points uniformly per unit volume in the box around the plasma
    (R with pdf ~ R, Z uniform) and accept each with probability s / s_max,
    where s is source.emission_density. Accepted points follow s exactly.
    Returns arrays (R, Z) of length n.
    """
    # Peak emission, found on a fine 1D rho grid (it is on axis unless T0
    # exceeds the ~65 keV peak of <sigma v>).
    rho = np.linspace(0.0, 1.0, 2001)
    s_max = ((1 - rho**2) ** (2 * p.alpha_n)
             * sigma_v_dt(temperature_keV(p, rho))).max()
    r1, r2 = p.R0 - p.a, p.R0 + p.a
    h = p.kappa * p.a
    R_acc, Z_acc = [], []
    while sum(len(r) for r in R_acc) < n:
        m = 4 * n
        R = np.sqrt(rng.uniform(r1**2, r2**2, m))   # pdf ~ R
        Z = rng.uniform(-h, h, m)
        keep = rng.uniform(0.0, s_max, m) < emission_density(p, R, Z)
        R_acc.append(R[keep])
        Z_acc.append(Z[keep])
    return np.concatenate(R_acc)[:n], np.concatenate(Z_acc)[:n]


def run_source_checks(p: GeneromakParams, out: Path, n: int) -> bool:
    """Sample the source, compare against expectations, print a report and
    save a figure. Returns True if all checks pass."""
    configure_cross_sections()
    materials = make_materials(p)
    build = build_geometry(p, materials)
    plasma = build_source(p)
    out.mkdir(parents=True, exist_ok=True)
    ok = True

    nr, nz = plasma.density.shape
    print(f"[source] mesh {nr} x {nz} (R x Z); T0 = {p.T0_keV:.1f} keV; "
          f"input <T> = {p.Ti_keV:.2f} keV, exact volume average on mesh = "
          f"{plasma.volume_avg_T_keV:.2f} keV; burn-weighted T (Muir kT) = "
          f"{plasma.burn_T_keV:.2f} keV")

    pos, u, E = sample_source_sites(build, materials, plasma, n,
                                    out / "sampling")
    R = np.hypot(pos[:, 0], pos[:, 1])
    Z = pos[:, 2]
    rho = rho_of_rz(p, R, Z)

    # Energy: Gaussian with mean e0 and the Muir sigma.
    sigma = np.sqrt(2 * E0_NEUTRON_EV * plasma.burn_T_keV * 1e3 / M_RAT_DT)
    z_mean = (E.mean() - E0_NEUTRON_EV) / (sigma / np.sqrt(n))
    width_ratio = E.std() / sigma
    passed = abs(z_mean) < 4 and abs(width_ratio - 1) < 0.02
    ok &= passed
    print(f"[energy] {'PASS' if passed else 'FAIL'}: mean "
          f"{E.mean() / 1e6:.4f} MeV (expected {E0_NEUTRON_EV / 1e6:.4f}, "
          f"{z_mean:+.1f} sigma); std {E.std() / 1e3:.1f} keV vs Muir "
          f"{sigma / 1e3:.1f} keV; FWHM {2.3548 * E.std() / 1e3:.0f} keV")

    # Space: compare with the independent rejection sampler.
    R_ref, Z_ref = rejection_sample(p, n, np.random.default_rng(2))
    rho_ref = rho_of_rz(p, R_ref, Z_ref)
    print(f"[space] fraction born outside the plasma (rho >= 1): "
          f"{np.mean(rho >= 1.0):.2e} (possible only in mesh elements that "
          "straddle the edge, where emission is ~0)")
    for name, a, b in (("R", R, R_ref), ("Z", Z, Z_ref),
                       ("rho", rho, rho_ref)):
        stat = ks_2samp(a, b)
        passed = stat.pvalue > 1e-3
        ok &= passed
        print(f"[space] {name:3s} OpenMC vs rejection sampler: "
              f"{'PASS' if passed else 'FAIL'} (KS D = {stat.statistic:.4f},"
              f" p = {stat.pvalue:.3f}); means {a.mean():8.2f} vs "
              f"{b.mean():8.2f}")

    # Angle: isotropic -> each direction cosine has mean 0 (sd 1/sqrt(3n))
    # and <u_z^2> = 1/3 (sd sqrt(4/45)/sqrt(n)).
    z_dir = np.abs(u.mean(axis=0)) / np.sqrt(1 / (3 * n))
    z_uz2 = abs((u[:, 2] ** 2).mean() - 1 / 3) / np.sqrt(4 / 45 / n)
    passed = bool(np.all(z_dir < 4) and z_uz2 < 4)
    ok &= passed
    print(f"[angle] {'PASS' if passed else 'FAIL'}: mean u = "
          f"{np.round(u.mean(axis=0), 4)}, <u_z^2> = "
          f"{(u[:, 2] ** 2).mean():.4f} (isotropic: 0, 1/3)")

    path = out / "source_check.png"
    plot_source_check(p, plasma, R, Z, rho, E, R_ref, Z_ref, rho_ref,
                      str(path))
    print(f"[plot] wrote {path}")
    return ok


# ---------------------------------------------------------------------------
# Convergence of the first-wall flux tally
# ---------------------------------------------------------------------------

def run_convergence(p: GeneromakParams, out: Path, particles: list[int],
                    batches: int) -> bool:
    """Run the model at each particles-per-batch value and print a table of
    relative errors. Returns True if the largest run is acceptable."""
    configure_cross_sections()
    gm = build_model(p, particles[0], batches)
    print(f"{batches} batches each; R = relative error; "
          "FOM = 1 / (R_total^2 T)")
    print(f"{'neutrons':>10s}{'R_total':>9s}{'R_14MeV':>9s}{'R_worst95':>10s}"
          f"{'R_tot*sqrtN':>12s}{'time[s]':>9s}{'FOM':>9s}  acceptable")
    for n in particles:
        gm.model.settings.particles = n
        start = time.time()
        statepoint = gm.model.run(cwd=out / f"n{n * batches}", output=False)
        elapsed = time.time() - start
        with openmc.StatePoint(statepoint) as sp:
            spec = tallies.first_wall_spectrum(sp, p,
                                               gm.volumes["first_wall"])
        errs = tallies.error_summary(spec, E0_NEUTRON_EV)
        total = n * batches
        print(f"{total:10,d}{errs.total_rel_err:9.2%}{errs.peak_rel_err:9.2%}"
              f"{errs.worst_main_rel_err:10.1%}"
              f"{errs.total_rel_err * np.sqrt(total):12.2f}{elapsed:9.0f}"
              f"{1 / (errs.total_rel_err**2 * elapsed):9.0f}  "
              f"{'yes' if errs.acceptable else 'no'}")
    return errs.acceptable


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("check", choices=["geometry", "source",
                                          "convergence"])
    parser.add_argument("--out", type=Path,
                        help="output folder (default outputs/<check>)")
    parser.add_argument("--volume-samples", type=int, default=20_000_000)
    parser.add_argument("--debug-particles", type=int, default=2_000)
    parser.add_argument("--particles", default="1000,5000,25000",
                        help="comma-separated particles per batch "
                             "(convergence check)")
    parser.add_argument("--batches", type=int, default=20)
    parser.add_argument("--samples", type=int, default=100_000,
                        help="source neutrons to sample (source check)")
    args = parser.parse_args()
    out = args.out or Path("outputs") / args.check
    p = GeneromakParams()
    if args.check == "geometry":
        ok = run_geometry_checks(p, out, args.volume_samples,
                                 args.debug_particles)
    elif args.check == "source":
        ok = run_source_checks(p, out, args.samples)
    else:
        ok = run_convergence(p, out,
                             [int(n) for n in args.particles.split(",")],
                             args.batches)
    print(f"ALL {args.check.upper()} CHECKS PASSED" if ok
          else "SOME CHECKS FAILED")
    raise SystemExit(0 if ok else 1)


if __name__ == "__main__":
    main()
