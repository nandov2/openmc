"""Verification checks that run OpenMC itself.

    python -m generomak.checks geometry [--out DIR]

Geometry phase:
  1. RZ plot colored by material (plots.plot_geometry).
  2. Layer order along the midplane, found with OpenMC's point search.
  3. Overlap check: transport with `openmc --geometry-debug`, which tests at
     every particle event whether the point is claimed by more than one cell.
  4. Volumes: OpenMC stochastic volume calculation vs exact Pappus volumes.

Nuclear data comes from OPENMC_CROSS_SECTIONS (see materials.py).
"""

import argparse
import subprocess
from pathlib import Path

import numpy as np
import openmc

from .geometry import Build, analytic_volumes, build_geometry, midplane_cells
from .materials import configure_cross_sections, make_materials
from .params import GeneromakParams
from .plots import plot_geometry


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


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("check", choices=["geometry"])
    parser.add_argument("--out", type=Path, default=Path("outputs/geometry"))
    parser.add_argument("--volume-samples", type=int, default=20_000_000)
    parser.add_argument("--debug-particles", type=int, default=2_000)
    args = parser.parse_args()
    ok = run_geometry_checks(GeneromakParams(), args.out,
                             args.volume_samples, args.debug_particles)
    print("ALL GEOMETRY CHECKS PASSED" if ok else "SOME CHECKS FAILED")
    raise SystemExit(0 if ok else 1)


if __name__ == "__main__":
    main()
