"""Command line: build the Generomak model, run OpenMC, report results.

    python -m generomak.run --particles 25000 --batches 20
    python -m generomak.run --particles 5000 --batches 20 --tbr --heating \
        --cross-sections ~/nuclear_data_fusion/endfb-viii.1/endfb-viii.1-hdf5/cross_sections.xml
    python -m generomak.run --postprocess --out outputs/run   # no transport

Nuclear data: --cross-sections PATH, else the OPENMC_CROSS_SECTIONS variable.
(--heating needs ENDF/B-VIII.1: see materials.check_photon_data.)

Output folder (default outputs/run):
  statepoint.*.h5, summary.h5   OpenMC results (per source neutron)
  first_wall_spectrum.csv       spectrum in n/cm^2/s, one row per group
  first_wall_spectrum.png       phi(E) and E*phi(E)

--postprocess re-reads an existing statepoint and redoes the report and
plots. It rebuilds the geometry from the current parameters to get the
first-wall volume, so do not change params.py between run and postprocess.
"""

import argparse
import time
from pathlib import Path

import openmc

from . import tallies
from .build import build_model
from .geometry import analytic_volumes, build_geometry
from .materials import configure_cross_sections, make_materials
from .params import GeneromakParams
from .plots import plot_spectra
from .source import E0_NEUTRON_EV


def report(sp: openmc.StatePoint, p: GeneromakParams, fw_volume: float,
           out: Path, library_label: str) -> None:
    """Print normalized results, statistics and sanity checks; save the
    spectrum as CSV and PNG."""
    n_hist = sp.n_particles * sp.n_batches
    print(f"S = P_fus / Q_DT = {p.neutron_rate:.4e} n/s;  first-wall volume "
          f"(Pappus) = {fw_volume:.4e} cm^3;  {n_hist:,} source neutrons")

    spec = tallies.first_wall_spectrum(sp, p, fw_volume)
    tallies.save_spectrum_csv(spec, out / "first_wall_spectrum.csv")
    plot_spectra({library_label: spec}, str(out / "first_wall_spectrum.png"),
                 f"First-wall neutron flux, P_fus = {p.P_fus_MW:.0f} MW, "
                 f"{n_hist:,} source neutrons")

    errs = tallies.error_summary(spec, E0_NEUTRON_EV)
    print(f"First-wall flux: {spec.total:.4e} +/- {spec.total_std_dev:.2e} "
          f"n/cm^2/s (rel. err {errs.total_rel_err:.2%})")
    print(f"  groups scored {errs.n_scored}/{errs.n_groups}; the "
          f"{errs.n_main} groups carrying {tallies.FLUX_FRACTION:.0%} of the "
          f"flux have worst rel. err {errs.worst_main_rel_err:.1%}; "
          f"14 MeV group rel. err {errs.peak_rel_err:.2%}")
    if errs.acceptable:
        print("  statistics ACCEPTABLE (total < "
              f"{tallies.TOTAL_REL_ERR_TARGET:.0%}, main groups < "
              f"{tallies.GROUP_REL_ERR_TARGET:.0%})")
    else:
        # Relative error falls as 1/sqrt(N): N_needed = N (err / target)^2
        worst = max(errs.worst_main_rel_err / tallies.GROUP_REL_ERR_TARGET,
                    errs.total_rel_err / tallies.TOTAL_REL_ERR_TARGET)
        print(f"  statistics NOT yet acceptable; about "
              f"{n_hist * worst**2:,.0f} source neutrons needed")

    sanity = tallies.spectrum_sanity(spec, E0_NEUTRON_EV)
    print(f"  sanity {'PASS' if sanity.ok else 'FAIL'}: E*phi(E) peak at "
          f"{sanity.peak_energy_ev / 1e6:.2f} MeV; {sanity.frac_above_10MeV:.0%}"
          f" of flux above 10 MeV, {sanity.frac_below_1MeV:.0%} below 1 MeV "
          "(moderated tail)")

    names = [t.name for t in sp.tallies.values()]
    if tallies.TRITIUM in names:
        tbr, tbr_sd = tallies.model_total(sp, tallies.TRITIUM)
        print(f"TBR = {tbr:.4f} +/- {tbr_sd:.4f}")
        for cell, (m, s) in tallies.per_cell(sp, tallies.TRITIUM).items():
            if m > 0:
                print(f"    {cell:18s} {m:.4f} +/- {s:.4f}  "
                      f"({m / tbr:.0%} of total)")
    if tallies.HEATING in names:
        to_w = tallies.ev_per_neutron_to_watts(p)
        heat, heat_sd = tallies.model_total(sp, tallies.HEATING)
        print(f"Total nuclear heating = {heat * to_w / 1e6:.1f} +/- "
              f"{heat_sd * to_w / 1e6:.1f} MW")
        for cell, (m, s) in tallies.per_cell(sp, tallies.HEATING).items():
            if m > 0:
                print(f"    {cell:18s} {m * to_w / 1e6:8.2f} +/- "
                      f"{s * to_w / 1e6:.2f} MW")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--particles", type=int, default=25_000,
                        help="source neutrons per batch")
    parser.add_argument("--batches", type=int, default=20)
    parser.add_argument("--groups", choices=tallies.GROUP_CHOICES,
                        default=tallies.DEFAULT_GROUPS)
    parser.add_argument("--tbr", action="store_true",
                        help="also tally tritium production (TBR)")
    parser.add_argument("--heating", action="store_true",
                        help="also tally heating (turns on photon transport)")
    parser.add_argument("--cross-sections", help="path to cross_sections.xml")
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--out", type=Path, default=Path("outputs/run"))
    parser.add_argument("--postprocess", action="store_true",
                        help="skip transport; re-read the statepoint in --out")
    args = parser.parse_args()

    library = configure_cross_sections(args.cross_sections)
    library_label = Path(library).parent.name  # e.g. fendl-3.2-hdf5
    print(f"Nuclear data: {library}")
    p = GeneromakParams()

    if args.postprocess:
        build = build_geometry(p, make_materials(p))
        fw_volume = analytic_volumes(build, p)["first_wall"]
        statepoint = sorted(args.out.glob("statepoint.*.h5"))[-1]
    else:
        gm = build_model(p, args.particles, args.batches, args.groups,
                         args.tbr, args.heating, args.seed)
        fw_volume = gm.volumes["first_wall"]
        args.out.mkdir(parents=True, exist_ok=True)
        start = time.time()
        statepoint = gm.model.run(cwd=args.out, output=False)
        elapsed = time.time() - start
        print(f"OpenMC run: {elapsed:.0f} s "
              f"({args.particles * args.batches / elapsed:,.0f} neutrons/s)")

    with openmc.StatePoint(statepoint) as sp:
        report(sp, p, fw_volume, args.out, library_label)


if __name__ == "__main__":
    main()
