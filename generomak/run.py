"""Command line: build the Generomak model, run OpenMC, report results.

    python -m generomak.run --particles 100000 --batches 20
    python -m generomak.run --particles 100000 --batches 20 --tbr --heating

Nuclear data: --cross-sections PATH, else the OPENMC_CROSS_SECTIONS variable.
Output folder (default outputs/run): OpenMC files (statepoint, summary) and
first_wall_spectrum.csv with the normalized spectrum.
"""

import argparse
import time
from pathlib import Path

import numpy as np
import openmc

from . import tallies
from .build import GeneromakModel, build_model
from .materials import configure_cross_sections
from .params import GeneromakParams
from .source import E0_NEUTRON_EV


def save_spectrum_csv(spec: tallies.FluxSpectrum, path: Path) -> None:
    """Group-wise first-wall flux in physical units, one row per group."""
    table = np.column_stack([spec.energy_edges[:-1], spec.energy_edges[1:],
                             spec.flux, spec.std_dev])
    np.savetxt(path, table, delimiter=",", fmt="%.6e",
               header="E_low_eV,E_high_eV,flux_n_per_cm2_s,std_dev_n_per_cm2_s")


def report(sp: openmc.StatePoint, gm: GeneromakModel, p: GeneromakParams,
           out: Path) -> tallies.ErrorSummary:
    """Print normalized results and statistics; save the spectrum CSV."""
    fw_volume = gm.volumes["first_wall"]
    n_hist = sp.n_particles * sp.n_batches
    print(f"S = P_fus / Q_DT = {p.neutron_rate:.4e} n/s;  first-wall volume "
          f"(Pappus) = {fw_volume:.4e} cm^3;  {n_hist:,} source neutrons")

    spec = tallies.first_wall_spectrum(sp, p, fw_volume)
    save_spectrum_csv(spec, out / "first_wall_spectrum.csv")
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

    names = [t.name for t in sp.tallies.values()]
    if tallies.TRITIUM in names:
        tbr, tbr_sd = tallies.model_total(sp, tallies.TRITIUM)
        print(f"TBR = {tbr:.4f} +/- {tbr_sd:.4f}")
        for cell, (m, s) in tallies.per_cell(sp, tallies.TRITIUM).items():
            if m > 0:
                print(f"    {cell:18s} {m:.4f} +/- {s:.4f}")
    if tallies.HEATING in names:
        to_w = tallies.ev_per_neutron_to_watts(p)
        heat, heat_sd = tallies.model_total(sp, tallies.HEATING)
        print(f"Total nuclear heating = {heat * to_w / 1e6:.1f} +/- "
              f"{heat_sd * to_w / 1e6:.1f} MW")
        for cell, (m, s) in tallies.per_cell(sp, tallies.HEATING).items():
            print(f"    {cell:18s} {m * to_w / 1e6:8.2f} +/- "
                  f"{s * to_w / 1e6:.2f} MW")
    return errs


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--particles", type=int, default=100_000,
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
    args = parser.parse_args()

    library = configure_cross_sections(args.cross_sections)
    print(f"Nuclear data: {library}")
    p = GeneromakParams()
    gm = build_model(p, args.particles, args.batches, args.groups,
                     args.tbr, args.heating, args.seed)

    args.out.mkdir(parents=True, exist_ok=True)
    start = time.time()
    statepoint = gm.model.run(cwd=args.out, output=False)
    elapsed = time.time() - start
    print(f"OpenMC run: {elapsed:.0f} s "
          f"({args.particles * args.batches / elapsed:,.0f} neutrons/s)")
    with openmc.StatePoint(statepoint) as sp:
        report(sp, gm, p, args.out)


if __name__ == "__main__":
    main()
