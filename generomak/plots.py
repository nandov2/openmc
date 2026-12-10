"""Figures for the Generomak model.

Geometry plots use OpenMC's own plotter (`Universe.plot`), which runs the
`openmc` executable in plot mode, so what you see is what the transport code
sees: every pixel is colored by the material OpenMC finds at that point.

Compare saved spectra (e.g. two nuclear data libraries) from the command line:
    python -m generomak.plots \
        FENDL-3.2=outputs/run_fendl/first_wall_spectrum.csv \
        ENDF/B-VIII.1=outputs/run_endf/first_wall_spectrum.csv --out cmp.png
"""

import argparse

import matplotlib

matplotlib.use("Agg")  # write files; no display needed (WSL)
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import to_rgb

from .geometry import Build, miller_rz
from .params import GeneromakParams
from .source import (E0_NEUTRON_EV, M_RAT_DT, PlasmaSource, sigma_v_dt,
                     temperature_keV)
from .tallies import FluxSpectrum, load_spectrum_csv

# Series colors for comparisons (same categorical order as materials).
OPENMC_COLOR = "#2a78d6"     # blue: what OpenMC sampled
REFERENCE_COLOR = "#eb6834"  # orange: independent reference / expectation
THIRD_COLOR = "#1baf7a"      # aqua

# One fixed color per material key (colorblind-validated categorical order).
# Void cells are left white.
MATERIAL_COLORS = {
    "inconel718": "#2a78d6",  # blue
    "flibe": "#eb6834",       # orange
    "beryllium": "#1baf7a",   # aqua
    "tih2": "#eda100",        # yellow
    "magnet": "#e87ba4",      # pink
    "tungsten": "#008300",    # green
    "ss316l": "#6250d6",      # violet
    "copper": "#e34948",      # red
    "pbli": "#7a5a3a",        # brown
    "ss316l_cu": "#9b6fd1",   # light violet
}


def _rgb255(hex_color: str) -> tuple[int, int, int]:
    return tuple(round(255 * c) for c in to_rgb(hex_color))


def plot_geometry(build: Build, p: GeneromakParams, path: str) -> None:
    """Save an RZ cross-section colored by material, with cell outlines.

    Three panels: the full machine (R >= 0), and zooms on the inboard and
    outboard midplane where the thin first-wall/vacuum-vessel layers are
    otherwise invisible.
    """
    universe = build.geometry.root_universe
    # OpenMC wants (R, G, B) in 0-255, not hex strings.
    colors = {mat: _rgb255(MATERIAL_COLORS[mat.name])
              for mat in build.geometry.get_all_materials().values()}

    # Zoom windows: 20 cm wide, centered on the first wall at each midplane.
    fw_index = 1 + [layer.name for layer in p.layers].index("first_wall")
    fw = build.boundaries[fw_index].points
    n = p.n_boundary_points
    r_fw_out, r_fw_in = fw[0, 0], fw[n // 2, 0]

    views = [
        ("Full machine (RZ)", (build.r_max / 2, 0.0, 0.0),
         (build.r_max, 2 * build.z_max), 600),
        ("Inboard midplane", (r_fw_in - 5.0, 0.0, 0.0), (20.0, 20.0), 400),
        ("Outboard midplane", (r_fw_out + 5.0, 0.0, 0.0), (20.0, 20.0), 400),
    ]
    fig, axes = plt.subplots(1, 3, figsize=(16, 7),
                             gridspec_kw={"width_ratios": [0.8, 1, 1]})
    for ax, (title, origin, width, pixels) in zip(axes, views):
        universe.plot(origin=origin, width=width, basis="xz",
                      pixels=pixels * pixels, color_by="material",
                      colors=colors, outline=True, axes=ax,
                      legend=(ax is axes[0]),
                      legend_kwargs={"loc": "upper center", "ncol": 3,
                                     "bbox_to_anchor": (0.5, -0.1),
                                     "fontsize": 9})
        ax.set_title(title)
        ax.set_xlabel("R [cm]")
        ax.set_ylabel("Z [cm]")
    fig.suptitle(f"Generomak geometry: R0={p.R0:.0f} cm, a={p.a:.1f} cm, "
                 f"kappa={p.kappa}, delta={p.delta}")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def plot_source_check(p: GeneromakParams, plasma: PlasmaSource,
                      R, Z, rho, E, R_ref, Z_ref, rho_ref, path: str) -> None:
    """Six panels comparing OpenMC's sampled source with expectations:
    birth map, model profiles, rho / R / Z distributions (OpenMC vs the
    independent rejection sampler), and the energy spectrum (vs Muir)."""
    fig, axes = plt.subplots(2, 3, figsize=(16, 9))

    # (a) Where neutrons are born, with the plasma boundary.
    ax = axes[0, 0]
    counts, r_edges, z_edges = np.histogram2d(R, Z, bins=(60, 100))
    counts = np.ma.masked_equal(counts, 0)  # leave empty bins white
    mesh = ax.pcolormesh(r_edges, z_edges, counts.T, cmap="Blues")
    fig.colorbar(mesh, ax=ax, label="samples per bin")
    r_b, z_b = miller_rz(p, 1.0, np.linspace(0, 2 * np.pi, 400))
    ax.plot(r_b, z_b, color="black", lw=1, label="plasma boundary")
    ax.set_aspect("equal")
    ax.set(title="Birth positions (OpenMC)", xlabel="R [cm]", ylabel="Z [cm]")
    ax.legend(loc="upper right", fontsize=8)

    # (b) The model profiles that define the source.
    ax = axes[0, 1]
    x = np.linspace(0, 1, 400)
    n_rel = (1 - x**2) ** p.alpha_n
    T = temperature_keV(p, x)
    s_rel = n_rel**2 * sigma_v_dt(T)
    ax.plot(x, n_rel, color=OPENMC_COLOR, lw=2, label="n / n0")
    ax.plot(x, T / p.T0_keV, color=REFERENCE_COLOR, lw=2, label="T / T0")
    ax.plot(x, s_rel / s_rel.max(), color=THIRD_COLOR, lw=2,
            label="emission n²<σv> (norm.)")
    ax.set(title=f"Profiles: T0 = {p.T0_keV:.0f} keV, alpha_n = {p.alpha_n},"
                 f" alpha_T = {p.alpha_T}", xlabel="rho", ylabel="relative")
    ax.legend(fontsize=8)

    # (c)-(e) Marginal distributions, OpenMC vs rejection sampler.
    for ax, name, a, b in ((axes[0, 2], "rho", rho, rho_ref),
                           (axes[1, 0], "R [cm]", R, R_ref),
                           (axes[1, 1], "Z [cm]", Z, Z_ref)):
        bins = np.linspace(min(a.min(), b.min()), max(a.max(), b.max()), 60)
        ax.hist(b, bins=bins, density=True, histtype="stepfilled",
                color=REFERENCE_COLOR, alpha=0.35,
                label="rejection sampler (reference)")
        ax.hist(a, bins=bins, density=True, histtype="step", lw=2,
                color=OPENMC_COLOR, label="OpenMC mesh source")
        ax.set(title=f"Distribution of {name.split()[0]}", xlabel=name,
               ylabel="probability density")
        ax.legend(fontsize=8)

    # (f) Energy spectrum vs the Muir Gaussian.
    ax = axes[1, 2]
    sigma = np.sqrt(2 * E0_NEUTRON_EV * plasma.burn_T_keV * 1e3 / M_RAT_DT)
    E_MeV = E / 1e6
    ax.hist(E_MeV, bins=60, density=True, histtype="step", lw=2,
            color=OPENMC_COLOR, label="OpenMC samples")
    e = np.linspace(E_MeV.min(), E_MeV.max(), 300)
    s_MeV = sigma / 1e6
    ax.plot(e, np.exp(-0.5 * ((e - E0_NEUTRON_EV / 1e6) / s_MeV) ** 2)
            / (s_MeV * np.sqrt(2 * np.pi)), color=REFERENCE_COLOR, lw=2,
            label=f"Muir, kT = {plasma.burn_T_keV:.1f} keV")
    ax.set(title="Birth energy", xlabel="E [MeV]",
           ylabel="probability density [1/MeV]")
    ax.legend(fontsize=8)

    fig.suptitle(f"Source check: {len(R):,} neutrons sampled by OpenMC")
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


def plot_spectra(spectra: dict[str, FluxSpectrum], path: str,
                 title: str) -> None:
    """First-wall neutron spectrum: phi(E) and E*phi(E), one line per run.

    Left: phi(E) per unit energy (spans many decades).
    Right: E*phi(E), flux per unit lethargy: removes the 1/E slope of a
    slowing-down spectrum, so the 14 MeV peak and the moderated tail sit on
    a comparable scale. Both log-log; x starts at the lowest group with any
    score. Shaded bands are +/- 1 sigma.
    """
    colors = (OPENMC_COLOR, REFERENCE_COLOR, THIRD_COLOR)
    fig, axes = plt.subplots(1, 2, figsize=(14, 5.5))
    scored = [s.energy_edges[:-1][s.flux > 0] for s in spectra.values()]
    e_min = min(e.min() for e in scored) / 1e6
    for ax, attr, ylabel in (
            (axes[0], "per_unit_energy", "phi(E)  [n / cm² / s / eV]"),
            (axes[1], "per_unit_lethargy", "E·phi(E)  [n / cm² / s]")):
        y_positive = [getattr(s, attr)[s.flux > 0] for s in spectra.values()]
        ax.set_ylim(0.5 * min(y.min() for y in y_positive),
                    2.0 * max(y.max() for y in y_positive))
        for (label, spec), color in zip(spectra.items(), colors):
            y = getattr(spec, attr)
            dy = y * np.where(spec.flux > 0, spec.rel_err, 0.0)
            edges = spec.energy_edges / 1e6
            ax.stairs(y, edges, color=color, lw=1.5,
                      label=f"{label}: total {spec.total:.3e} n/cm²/s")
            ax.stairs(y + dy, edges, baseline=y - dy, fill=True,
                      color=color, alpha=0.25)
        ax.axvline(E0_NEUTRON_EV / 1e6, color="0.4", ls="--", lw=1)
        ax.annotate("14.08 MeV birth", (E0_NEUTRON_EV / 1e6, 0.97),
                    xycoords=("data", "axes fraction"), ha="right",
                    va="top", fontsize=8, color="0.3", rotation=90)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(e_min, 2e1)
        ax.set_xlabel("Neutron energy E [MeV]")
        ax.set_ylabel(ylabel)
        ax.grid(True, which="major", alpha=0.3)
    axes[0].set_title("Flux per unit energy")
    axes[1].set_title("Flux per unit lethargy")
    axes[1].legend(loc="upper left", fontsize=8)
    fig.suptitle(title)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description="Overlay saved spectra")
    parser.add_argument("spectra", nargs="+", help="LABEL=path/to/csv")
    parser.add_argument("--out", default="outputs/spectrum_comparison.png")
    parser.add_argument("--title", default="First-wall neutron flux spectrum")
    args = parser.parse_args()
    spectra = {}
    for item in args.spectra:
        label, path = item.split("=", 1)
        spectra[label] = load_spectrum_csv(path)
    plot_spectra(spectra, args.out, args.title)
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
