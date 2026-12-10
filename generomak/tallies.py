"""Tally definitions and their normalization to physical units.

OpenMC reports every tally per source neutron. Physical values follow from
the D-T neutron rate S = P_fus / Q_DT (params.neutron_rate):

  flux:      OpenMC "flux" = track length summed over the cell [cm per
             source neutron]. Dividing by the cell volume V gives the
             volume-averaged scalar flux per source neutron [1/cm^2]; times S
             gives phi [n / cm^2 / s].
  tritium:   "H3-production" = tritons made per source neutron; summed over
             the model it is the tritium breeding ratio (TBR).
  heating:   "heating" = energy deposited [eV per source neutron]; times
             S and J/eV gives watts. Needs photon transport so gamma energy
             is deposited where the gammas stop, not where they were born.

Required tally: the first-wall neutron flux spectrum. TBR and heating are
optional (run.py flags).
"""

from dataclasses import dataclass

import numpy as np
import openmc

from .geometry import Build
from .params import JOULE_PER_MEV, GeneromakParams

# Energy groups for the flux spectrum. VITAMIN-J-175 is a standard fusion
# shielding structure (1e-5 eV - 19.64 MeV); CCFE-709 is much finer.
DEFAULT_GROUPS = "VITAMIN-J-175"
GROUP_CHOICES = ("VITAMIN-J-175", "CCFE-709")

FW_SPECTRUM = "first_wall_flux_spectrum"
FW_TOTAL = "first_wall_flux_total"
TRITIUM = "tritium_production"
HEATING = "heating"
TOTAL_SUFFIX = "_total"  # unfiltered twin of a per-cell tally


def make_tallies(build: Build, groups: str = DEFAULT_GROUPS,
                 tbr: bool = False, heating: bool = False) -> openmc.Tallies:
    """Tallies for one run.

    Always: the first-wall neutron flux spectrum, plus the same flux with no
    energy filter (so OpenMC computes the total's uncertainty directly; the
    group errors cannot simply be combined because groups are correlated).
    Optional: tritium production and heating in every material-filled cell.
    """
    fw = openmc.CellFilter([build.cells["first_wall"]])
    neutrons = openmc.ParticleFilter(["neutron"])

    spectrum = openmc.Tally(name=FW_SPECTRUM)
    spectrum.filters = [fw, neutrons,
                        openmc.EnergyFilter.from_group_structure(groups)]
    spectrum.scores = ["flux"]

    total = openmc.Tally(name=FW_TOTAL)
    total.filters = [fw, neutrons]
    total.scores = ["flux"]
    tallies = [spectrum, total]

    # Optional per-cell tallies, each with an unfiltered twin for the
    # model-wide total and its exact uncertainty (same reason as above).
    filled = [c for c in build.cells.values() if c.fill is not None]
    optional = []
    if tbr:
        optional.append((TRITIUM, "H3-production"))
    if heating:
        optional.append((HEATING, "heating"))  # neutron + photon deposition
    for name, score in optional:
        per_cell_tally = openmc.Tally(name=name)
        per_cell_tally.filters = [openmc.CellFilter(filled)]
        per_cell_tally.scores = [score]
        whole_model = openmc.Tally(name=name + TOTAL_SUFFIX)
        whole_model.scores = [score]
        tallies += [per_cell_tally, whole_model]
    return openmc.Tallies(tallies)


# ---------------------------------------------------------------------------
# Reading results back in physical units
# ---------------------------------------------------------------------------

@dataclass
class FluxSpectrum:
    """First-wall neutron flux spectrum, volume-averaged over the cell."""
    energy_edges: np.ndarray  # eV, length G + 1
    flux: np.ndarray          # n / cm^2 / s in each group, length G
    std_dev: np.ndarray       # 1-sigma of flux, length G
    total: float              # n / cm^2 / s, all energies
    total_std_dev: float

    @property
    def rel_err(self) -> np.ndarray:
        """Relative error per group (inf where the group scored nothing)."""
        safe = np.where(self.flux > 0, self.flux, 1.0)
        return np.where(self.flux > 0, self.std_dev / safe, np.inf)

    @property
    def per_unit_energy(self) -> np.ndarray:
        """phi(E) [n / cm^2 / s / eV]: group flux / group width dE."""
        return self.flux / np.diff(self.energy_edges)

    @property
    def per_unit_lethargy(self) -> np.ndarray:
        """E * phi(E) [n / cm^2 / s]: group flux / lethargy width
        du = ln(E_hi / E_lo). On a log-energy axis the area under this curve
        is proportional to flux, so peaks and tails compare fairly."""
        return self.flux / np.diff(np.log(self.energy_edges))


def save_spectrum_csv(spec: FluxSpectrum, path) -> None:
    """One row per group; the total is written in the header."""
    table = np.column_stack([spec.energy_edges[:-1], spec.energy_edges[1:],
                             spec.flux, spec.std_dev])
    np.savetxt(path, table, delimiter=",", fmt="%.6e",
               header=f"total_flux={spec.total:.6e},"
                      f"total_std_dev={spec.total_std_dev:.6e}\n"
                      "E_low_eV,E_high_eV,flux_n_per_cm2_s,"
                      "std_dev_n_per_cm2_s")


def load_spectrum_csv(path) -> FluxSpectrum:
    """Inverse of save_spectrum_csv."""
    with open(path) as f:
        header = dict(item.split("=") for item in
                      f.readline().lstrip("# ").strip().split(","))
    table = np.loadtxt(path, delimiter=",")
    edges = np.append(table[:, 0], table[-1, 1])
    return FluxSpectrum(edges, table[:, 2], table[:, 3],
                        float(header["total_flux"]),
                        float(header["total_std_dev"]))


@dataclass
class SpectrumSanity:
    """Physics sanity of a first-wall spectrum."""
    peak_energy_ev: float     # center of the highest E*phi(E) group > 1 MeV
    peak_near_birth: bool     # within 1 MeV of the birth energy (the birth
                              # spectrum is ~0.8 MeV wide, so neighbouring
                              # groups can hold the maximum)
    frac_above_10MeV: float    # mostly uncollided source neutrons
    frac_below_1MeV: float     # neutrons slowed down by scattering

    @property
    def ok(self) -> bool:
        """A first wall must see a 14 MeV peak plus a moderated tail
        (neutrons scattered back from the blanket)."""
        return self.peak_near_birth and self.frac_below_1MeV > 0.10


def spectrum_sanity(spec: FluxSpectrum, birth_energy_ev: float):
    lo, hi = spec.energy_edges[:-1], spec.energy_edges[1:]
    fast = lo >= 1e6
    i_peak = np.flatnonzero(fast)[np.argmax(spec.per_unit_lethargy[fast])]
    peak = float(np.sqrt(lo[i_peak] * hi[i_peak]))
    return SpectrumSanity(
        peak_energy_ev=peak,
        peak_near_birth=abs(peak - birth_energy_ev) < 1e6,
        frac_above_10MeV=float(spec.flux[lo >= 1e7].sum() / spec.flux.sum()),
        frac_below_1MeV=float(spec.flux[hi <= 1e6].sum() / spec.flux.sum()))


def first_wall_spectrum(sp: openmc.StatePoint, p: GeneromakParams,
                        fw_volume_cm3: float) -> FluxSpectrum:
    """phi = (OpenMC flux tally / V_fw) * S, for each group and the total."""
    factor = p.neutron_rate / fw_volume_cm3
    spectrum = sp.get_tally(name=FW_SPECTRUM)
    total = sp.get_tally(name=FW_TOTAL)
    bins = spectrum.find_filter(openmc.EnergyFilter).bins  # (G, 2) [lo, hi]
    edges = np.append(bins[:, 0], bins[-1, 1])
    return FluxSpectrum(edges,
                        spectrum.mean.ravel() * factor,
                        spectrum.std_dev.ravel() * factor,
                        float(total.mean.ravel()[0] * factor),
                        float(total.std_dev.ravel()[0] * factor))


def per_cell(sp: openmc.StatePoint, name: str) -> dict[str, tuple]:
    """{cell name: (mean, std_dev)} per source neutron for a per-cell tally."""
    tally = sp.get_tally(name=name)
    cells = sp.summary.geometry.get_all_cells()
    ids = tally.find_filter(openmc.CellFilter).bins
    return {cells[i].name: (m, s) for i, m, s in
            zip(ids, tally.mean.ravel(), tally.std_dev.ravel())}


def model_total(sp: openmc.StatePoint, name: str) -> tuple[float, float]:
    """(mean, std_dev) per source neutron of a tally's unfiltered twin."""
    tally = sp.get_tally(name=name + TOTAL_SUFFIX)
    return float(tally.mean.ravel()[0]), float(tally.std_dev.ravel()[0])


def ev_per_neutron_to_watts(p: GeneromakParams) -> float:
    """Conversion factor: eV per source neutron * S [n/s] * J/eV -> W."""
    return p.neutron_rate * JOULE_PER_MEV * 1e-6


# ---------------------------------------------------------------------------
# Statistical acceptance of the required tally
# ---------------------------------------------------------------------------

# Rule of thumb from MCNP practice (MCNP manual, tally fluctuation charts):
# a tally bin with relative error below 0.10 is generally reliable. We ask
# that of every group in the "main" part of the spectrum (the groups that
# together carry FLUX_FRACTION of the flux), and 1% for the total.
TOTAL_REL_ERR_TARGET = 0.01
GROUP_REL_ERR_TARGET = 0.10
FLUX_FRACTION = 0.95


@dataclass
class ErrorSummary:
    total_rel_err: float
    n_groups: int
    n_scored: int            # groups with a nonzero score
    n_main: int              # groups carrying FLUX_FRACTION of the flux
    worst_main_rel_err: float
    peak_rel_err: float      # group containing the 14 MeV birth energy

    @property
    def acceptable(self) -> bool:
        return (self.total_rel_err < TOTAL_REL_ERR_TARGET
                and self.worst_main_rel_err < GROUP_REL_ERR_TARGET)


def error_summary(spec: FluxSpectrum, peak_energy_ev: float) -> ErrorSummary:
    rel = spec.rel_err
    # Groups sorted by flux, largest first, until FLUX_FRACTION is covered.
    order = np.argsort(spec.flux)[::-1]
    cumulative = np.cumsum(spec.flux[order]) / spec.flux.sum()
    main = order[: np.searchsorted(cumulative, FLUX_FRACTION) + 1]
    peak = np.searchsorted(spec.energy_edges, peak_energy_ev) - 1
    return ErrorSummary(total_rel_err=spec.total_std_dev / spec.total,
                        n_groups=len(spec.flux),
                        n_scored=int(np.count_nonzero(spec.flux)),
                        n_main=len(main),
                        worst_main_rel_err=float(rel[main].max()),
                        peak_rel_err=float(rel[peak]))
