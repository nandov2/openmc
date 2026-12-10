"""Checks for tallies.py and build.py, including one tiny transport run.

The transport test needs nuclear data (OPENMC_CROSS_SECTIONS) and takes
about half a minute.
"""

import os

import numpy as np
import openmc
import pytest

from generomak import tallies
from generomak.build import build_model
from generomak.geometry import build_geometry
from generomak.materials import configure_cross_sections, make_materials
from generomak.params import GeneromakParams

needs_data = pytest.mark.skipif(
    not os.environ.get("OPENMC_CROSS_SECTIONS"),
    reason="OPENMC_CROSS_SECTIONS not set")


def test_required_tallies_only_by_default():
    gm = build_model(GeneromakParams(), particles=100, batches=2)
    names = [t.name for t in gm.model.tallies]
    assert names == [tallies.FW_SPECTRUM, tallies.FW_TOTAL]
    spectrum = gm.model.tallies[0]
    cell_ids = list(spectrum.find_filter(openmc.CellFilter).bins)
    assert cell_ids == [gm.build.cells["first_wall"].id]
    assert len(spectrum.find_filter(openmc.EnergyFilter).bins) == 175
    assert gm.model.settings.photon_transport is False


def test_optional_tallies():
    # make_tallies directly: build_model(heating=True) refuses FENDL-3.2
    # photon data (see materials.check_photon_data).
    p = GeneromakParams()
    build = build_geometry(p, make_materials(p))
    names = {t.name for t in tallies.make_tallies(build, tbr=True,
                                                  heating=True)}
    assert {tallies.TRITIUM, tallies.TRITIUM + tallies.TOTAL_SUFFIX,
            tallies.HEATING, tallies.HEATING + tallies.TOTAL_SUFFIX} <= names


def test_source_and_volume_come_from_params():
    p = GeneromakParams()
    gm = build_model(p, particles=100, batches=2)
    assert gm.model.settings.source[0] is gm.plasma.source
    assert gm.volumes["first_wall"] > 0


def test_error_summary_criteria():
    edges = np.array([1.0, 10.0, 100.0, 1e7, 2e7])
    flux = np.array([1.0, 1.0, 10.0, 88.0])
    spec = tallies.FluxSpectrum(edges, flux, 0.05 * flux, flux.sum(),
                                0.005 * flux.sum())
    errs = tallies.error_summary(spec, 14.08e6)
    assert errs.n_main == 2          # 88 + 10 = 98% >= 95%
    assert errs.peak_rel_err == pytest.approx(0.05)
    assert errs.acceptable


@needs_data
def test_tiny_run_normalization(tmp_path):
    configure_cross_sections()
    p = GeneromakParams()
    gm = build_model(p, particles=300, batches=3)
    statepoint = gm.model.run(cwd=tmp_path, output=False)
    with openmc.StatePoint(statepoint) as sp:
        spec = tallies.first_wall_spectrum(sp, p, gm.volumes["first_wall"])
        raw_total = sp.get_tally(name=tallies.FW_TOTAL).mean.ravel()[0]
    # Same histories, same estimator: the groups sum to the total.
    assert spec.flux.sum() == pytest.approx(spec.total, rel=1e-9)
    # phi = (tally / V) * S
    assert spec.total == pytest.approx(
        raw_total / gm.volumes["first_wall"] * p.neutron_rate)
    # Physics sanity: 14 MeV peak plus a moderated tail.
    assert tallies.spectrum_sanity(spec, 14.08e6).ok
