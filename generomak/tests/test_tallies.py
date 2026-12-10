"""Postprocessing checks for tallies.py on small synthetic spectra."""

import numpy as np
import pytest

from generomak.tallies import (FluxSpectrum, load_spectrum_csv,
                               save_spectrum_csv, spectrum_sanity)


def make_spectrum(flux):
    """Four groups: thermal, epithermal, fast, 14 MeV."""
    edges = np.array([1e-2, 1e3, 1e6, 1.38e7, 1.42e7])
    flux = np.asarray(flux, float)
    return FluxSpectrum(edges, flux, 0.01 * flux, flux.sum(),
                        0.01 * flux.sum())


def test_per_unit_energy_and_lethargy():
    spec = make_spectrum([1.0, 2.0, 3.0, 4.0])
    widths = np.diff(spec.energy_edges)
    du = np.log(spec.energy_edges[1:] / spec.energy_edges[:-1])
    assert spec.per_unit_energy == pytest.approx(spec.flux / widths)
    assert spec.per_unit_lethargy == pytest.approx(spec.flux / du)
    # Integrating either form over its variable gives back the total flux.
    assert (spec.per_unit_energy * widths).sum() == pytest.approx(10.0)
    assert (spec.per_unit_lethargy * du).sum() == pytest.approx(10.0)


def test_csv_round_trip(tmp_path):
    spec = make_spectrum([1.0, 2.0, 3.0, 4.0])
    save_spectrum_csv(spec, tmp_path / "s.csv")
    back = load_spectrum_csv(tmp_path / "s.csv")
    assert back.energy_edges == pytest.approx(spec.energy_edges)
    assert back.flux == pytest.approx(spec.flux)
    assert back.std_dev == pytest.approx(spec.std_dev)
    assert back.total == pytest.approx(spec.total)
    assert back.total_std_dev == pytest.approx(spec.total_std_dev)


def test_sanity_accepts_peak_plus_tail():
    sanity = spectrum_sanity(make_spectrum([2.0, 2.0, 2.0, 4.0]), 14.08e6)
    assert sanity.peak_near_birth
    assert sanity.frac_below_1MeV == pytest.approx(0.4)
    assert sanity.ok


def test_sanity_rejects_spectrum_without_tail():
    # Only uncollided 14 MeV neutrons: no moderated tail -> not a first wall.
    sanity = spectrum_sanity(make_spectrum([0.0, 0.0, 0.1, 10.0]), 14.08e6)
    assert sanity.peak_near_birth
    assert not sanity.ok
