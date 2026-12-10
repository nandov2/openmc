"""Sanity checks for materials.py.

Needs nuclear data: set OPENMC_CROSS_SECTIONS to a cross_sections.xml
(FENDL-3.2 or ENDF/B-VIII.1). Tests are skipped if it is not set.
"""

import os

import openmc
import openmc.data
import pytest

from generomak.materials import (INCONEL718_WT, SS316L_WT,
                                 configure_cross_sections, flibe_density,
                                 make_materials, pbli_density)
from generomak.params import GeneromakParams, Layer

needs_data = pytest.mark.skipif(
    not os.environ.get("OPENMC_CROSS_SECTIONS"),
    reason="OPENMC_CROSS_SECTIONS not set")


@pytest.fixture(scope="module")
def library_nuclides():
    """Names of all neutron nuclides in the configured library."""
    path = configure_cross_sections()
    library = openmc.data.DataLibrary.from_xml(path)
    return {name for lib in library.libraries if lib["type"] == "neutron"
            for name in lib["materials"]}


def li6_atom_fraction(mat):
    """Li-6 / (Li-6 + Li-7) by atoms."""
    dens = mat.get_nuclide_atom_densities()
    return dens["Li6"] / (dens["Li6"] + dens["Li7"])


def test_no_data_configured_raises(monkeypatch):
    monkeypatch.delenv("OPENMC_CROSS_SECTIONS", raising=False)
    with pytest.raises(ValueError, match="OPENMC_CROSS_SECTIONS"):
        configure_cross_sections()


def test_cited_weight_fractions_sum_to_one():
    assert sum(INCONEL718_WT.values()) == pytest.approx(1.0, abs=1e-6)
    assert sum(SS316L_WT.values()) == pytest.approx(1.0, abs=1e-6)


@needs_data
def test_default_material_set(library_nuclides):
    mats = make_materials(GeneromakParams())
    assert set(mats) == {"tungsten", "inconel718", "flibe", "beryllium",
                         "tih2", "magnet"}


@needs_data
def test_every_nuclide_is_in_the_library(library_nuclides):
    for mat in make_materials(GeneromakParams()).values():
        missing = set(mat.get_nuclides()) - library_nuclides
        assert not missing, f"{mat.name}: {missing} not in library"


@needs_data
@pytest.mark.parametrize("pct", [7.589, 30.0, 90.0])
def test_li6_enrichment_flows_from_params(library_nuclides, pct):
    mats = make_materials(GeneromakParams(li6_enrichment_pct=pct))
    assert li6_atom_fraction(mats["flibe"]) == pytest.approx(pct / 100,
                                                             rel=1e-6)


@needs_data
def test_densities(library_nuclides):
    mats = make_materials(GeneromakParams())
    assert mats["flibe"].get_mass_density() == pytest.approx(
        flibe_density(900.0))
    assert flibe_density(900.0) == pytest.approx(1.973, abs=1e-3)
    assert mats["tungsten"].get_mass_density() == pytest.approx(19.3)
    # Smear: 0.50 * 8.00 (SS316L) + 0.30 * 8.96 (Cu) + 0.20 * void
    assert mats["magnet"].get_mass_density() == pytest.approx(6.688,
                                                              rel=1e-3)


@needs_data
def test_assignment_variants(library_nuclides):
    """Pb-17Li breeder and the 50/50 SS316/Cu TF used in deliverables/."""
    layers = (Layer("blanket", "pbli", 50.0, 80.0),
              Layer("tf_coil", "ss316l_cu", 45.0, 45.0))
    mats = make_materials(GeneromakParams(layers=layers,
                                          li6_enrichment_pct=60.0))
    assert pbli_density(773.0) == pytest.approx(9.600, abs=1e-3)
    assert mats["pbli"].get_mass_density() == pytest.approx(9.600, abs=1e-3)
    assert li6_atom_fraction(mats["pbli"]) == pytest.approx(0.60, rel=1e-6)
    dens = mats["pbli"].get_nuclide_atom_densities()
    li = dens["Li6"] + dens["Li7"]
    assert li / sum(dens.values()) == pytest.approx(0.17, rel=1e-6)
    assert mats["ss316l_cu"].get_mass_density() == pytest.approx(
        0.5 * 8.00 + 0.5 * 8.96, rel=1e-3)
    for mat in mats.values():
        assert not set(mat.get_nuclides()) - library_nuclides


@needs_data
def test_unknown_material_raises(library_nuclides):
    p = GeneromakParams(layers=(Layer("first_wall", "unobtainium", 1.0, 1.0),))
    with pytest.raises(ValueError, match="unobtainium"):
        make_materials(p)
