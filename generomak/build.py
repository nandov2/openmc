"""Assemble the complete openmc.Model from GeneromakParams.

    params -> materials -> geometry -> source -> settings + tallies -> Model

Nuclear data must already be configured (materials.configure_cross_sections).
"""

from dataclasses import dataclass

import openmc

from .geometry import Build, analytic_volumes, build_geometry
from .materials import check_photon_data, make_materials
from .params import GeneromakParams
from .source import PlasmaSource, build_source
from .tallies import DEFAULT_GROUPS, make_tallies


@dataclass
class GeneromakModel:
    model: openmc.Model
    build: Build
    plasma: PlasmaSource
    volumes: dict[str, float]  # exact (Pappus) cell volumes [cm^3]


def build_model(p: GeneromakParams, particles: int, batches: int,
                groups: str = DEFAULT_GROUPS, tbr: bool = False,
                heating: bool = False, seed: int = 1) -> GeneromakModel:
    """Build the fixed-source model.

    particles: neutrons per batch; batches: number of batches. OpenMC's
    uncertainties come from the spread between batch results, so use at
    least ~10 batches.
    heating: also turns on photon transport (needed for correct heating).
    """
    materials = make_materials(p)
    if heating:
        check_photon_data(materials)  # fail early instead of a segfault
    build = build_geometry(p, materials)
    plasma = build_source(p)

    settings = openmc.Settings()
    settings.run_mode = "fixed source"
    settings.particles = particles
    settings.batches = batches
    settings.source = plasma.source
    settings.photon_transport = heating
    settings.seed = seed
    settings.output = {"tallies": False}  # results are read from statepoint

    model = openmc.Model(geometry=build.geometry,
                         materials=openmc.Materials(materials.values()),
                         settings=settings,
                         tallies=make_tallies(build, groups, tbr, heating))
    return GeneromakModel(model, build, plasma, analytic_volumes(build, p))
