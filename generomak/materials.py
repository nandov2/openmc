"""Material factory for the Generomak model.

Every composition is cited. Unless noted otherwise, compositions and densities
are from the PNNL "Compendium of Material Composition Data for Radiation
Transport Modeling", PNNL-15870 Rev. 1 (2011); the material number is given
next to each entry. Anything that is a modelling choice rather than a cited
value is marked ASSUMPTION.

No S(alpha,beta) thermal-scattering tables are attached (FENDL-3.2 ships none,
and hydrogen bound in TiH2 has no table in either library), so all nuclides
are treated as a free gas. ASSUMPTION: acceptable for a fast fusion spectrum.

Usage:
    configure_cross_sections()          # before building materials
    mats = make_materials(params)       # {"flibe": Material, ...}
"""

import os

import h5py
import openmc
import openmc.data

from .params import GeneromakParams

# ---------------------------------------------------------------------------
# Nuclear data
# ---------------------------------------------------------------------------

def configure_cross_sections(path: str | None = None) -> str:
    """Point OpenMC at a cross_sections.xml and return the path used.

    Priority: the explicit `path` argument, then the OPENMC_CROSS_SECTIONS
    environment variable. Nothing is hard-coded. This must run before materials
    are built, because `Material.add_element` checks the library to decide
    which natural isotopes it can expand an element into.
    """
    path = path or os.environ.get("OPENMC_CROSS_SECTIONS")
    if not path:
        raise ValueError(
            "No nuclear data configured: pass a cross_sections.xml path or "
            "set the OPENMC_CROSS_SECTIONS environment variable "
            "(FENDL-3.2 or ENDF/B-VIII.1).")
    openmc.config["cross_sections"] = path  # raises if the file is missing
    return path


def check_photon_data(materials: dict[str, openmc.Material]) -> None:
    """Raise ValueError if photon transport would crash on this library.

    OpenMC 0.15.3-dev segfaults in Compton scattering (physics.cpp,
    sample_photon_reaction: subshell_map_ is indexed without checking it
    exists) when a photon file has no atomic-relaxation data. FENDL-3.2's
    photon files lack it (no subshell binding energies); ENDF/B-VIII.1's
    have it. Call this before any run with photon transport.
    """
    library = openmc.data.DataLibrary.from_xml(openmc.config["cross_sections"])
    photon_files = {name: lib["path"] for lib in library.libraries
                    if lib["type"] == "photon" for name in lib["materials"]}
    elements = {openmc.data.zam(n)[0] for m in materials.values()
                for n in m.get_nuclides()}
    for z in sorted(elements):
        symbol = openmc.data.ATOMIC_SYMBOL[z]
        with h5py.File(photon_files[symbol]) as f:
            shells = f[symbol]["subshells"]
            first = shells[shells.attrs["designators"][0].decode()]
            if "binding_energy" not in first.attrs:
                raise ValueError(
                    f"photon data for {symbol} has no atomic relaxation data;"
                    " this OpenMC build crashes in Compton scattering with "
                    "such data (FENDL-3.2). Use ENDF/B-VIII.1 for --heating.")


# ---------------------------------------------------------------------------
# Cited compositions (element: weight fraction)
# ---------------------------------------------------------------------------

# PNNL-15870 #156, Inconel-718, density 8.19 g/cm3 (from MatWeb).
INCONEL718_WT = {
    "B": 0.000050, "C": 0.000730, "Al": 0.005000, "Si": 0.003180,
    "P": 0.000140, "S": 0.000140, "Ti": 0.009000, "Cr": 0.190000,
    "Mn": 0.003180, "Fe": 0.170000, "Ni": 0.525000, "Co": 0.009100,
    "Cu": 0.002730, "Nb": 0.051250, "Mo": 0.030500,
}
INCONEL718_DENSITY = 8.19

# PNNL-15870 #301, Steel, Stainless 316L, density 8.00 g/cm3.
SS316L_WT = {
    "C": 0.000300, "Si": 0.010000, "P": 0.000450, "S": 0.000300,
    "Cr": 0.170000, "Mn": 0.020000, "Fe": 0.653950, "Ni": 0.120000,
    "Mo": 0.025000,
}
SS316L_DENSITY = 8.00


def _from_weight_fractions(name: str, fractions: dict, density: float):
    """Build a material from {element: weight fraction} and a density."""
    mat = openmc.Material(name=name)
    for element, fraction in fractions.items():
        mat.add_element(element, fraction, "wo")
    mat.set_density("g/cm3", density)
    return mat


# ---------------------------------------------------------------------------
# Individual materials. Each builder takes the parameter set so that
# parameter-dependent materials (FLiBe enrichment) share one signature.
# ---------------------------------------------------------------------------

def _tungsten(p: GeneromakParams) -> openmc.Material:
    """First-wall armor. PNNL-15870 #331: pure W, 19.3 g/cm3."""
    mat = openmc.Material(name="tungsten")
    mat.add_element("W", 1.0)
    mat.set_density("g/cm3", 19.3)
    return mat


def _beryllium(p: GeneromakParams) -> openmc.Material:
    """Neutron multiplier via Be-9(n,2n). PNNL-15870 #24: 1.848 g/cm3."""
    mat = openmc.Material(name="beryllium")
    mat.add_element("Be", 1.0)
    mat.set_density("g/cm3", 1.848)
    return mat


def _inconel718(p: GeneromakParams) -> openmc.Material:
    """Vacuum-vessel and tank structure (the ARC choice)."""
    return _from_weight_fractions("inconel718", INCONEL718_WT,
                                  INCONEL718_DENSITY)


def _ss316l(p: GeneromakParams) -> openmc.Material:
    """Magnet structural steel."""
    return _from_weight_fractions("ss316l", SS316L_WT, SS316L_DENSITY)


def _copper(p: GeneromakParams) -> openmc.Material:
    """Magnet stabilizer. PNNL-15870 #102: pure Cu, 8.96 g/cm3."""
    mat = openmc.Material(name="copper")
    mat.add_element("Cu", 1.0)
    mat.set_density("g/cm3", 8.96)
    return mat


def _tih2(p: GeneromakParams) -> openmc.Material:
    """Neutron shield. PNNL-15870 #327: TiH2, 3.75 g/cm3.
    ASSUMPTION: TiH2 as the shield material (hydrogen moderates, Ti absorbs);
    check against the ARC shield design."""
    mat = openmc.Material(name="tih2")
    mat.add_element("Ti", 1.0, "ao")
    mat.add_element("H", 2.0, "ao")
    mat.set_density("g/cm3", 3.75)
    return mat


# FLiBe density correlation rho = 2413 - 0.4884 T  [kg/m3, T in K]
# (Janz; recommended in Romatoski & Hu, Ann. Nucl. Energy 109 (2017) 635).
# ASSUMPTION: blanket salt at 900 K (ARC-like operating range).
FLIBE_TEMPERATURE_K = 900.0


def flibe_density(temperature_k: float) -> float:
    """FLiBe density in g/cm3 at the given temperature."""
    return (2413.0 - 0.4884 * temperature_k) / 1000.0


def _flibe(p: GeneromakParams) -> openmc.Material:
    """Tritium-breeding molten salt 2LiF-BeF2 = Li2BeF4 (atom ratio 2:1:4).
    Lithium is enriched in Li-6 to `p.li6_enrichment_pct` atom percent; the
    Li-6(n,t) reaction is the main tritium producer."""
    mat = openmc.Material(name="flibe")
    mat.add_element("Li", 2.0, "ao",
                    enrichment=p.li6_enrichment_pct,
                    enrichment_target="Li6",
                    enrichment_type="ao")
    mat.add_element("Be", 1.0, "ao")
    mat.add_element("F", 4.0, "ao")
    mat.set_density("g/cm3", flibe_density(FLIBE_TEMPERATURE_K))
    return mat


# Pb-17Li eutectic density rho = 10520.35 - 1.19051 T  [kg/m3, T in K]
# (Mas de les Valls et al., J. Nucl. Mater. 376 (2008) 353, recommended
# correlation). ASSUMPTION: liquid metal at 773 K (500 C), a typical
# blanket operating point (melting point ~508 K).
PBLI_TEMPERATURE_K = 773.0
PBLI_LI_ATOM_PCT = 17.0  # eutectic: Pb-17 at% Li


def pbli_density(temperature_k: float) -> float:
    """Pb-17Li density in g/cm3 at the given temperature."""
    return (10520.35 - 1.19051 * temperature_k) / 1000.0


def _pbli(p: GeneromakParams) -> openmc.Material:
    """Lead-lithium eutectic breeder, Pb-17Li (17 at% Li, 83 at% Pb).
    Pb multiplies neutrons via Pb(n,2n); lithium is enriched in Li-6 to
    `p.li6_enrichment_pct`, the same parameter as FLiBe."""
    mat = openmc.Material(name="pbli")
    mat.add_element("Pb", 100.0 - PBLI_LI_ATOM_PCT, "ao")
    mat.add_element("Li", PBLI_LI_ATOM_PCT, "ao",
                    enrichment=p.li6_enrichment_pct,
                    enrichment_target="Li6",
                    enrichment_type="ao")
    mat.set_density("g/cm3", pbli_density(PBLI_TEMPERATURE_K))
    return mat


# ASSUMPTION: superconducting-magnet winding packs (TF, CS, PF) are smeared
# into one homogeneous mixture by volume. The remaining 20% is cryogenic
# helium and insulation, modelled as void. REBCO tape layers are neglected.
MAGNET_VOLUME_FRACTIONS = {"ss316l": 0.50, "copper": 0.30}


def _magnet(p: GeneromakParams) -> openmc.Material:
    """Smeared magnet winding pack (OpenMC warns about the void fraction;
    that is intended)."""
    components = [_ss316l(p), _copper(p)]
    fractions = [MAGNET_VOLUME_FRACTIONS[m.name] for m in components]
    return openmc.Material.mix_materials(components, fractions, "vo",
                                         name="magnet")


def _ss316l_cu(p: GeneromakParams) -> openmc.Material:
    """TF variant for the assignment's heat-load comparison: 50% SS316L,
    50% Cu by volume, no void."""
    return openmc.Material.mix_materials([_ss316l(p), _copper(p)],
                                         [0.5, 0.5], "vo", name="ss316l_cu")


# Registry: material key (used in the layer table) -> builder.
# "void" is not here: void regions get fill=None in geometry.py.
_BUILDERS = {
    "tungsten": _tungsten,
    "beryllium": _beryllium,
    "inconel718": _inconel718,
    "ss316l": _ss316l,
    "copper": _copper,
    "tih2": _tih2,
    "flibe": _flibe,
    "pbli": _pbli,
    "magnet": _magnet,
    "ss316l_cu": _ss316l_cu,
}
VOID = "void"
MATERIAL_KEYS = frozenset(_BUILDERS) | {VOID}


def make_materials(p: GeneromakParams) -> dict[str, openmc.Material]:
    """Build every material the model uses, keyed by name.

    Included: the materials named in the layer table, plus "magnet" for the
    CS and PF coils. Only used materials are built, so OpenMC loads no
    unnecessary nuclear data. Raises ValueError for an unknown material key.
    """
    needed = {layer.material for layer in p.layers} | {"magnet"}
    unknown = needed - MATERIAL_KEYS
    if unknown:
        raise ValueError(f"unknown material(s) {sorted(unknown)}; "
                         f"choose from {sorted(MATERIAL_KEYS)}")
    return {key: _BUILDERS[key](p) for key in sorted(needed - {VOID})}
