"""Single source of truth for every Generomak input.

All lengths are in cm (OpenMC's native unit). Every other module reads its
numbers from a `GeneromakParams` instance, so changing one field here moves
everything downstream (geometry, source, normalization, volumes, plots).

Design:
  * `GeneromakParams` is a frozen dataclass: inputs cannot be mutated after
    construction, so a model can never silently disagree with its parameters.
    Use `dataclasses.replace(p, kappa=1.7)` to make a variant.
  * Quantities derived from inputs (minor radius, central-solenoid bore,
    neutron source rate, ...) are read-only properties, never stored copies.
  * `__post_init__` validates the inputs and raises ValueError on anything
    unphysical or geometrically impossible.
"""

from dataclasses import dataclass

import openmc.data

# ---------------------------------------------------------------------------
# Physical constants
# ---------------------------------------------------------------------------

# Atomic mass unit -> MeV (CODATA 2018 recommended value).
MEV_PER_AMU = 931.49410242
JOULE_PER_MEV = 1.0e6 * openmc.data.JOULE_PER_EV

# D + T -> He4 + n. Q is the mass defect. Atomic masses come from the AME
# tables bundled with OpenMC (electron masses cancel: 2 electrons on each side).
Q_DT_MEV = MEV_PER_AMU * (
    openmc.data.atomic_mass("H2")
    + openmc.data.atomic_mass("H3")
    - openmc.data.atomic_mass("He4")
    - openmc.data.NEUTRON_MASS
)  # ~17.59 MeV


# ---------------------------------------------------------------------------
# Building blocks of the radial build
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class Layer:
    """One shell of the toroidal radial build, outside the plasma.

    Layers are listed inside-out. Each layer's outer boundary is the previous
    boundary offset outward by (t_inboard at the inboard midplane, t_outboard
    at the outboard midplane), so changing one thickness shifts every layer
    beyond it. `material` is a key understood by materials.py ("void" = empty).
    """
    name: str
    material: str
    t_inboard: float   # cm, thickness at the inboard midplane (R < R0)
    t_outboard: float  # cm, thickness at the outboard midplane (R > R0)


@dataclass(frozen=True)
class PFCoil:
    """Axisymmetric poloidal-field coil: a rectangular ring in the RZ plane.
    The whole winding pack is smeared into one homogeneous material."""
    name: str
    r: float   # cm, radius of the rectangle center
    z: float   # cm, height of the rectangle center
    dr: float  # cm, radial width
    dz: float  # cm, vertical height


# ASSUMPTION: an ARC-style radial build (double-walled vacuum vessel with a
# FLiBe cooling channel and Be multiplier, immersed in a FLiBe tank). Every
# thickness below is a starting value to check against Sorbom et al., Fus. Eng.
# Des. 100 (2015) 378 and Kuang et al., Fus. Eng. Des. 137 (2018) 221.
DEFAULT_LAYERS = (
    Layer("scrape_off_layer", "void",        2.0,  5.0),
    Layer("first_wall",       "tungsten",    0.2,  0.2),
    Layer("vv_inner_wall",    "inconel718",  1.0,  1.0),
    Layer("vv_cooling",       "flibe",       2.0,  2.0),
    Layer("multiplier",       "beryllium",   1.0,  1.0),
    Layer("vv_outer_wall",    "inconel718",  3.0,  3.0),
    Layer("blanket",          "flibe",      40.0, 80.0),
    Layer("blanket_tank",     "inconel718",  3.0,  3.0),
    Layer("shield",           "tih2",       25.0, 30.0),
    Layer("tf_gap",           "void",        2.0,  5.0),
    Layer("tf_coil",          "magnet",     45.0, 45.0),
)

# ASSUMPTION: PF coil positions and sizes are placeholders, chosen to sit
# outside the default TF shell. They are checked for overlaps in the geometry
# phase and should be compared against a published ARC coil set.
DEFAULT_PF_COILS = (
    PFCoil("pf1_upper", 150.0,  420.0, 40.0, 40.0),
    PFCoil("pf1_lower", 150.0, -420.0, 40.0, 40.0),
    PFCoil("pf2_upper", 450.0,  440.0, 40.0, 40.0),
    PFCoil("pf2_lower", 450.0, -440.0, 40.0, 40.0),
    PFCoil("pf3_upper", 680.0,  250.0, 40.0, 40.0),
    PFCoil("pf3_lower", 680.0, -250.0, 40.0, 40.0),
)


# ---------------------------------------------------------------------------
# The parameter set
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class GeneromakParams:
    # --- Plasma shape (Miller parametrization, used by geometry.py) --------
    # Starting values are ARC-like (Sorbom 2015, Table 1). Check them against
    # the published reference before quoting results.
    R0: float = 330.0     # cm, major radius
    A: float = 2.92       # aspect ratio R0/a  (ARC: a = 1.13 m)
    kappa: float = 1.84   # elongation (tall plasma: kappa > 1)
    delta: float = 0.3    # triangularity
    # Vertices of the plasma-boundary polygon (every layer reuses the count).
    # 64 vertices: max chord deviation from the smooth Miller curve ~0.13 cm
    # (sagitta L^2 / 8 r with edge L ~ 11 cm, curvature radius r ~ a). More
    # vertices slow both model construction (OpenMC's Polygon checks for
    # self-intersection in O(n^2) Python) and particle tracking.
    n_boundary_points: int = 64

    # --- Plasma physics (used by source.py) --------------------------------
    P_fus_MW: float = 525.0  # total D-T fusion power (ARC: 525 MW)
    # ASSUMPTION: volume-averaged ion temperature for an ARC-like plasma.
    Ti_keV: float = 14.0
    # Profile shapes n, T ~ (1 - rho^2)^alpha. Same convention and default
    # values as the course POPCON script (s906_popcon.py), where they are
    # also marked unverified. ASSUMPTION.
    alpha_n: float = 0.5
    alpha_T: float = 1.0

    # --- Breeder -----------------------------------------------------------
    # Li-6 atom percent in lithium. Default: natural abundance from OpenMC's
    # bundled IUPAC table (7.589 at%).
    li6_enrichment_pct: float = 100.0 * openmc.data.NATURAL_ABUNDANCE["Li6"]

    # --- Radial build and coils ---------------------------------------------
    layers: tuple[Layer, ...] = DEFAULT_LAYERS
    # Central solenoid: an annulus just inside the TF inboard leg.
    # ASSUMPTION: CS dimensions are starting values, not from a reference.
    cs_gap: float = 3.0           # cm, radial gap between CS and TF inboard leg
    cs_thickness: float = 50.0    # cm, radial thickness of the CS winding
    cs_half_height: float = 350.0 # cm, CS extends over -h < z < h
    pf_coils: tuple[PFCoil, ...] = DEFAULT_PF_COILS

    # ----------------------------------------------------------------------
    # Derived quantities (read-only, always consistent with the inputs)
    # ----------------------------------------------------------------------

    @property
    def a(self) -> float:
        """Minor radius [cm]."""
        return self.R0 / self.A

    @property
    def inboard_build(self) -> float:
        """Total radial thickness of all layers at the inboard midplane [cm]."""
        return sum(layer.t_inboard for layer in self.layers)

    @property
    def outboard_build(self) -> float:
        """Total radial thickness of all layers at the outboard midplane [cm]."""
        return sum(layer.t_outboard for layer in self.layers)

    @property
    def cs_outer_radius(self) -> float:
        """Outer radius of the central solenoid [cm]: the innermost point of
        the radial build (TF inboard leg) minus the CS gap."""
        return self.R0 - self.a - self.inboard_build - self.cs_gap

    @property
    def cs_inner_radius(self) -> float:
        """Bore radius of the central solenoid [cm]."""
        return self.cs_outer_radius - self.cs_thickness

    @property
    def T0_keV(self) -> float:
        """Central ion temperature [keV] for T = T0 (1 - rho^2)^alpha_T.

        Uses the large-aspect-ratio (cylindrical) volume average,
        <(1 - rho^2)^alpha> = 1 / (1 + alpha), so T0 = <T> (1 + alpha_T).
        This is the same relation as the course POPCON script. It ignores the
        small toroidal (R-weighting) correction; source.py reports the exact
        volume average of the profile it actually builds.
        """
        return self.Ti_keV * (1.0 + self.alpha_T)

    @property
    def neutron_rate(self) -> float:
        """D-T neutron source rate S [neutrons/s].

        One reaction releases Q = 17.59 MeV and exactly one neutron, so
        S = P_fus / Q. (Dividing by 14.1 MeV instead would overcount by 25%,
        because the 3.5 MeV alpha carries the rest of the energy.)
        """
        return self.P_fus_MW * 1.0e6 / (Q_DT_MEV * JOULE_PER_MEV)

    def layer(self, name: str) -> Layer:
        """Look up a layer by name (raises KeyError if absent)."""
        for layer in self.layers:
            if layer.name == name:
                return layer
        raise KeyError(f"no layer named {name!r}")

    # ----------------------------------------------------------------------
    # Validation
    # ----------------------------------------------------------------------

    def __post_init__(self):
        # Plasma shape
        if self.R0 <= 0:
            raise ValueError(f"R0 must be positive, got {self.R0}")
        if self.A <= 1:
            raise ValueError(f"aspect ratio A must exceed 1, got {self.A}")
        if self.kappa <= 0:
            raise ValueError(f"kappa must be positive, got {self.kappa}")
        if not -1 < self.delta < 1:
            raise ValueError(f"delta must lie in (-1, 1), got {self.delta}")
        # An even count guarantees vertices exactly at theta = 0 and pi,
        # i.e. at the outboard and inboard midplanes.
        if self.n_boundary_points < 16 or self.n_boundary_points % 2:
            raise ValueError("n_boundary_points must be an even number >= 16")

        # Plasma physics
        if self.P_fus_MW <= 0:
            raise ValueError(f"P_fus_MW must be positive, got {self.P_fus_MW}")
        if self.alpha_n < 0 or self.alpha_T < 0:
            raise ValueError("profile exponents alpha_n, alpha_T must be >= 0")
        # Bosch-Hale's D-T fit is valid for 0.2 <= T <= 100 keV.
        if self.Ti_keV < 0.2 or self.T0_keV > 100.0:
            raise ValueError(
                f"Ti_keV={self.Ti_keV} gives T0={self.T0_keV:.1f} keV; "
                "Bosch-Hale is valid only for 0.2-100 keV")

        # Breeder
        if not 0 <= self.li6_enrichment_pct <= 100:
            raise ValueError("li6_enrichment_pct must lie in [0, 100]")

        # Radial build
        if not self.layers:
            raise ValueError("at least one layer is required")
        names = [layer.name for layer in self.layers]
        if len(set(names)) != len(names):
            raise ValueError(f"layer names must be unique: {names}")
        for layer in self.layers:
            if layer.t_inboard <= 0 or layer.t_outboard <= 0:
                raise ValueError(
                    f"layer {layer.name!r} has a non-positive thickness")

        # Everything inboard of the plasma must fit between the axis and the
        # plasma edge at R0 - a.
        if self.inboard_build >= self.R0 - self.a:
            raise ValueError(
                f"inboard build {self.inboard_build:.1f} cm exceeds the "
                f"available space R0 - a = {self.R0 - self.a:.1f} cm")
        if self.cs_gap < 0:
            raise ValueError("cs_gap must be >= 0")
        if self.cs_thickness <= 0 or self.cs_half_height <= 0:
            raise ValueError("CS thickness and half-height must be positive")
        if self.cs_inner_radius < 0:
            raise ValueError(
                f"CS bore radius would be {self.cs_inner_radius:.1f} cm; "
                "reduce the inboard build, CS gap, or CS thickness")

        # PF coils: sizes positive, entirely at R > 0. Overlaps with the TF
        # shell are checked in geometry.py, where the shell actually exists.
        for coil in self.pf_coils:
            if coil.dr <= 0 or coil.dz <= 0:
                raise ValueError(f"PF coil {coil.name!r} needs dr, dz > 0")
            if coil.r - coil.dr / 2 <= 0:
                raise ValueError(f"PF coil {coil.name!r} crosses the axis")
