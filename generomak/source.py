"""D-T plasma neutron source built from GeneromakParams.

Space: neutrons are born where the plasma burns. The emission density is
    s(R, Z) ~ n_D n_T <sigma v>(T) ~ n(rho)^2 <sigma v>(T(rho))
for a 50/50 D-T mix, with profiles
    n(rho) = n0 (1 - rho^2)^alpha_n,   T(rho) = T0 (1 - rho^2)^alpha_T
and rho the flux-surface label (rho = 0 on axis, 1 at the plasma edge).
The overall scale (n0, the 1/4 from n_D = n_T = n/2) cancels: OpenMC works per
source neutron and run.py multiplies by S = P_fus / Q_DT afterwards.

OpenMC samples this through `openmc.stats.MeshSpatial`: an (R, Z) cylindrical
mesh covering the plasma, with each element's strength set to s at the
element center (zero outside the plasma). OpenMC picks an element with
probability ~ s * volume, then a uniform point inside it.

Energy: Gaussian (Muir) spectrum, mean e0, sigma = sqrt(2 e0 kT / m_rat)
(Brysk, Plasma Phys. 15, 611 (1973); `openmc.stats.muir`), so the width grows
as sqrt(T). One spectrum serves the whole plasma, with kT = the burn-weighted
ion temperature (what a neutron spectrometer would infer).

Angle: isotropic (thermal plasma, no beam-driven anisotropy).
"""

from dataclasses import dataclass

import numpy as np
import openmc
import openmc.data

from .geometry import miller_rz
from .params import GeneromakParams

# ASSUMPTION: mean neutron birth energy, as specified for this project. For
# comparison, zero-temperature D-T kinematics gives Q * m_He4 / (m_He4 + m_n)
# = 14.05 MeV; thermal motion of the reactants shifts the mean up by a few
# tens of keV at 10-20 keV (Ballabio et al., Nucl. Fusion 38, 1723 (1998)).
E0_NEUTRON_EV = 14.08e6

# Mass of the reactants D + T in amu (for the Muir width), from OpenMC's AME
# masses: ~5.03.
M_RAT_DT = openmc.data.atomic_mass("H2") + openmc.data.atomic_mass("H3")

# Mesh element size for the spatial source [cm]. 2 cm elements resolve the
# profiles finely compared with a ~ 113 cm.
SOURCE_MESH_CM = 2.0


# ---------------------------------------------------------------------------
# Reaction rate
# ---------------------------------------------------------------------------

def sigma_v_dt(T_keV):
    """Maxwellian-averaged D-T reactivity <sigma v> [cm^3/s].

    Bosch & Hale, Nucl. Fusion 32, 611 (1992), Eqs. 12-14 with the T(d,n)He4
    coefficients of Table VII. Valid for 0.2 <= T <= 100 keV; T is clipped to
    that range (below 0.2 keV the rate is negligible anyway). Same formula and
    coefficients as the course POPCON script (which returns m^3/s).
    """
    T = np.clip(T_keV, 0.2, 100.0)
    BG, mrc2 = 34.3827, 1124656.0  # keV^(1/2), keV
    C1, C2, C3, C4, C5, C6, C7 = (1.17302e-9, 1.51361e-2, 7.51886e-2,
                                  4.60643e-3, 1.35e-2, -1.0675e-4, 1.366e-5)
    theta = T / (1 - T * (C2 + T * (C4 + T * C6))
                 / (1 + T * (C3 + T * (C5 + T * C7))))
    xi = (BG**2 / (4 * theta)) ** (1 / 3)
    return C1 * theta * np.sqrt(xi / (mrc2 * T**3)) * np.exp(-3 * xi)


# ---------------------------------------------------------------------------
# Flux-surface coordinate
# ---------------------------------------------------------------------------

def rho_of_rz(p: GeneromakParams, r, z):
    """Flux-surface label rho at points (r, z).

    The Miller surfaces in geometry.miller_rz are linear in rho about the
    point (R0, 0): surface rho is the plasma boundary shrunk by the factor
    rho toward (R0, 0). So for a point at distance d from (R0, 0) in polar
    direction psi, rho = d / d_edge(psi), where d_edge(psi) is the distance to
    the boundary in that direction. d_edge is tabulated on a fine boundary
    curve and interpolated (periodic in psi).
    ASSUMPTION: self-similar surfaces (same kappa, delta at every rho, no
    Shafranov shift), the same assumption as the geometry.
    """
    theta = np.linspace(0.0, 2.0 * np.pi, 4096, endpoint=False)
    r_edge, z_edge = miller_rz(p, 1.0, theta)
    psi_edge = np.arctan2(z_edge, r_edge - p.R0)
    d_edge = np.hypot(r_edge - p.R0, z_edge)
    # The lookup needs each direction psi to hit the boundary once, i.e. psi
    # increasing with theta. True for any realistic delta; guard anyway.
    if np.any(np.diff(np.unwrap(psi_edge)) <= 0):
        raise ValueError("plasma boundary is not star-shaped about (R0, 0)")
    order = np.argsort(psi_edge)

    r, z = np.asarray(r, float), np.asarray(z, float)
    psi = np.arctan2(z, r - p.R0)
    d_edge_at_psi = np.interp(psi, psi_edge[order], d_edge[order],
                              period=2.0 * np.pi)
    return np.hypot(r - p.R0, z) / d_edge_at_psi


# ---------------------------------------------------------------------------
# Profiles and emission density
# ---------------------------------------------------------------------------

def temperature_keV(p: GeneromakParams, rho):
    """Ion temperature T0 (1 - rho^2)^alpha_T; 0 outside the plasma."""
    x = np.clip(1.0 - np.asarray(rho, float) ** 2, 0.0, None)
    return p.T0_keV * x ** p.alpha_T


def emission_density(p: GeneromakParams, r, z):
    """Relative neutron emission per unit volume at (r, z):
    (1 - rho^2)^(2 alpha_n) <sigma v>(T(rho)); exactly 0 for rho >= 1."""
    rho = rho_of_rz(p, r, z)
    inside = rho < 1.0
    x = np.clip(1.0 - rho**2, 0.0, None)
    density = x ** (2 * p.alpha_n) * sigma_v_dt(temperature_keV(p, rho))
    return np.where(inside, density, 0.0)


# ---------------------------------------------------------------------------
# OpenMC source
# ---------------------------------------------------------------------------

@dataclass
class PlasmaSource:
    """The OpenMC source plus the numbers used to build it (for checks)."""
    source: openmc.IndependentSource
    mesh: openmc.CylindricalMesh
    density: np.ndarray        # emission density at element centers, (nr, nz)
    burn_T_keV: float          # emission-weighted ion temperature (Muir kT)
    volume_avg_T_keV: float    # exact volume average of T(rho) on the mesh


def build_source(p: GeneromakParams,
                 element_cm: float = SOURCE_MESH_CM) -> PlasmaSource:
    """Mesh-based D-T source over the plasma cross-section."""
    # (R, Z) mesh just covering the plasma; one phi bin (axisymmetric).
    nr = int(np.ceil(2 * p.a / element_cm))
    nz = int(np.ceil(2 * p.kappa * p.a / element_cm))
    r_grid = np.linspace(p.R0 - p.a, p.R0 + p.a, nr + 1)
    z_grid = np.linspace(-p.kappa * p.a, p.kappa * p.a, nz + 1)
    mesh = openmc.CylindricalMesh(r_grid=r_grid, z_grid=z_grid,
                                  name="plasma source mesh")

    # Emission density at element centers, shape (nr, nz).
    r_mid = 0.5 * (r_grid[:-1] + r_grid[1:])
    z_mid = 0.5 * (z_grid[:-1] + z_grid[1:])
    R, Z = np.meshgrid(r_mid, z_mid, indexing="ij")
    density = emission_density(p, R, Z)

    # Element volumes: pi (r2^2 - r1^2) dz (one full 2 pi phi bin).
    dV = (np.pi * np.diff(r_grid**2))[:, None] * np.diff(z_grid)[None, :]
    rho = rho_of_rz(p, R, Z)
    inside = rho < 1.0
    T = temperature_keV(p, rho)
    burn_T = float((density * dV * T).sum() / (density * dV).sum())
    volume_avg_T = float((T * dV)[inside].sum() / dV[inside].sum())

    # OpenMC orders mesh elements with r varying fastest, then phi, then z,
    # i.e. Fortran order of the (nr, nphi=1, nz) array. volume_normalized=True
    # makes OpenMC multiply each density by its element volume.
    space = openmc.stats.MeshSpatial(mesh, strengths=density.ravel(order="F"),
                                     volume_normalized=True)
    energy = openmc.stats.muir(e0=E0_NEUTRON_EV, m_rat=M_RAT_DT,
                               kt=burn_T * 1e3)
    source = openmc.IndependentSource(space=space, energy=energy,
                                      angle=openmc.stats.Isotropic(),
                                      particle="neutron")
    return PlasmaSource(source, mesh, density, burn_T, volume_avg_T)
