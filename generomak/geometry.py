"""Axisymmetric (RZ) tokamak geometry built entirely from GeneromakParams.

How the model is constructed
----------------------------
Every 2D shape here is drawn in the (R, Z) half-plane and revolved about the
Z axis, so each cell is a full 3D toroidal (or cylindrical) shell.

1. Plasma: the last closed flux surface is a Miller D-shape, discretized into
   an `openmc.model.Polygon` with basis="rz" (in RZ basis each polygon edge
   becomes a cone/cylinder/plane, i.e. an exact surface of revolution).
2. Layers: each layer's outer boundary is the previous boundary pushed outward
   with `Polygon.offset`, which takes one distance per vertex. The distance
   blends from t_inboard (inboard midplane) to t_outboard (outboard midplane),
   so inboard and outboard thicknesses can differ. Changing one thickness
   moves every boundary outside it.
3. CS and PF coils: rectangular rings in RZ, i.e. bounded by ZCylinders and
   ZPlanes.
4. Everything sits inside a vacuum-boundary cylinder; leftover space is void.

Omitted on purpose (README limitations): ports, divertor, TF coil toroidal
discreteness (the TF is a smeared axisymmetric shell).
"""

from dataclasses import dataclass

import numpy as np
import openmc
from openmc.model import Polygon

from .materials import VOID
from .params import GeneromakParams

# Clearance between the outermost component and the vacuum boundary [cm].
BOUNDARY_MARGIN = 20.0


# ---------------------------------------------------------------------------
# Plasma shape
# ---------------------------------------------------------------------------

def boundary_theta(p: GeneromakParams) -> np.ndarray:
    """Poloidal angles of the plasma-boundary vertices. theta = 0 is the
    outboard midplane, theta = pi the inboard midplane (both included because
    n_boundary_points is even)."""
    return np.linspace(0.0, 2.0 * np.pi, p.n_boundary_points, endpoint=False)


def miller_rz(p: GeneromakParams, rho, theta):
    """Miller flux surface of normalized minor radius rho.

        R = R0 + rho a cos(theta + arcsin(delta) sin(theta))
        Z = kappa rho a sin(theta)

    Miller et al., Phys. Plasmas 5, 973 (1998), Eq. 36, with no Shafranov shift
    and the same kappa, delta on every surface. The arcsin(delta) form makes
    delta the true triangularity: the top of the plasma sits exactly at
    R = R0 - delta a. (Writing delta instead of arcsin(delta) is a common
    approximation; it differs by < 0.5% of a at delta = 0.3.)
    rho = 1 is the plasma boundary; source.py uses rho < 1.
    """
    x = np.arcsin(p.delta)
    r = p.R0 + rho * p.a * np.cos(theta + x * np.sin(theta))
    z = p.kappa * rho * p.a * np.sin(theta)
    return r, z


def offset_distances(theta: np.ndarray, t_inboard: float, t_outboard: float):
    """Per-vertex offset distance for one layer.

    Weight w = (1 + cos theta) / 2 is 1 at the outboard midplane and 0 at the
    inboard midplane, so the distance equals t_outboard / t_inboard exactly
    there and blends smoothly in between (the top/bottom get the average).
    ASSUMPTION: this smooth cosine blend is a modelling choice; real builds
    change thickness more abruptly.
    """
    w = 0.5 * (1.0 + np.cos(theta))
    return t_inboard + (t_outboard - t_inboard) * w


# ---------------------------------------------------------------------------
# Building blocks
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class Ring:
    """A rectangular ring in RZ (a coil): r, z is the rectangle center."""
    r: float
    z: float
    dr: float
    dz: float

    def region(self) -> openmc.Region:
        """OpenMC region bounded by two ZCylinders and two ZPlanes."""
        inner = openmc.ZCylinder(r=self.r - self.dr / 2)
        outer = openmc.ZCylinder(r=self.r + self.dr / 2)
        bottom = openmc.ZPlane(z0=self.z - self.dz / 2)
        top = openmc.ZPlane(z0=self.z + self.dz / 2)
        return +inner & -outer & +bottom & -top

    def corners(self) -> np.ndarray:
        """The four (R, Z) corners."""
        return np.array([[self.r + sr * self.dr / 2, self.z + sz * self.dz / 2]
                         for sr in (-1, 1) for sz in (-1, 1)])

    def contains(self, r: float, z: float) -> bool:
        """True if (r, z) lies strictly inside the rectangle."""
        return abs(r - self.r) < self.dr / 2 and abs(z - self.z) < self.dz / 2

    def overlaps(self, other: "Ring") -> bool:
        """True if two rectangles overlap (axis-aligned box test)."""
        return (abs(self.r - other.r) < (self.dr + other.dr) / 2
                and abs(self.z - other.z) < (self.dz + other.dz) / 2)

    @property
    def volume(self) -> float:
        """Exact volume of the revolved rectangle: 2 pi r dr dz."""
        return 2.0 * np.pi * self.r * self.dr * self.dz


@dataclass
class Build:
    """Everything downstream modules need from the geometry."""
    geometry: openmc.Geometry
    cells: dict[str, openmc.Cell]   # by name: plasma, each layer, cs, PF coils, void
    boundaries: list[Polygon]       # [0] plasma edge, [i+1] outer edge of layer i
    rings: dict[str, Ring]          # CS and PF coils by name
    r_max: float                    # vacuum-boundary radius [cm]
    z_max: float                    # vacuum-boundary half-height [cm]


# ---------------------------------------------------------------------------
# Assembly
# ---------------------------------------------------------------------------

def build_geometry(p: GeneromakParams,
                   materials: dict[str, openmc.Material]) -> Build:
    """Construct all cells from the parameter set and the material dict."""

    def fill(key: str):
        return None if key == VOID else materials[key]

    # 1. Plasma boundary polygon.
    theta = boundary_theta(p)
    plasma_points = np.column_stack(miller_rz(p, 1.0, theta))
    plasma_edge = Polygon(plasma_points, basis="rz")
    # Polygon reverses clockwise input. Our vertices go counter-clockwise, so
    # the order is kept, and vertex k keeps angle theta[k] through every
    # offset below. Fail loudly if that ever stops being true.
    if not np.allclose(plasma_edge.points, plasma_points):
        raise RuntimeError("Polygon reordered the plasma-boundary vertices")

    # 2. Successive outward offsets, one per layer.
    boundaries = [plasma_edge]
    for layer in p.layers:
        d = offset_distances(theta, layer.t_inboard, layer.t_outboard)
        boundaries.append(boundaries[-1].offset(d))

    cells = {"plasma": openmc.Cell(name="plasma", region=-plasma_edge)}
    for layer, inner, outer in zip(p.layers, boundaries[:-1], boundaries[1:]):
        cells[layer.name] = openmc.Cell(
            name=layer.name, fill=fill(layer.material),
            region=+inner & -outer)

    # 3. Coils. The CS is a ring centered on z = 0.
    rings = {"cs": Ring(r=0.5 * (p.cs_inner_radius + p.cs_outer_radius), z=0.0,
                        dr=p.cs_thickness, dz=2.0 * p.cs_half_height)}
    for coil in p.pf_coils:
        rings[coil.name] = Ring(coil.r, coil.z, coil.dr, coil.dz)
    _check_coil_clearance(rings, boundaries[-1])

    ring_regions = {}
    for name, ring in rings.items():
        ring_regions[name] = ring.region()
        cells[name] = openmc.Cell(name=name, fill=materials["magnet"],
                                  region=ring_regions[name])

    # 4. Vacuum boundary enclosing everything, and the void that fills the
    # rest (CS bore, gaps between coils and TF shell).
    outer_points = boundaries[-1].points
    corners = np.vstack([ring.corners() for ring in rings.values()])
    r_max = max(outer_points[:, 0].max(), corners[:, 0].max()) + BOUNDARY_MARGIN
    z_max = max(np.abs(outer_points[:, 1]).max(),
                np.abs(corners[:, 1]).max()) + BOUNDARY_MARGIN
    wall = openmc.ZCylinder(r=r_max, boundary_type="vacuum")
    floor = openmc.ZPlane(z0=-z_max, boundary_type="vacuum")
    ceiling = openmc.ZPlane(z0=z_max, boundary_type="vacuum")

    void_region = -wall & +floor & -ceiling & +boundaries[-1]
    for region in ring_regions.values():
        void_region &= ~region
    cells["void"] = openmc.Cell(name="void", region=void_region)

    # merge_surfaces: coils that share an edge (e.g. the upper and lower PF
    # coil of a mirrored pair share their inner and outer ZCylinders) would
    # otherwise create two coincident surfaces; a particle reaching them can
    # cross back and forth forever. OpenMC merges duplicates at export.
    geometry = openmc.Geometry(list(cells.values()), merge_surfaces=True)
    return Build(geometry, cells, boundaries, rings, r_max, z_max)


def _check_coil_clearance(rings: dict[str, Ring], tf_outer: Polygon) -> None:
    """Raise ValueError if any coil overlaps the layered torus or another coil.

    The outermost boundary polygon is convex (it is an offset of a convex
    D-shape), so two convex shapes overlap only if a corner of one lies inside
    the other; with ~100 polygon vertices, testing polygon vertices against the
    rectangle and rectangle corners against the polygon covers it. --geometry-
    debug in checks.py is the independent test.
    """
    torus = -tf_outer
    for name, ring in rings.items():
        if (any((r, 0.0, z) in torus for r, z in ring.corners())
                or any(ring.contains(r, z) for r, z in tf_outer.points)):
            raise ValueError(f"coil {name!r} overlaps the TF shell; "
                             "move it or thin the radial build")
    names = list(rings)
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            if rings[a].overlaps(rings[b]):
                raise ValueError(f"coils {a!r} and {b!r} overlap")


# ---------------------------------------------------------------------------
# Analytic volumes (Pappus)
# ---------------------------------------------------------------------------

def revolved_polygon_volume(points: np.ndarray) -> float:
    """Volume swept by revolving a closed RZ polygon about the Z axis.

    Pappus's centroid theorem: V = 2 pi * R_centroid * Area. Area and centroid
    come from the shoelace formula, which is exact for a polygon, so this is
    the exact volume of the polygonal cell OpenMC actually tracks through.
    Points must be counter-clockwise (Polygon guarantees this).
    """
    r, z = points[:, 0], points[:, 1]
    r_next, z_next = np.roll(r, -1), np.roll(z, -1)
    cross = r * z_next - r_next * z
    area = 0.5 * cross.sum()
    r_centroid = ((r + r_next) * cross).sum() / (6.0 * area)
    return 2.0 * np.pi * r_centroid * area


def analytic_volumes(build: Build, p: GeneromakParams) -> dict[str, float]:
    """Exact volume [cm^3] of every cell except the outer void."""
    shell_volumes = [revolved_polygon_volume(b.points) for b in build.boundaries]
    volumes = {"plasma": shell_volumes[0]}
    for i, layer in enumerate(p.layers):
        volumes[layer.name] = shell_volumes[i + 1] - shell_volumes[i]
    for name, ring in build.rings.items():
        volumes[name] = ring.volume
    return volumes


# ---------------------------------------------------------------------------
# Layer-order check
# ---------------------------------------------------------------------------

def midplane_cells(build: Build, r_values) -> list[str]:
    """Name of the cell found at each radius along the z = 0 midplane.
    Uses OpenMC's own point search, so it checks the real cell regions."""
    return [build.geometry.find((r, 0.0, 0.0))[-1].name for r in r_values]
