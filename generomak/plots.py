"""Figures for the Generomak model.

Geometry plots use OpenMC's own plotter (`Universe.plot`), which runs the
`openmc` executable in plot mode, so what you see is what the transport code
sees: every pixel is colored by the material OpenMC finds at that point.
"""

import matplotlib

matplotlib.use("Agg")  # write files; no display needed (WSL)
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb

from .geometry import Build
from .params import GeneromakParams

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
