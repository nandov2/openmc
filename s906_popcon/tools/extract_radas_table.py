#!/usr/bin/env python3
"""
Extract a coronal Lz(Te) and <Z>(Te) table from a radas output file into a small CSV
that s906_popcon.py can read without xarray/netCDF.

Run with the CFSPOPCON venv (has xarray + netCDF4):
    ~/venvs/popcon/Scripts/python.exe tools/extract_radas_table.py \
        ~/src/radas_mo/radas_dir/output/molybdenum.nc data/Mo_coronal_openadas89.csv --ne 6e20
"""
import argparse
import datetime
import numpy as np
import xarray as xr

ap = argparse.ArgumentParser()
ap.add_argument("nc")
ap.add_argument("csv")
ap.add_argument("--ne", type=float, default=6e20, help="electron density to evaluate at [m^-3]")
a = ap.parse_args()

ds = xr.open_dataset(a.nc)
Te_eV = ds["dim_electron_temp"].values
ne_grid = ds["dim_electron_density"].values
i = int(np.argmin(np.abs(np.log(ne_grid / a.ne))))
Lz = ds["coronal_Lz"].isel(dim_electron_density=i).values
Zbar = ds["coronal_mean_charge_state"].isel(dim_electron_density=i).values

# density sensitivity: spread of Lz over the 1e19..1e21 range, reported in the header
j = (ne_grid >= 1e19) & (ne_grid <= 1e21)
L_all = ds["coronal_Lz"].isel(dim_electron_density=np.where(j)[0]).values
spread = np.nanmax(L_all, axis=1) / np.nanmin(L_all, axis=1)

ok = np.isfinite(Lz) & (Lz > 0) & np.isfinite(Zbar)
with open(a.csv, "w") as f:
    f.write(f"# species={ds.attrs.get('species_name')} Z={ds.attrs.get('atomic_number')} "
            f"radas_version={ds.attrs.get('radas_version')} extracted={datetime.date.today()}\n")
    f.write(f"# source file: {a.nc}\n")
    f.write("# data: OpenADAS adf11 1989 (Abels-van Maanen 1985), coronal equilibrium computed by radas\n")
    f.write(f"# evaluated at ne = {ne_grid[i]:.3e} m^-3 (requested {a.ne:.1e}); "
            f"max/min Lz over ne in [1e19,1e21] at any Te = {np.nanmax(spread[ok]):.2f}\n")
    f.write("Te_keV,Lz_Wm3,Zbar\n")
    for T, L, Z in zip(Te_eV[ok] / 1e3, Lz[ok], Zbar[ok]):
        f.write(f"{T:.6e},{L:.6e},{Z:.6f}\n")
print(f"wrote {ok.sum()} rows to {a.csv}; ne used = {ne_grid[i]:.3e}; "
      f"max ne-spread of Lz = {np.nanmax(spread[ok]):.2f}")
