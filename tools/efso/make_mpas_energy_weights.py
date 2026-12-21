#!/usr/bin/env python
"""Weights of the total-energy norm for oops' "Diagonal" norm, in MPAS-JEDI's
increment format.

    J = 1/2 sum_cells sum_levels w_c w_l [u^2 + v^2 + Cp/Tr T^2 + eps L^2/(Cp Tr) q^2]
        + 1/2 sum_cells w_c Rd Tr/Pr^2 ps^2          (Ehrendorfer et al. 1999)

w_c is the cell's share of the area of the target region and w_l the layer's
share of the column mass (pressure thickness). The weights are written into a
copy of an increment file that MPAS-JEDI wrote, so it reads them back as an
increment; variables without a weight are set to zero. The file holds C, without
the 1/2: the EFSO application applies it.

    python make_mpas_energy_weights.py \\
        --template  letkf.increment.mem001.nc   # any increment MPAS-JEDI wrote
        --grid      x1.40962.invariant.nc       # areaCell, latCell, lonCell
        --state     bg.mean.nc                  # pressure (Pa) for the layer masses
        --map       <name of u>=u <name of v>=v <name of T>=T <name of q>=q <name of ps>=ps \\
        --out       energy_weights.nc

--map gives, for each field of the template file, its kind. Use the names as they are
in the file MPAS-JEDI wrote (ncdump -h; the script lists them if one is missing), for the
increment variables eastward_wind, northward_wind, air_temperature,
water_vapor_mixing_ratio_wrt_moist_air (kg/kg) and air_pressure_at_surface (Pa).
"""

import argparse
import shutil

import netCDF4 as nc4
import numpy as np

CP, RD, LV = 1005.7, 287.05, 2.5e6     # J/kg/K, J/kg/K, J/kg
T_REF, P_REF = 280.0, 100000.0         # K, Pa


def coefficients(moist_weight):
    """Energy per squared unit of each kind of variable (J/kg), without the 1/2."""
    return {"u": 1.0, "v": 1.0, "T": CP / T_REF, "q": moist_weight * LV**2 / (CP * T_REF),
            "ps": RD * T_REF / P_REF**2}


def column_weights(grid, region):
    """Area share of each cell inside ``region`` [lat_min, lat_max, lon_min, lon_max]."""
    area = np.asarray(grid["areaCell"][:], dtype=np.float64)
    if region:
        lat, lon = np.degrees(grid["latCell"][:]), np.degrees(grid["lonCell"][:]) % 360.0
        south, north, west, east = region
        west, east = west % 360.0, east % 360.0
        inside_lon = (lon >= west) & (lon <= east) if west <= east else (lon >= west) | (lon <= east)
        area = np.where((lat >= south) & (lat <= north) & inside_lon, area, 0.0)
    if area.sum() <= 0:
        raise SystemExit("No cells in the target region")
    return area / area.sum()


def layer_weights(pressure, top_hpa):
    """Share of the column mass of each layer, from the layer pressures (ncell, nlev),
    level 0 at the surface; layers above ``top_hpa`` get no weight."""
    p = pressure
    half = np.empty((p.shape[0], p.shape[1] + 1))
    half[:, 1:-1] = 0.5 * (p[:, 1:] + p[:, :-1])
    half[:, 0] = 1.5 * p[:, 0] - 0.5 * p[:, 1]
    half[:, -1] = np.maximum(1.5 * p[:, -1] - 0.5 * p[:, -2], 0.0)
    layer = np.abs(np.diff(half, axis=1)) * (p >= 100.0 * top_hpa)
    return layer / np.maximum(layer.sum(axis=1, keepdims=True), 1e-12)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--template", required=True, help="an increment file written by MPAS-JEDI")
    parser.add_argument("--grid", required=True, help="MPAS file with areaCell, latCell, lonCell")
    parser.add_argument("--state", required=True, help="MPAS state with 'pressure' (Pa)")
    parser.add_argument("--map", nargs="+", required=True, metavar="NAME=KIND",
                        help="increment variable = u | v | T | q | ps")
    parser.add_argument("--out", required=True)
    parser.add_argument("--moist-weight", type=float, default=1.0, help="0 = dry norm")
    parser.add_argument("--region", type=float, nargs=4, metavar=("S", "N", "W", "E"))
    parser.add_argument("--top-hpa", type=float, default=0.0, help="ignore layers above")
    args = parser.parse_args(argv)

    kinds = dict(item.split("=", 1) for item in args.map)
    coefficient = coefficients(args.moist_weight)
    unknown = set(kinds.values()) - set(coefficient)
    if unknown:
        raise SystemExit(f"Unknown kinds {sorted(unknown)}: use u, v, T, q or ps")
    with nc4.Dataset(args.template) as template:
        names = [n for n, v in template.variables.items() if "nCells" in v.dimensions]
    missing = set(kinds) - set(names)
    if missing:
        raise SystemExit(f"Not in the template: {sorted(missing)}; its fields are {names}")
    with nc4.Dataset(args.grid) as grid:
        w_c = column_weights(grid, args.region)
    with nc4.Dataset(args.state) as state:
        pressure = np.asarray(state["pressure"][0], dtype=np.float64)
    w_cl = w_c[:, None] * layer_weights(pressure, args.top_hpa)

    shutil.copyfile(args.template, args.out)
    with nc4.Dataset(args.out, "a") as out:
        for name, var in out.variables.items():
            dims = var.dimensions
            if "nCells" not in dims or name in ("latCell", "lonCell", "areaCell"):
                continue
            kind = kinds.get(name)
            if kind is None:
                var[:] = 0.0
                continue
            weight = w_cl if "nVertLevels" in dims else w_c
            if kind != "ps" and "nVertLevels" not in dims:
                raise SystemExit(f"{name}: a 3-D kind ({kind}) on a 2-D variable")
            var[:] = np.broadcast_to(coefficient[kind] * weight, var.shape)
        out.setncattr("efso_norm", "total energy, Ehrendorfer et al. (1999), without the 1/2")
    print(f"Wrote {args.out}")


if __name__ == "__main__":
    main()
