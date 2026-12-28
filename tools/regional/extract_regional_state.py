#!/usr/bin/env python3
"""Cut a global MPAS state onto a limited-area mesh that is a subset of the global mesh.

The regional mesh (e.g. conus480km, cut from x1.2562 with the MPAS limited-area tool) keeps the
global cells, edges and vertices, so every field is copied exactly (no interpolation): each
regional cell/edge/vertex is matched to the global one at the same latitude/longitude. The output
has the layout and attributes of a regional template file (e.g. conus480km.mpasout...nc, which
keeps its bdyMask* fields); every template variable on nCells/nEdges/nVertices that is also in
the global file is overwritten.

Used to make the regional EnKF test ensemble from the global 480 km members:

  for m in 01 02 03 04 05; do
    python3 extract_regional_state.py \
      --global-state bg/ensemble/mem$m/mpasout.2018-04-15_00.00.00.nc \
      --global-mesh bg/x1.2562.invariant.nc \
      --regional-mesh bg/conus480km.invariant.nc \
      --template bg/conus480km.mpasout.2018-04-15_00.00.00.nc \
      --output bg/ensemble/mem$m/conus480km.mpasout.2018-04-15_00.00.00.nc
  done
"""

import argparse
import shutil

import netCDF4
import numpy as np


def unit_xyz(lat, lon):
    return np.stack([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)], axis=1)


def match(gmesh, rmesh, kind, tol=1e-6):
    """Index into the global mesh of every regional point of `kind` (Cell, Edge, Vertex)."""
    g = unit_xyz(gmesh['lat' + kind][:].astype(float), gmesh['lon' + kind][:].astype(float))
    r = unit_xyz(rmesh['lat' + kind][:].astype(float), rmesh['lon' + kind][:].astype(float))
    try:
        from scipy.spatial import cKDTree
        dist, idx = cKDTree(g).query(r)
    except ImportError:
        idx = np.empty(len(r), dtype=int)
        dist = np.empty(len(r))
        for i in range(0, len(r), 256):
            d = ((r[i:i+256, None, :] - g[None, :, :])**2).sum(-1)
            idx[i:i+256] = d.argmin(1)
            dist[i:i+256] = np.sqrt(d.min(1))
    if dist.max() > tol:
        raise SystemExit('%s: regional point %d is %.3g (unit sphere) from the nearest global '
                         'one: the regional mesh is not a subset of the global mesh'
                         % (kind, int(dist.argmax()), dist.max()))
    if len(np.unique(idx)) != len(idx):
        raise SystemExit('%s: two regional points match the same global point' % kind)
    return idx


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--global-state', required=True)
    p.add_argument('--global-mesh', required=True, help='global invariant/grid file')
    p.add_argument('--regional-mesh', required=True, help='regional invariant/grid file')
    p.add_argument('--template', required=True, help='regional file with the output layout')
    p.add_argument('--output', required=True)
    a = p.parse_args()

    with netCDF4.Dataset(a.global_mesh) as gm, netCDF4.Dataset(a.regional_mesh) as rm:
        idx = {dim: match(gm, rm, kind) for dim, kind in
               (('nCells', 'Cell'), ('nEdges', 'Edge'), ('nVertices', 'Vertex'))}

    shutil.copyfile(a.template, a.output)
    copied, kept = [], []
    with netCDF4.Dataset(a.global_state) as gs, netCDF4.Dataset(a.output, 'r+') as out:
        for name, var in out.variables.items():
            hdim = [d for d in var.dimensions if d in idx]
            if not hdim or name not in gs.variables or name.startswith('bdyMask'):
                kept.append(name)
                continue
            src = gs.variables[name]
            if src.dimensions != var.dimensions:
                raise SystemExit('%s: dimensions %s (global) and %s (template) differ'
                                 % (name, src.dimensions, var.dimensions))
            axis = var.dimensions.index(hdim[0])
            var[:] = np.take(src[:], idx[hdim[0]], axis=axis)
            copied.append(name)
        if 'xtime' in gs.variables and 'xtime' in out.variables:
            out.variables['xtime'][:] = gs.variables['xtime'][:]
    print('%s: %d fields copied from %s; kept from the template: %s'
          % (a.output, len(copied), a.global_state, ', '.join(kept) or '-'))


if __name__ == '__main__':
    main()
