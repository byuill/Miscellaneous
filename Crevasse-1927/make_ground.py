"""Builds data/ground-1927.npz from Tulane's open Delft3D model (Khalifa, 2024, CC BY 4.0, doi 10.5281/zenodo.12639858).

python make_ground.py FOLDER     FOLDER holds the unzipped Run-31-Shared files

Changes made to their data: the curved grid is averaged onto 100 m squares, only the northern 45 x 35 km is kept,
and the breach is moved about 1.5 km to where the map in Day et al. (2016) and the town's own coordinates put it.
"""
import re
import sys
from pathlib import Path

import numpy as np
from scipy.interpolate import NearestNDInterpolator
from scipy.spatial import cKDTree

HERE = Path(__file__).parent
CELL, X0, Y0, NX, NY = 100., 787500., 3281000., 450, 350             # UTM 15N, metres
BREACH = np.array([(797680, 3307390), (798720, 3307560), (799750, 3308090)], float)          # west end, middle, east end


def read(folder):
    folder = Path(folder); text = (folder / 'BRE_C_cut5_div.grd').read_text(); m, n = 518, 961
    v = np.array(re.sub(r'ETA=\s*\d+', '', text[text.index('ETA='):]).split(), float); x, y = v[:m * n].reshape(n, m), v[m * n:].reshape(n, m)
    d = {k: np.array((folder / f).read_text().split(), float).reshape(n + 1, m + 1)[:n, :m] for k, f in (('depth', 'Bathymetry.dep'), ('level', 'Initial-WL.dep'))}
    ok = x > 0; dams = []
    for line in (folder / 'thindams.thd').read_text().splitlines():
        a = line.split(); m1, n1, m2, n2 = map(int, a[:4])
        for i in range(min(m1, m2), max(m1, m2) + 1):
            for j in range(min(n1, n2), max(n1, n2) + 1):
                p = ((j - 2, i - 1), (j - 1, i - 1)) if a[4] == 'U' else ((j - 1, i - 2), (j - 1, i - 1))
                if all(0 <= b < n and 0 <= c < m and ok[b, c] for b, c in p):
                    dams.append([(x[q], y[q]) for q in p])
    return x[ok], y[ok], -d['depth'][ok], d['level'][ok], np.array(dams)


def record(folder):
    """Day, breach flow (m3/s). Their record is squeezed 20 times and starts at minute 5760."""
    s = (Path(folder) / 'bct.bct').read_text().split('table-name')[-1]; r = np.array([k.split()[:2] for k in s.splitlines() if re.match(r'\s*\d', k)], float); r = r[r[:, 0] >= 5760]
    return np.c_[(r[:, 0] - 5760) * 20 / 1440, -r[:, 1]]


def crossed(dams, nx, ny, cell, x0, y0):
    """Faces between cells whose centres lie on opposite sides of a levee."""
    bu, bv = np.zeros((ny, nx + 1), bool), np.zeros((ny + 1, nx), bool)
    for (ax, ay), (bx, by) in dams:
        ax, bx, ay, by = (ax - x0) / cell - .5, (bx - x0) / cell - .5, (ay - y0) / cell - .5, (by - y0) / cell - .5          # in cells: centres at whole numbers
        for j in range(int(np.ceil(min(ay, by))), int(np.floor(max(ay, by))) + 1):
            if ay != by and 0 <= j < ny:
                i = int(np.floor(ax + (j - ay) / (by - ay) * (bx - ax))) + 1
                if 0 <= i <= nx: bu[j, i] = True
        for i in range(int(np.ceil(min(ax, bx))), int(np.floor(max(ax, bx))) + 1):
            if ax != bx and 0 <= i < nx:
                j = int(np.floor(ay + (i - ax) / (bx - ax) * (by - ay))) + 1
                if 0 <= j <= ny: bv[j, i] = True
    return bu, bv


def build(folder):
    x, y, z, level, dams = read(folder); X, Y = np.meshgrid(X0 + (np.arange(NX) + .5) * CELL, Y0 + (np.arange(NY) + .5) * CELL); P = np.c_[X.ravel(), Y.ravel()]
    near = cKDTree(np.c_[x, y]).query(P)[0].reshape(X.shape); i, j = ((x - X0) // CELL).astype(int), ((y - Y0) // CELL).astype(int); k = (i >= 0) & (i < NX) & (j >= 0) & (j < NY)
    count = np.zeros(X.shape); total = np.zeros(X.shape); np.add.at(count, (j[k], i[k]), 1); np.add.at(total, (j[k], i[k]), z[k])
    ground = np.where(count > 0, total / np.maximum(count, 1), NearestNDInterpolator(np.c_[x, y], z)(P).reshape(X.shape)); start = NearestNDInterpolator(np.c_[x, y], level)(P).reshape(X.shape)
    deep = np.zeros(X.shape); np.add.at(deep, (j[k], i[k]), z[k] < -1); share = deep / np.maximum(count, 1); ground = np.where((share > .3) & (ground > -2.5), np.minimum(ground, -2.5 * share + .35 * (1 - share)), ground)     # keep narrow canals joined up
    live = (near < 90).astype('u1')
    line = np.interp(X, BREACH[:, 0], BREACH[:, 1]); live[(X > BREACH[0, 0] - 1500) & (X < BREACH[-1, 0] + 400) & (Y > line + 50)] = 0          # the river side of the levee
    ring = np.zeros(X.shape, bool); ring[[0, -1]] = ring[:, [0, -1]] = True; live[ring & (live > 0) & (ground < .6)] = 2; live[ring & (live == 1)] = 0
    bu, bv = crossed(dams, NX, NY, CELL, X0, Y0); far = lambda x, y: np.hypot(x - BREACH[1, 0], y - BREACH[1, 1]) > 1560          # no old levee stubs inside the opening
    xu, yu = np.meshgrid(X0 + np.arange(NX + 1) * CELL, Y0 + (np.arange(NY) + .5) * CELL); xv, yv = np.meshgrid(X0 + (np.arange(NX) + .5) * CELL, Y0 + np.arange(NY + 1) * CELL)
    ju, jv = crossed(np.array([[BREACH[-1] + (0, 60), (800020, 3308230)], [(800020, 3308230), (800320, 3308290)]]), NX, NY, CELL, X0, Y0)          # the back levee met the river levee here
    return dict(ground=ground.astype('f4'), start=start.astype('f4'), live=live, bu=bu & far(xu, yu) | ju, bv=bv & far(xv, yv) | jv, corner=np.array([X0, Y0]), cell=CELL, breach=BREACH, flow=record(folder))


if __name__ == '__main__':
    (HERE / 'data').mkdir(exist_ok=True); g = build(sys.argv[1]); np.savez_compressed(HERE / 'data' / 'ground-1927.npz', **g); print({k: getattr(v, 'shape', v) for k, v in g.items()}, (g['live'] == 1).sum() * .01, 'km2')
