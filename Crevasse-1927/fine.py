"""A close-up of the 1927 breach: 20 to 50 m cells over 16 x 10 km, with the river, the levee and the blasting inside the mesh.

python fine.py run FOLDER --parent FOLDER [--set cell=25 ...]     run it (start the same command again to carry on after a stop)
python fine.py compare FOLDER                                     compare with the cores and the flow record
The parent is a finished `python splay.py run FOLDER --breach --set frame=0.5`. It supplies the water level around the edges.
"""
import argparse
import json
import os
import subprocess
from pathlib import Path

import numpy as np
from scipy.interpolate import LinearNDInterpolator, NearestNDInterpolator
from scipy.ndimage import distance_transform_edt, gaussian_filter
from scipy.spatial import cKDTree

import make_ground
import splay

HERE = Path(__file__).parent
BOX = (792500., 3299000., 16000., 10000.)                                                    # west, south, width, height: UTM 15N, m
DEFAULT = dict(splay.DEFAULT, cell=25., frame=.25, breach=True, tulane='/tmp/tulane', parent='',
               levee=75., crest=6., river_bed=-1., relief=.05, patchy=.15, seed=1927.,          # m; random unevenness of the marsh (m) and of its plants (share)
               clay_tc=4.5, clay_rate=1.5e-3, clay_dens=1300., clay_above=.6, tall=1.5, cave=20.,    # N/m2; kg/m2/s; kg/m3; ground higher than this (m) is clay; m; m a day
               save=2.)                                                                     # days between save points


def case(**changes):
    bad = set(changes) - set(DEFAULT)
    if bad:
        raise ValueError(f'Unknown setting: {", ".join(sorted(bad))}. Choose from: {", ".join(DEFAULT)}')
    c = dict(DEFAULT, **changes)
    if not 10 <= c['cell'] <= 50 or BOX[2] % c['cell'] or BOX[3] % c['cell']:
        raise ValueError('cell must be 10 to 50 m and divide 16 km and 10 km evenly, such as 50, 25 or 20')
    return c


def along(X, Y):
    """Distance along the levee from the middle of the breach, and distance out towards the river."""
    B = make_ground.BREACH; way = np.r_[[B[0] - 3000 * np.array([.987, .161])], B, [B[-1] + 3000 * np.array([.888, .457])]]; best = np.full(X.shape, np.inf); s, t = np.zeros(X.shape), np.zeros(X.shape); start = -3000 - np.hypot(*(B[1] - B[0]))
    for a, b in zip(way, way[1:]):
        e = (b - a) / np.hypot(*(b - a)); size = np.hypot(*(b - a)); p = np.clip((X - a[0]) * e[0] + (Y - a[1]) * e[1], 0, size); d = np.hypot(X - a[0] - p * e[0], Y - a[1] - p * e[1]); side = np.sign((Y - a[1]) * e[0] - (X - a[0]) * e[1]); k = d < best
        best[k], s[k], t[k] = d[k], (start + p)[k], (side * d)[k]; start += size
    return s, t


def ground(c):
    """The 1927 ground straight from Tulane's grid (45 to 95 m apart here), joined smoothly, with the levee and a strip of river added."""
    e = c['cell']; nx, ny = int(BOX[2] / e), int(BOX[3] / e); x, y, z, _, dams = make_ground.read(next(Path(c['tulane']).rglob('BRE_C_cut5_div.grd')).parent); k = (x > BOX[0] - 500) & (x < BOX[0] + BOX[2] + 500) & (y > BOX[1] - 500) & (y < BOX[1] + BOX[3] + 500); x, y, z = x[k], y[k], z[k]
    X, Y = np.meshgrid(BOX[0] + (np.arange(nx) + .5) * e, BOX[1] + (np.arange(ny) + .5) * e); P = np.c_[X.ravel(), Y.ravel()]; near = cKDTree(np.c_[x, y]).query(P)[0].reshape(X.shape); Z = LinearNDInterpolator(np.c_[x, y], z)(P).reshape(X.shape); Z = np.where(np.isfinite(Z), Z, NearestNDInterpolator(np.c_[x, y], z)(P).reshape(X.shape))
    deep = np.c_[x, y][z < -1]; depth = z[z < -1]; pairs = cKDTree(deep).query_pairs(135, output_type='ndarray'); thin = pairs[np.hypot(*(deep[pairs[:, 0]] - deep[pairs[:, 1]]).T) > 1]          # canals one grid cell wide: joined up as 50 m channels
    w = np.linspace(0, 1, 14)[:, None]; A, D = (deep[thin[:, 0]][None] * (1 - w[..., None]) + deep[thin[:, 1]][None] * w[..., None]).reshape(-1, 2), (depth[thin[:, 0]] * (1 - w) + depth[thin[:, 1]] * w).ravel(); d, n = cKDTree(A).query(P, distance_upper_bound=max(25., .71 * e)); hit = np.isfinite(d); Z = Z.ravel(); Z[hit] = np.minimum(Z[hit], D[n[hit]]); Z = Z.reshape(X.shape)
    live = (near < 90).astype('u1'); s, t = along(X, Y); B = make_ground.BREACH; reach = c['widest'] / 2; live[(X > B[0, 0] - 1500) & (X < B[-1, 0] + 400) & (t > 0)] = 0
    wall = (t > 0) & (t <= c['levee']) & (abs(s) <= reach); river = (t > c['levee']) & (t <= c['levee'] + 3 * e) & (abs(s) <= reach); gap = (abs(s) <= reach) & (t <= 0) & (t > -150); live[wall | gap] = 1; live[river] = 3
    marsh = (Z > -.6) & (Z < 1.2) & (live == 1) & ~wall; swamp = marsh & (distance_transform_edt(~((Z >= 1.2) & (live > 0))) * e < c['swamp_width']); man = np.where(Z <= -.6, c['water_n'], np.where(swamp, c['swamp_n'], np.where(marsh, c['marsh_n'], c['land_n'])))
    rng = np.random.default_rng(int(c['seed'])); m = int(40); size = (int(BOX[3] / m) + 2, int(BOX[2] / m) + 2)          # the same bumps whatever the cells
    def bumps():
        a = gaussian_filter(rng.normal(size=size), 1.); a /= a.std(); from scipy.ndimage import map_coordinates; return np.clip(map_coordinates(a, [(Y - BOX[1]) / m, (X - BOX[0]) / m], order=1, mode='nearest'), -2, 2)
    one, two = bumps(), bumps(); Z = np.where(marsh, Z + c['relief'] * one, Z); man = np.where(marsh, man * (1 + c['patchy'] * two), man)
    Z = np.where(wall, c['crest'], np.where(river, c['river_bed'], Z)); man = np.where(wall, .025, np.where(river, c['water_n'], man)); clay = ((Z > c['clay_above']) | (wall) | ((t <= 0) & (t > -200) & (abs(s) <= reach))).astype('u1')
    ring = np.zeros(X.shape, bool); ring[[0, -1]] = ring[:, [0, -1]] = True; live[ring & (live == 1)] = 2; live[ring & (live == 3)] = 0
    bu, bv = make_ground.crossed(dams, nx, ny, e, BOX[0], BOX[1]); off = lambda x, y: np.hypot(x - B[1, 0], y - B[1, 1]) > 1560; xu, yu = np.meshgrid(BOX[0] + np.arange(nx + 1) * e, BOX[1] + (np.arange(ny) + .5) * e); xv, yv = np.meshgrid(BOX[0] + (np.arange(nx) + .5) * e, BOX[1] + np.arange(ny + 1) * e)
    ju, jv = make_ground.crossed(np.array([[B[-1] + (0, 60), (800020, 3308230)], [(800020, 3308230), (800320, 3308290)]]), nx, ny, e, BOX[0], BOX[1]); q = np.flatnonzero(wall)
    return dict(x=X, y=Y, z=Z.astype('f4'), man=man.astype('f4'), live=live, clay=clay, bu=bu & off(xu, yu) | ju, bv=bv & off(xv, yv) | jv, opening=dict(zip(q.tolist(), s.ravel()[q].round(1).tolist())), s=s, t=t, corner=np.array(BOX[:2]), flow=np.load(HERE / 'data' / 'ground-1927.npz')['flow'])


def edges(c, g, path):
    """Water level at the outer ring through time, from the 100 m run."""
    p = Path(c['parent']); e = json.loads((p / 'case.json').read_text())['cell']; corner = np.load(HERE / 'data' / 'ground-1927.npz')['corner']; cells = np.flatnonzero(g['live'] == 2); i, j = ((g['x'].ravel()[cells] - corner[0]) // e).astype(int), ((g['y'].ravel()[cells] - corner[1]) // e).astype(int)
    day, level = [], []
    for f in splay.frames(p):
        day.append(f['day']); level.append((f['h'] + f['z'])[j, i])
    with open(path, 'wb') as f:
        np.array([len(day), len(cells)], 'i4').tofile(f); np.array(day, 'f8').tofile(f); cells.astype('i4').tofile(f); np.array(level, 'f4').tofile(f)


def prepare(folder, c):
    folder = Path(folder); folder.mkdir(parents=True, exist_ok=True); g = ground(c); ny, nx = g['z'].shape; r = splay.record(c, g); s = splay.classes(c)
    with open(folder / 'settings.txt', 'w') as f:
        print(nx, ny, c['cell'], c['speedup'], c['days'], c['frame'], c['cfl'], c['edge'], file=f); print(len(s), 9e-5, c['sand_scale'], file=f); [print(*k, file=f) for k in s]; print(c['soil_tc'], c['soil_rate'], 152, file=f)
        print(3, c['first'], c['blasted'], c['blast_start'], c['blast_days'], c['floor'], 0, 0, 0, c['hold'], c['widest'], file=f); print(*[0] * 11, c['marsh_n'], 0, 0, c['bottom'], 0, file=f); print(len(r), file=f); np.savetxt(f, r, '%.4f'); print(len(g['opening']), file=f); [print(a, b, file=f) for a, b in g['opening'].items()]
        print(c['clay_tc'], c['clay_rate'], c['clay_dens'], c['tall'], c['save'], c['levee'], c['cave'], file=f)
    with open(folder / 'ground.bin', 'wb') as f:
        for a in (g['z'], g['man'], np.minimum(g['man'], c['soil_n']), np.where(g['live'] == 3, r[0, 2], c['edge'])):
            a.astype('f4').tofile(f)
        for a in (g['live'], g['bu'], g['bv'], g['clay']):
            a.astype('u1').tofile(f)
    if c['parent']:
        edges(c, g, folder / 'edges.bin')
    (folder / 'case.json').write_text(json.dumps(c, indent=1)); return g


def run(folder, threads=2, **changes):
    folder = Path(folder); c = case(**changes)
    if not (folder / 'out.state').exists() or json.loads((folder / 'case.json').read_text()) != c:          # otherwise carry on from the save point
        (folder / 'out.state').unlink(missing_ok=True); prepare(folder, c)
    subprocess.run([str(splay.program()), *[str(folder / k) for k in ('settings.txt', 'ground.bin', 'out')], *([str(folder / 'edges.bin')] if c['parent'] else [])], check=True, env=dict(os.environ, OMP_NUM_THREADS=str(threads))); return result(folder)


def result(folder):
    return dict(splay.result(folder), corner=np.array(BOX[:2]))


def compare(r):
    """As splay.compare, for the cores inside the box, plus the match to the measured flow."""
    import cores
    table = cores.table; e = r['case']['cell']; ny, nx = r['mud'].shape; cores.table = lambda: [k for k in table() if 300 < k['east'] - BOX[0] < BOX[2] - 300 and 300 < k['north'] - BOX[1] < BOX[3] - 300]
    try:
        out = splay.compare(r)
    finally:
        cores.table = table
    log = r['log']; f = np.load(HERE / 'data' / 'ground-1927.npz')['flow']; day = np.arange(.5, log[-1, 0], .5); model = np.interp(day, log[:, 0], log[:, 1]); seen = np.interp(day, f[:, 0], f[:, 1]); edge = np.zeros((ny, nx), bool); edge[1:-1, 1:-1] = True
    return dict(out, cores_used=len(out['core_cm']), record_peak=float(f[:, 1].max()), record_water_m3=float(np.trapezoid(seen, day) * 86400), flow_miss=float(np.sqrt(((model - seen) ** 2).mean())), day_of_peak=float(log[log[:, 1].argmax(), 0]), lowest_floor_m=float(log[:, 3].min()), deepest_cut_m=float((r['z0'] - r['z'])[edge].max()))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); p.add_argument('do', choices=('run', 'compare')); p.add_argument('folder'); p.add_argument('--parent', default=''); p.add_argument('--set', nargs='*', default=[]); p.add_argument('--threads', type=int, default=2); a = p.parse_args()
    ch = {k: (v if k in ('flow', 'tulane') else float(v)) for k, v in (s.split('=') for s in a.set)}; r = run(a.folder, a.threads, parent=a.parent, **ch) if a.do == 'run' else result(a.folder); out = compare(r)
    (Path(a.folder) / 'compare.json').write_text(json.dumps(out, indent=1)); print(json.dumps({k: v for k, v in out.items() if not isinstance(v, list)}, indent=1))


if __name__ == '__main__':
    main()
