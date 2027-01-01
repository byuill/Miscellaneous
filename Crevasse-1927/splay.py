"""Blast to splay: the Caernarvon crevasse of 1927.

python splay.py run FOLDER [--breach] [--set name=value ...]     run a case and compare it with the cores
python splay.py compare FOLDER                                   compare again
"""
import argparse
import json
import math
import os
import subprocess
import tempfile
from pathlib import Path

import numpy as np

import cores

HERE = Path(__file__).parent
DEFAULT = dict(
    cell=100., speedup=10., frame=1., cfl=.45, edge=.2,                                    # m; bed change sped up; days between frames; sea level at the edge, m
    flow='tulane', flow_scale=1., days=80.,                                                # 'tulane': Corps measurements, 80 days. 'day': 7,800 m3/s average over 108 days
    marsh_n=0.081, swamp_n=0.051, land_n=.05, water_n=.02, soil_n=0.0111, swamp_width=2000.,    # drag of plants and ground; soil_n is the part that pushes on the mud
    sediment=0.80, sand=.10, silt=0.34, floc=0.20,                                           # kg/m3 in the river; shares; the rest is loose clay
    silt_ws=7.9e-04, floc_ws=1.3e-4, clay_ws=1e-6, sand_ws=6e-3, mud_tc=0.19, mud_rate=1e-3,   # m/s; N/m2; kg/m2/s
    soil_tc=2., soil_rate=1e-3, sand_scale=1.,
    breach=False, width=2000., first=305., blasted=1000., blast_start=2., blast_days=10., floor=2.5, deepest=1., widen=20., deepen=.2, hold=1.5, widest=2500., river=.8,          # m; m a day; m/s
    years=False, sink=.010, peat=.007, grow=2., pack=.3, pack_years=10., close=1e9, quiet=1000., quiet_flow=500., stage=1.463e-4, reach_area=1.04e8, reach_depth=20., slack=.5, bank=2.5, bottom=-10., dams=.5,
    cut=0., cut_width=400., to_bay=False, keep=0.)          # decades: m a year; years; m


def case(**changes):
    bad = set(changes) - set(DEFAULT)
    if bad:
        raise ValueError(f'Unknown setting: {", ".join(sorted(bad))}. Choose from: {", ".join(DEFAULT)}')
    c = dict(DEFAULT, **changes)
    if not 0 <= c['sand'] + c['silt'] + c['floc'] <= 1:
        raise ValueError('sand, silt and floc are shares of the mud and must add to 1 or less')
    if c['cell'] not in (200, 100, 50, 25):
        raise ValueError('cell must be 200, 100, 50 or 25 m')
    if c['speedup'] < 1 or c['days'] <= 0 or c['frame'] <= 0:
        raise ValueError('speedup must be 1 or more, and days and frame above 0')
    return c


def program():
    source = HERE / 'splay.c'; out = Path(tempfile.gettempdir()) / f'splay-{int(source.stat().st_mtime)}'
    if not out.exists():
        subprocess.run(['gcc', '-O3', '-march=native', '-ffast-math', '-fno-finite-math-only', '-fopenmp', '-fno-math-errno', str(source), '-o', str(out), '-lm'], check=True)
    return out


CUT = np.array([(798720, 3307500), (799700, 3306300), (800500, 3304100), (802900, 3301100), (804300, 3300300)], float)          # a lead channel from the breach to Lake Lery, along the old canal


TO_BAY = np.array([(809500, 3300500), (810800, 3297000), (816000, 3296700), (820000, 3295500), (825000, 3295000)], float)          # and on from the lake to open water


def coarse(g):
    """The same ground on 200 m cells: twice as rough a picture, about eight times faster."""
    z, live, bu, bv = g['ground'], g['live'], g['bu'], g['bv']; ny, nx = z.shape; box = lambda a: a.reshape(ny // 2, 2, nx // 2, 2)
    on = box((live > 0).astype('f4')).sum((1, 3)); new = np.where(on >= 2, 1, 0).astype('u1'); new[(box(live == 2).any((1, 3)))] = 2; ground = box(np.where(live > 0, z, 0)).sum((1, 3)) / np.maximum(on, 1); a = bu[:, ::2].copy(); a[:, 1:] |= bu[:, 1::2]; b = bv[::2].copy(); b[1:] |= bv[1::2]          # a levee inside a coarse cell moves to its edge
    return dict(g, ground=ground.astype('f4'), live=new, bu=a[::2] | a[1::2], bv=b[:, ::2] | b[:, 1::2], cell=200.)


def ground(c):
    """The 1927 ground on the case's cells, with plants and the breach line."""
    g = dict(np.load(HERE / 'data' / 'ground-1927.npz')); g = coarse(g) if c['cell'] > g['cell'] else g; k = int(round(g['cell'] / c['cell'])); live, z = g['live'], g['ground']; out = dict(corner=g['corner'], breach=g['breach'], flow=g['flow'])
    from scipy.ndimage import distance_transform_edt
    marsh = (z > -.6) & (z < 1.2); swamp = marsh & (distance_transform_edt(~((z >= 1.2) & (live > 0))) * g['cell'] < c['swamp_width'])
    n = np.where(z <= -.6, c['water_n'], np.where(swamp, c['swamp_n'], np.where(marsh, c['marsh_n'], c['land_n']))); up = lambda a: np.kron(a, np.ones((k, k), a.dtype)); fine = up(live); ny, nx = fine.shape
    if k > 1:                                                                               # only the outermost ring holds the sea level
        inner = np.zeros_like(fine, bool); inner[1:-1, 1:-1] = True; fine[inner & (fine == 2)] = 1; ring = ~inner; fine[ring & (up(live) != 2)] = 0
    z, n = up(z), up(n)
    if c['cut']:
        X, Y = np.meshgrid(g['corner'][0] + (np.arange(nx) + .5) * c['cell'], g['corner'][1] + (np.arange(ny) + .5) * c['cell']); d = np.min([np.hypot(X - a - t * (b - a), Y - e - t * (f - e)) for way in [np.r_[CUT, TO_BAY] if c['to_bay'] else CUT] for (a, e), (b, f) in zip(way, way[1:]) for t in np.linspace(0, 1, 60)], 0); inside = d <= max(c['cut_width'], c['cell'] * 1.01) / 2; z = np.where(inside, np.minimum(z, -c['cut']), z); n = np.where(inside, c['water_n'], n)
    bu, bv = np.zeros((ny, nx + 1), 'u1'), np.zeros((ny + 1, nx), 'u1'); bu[:, ::k] = np.repeat(g['bu'], k, 0); bv[::k] = np.repeat(g['bv'], k, 1)
    X, Y = np.meshgrid(g['corner'][0] + (np.arange(nx) + .5) * c['cell'], g['corner'][1] + (np.arange(ny) + .5) * c['cell']); B = g['breach']; s = np.r_[0, np.cumsum(np.hypot(*np.diff(B, axis=0).T))]; q = np.arange(-c['widest'] / 2, c['widest'] / 2 + 1, c['cell'] / 4)
    line = np.c_[[np.interp(q + s[1], s, B[:, i]) + np.where(q + s[1] > s[-1], (q + s[1] - s[-1]) * [.888, .457][i], 0) + np.where(q + s[1] < 0, (q + s[1]) * [.987, .161][i], 0) for i in (0, 1)]].T
    cells = {}
    for (a, b), d in zip(line, q):                                                          # the first land cell south of the levee line
        i, j = int((a - g['corner'][0]) // c['cell']), int((b - g['corner'][1]) // c['cell'])
        while j > 0 and fine[j, i] != 1:
            j -= 1
        t = j * nx + i
        if t not in cells or abs(d) < abs(cells[t]):
            cells[t] = d
    return dict(out, x=X, y=Y, z=z.astype('f4'), man=n.astype('f4'), live=fine.astype('u1'), bu=bu, bv=bv, opening=cells, swamp=up(swamp))


def decades(c, g):
    """The whole river (m3/s) and its mud, from April 29, 1927. The level follows from the flow, less what the breach takes."""
    a = np.loadtxt(HERE / 'data' / 'river-1927-2011.csv', delimiter=',', skiprows=1); f = g['flow']; day = a[:, 0]; flow = a[:, 1] / c['stage']; flow += np.interp(day, f[:, 0], f[:, 1], right=0)          # in 1927 the gauge had already dropped
    year = 1927.33 + day / 365.25; dams = np.interp(year, [1950, 1965], [1, c['dams']]); return np.c_[day, flow, a[:, 1] * c['river'], dams * np.clip(flow / 30000, .2, 1.2) ** .5]          # muddier in flood; about half as muddy after the Missouri dams


def record(c, g):
    """Day after April 29, flow (m3/s) and river level at the breach (m)."""
    if c['years']:
        return decades(c, g)
    stage = np.loadtxt(HERE / 'data' / 'stage-1927.csv', delimiter=',', skiprows=1); t = np.arange(0, c['days'] + .01, .5)
    level = np.interp(t + 119, stage[:, 0], stage[:, 1]) * c['river']; f = g['flow']; q = np.interp(t, f[:, 0], f[:, 1])
    if c['flow'] == 'day':                                                                  # same shape, stretched to 108 days and raised to their average
        q = np.interp(t * 80 / 108, f[:, 0], f[:, 1]); q *= 7800 / q.mean() if c['days'] == 108 else 7800 / np.interp(np.arange(0, 80, .1), f[:, 0], f[:, 1]).mean()
    return np.c_[t, q * c['flow_scale'], level, np.ones(len(t))]


def classes(c):
    """settling speed, critical push, pick-up rate, density in place (kg/m3), river concentration."""
    clay = 1 - c['sand'] - c['silt'] - c['floc']; return [(c[f'{k}_ws'], c['mud_tc'], c['mud_rate'], d, c['sediment'] * s) for k, d, s in (('sand', 1590, c['sand']), ('silt', 850, c['silt']), ('floc', 500, c['floc']), ('clay', 500, clay))]


def run(folder, threads=2, **changes):
    c = case(**changes); folder = Path(folder); folder.mkdir(parents=True, exist_ok=True); g = ground(c); ny, nx = g['z'].shape; r = record(c, g); s = classes(c)
    with open(folder / 'settings.txt', 'w') as f:
        print(nx, ny, c['cell'], c['speedup'], c['days'], c['frame'], c['cfl'], c['edge'], file=f); print(len(s), 9e-5, c['sand_scale'], file=f); [print(*k, file=f) for k in s]; print(c['soil_tc'], c['soil_rate'], 152, file=f)
        print(2 if c['years'] else int(c['breach']), c['first'] if c['breach'] or c['years'] else c['width'], c['blasted'], c['blast_start'], c['blast_days'], c['floor'], c['deepest'], c['widen'], c['deepen'], c['hold'], c['widest'], file=f); print(c['sink'], c['peat'], c['grow'], c['pack'], c['pack_years'], c['close'], c['quiet'], c['quiet_flow'], c['stage'] * c['river'], c['reach_area'], c['reach_depth'], c['marsh_n'], c['slack'], c['bank'], c['bottom'], c['keep'], file=f); print(len(r), file=f); np.savetxt(f, r, '%.4f'); print(len(g['opening']), file=f); [print(a, b, file=f) for a, b in g['opening'].items()]
    with open(folder / 'ground.bin', 'wb') as f:
        for a in (g['z'], g['man'], np.minimum(g['man'], c['soil_n']), np.full_like(g['z'], c['edge'])):
            a.astype('f4').tofile(f)
        for a in (g['live'], g['bu'], g['bv']):
            a.astype('u1').tofile(f)
    (folder / 'case.json').write_text(json.dumps(c, indent=1))
    subprocess.run([str(program()), str(folder / 'settings.txt'), str(folder / 'ground.bin'), str(folder / 'out')], check=True, env=dict(os.environ, OMP_NUM_THREADS=str(threads)), stdout=subprocess.DEVNULL); return result(folder)


def result(folder):
    folder = Path(folder); c = json.loads((folder / 'case.json').read_text()); nx, ny = map(int, (folder / 'settings.txt').open().readline().split()[:2]); a = np.fromfile(folder / 'out.end', 'f4').reshape(-1, ny, nx)
    return dict(case=c, z=a[0], z0=a[1], h=a[2], soil=a[3], push=a[4], fast=a[5], bed=a[6:], mud=a[6:].sum(0), log=np.loadtxt(folder / 'out.log', ndmin=2), corner=np.load(HERE / 'data' / 'ground-1927.npz')['corner'])


def frames(folder):
    folder = Path(folder); nx, ny = map(int, (folder / 'settings.txt').open().readline().split()[:2])
    with open(folder / 'out.frames', 'rb') as f:
        while (head := np.fromfile(f, 'f8', 4)).size == 4:
            a = np.fromfile(f, 'f4', 8 * nx * ny).reshape(8, ny, nx); yield dict(day=head[0], flow=head[1], width=head[2], floor=head[3], h=a[0], u=a[1], v=a[2], speed=np.hypot(a[1], a[2]), mud=a[3], bed=a[4], soil=a[5], z=a[6], plant=a[7])


def compare(r):
    """Thickness at each core, area, mass and share trapped. Model mass becomes thickness with the density measured in the cores."""
    t = cores.table(); c = r['case']; e = c['cell']; d = np.array([k['distance_m'] for k in t], float); seen = np.array([k['thickness_cm'] for k in t], float); solid = cores.density(d) * cores.mineral(d); w = max(1, round(150 / e)); made = []
    for k, s in zip(t, solid):
        i, j = int((k['east'] - r['corner'][0]) // e), int((k['north'] - r['corner'][1]) // e); made.append(100 * float(np.median(r['mud'][j - w:j + w + 1, i - w:i + w + 1])) / s)
    made = np.array(made); ny, nx = r['mud'].shape; X, Y = np.meshgrid(r['corner'][0] + (np.arange(nx) + .5) * e, r['corner'][1] + (np.arange(ny) + .5) * e); far = np.hypot(X - cores.START[0], Y - cores.START[1]); thick = 100 * r['mud'] / (cores.density(far) * np.maximum(cores.mineral(far), .7)); last = r['log'][-1]; miss = made - seen
    return dict(typical_miss_cm=float(np.sqrt((miss ** 2).mean())), bias_cm=float(miss.mean()), skill=float(1 - (miss ** 2).sum() / (seen ** 2).sum()), match=float(np.corrcoef(made, seen)[0, 1]), area_over_2cm_km2=float((thick >= 2).sum() * e * e / 1e6), mud_in_kg=float(last[8]), mud_left_kg=float(last[9]), trapped=float(last[9] / last[8]), soil_lost_kg=float(last[12]), balance=float((last[9] + last[10] + last[11]) / last[8] - 1), water_m3=float(last[6]), peak_flow=float(r['log'][:, 1].max()), width=float(last[2]), deepest_m=float(np.percentile(r['log'][:, 5], 100)), model_cm=made.round(1).tolist(), core_cm=seen.tolist(), distance_m=d.tolist())


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); p.add_argument('do', choices=('run', 'compare')); p.add_argument('folder'); p.add_argument('--breach', action='store_true'); p.add_argument('--set', nargs='*', default=[]); p.add_argument('--threads', type=int, default=2); a = p.parse_args()
    ch = {k: (v if k == 'flow' else float(v)) for k, v in (s.split('=') for s in a.set)}
    if a.breach:
        ch['breach'] = True
    r = run(a.folder, a.threads, **ch) if a.do == 'run' else result(a.folder); out = compare(r); (Path(a.folder) / 'compare.json').write_text(json.dumps(out, indent=1)); print(json.dumps({k: v for k, v in out.items() if not isinstance(v, list)}, indent=1))


if __name__ == '__main__':
    main()
