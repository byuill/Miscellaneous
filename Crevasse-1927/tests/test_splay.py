import math
import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).parents[1]))
import cores
import splay

gcc = pytest.mark.skipif(not shutil.which('gcc'), reason='needs gcc')
STILL = [(6e-3, .15, 1e-3, 1590, 0.), (5e-4, .15, 1e-3, 850, 0.)]


def solve(folder, z, level, n, dx, days, live=None, flow=0., cells=(), sediment=STILL, soil=(99, 0, 152), edge=0., every=None, soil_n=None, speedup=1.):
    """Runs the solver on any ground, with a steady flow into the given cells."""
    ny, nx = z.shape; live = np.ones(z.shape, 'u1') if live is None else live; man = np.broadcast_to(np.float32(n), z.shape); folder = Path(folder)
    rows = [f'{nx} {ny} {dx} {speedup} {days} {every or days} .45 {edge}', f'{len(sediment)} 9e-5 1', *(' '.join(map(str, k)) for k in sediment), ' '.join(map(str, soil)), '0 1e9 0 0 0 0 0 0 0 1 1e9', '0 0 1 0 1 1e9 1 0 0 1 1 .08 1 2.5 -99 0', '2', f'0 {flow} 0 1', f'{days} {flow} 0 1', str(max(1, len(cells))), *(f'{c} 0' for c in (cells or [nx * (ny // 2) + 1]))]
    (folder / 's.txt').write_text('\n'.join(rows))
    with open(folder / 'g.bin', 'wb') as f:
        for a in (z, man, man if soil_n is None else np.full(z.shape, soil_n), np.broadcast_to(level, z.shape)):
            np.asarray(a, 'f4').tofile(f)
        for a in (live, np.zeros((ny, nx + 1)), np.zeros((ny + 1, nx))):
            np.asarray(a, 'u1').tofile(f)
    subprocess.run([str(splay.program()), str(folder / 's.txt'), str(folder / 'g.bin'), str(folder / 'o')], check=True, stdout=subprocess.DEVNULL, env=dict(os.environ, OMP_NUM_THREADS='1')); a = np.fromfile(folder / 'o.end', 'f4').reshape(-1, ny, nx)
    return dict(z=a[0], h=a[2], soil=a[3], fast=a[5], bed=a[6:], log=np.loadtxt(folder / 'o.log', ndmin=2))


@gcc
def test_a_dam_break_matches_the_exact_answer(tmp_path):
    """2 m of water let go onto 0.5 m, no drag (Stoker, 1957)."""
    nx, dx, t = 400, 5., 100.; z = np.zeros((5, nx)); x = (np.arange(nx) + .5) * dx - nx * dx / 2; r = solve(tmp_path, z, np.where(x < 0, 2., .5), 0., dx, t / 86400)
    from scipy.optimize import brentq
    g, a, b = 9.81, 2., .5; c0 = math.sqrt(g * a); speed = lambda h: (h - b) * math.sqrt(g / 2 * (1 / h + 1 / b)); hm = brentq(lambda h: 2 * (c0 - math.sqrt(g * h)) - speed(h), b + 1e-6, a); um = speed(hm); front = um * hm / (hm - b)
    exact = np.where(x < -c0 * t, a, np.where(x < (um - math.sqrt(g * hm)) * t, (2 * c0 - x / t) ** 2 / 9 / g, np.where(x < front * t, hm, b))); assert abs(r['h'][2] - exact)[1:-1].mean() < .02 and x[1 + np.argmax(r['h'][2, 1:] < (hm + b) / 2)] / t == pytest.approx(front, rel=.03)


@gcc
def test_a_steady_flow_has_the_manning_depth(tmp_path):
    nx, dx, S, q, n = 200, 50., 5e-4, 1., .04; x = (np.arange(nx) + .5) * dx; z = np.tile(-S * x, (6, 1)); live = np.ones(z.shape, 'u1'); live[:, -1] = 2; by_hand = (q * n / math.sqrt(S)) ** .6
    r = solve(tmp_path, z, z + .3, n, dx, .6, live, q * 4 * dx, [nx * j + 1 for j in range(1, 5)], edge=float(z[0, -1] + by_hand)); assert np.median(r['h'][2, 40:160]) == pytest.approx(by_hand, rel=.02)


@gcc
def test_mud_settles_as_it_should_and_none_is_lost(tmp_path):
    """In a steady flow with nothing picked up, the mud left behind thins out as exp(-w x / q)."""
    nx, dx, S, q, n, w = 200, 50., 1e-4, .8, .04, 5e-4; x = (np.arange(nx) + .5) * dx; z = np.tile(-S * x, (6, 1)); live = np.ones(z.shape, 'u1'); live[:, -1] = 2; h = (q * n / math.sqrt(S)) ** .6
    r = solve(tmp_path, z, z + h, n, dx, 4., live, q * 4 * dx, [nx * j + 1 for j in range(1, 5)], [(6e-3, .15, 1e-3, 1590, 0.), (w, 99, 1e-3, 850, .5)], edge=float(z[0, -1] + h), soil_n=.001, speedup=3.)
    a = r['bed'][1][2]; fit = -np.polyfit(x[20:150], np.log(a[20:150]), 1)[0]; assert fit == pytest.approx(w / q, rel=.05); last = r['log'][-1]; assert (last[9] + last[10] + last[11]) / last[8] == pytest.approx(1, abs=2e-3)


@gcc
def test_mud_stays_down_below_the_critical_push_and_lifts_above_it(tmp_path):
    z = np.zeros((6, 60)); live = np.ones(z.shape, 'u1'); live[:, -1] = 2; left = []
    for q in (.2, 1.5):
        r = solve(tmp_path, z, 1., .02, 50., 1., live, q * 200, [60 * j + 1 for j in range(1, 5)], [(6e-3, .15, 1e-3, 1590, 0.), (5e-4, .15, 1e-3, 850, .3)], edge=1., soil_n=.018); left.append(r['bed'][1][2, 10:50].mean() / r['log'][-1, 8])
    assert left[1] < .1 * left[0]


@gcc
def test_no_mud_is_lost_over_years_and_a_dredged_breach_keeps_flowing(tmp_path):
    flow = {}
    for name, more in (('alone', {}), ('kept', dict(cut=5., floor=-5., deepest=-5., first=400., blasted=400., widen=0., deepen=0., keep=1500.))):
        splay.run(tmp_path / name, 1, years=True, cell=200., speedup=400., days=1100., frame=550., **more); l = np.loadtxt(tmp_path / name / 'out.log'); end = l[-1]; assert (end[9] + end[10] + end[11] + end[16]) / end[8] == pytest.approx(1, abs=.01); flow[name] = l[l[:, 0] > 730, 1].max()
    assert flow['kept'] > 3 * flow['alone'] and flow['kept'] > 200


def test_cores_follow_the_paper():
    m = cores.measured(); t = cores.table(); assert len(m) == 29 and m[:, 1].max() == 42 and len(t) == 27; far = m[m[:, 0] > 1000]; slope, start = np.polyfit(far[:, 0], far[:, 1], 1); assert slope == pytest.approx(-.003, rel=.06) and start == pytest.approx(29.475, rel=.03)
    from math import hypot
    b = np.load(Path(splay.__file__).parent / 'data' / 'ground-1927.npz')['breach']; assert hypot(*(b[-1] - b[0])) == pytest.approx(2000, rel=.12)          # the 2 km opening drawn on their map


@pytest.mark.parametrize('bad, word', [({'speed': 2}, 'Unknown'), ({'sand': 1.2}, 'shares'), ({'cell': 70.}, 'cell'), ({'days': 0}, 'days')])
def test_mistakes_are_named(bad, word):
    with pytest.raises(ValueError, match=word):
        splay.case(**bad)
