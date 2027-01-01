import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).parents[1]))
import fine
import splay


def small(folder, days=.3, save=.1, stop=None, tall=99., tc=5., edge=None):
    """A river behind a levee that is cut, above a flat marsh, on 40 x 30 cells of 25 m."""
    folder.mkdir(exist_ok=True); nx, ny, dx = 40, 30, 25.; c = fine.case(); z = np.full((ny, nx), .4, 'f4'); z[:10] = -.3; live = np.ones((ny, nx), 'u1'); live[[0, -1]] = live[:, [0, -1]] = 0; live[0, 1:-1] = 2; z[-4:-2] = 6; live[-2, 1:-1] = 3; z[-2] = -1; wall = np.flatnonzero(z == 6); s = (wall % nx - nx / 2 + .5) * dx
    with open(folder / 'settings.txt', 'w') as f:
        print(nx, ny, dx, 10, days, .05, .45, .2, file=f); print(4, 9e-5, 1, file=f); [print(*k, file=f) for k in splay.classes(c)]; print(2, 1e-3, 152, file=f); print(3, 300, 300, 2, 10, 2.5, 0, 0, 0, 1.5, 2500, file=f); print(*[0] * 11, .08, 0, 0, -10, 0, file=f); print(2, file=f); print('0 0 4.5 1\n99 0 4.5 1', file=f); print(len(wall), file=f); [print(a, b, file=f) for a, b in zip(wall, s)]; print(tc, 1.5e-3, 1300, tall, save, 50, 400, file=f)
    with open(folder / 'ground.bin', 'wb') as f:
        for a in (z, np.full_like(z, .04), np.full_like(z, .0111), np.where(live == 3, 4.5, .2)):
            a.astype('f4').tofile(f)
        for a in (live, np.zeros((ny, nx + 1)), np.zeros((ny + 1, nx)), z > 1):
            a.astype('u1').tofile(f)
    return folder


def go(folder, *more):
    subprocess.run([str(splay.program()), *[str(folder / k) for k in ('settings.txt', 'ground.bin', 'out')], *more], check=True, env=dict(os.environ, OMP_NUM_THREADS='1'), stdout=subprocess.DEVNULL); a = np.fromfile(folder / 'out.end', 'f4').reshape(-1, 30, 40); return a, np.loadtxt(folder / 'out.log', ndmin=2)


def test_mud_from_the_river_is_all_accounted_for(tmp_path):
    a, log = go(small(tmp_path)); last = log[-1]; assert last[1] > 300 and last[8] > 0 and abs((last[9] + last[10] + last[11]) / last[8] - 1) < .002


def test_the_hole_widens_when_banks_may_cave_and_ground_is_only_moved(tmp_path):
    a, still = go(small(tmp_path / 'a')); b, caving = go(small(tmp_path / 'b', tall=1.)); assert still[-1, 2] == pytest.approx(300, abs=30) and caving[-1, 2] > still[-1, 2] + 40
    c, _ = go(small(tmp_path / 'c', tall=1., tc=1e9)); moved = (c[0] - c[1]) - sum(c[6 + k] / d for k, d in enumerate((1590, 850, 500, 500))); blown = moved[-4:-2, 14:26]; assert (moved < -.5).sum() > blown.size          # banks fell beyond the blasted part


def test_a_stopped_run_carries_on_to_the_same_answer(tmp_path):
    whole, log = go(small(tmp_path / 'a')); f = small(tmp_path / 'b', days=.3); p = subprocess.Popen([str(splay.program()), *[str(f / k) for k in ('settings.txt', 'ground.bin', 'out')]], env=dict(os.environ, OMP_NUM_THREADS='1'), stdout=subprocess.DEVNULL)
    while not (f / 'out.state').exists() and p.poll() is None:
        pass
    p.kill(); p.wait(); (f / 'out.end').unlink(missing_ok=True); again, log2 = go(f); assert len(log) == len(log2) and np.allclose(whole[0], again[0], atol=.02) and log2[-1, 8] == pytest.approx(log[-1, 8], rel=.01)
    assert len(list(splay.frames(f))) == len(list(splay.frames(tmp_path / 'a')))


def test_mistakes_are_named():
    with pytest.raises(ValueError, match='Unknown'):
        fine.case(speed=1)
    with pytest.raises(ValueError, match='divide'):
        fine.case(cell=30.)


def test_distance_along_the_levee():
    s, t = fine.along(np.array([798720., 797680.]), np.array([307560. + 3e6, 3307390. + 100])); assert abs(s[0]) < 1 and abs(t[0]) < 1 and s[1] < -1000 and t[1] > 90
