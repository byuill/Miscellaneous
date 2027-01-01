import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE))
import tune
from river import CFS, FT, OUTLETS, River


@pytest.fixture(scope='module')
def R():
    return River()


def test_water_is_conserved(R):
    q = 1.5e6 * CFS; r = R.solve(q, [[], [(81.5, 1000.)], [(150., 500.), (90., 800., 'west')]]); assert r['miss'] < .5 and np.allclose(r['flow'][-1], q, atol=1); top = R.mile > 60
    for j in range(3):
        assert r['flow'][top, j][0] + r['crevasse'][j].sum() * (1 if j else 0) == pytest.approx(q, rel=1e-4)


def test_it_matches_the_exact_answer_in_a_plain_channel(R):
    S = River(); n = len(S.mile); h = S.level - (-15.); w = 800.; S.T = dict(area_channel=np.tile(w * np.clip(h, 0, None), (n, 1)), area_bank=np.zeros((n, len(h))), carry_channel=np.tile(w * np.clip(h, 0, None) ** (5 / 3), (n, 1)), carry_bank=np.zeros((n, len(h))), top=np.full((n, len(h)), w)); S.tune(n=[.025] * 5, ease=0., clog=0., gulf=0., gulf_rise=0.); q = 20000.; r = S.solve(q, outlets=False); y = 0.
    for _ in range((n - 1) * 10):          # the same equation in 20 m steps
        d = y + 15; u = q / w / d; y += 20 * (.025 * u) ** 2 / d ** (4 / 3) / (1 - u * u / 9.81 / d)
    assert r['level'][-1, 0] == pytest.approx(y, abs=.01)


def test_taking_water_out_lowers_the_river_everywhere_above_sea_level(R):
    r = R.solve(1.5e6 * CFS, [[], [(81.5, 1000.)]]); d = r['level'][:, 0] - r['level'][:, 1]; on = R.mile > 30; assert d[on].min() > 0 and 78 < R.mile[d.argmax()] < 86


def test_above_the_city_the_place_does_not_matter_to_the_city(R):
    q = 1.5e6 * CFS; v = [float(np.ptp(R.at(R.solve(np.array([q, q]), fixed=[(m, np.array([0., 7000.]))])['level'], 102.8))) for m in (110., 160., 210.)]; assert max(v) - min(v) < .005 and v[0] > .4


def test_close_gaps_share_and_far_gaps_do_not(R):
    one, close, far = (R.solve(1.5e6 * CFS, [c])['crevasse'].sum() for c in ([(105., 1000.)], [(105., 500.), (105.3, 500.)], [(100., 500.), (110., 500.)])); assert close == pytest.approx(one, rel=.12) and far > 1.15 * one


def test_openings_it_was_not_tuned_to(R):
    for y in ('2018', '2019', '2020'):
        t = [d for d in tune.rows() if d['case'] == y and 40 < d['mile'] < 180]; r = R.solve(t[0]['flow'], fixed=[(tune.SPILLWAY, t[0]['out'])]); e = [R.at(r['level'], d['mile'])[0] / FT - d['ft'] for d in t]; assert np.sqrt(np.mean(np.square(e))) < .8


def test_levees_rise_upriver_and_outlets_add_up():
    R = River(); k = (R.mile > 45) & (R.mile < 229)
    for c in (R.west, R.east):
        assert np.isfinite(c[k]).all() and np.corrcoef(R.mile[k], c[k])[0, 1] > .98
    assert 1 - np.prod([1 - f for _, f in OUTLETS]) == pytest.approx(.448, abs=.02)


def test_the_web_page_gives_the_same_answer(R):
    js = f"""const fs=require('fs');require('{HERE}/page/solver.js');const S=globalThis.RiverSolver,R=S.unpack(JSON.parse(fs.readFileSync('{HERE}/page/river.json')));const r=S.solve(R,{1.5e6 * CFS},[{{mile:81.5,width:1000,side:'east'}},{{mile:150,width:400,side:'west'}}]);console.log(JSON.stringify([...r.level]))"""
    a = np.array(json.loads(subprocess.run(['node', '-e', js], check=True, capture_output=True, text=True).stdout)); b = R.solve(1.5e6 * CFS, [(81.5, 1000., 'east'), (150., 400., 'west')])['level'][:, 0]; assert abs(a - b).max() < .02
