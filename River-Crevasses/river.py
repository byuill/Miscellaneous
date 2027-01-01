"""Water levels along the lowermost Mississippi, Gulf to Red River Landing, with crevasses anywhere, in any number and size.

python river.py --flow 1500000 --crevasse 81.5:1070 --crevasse 128:600:west:3          river mile : width (m) [: side [: floor, m above sea level]]

The river is steady, solved from the Gulf upstream across sections every 200 m (standard step, energy equation, Manning friction). The flow through a
crevasse depends on the river level beside it, its width, and the land behind it, which backs the water up (see `through`). All crevasses, the
natural outlets and the river are solved together. Many cases run at once.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter1d

HERE = Path(__file__).parent
FT, CFS, MILE, G = .3048, .028316847, 1609.344, 9.81
PLACES = {'Venice': 10.7, 'Empire': 29.5, 'Pointe a la Hache': 48.7, 'Caernarvon': 81.5, 'New Orleans': 102.8, 'Bonnet Carre': 128., 'Reserve': 138.7, 'Donaldsonville': 173.6, 'Baton Rouge': 228.4, 'Red River Landing': 302.4}
# Natural and built outlets near the mouth: mile, share of the river arriving there. They add up to 45 % of the flow (Allison et al. 2012). How that splits is partly assumed.
OUTLETS = ((44., .01), (38., .03), (20., .07), (11.5, .109), (10.5, .12), (4.7, .09), (3., .158))
SETTINGS = json.loads((HERE / 'data' / 'settings.json').read_text()) if (HERE / 'data' / 'settings.json').exists() else {}
DEFAULT = dict(n=[.020, .020, .020, .020, .020], bank_n=.09, gulf=.45, gulf_rise=.0, ease=.0, clog=.0, loss=(.1, .3), weir=1.7, spread=17., spread_power=.62, back=.6, apart=3000.) | SETTINGS
KNOTS = np.array([0., 45., 97., 165., 228., 304.])


class River:
    def __init__(self, every=1, **change):
        d = np.load(HERE / 'data' / 'river.npz'); pick = lambda k: d[k][::every].astype(float); self.set = {**DEFAULT, **change}
        self.mile, self.lon, self.lat, self.curve, self.width, self.bed = (pick(k) for k in ('mile', 'lon', 'lat', 'curve', 'width', 'bed')); self.dx = float(d['step']) * every; self.level = d['level'].astype(float); self.dl = self.level[1] - self.level[0]
        self.west, self.east = pick('crest_west'), pick('crest_east'); self.land = {k: gaussian_filter1d(pick('land_' + k), 25 / every) for k in ('west', 'east')}; self.T = {k: pick(k) for k in ('area_channel', 'area_bank', 'carry_channel', 'carry_bank', 'top')}
        if every > 1:          # average the sections that are skipped over
            n = len(d['mile'])
            for k in self.T:
                a = d[k].astype(float); self.T[k] = np.array([a[max(0, i - every // 2):i + every // 2 + 1].mean(0) for i in range(0, n, every)])
        self.tune()

    def tune(self, **change):
        self.set.update(change); n = np.asarray(self.set['n'], float); mid = (KNOTS[1:] + KNOTS[:-1]) / 2; self.n = np.interp(self.mile, mid, n) if len(n) == len(mid) else np.interp(self.mile, KNOTS, n); T = self.T
        kc, kb = T['carry_channel'] / self.n[:, None], T['carry_bank'] / self.set['bank_n']; self.K = kc + kb; A = T['area_channel'] + T['area_bank']; self.A = A
        self.alpha = np.where(A > 1, (kc ** 3 / np.maximum(T['area_channel'], 1) ** 2 + kb ** 3 / np.maximum(T['area_bank'], 1) ** 2) / np.maximum(self.K, 1) ** 3 * A ** 2, 1); return self

    def look(self, table, i, h):
        x = np.clip((h - self.level[0]) / self.dl, 0, len(self.level) - 1.001); k = x.astype(int); t = x - k; r = table[i]; return r[k] * (1 - t) + r[k + 1] * t

    def through(self, h, width, floor, land, crowd):
        """Flow through a crevasse (m3/s), the smaller of two limits. Gap: a free weir over its floor. Land behind: fitted to runs of the 2D model
        (../Crevasse-1927/fine.py) at Caernarvon from 300 to 2,000 m wide, where the flow grows only as width to the power 0.62. `crowd` is this
        width plus that of neighbors on the same side, fading over `apart` metres: close neighbors share the same land."""
        s = self.set; gap = s['weir'] * width * np.maximum(h - floor, 0) ** 1.5; behind = s['spread'] * width * np.maximum(crowd, 1e-9) ** (s['spread_power'] - 1) * np.maximum(h - land - s['back'], 0) ** (5 / 3); return np.where(width > 0, np.minimum(gap, behind), 0.)

    def climb(self, mouth, top, W, fixed=(), outlets=True):
        """Level and flow at every section, given the flow reaching the mouth (one value per case) and W from `arrange`."""
        m = len(mouth); N = len(self.mile); H, Q = np.empty((N, m)), np.empty((N, m)); place, width, floor, land, crowd = W; take = np.zeros_like(width); q = np.array(mouth, float); s = self.set; h = s['gulf'] + s['gulf_rise'] * q / 1e4; cc, ce = s['loss']
        hold, out, share = {}, {}, np.ones(N); [hold.setdefault(self.near(a), []).append(np.asarray(b, float)) for a, b in fixed]
        for a, b in (OUTLETS if outlets else ()):
            k = self.near(a); out.setdefault(k, []).append(b); share[:k] *= 1 - b
        there = set(np.unique(place[width > 0]).tolist()); ease = lambda q, i: (q / 25000.) ** s['ease'] * np.minimum(q / (top * share[i]), 1) ** s['clog']          # friction falls as the flow grows; below a crevasse the slowed river clogs
        K, A = self.look(self.K, 0, h) * ease(q, 0), self.look(self.A, 0, h); v = self.look(self.alpha, 0, h) * (q / A) ** 2 / 2 / G; H[0], Q[0] = h, q
        for i in range(1, N):
            sf = (q / K) ** 2; e = h + v; x = h + self.dx * sf; c = ease(q, i)
            for _ in range(5):
                K2, A2 = self.look(self.K, i, x) * c, self.look(self.A, i, x); v2 = self.look(self.alpha, i, x) * (q / A2) ** 2 / 2 / G; fall = (2 * q / (K + K2)) ** 2 * self.dx; d = v2 - v; x = x + .9 * (e + fall + np.where(d < 0, -d * cc, d * ce) - v2 - x)
            h, K, A, v = x, K2, A2, v2; H[i] = h; extra = 0.
            for f in out.get(i, ()):
                extra = extra + q * f / (1 - f)
            for b in hold.get(i, ()):
                extra = extra + b
            if i in there:
                on = place == i; t = np.where(on, self.through(h[:, None], width, floor, land, crowd), 0); take += t; extra = extra + t.sum(1)
            if np.any(extra):          # just above an outlet the river is faster, so it stands a little lower: the energy is the same
                new = q + extra; h = h + v - v * (new / q) ** 2; v = v * (new / q) ** 2; q = new; K, A = self.look(self.K, i, h) * ease(q, i), self.look(self.A, i, h)
            Q[i] = q
        return H, Q, take

    def arrange(self, cases):
        """Crevasses as arrays, one row per case. Each is (mile, width m, side='east', floor m=the land behind)."""
        n = max((len(c) for c in cases), default=0); m = len(cases); place, width, floor, land, crowd = np.zeros((m, n), int), np.zeros((m, n)), np.full((m, n), 99.), np.full((m, n), 99.), np.zeros((m, n))
        for j, c in enumerate(cases):
            for k, p in enumerate(c):
                side = p[2] if len(p) > 2 and p[2] else 'east'; i = self.near(p[0]); place[j, k], width[j, k], land[j, k] = max(i, 1), p[1], self.land[side][i]; floor[j, k] = p[3] if len(p) > 3 and p[3] is not None else land[j, k]
                crowd[j, k] = sum(o[1] * np.exp(-abs(self.near(o[0]) - i) * self.dx / self.set['apart']) for o in c if (o[2] if len(o) > 2 and o[2] else 'east') == side)
                floor[j, k] = max(floor[j, k], -50)
        land = np.maximum(land, floor * (floor < 99) + land * (floor >= 99)) if n else land; return place, width, floor, land, crowd

    def near(self, mile):
        return int(np.argmin(abs(self.mile - mile)))

    def solve(self, flow, crevasses=(), fixed=(), outlets=True):
        """flow (m3/s) at the top: a number, or one per case. crevasses: a list for one case, or a list of such lists.
        fixed: [(mile, m3/s)] taken out whatever the level. Returns level (m) and flow per section and case, and each crevasse's flow."""
        cases = [list(c) for c in crevasses] if len(crevasses) and isinstance(crevasses[0], list) else [list(crevasses)]; flow = np.atleast_1d(np.asarray(flow, float)); m = max(len(cases), len(flow)); cases = cases * m if len(cases) == 1 else cases; flow = np.array(np.broadcast_to(flow, m)); W = self.arrange(cases)
        keep = np.prod([1 - f for _, f in OUTLETS]) if outlets else 1.; f = lambda x: self.climb(x, flow, W, fixed, outlets)[1][-1] - flow; a, b = np.full(m, 50.), flow * keep * 1.02 + 50.; fa, fb = f(a), f(b)
        for _ in range(25):          # the flow at the mouth that gives the wanted flow at the top: regula falsi inside a bracket
            d = fb - fa; x = np.where(abs(d) > 1e-9, b - fb * (b - a) / np.where(abs(d) > 1e-9, d, 1), b); fx = f(x)
            if np.max(abs(fx)) < .5:
                break
            same = np.sign(fx) == np.sign(fb); a, fa = np.where(same, a, b), np.where(same, fa / 2, fb); b, fb = x, fx
        H, Q, take = self.climb(x, flow, W, fixed, outlets); return dict(level=H, flow=Q, crevasse=take, miss=float(np.max(abs(fx))))

    def banks(self, r):
        """Level at the west and east banks: in a bend the water piles up on the outside, by about speed squared x width / (g x bend radius)."""
        i = np.arange(len(self.mile))[:, None]; h = r['level']; x = np.clip((h - self.level[0]) / self.dl, 0, len(self.level) - 1.001); k = x.astype(int); t = x - k; A = self.A[i, k] * (1 - t) + self.A[i, k + 1] * t; u = r['flow'] / A; tilt = u ** 2 * np.minimum(self.width, 1500)[:, None] * np.clip(self.curve, -1e-3, 1e-3)[:, None] / G; return h - tilt / 2, h + tilt / 2

    def at(self, a, mile):
        return np.array([np.interp(mile, self.mile, a[:, k]) for k in range(a.shape[1])])


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); p.add_argument('--flow', type=float, default=1.5e6, help='ft3/s at the top'); p.add_argument('--crevasse', action='append', default=[], help='mile:width m[:side[:floor m]]'); a = p.parse_args(); R = River(); c = [(float(k[0]), float(k[1]), k[2] if len(k) > 2 else 'east', float(k[3]) if len(k) > 3 else None) for k in (w.split(':') for w in a.crevasse)]
    r = R.solve(a.flow * CFS, [[], c]); w, e = R.banks(r); print(f"{'':20}{'closed':>9}{'open':>9}{'change':>9}   levee (lower side)   (ft)")
    for k, m in PLACES.items():
        x, y = R.at(r['level'], m) / FT; i = R.near(m); top = np.nanmin([R.west[i], R.east[i]]) / FT if np.isfinite([R.west[i], R.east[i]]).any() else np.nan; print(f'{k:20}{x:9.1f}{y:9.1f}{y - x:9.1f}{top:12.1f}')
    for (m, wd, *_), q in zip(c, r['crevasse'][1]):
        print(f'mile {m:g}: {wd:g} m wide takes {q / CFS:,.0f} ft3/s')


if __name__ == '__main__':
    main()
