"""Was the dynamite needed? Water levels from Red River Landing to the Gulf, with and without the 1927 breach at Caernarvon.

python dynamite.py            runs 60,000 versions of the river, prints the answer, writes dynamite.json

The river is a chain of 1 km slices: flow, depth and friction set the slope of the water (a steady backwater calculation, right for
crests that last for weeks). Width, depth and friction are not known well, so many versions are drawn and each is weighted by how well it
matches floods with no break or spillway open (1912, 1916, 1929). The 1937, 1945 and 1927 crests are then predicted, not fitted.
The size of the breach's effect is last scaled by how far off the 1937 spillway effect was.
"""
import csv
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent
FT, CFS, MILE, G = .3048, .028316847, 1609.344, 9.81
TOP, END, DX = 302.4, -18., 1000.                                # river miles above Head of Passes; slice, m
MILES = np.arange(END, TOP, DX / MILE)
NEW_ORLEANS, DONALDSONVILLE, BATON_ROUGE, LANDING, CAERNARVON, BONNET_CARRE, JUNIOR = 102.8, 175.4, 228.4, 302.4, 81., 128., 55.
GRADE = {NEW_ORLEANS: 24.02, DONALDSONVILLE: 36.91, BATON_ROUGE: 46.30}          # ft: the standard of 3 ft above the 1912 high water
RECORD = 21.27                                                   # ft: the highest New Orleans had seen, in 1922


def draw(count, seed=1927):
    """Plausible rivers. Widths and mean bed heights are rough values for the lower river, moved up and down together."""
    r = np.random.default_rng(seed); k = lambda *v: np.interp(MILES, (-18, 0, 90, 103, 175, 228, 302.4), v)
    width = k(2200, 1000, 760, 740, 800, 900, 1150)[:, None] * r.uniform(.85, 1.15, count); bed = k(-6, -13.5, -18, -18, -14, -10, -2)[:, None] + r.uniform(-4, 4, count)
    a, b, c = r.uniform(.013, .024, count), r.uniform(.019, .032, count), r.uniform(.014, .034, count); m = MILES[:, None]; n = np.where(m < 103, a, np.where(m < 228.4, b, c))
    return dict(width=width, bed=bed, n=n, gulf=r.uniform(0., .6, count), rise=r.uniform(.6, 1.4, count))


def level(v, flow, out=()):
    """Water level (m) in every slice and version. flow (m3/s) at the top; out: (river mile, m3/s) leaving on the way down."""
    flow = np.broadcast_to(flow, v['gulf'].shape); h = np.empty(v['bed'].shape); h[0] = v['gulf']; here = flow - sum(q for _, q in out)
    for i in range(1, len(MILES)):
        here = flow - sum((q if MILES[i] <= m else 0) for m, q in out)          # below mile m the river has lost q
        w, n = (v['width'][i] + v['width'][i - 1]) / 2, v['n'][i]; bed = (v['bed'][i] + v['bed'][i - 1]) / 2; x = h[i - 1] + DX * 3e-5
        for _ in range(4):
            d = np.maximum((x + h[i - 1]) / 2 - bed, 2.); u = here / (w * d); x = h[i - 1] + DX * n * n * u * abs(u) / d ** (4 / 3)
        h[i] = x
    return h


def at(h, mile):
    i = np.clip(np.searchsorted(MILES, mile), 1, len(MILES) - 1); t = (mile - MILES[i - 1]) / (MILES[i] - MILES[i - 1]); return (h[i - 1] * (1 - t) + h[i] * t) / FT


def solve(v, want, out=(), low=18000., high=70000.):
    """The flow at the top that best matches the wanted stages {mile: ft}, for each version (halving the range)."""
    a, b = np.full(v['gulf'].shape, low), np.full(v['gulf'].shape, high)
    for _ in range(13):
        q = (a + b) / 2; h = level(v, q, out); miss = np.mean([at(h, m) - s for m, s in want.items()], 0); a, b = np.where(miss < 0, q, a), np.where(miss < 0, b, q)
    return (a + b) / 2


def floods():
    t = {}
    for r in csv.DictReader(open(HERE / 'data' / 'floods.csv')):
        t.setdefault(int(r['year']), {})[float(r['river_mile'])] = float(r['stage_ft'])
    return t


def weigh(v, f):
    """Weight of each version: the three open-river floods, and 1.25 million ft3/s at about 17 to 18.5 ft at New Orleans."""
    miss = 0
    for y in (1912, 1916, 1929):
        h = level(v, solve(v, f[y])); miss = miss + sum(((at(h, m) - s) / .35) ** 2 for m, s in f[y].items())
    miss = miss + ((at(level(v, 1.25e6 * CFS), NEW_ORLEANS) - 17.9) / .8) ** 2 + ((at(level(v, 1.381e6 * CFS), BATON_ROUGE) - 42.1) / 1.2) ** 2; w = np.exp(-.5 * (miss - miss.min())); return w / w.sum()


def spread(x, w, points=(5, 50, 95)):
    i = np.argsort(x); c = np.cumsum(w[i]); return [float(np.interp(p / 100, c, x[i])) for p in points]


def breach_flow(days, doubt=True):
    """Flow through Caernarvon (m3/s) on days of 1927, smoothed over 5 days, from the Corps measurements in Tulane's files.
    One reading, 3,000 on May 16 between 7,200 and 7,600, looks wrong. doubt=True leaves it out."""
    f = np.load(HERE / 'data' / 'ground-1927.npz')['flow']; f = f[abs(f[:, 0] - 17) > .5] if doubt else f; return np.array([np.interp(np.linspace(d - 2.5, d + 2.5, 41) - 119, f[:, 0], f[:, 1], left=0).mean() if d > 119 else 0. for d in days])


def gauges_only(f, donaldsonville):
    """Second opinion, almost without the model: New Orleans stood at a steady share of Donaldsonville in floods with nothing open."""
    ratio = [f[k][NEW_ORLEANS] / f[k][DONALDSONVILLE] for k in (1912, 1916, 1929)]; return [float(min(ratio) * donaldsonville), float(max(ratio) * donaldsonville)]


def rivers(count=60000, keep=1500):
    v, f = draw(count), floods(); w = weigh(v, f); k = np.random.default_rng(5).choice(count, keep, p=w); return {a: (b[:, k] if b.ndim == 2 else b[k]) for a, b in v.items()}, f, float(1 / (w ** 2).sum())


def daily(v, scale, r):
    """New Orleans day by day from April 20: seen, and for 400 versions with the breach's effect added back."""
    stage = np.loadtxt(HERE / 'data' / 'stage-1927.csv', delimiter=',', skiprows=1); day = np.arange(110, 200); seen = np.interp(day, stage[:, 0], stage[:, 1]) / FT; n = 400; few = {a: (b[:, :n] if b.ndim == 2 else b[:n]) for a, b in v.items()}; doubt = r.random(n) < .5; size = r.normal(1, .10, n); a, b = breach_flow(day), breach_flow(day, False); lost = np.where(doubt[None], a[:, None], b[:, None]) * size; free = np.tile(seen[:, None], n)
    for i, s in enumerate(seen):
        if a[i] > 0:
            cut = [(CAERNARVON, lost[i])]; flow = solve(few, {NEW_ORLEANS: s}, cut, 5000.); free[i] += (at(level(few, flow), NEW_ORLEANS) - at(level(few, flow, cut), NEW_ORLEANS)) * scale[:n]
    return day, seen, (a + b) / 2, free


def main():
    v, f, size = rivers(); n = len(v['gulf']); one = np.ones(n) / n; r = np.random.default_rng(6); out = dict(effective_versions=size)
    for y, q in ((1937, 211e3), (1945, 318e3), (1945, 200e3)):                          # tests: crests upriver and spillway flow given, New Orleans predicted
        cut = [(BONNET_CARRE, q * CFS)]; flow = solve(v, {m: s for m, s in f[y].items() if m in (BATON_ROUGE, DONALDSONVILLE)}, cut); h, free = level(v, flow, cut), level(v, flow)
        out[f'test_{y}_spillway_{q / 1e3:.0f}k'] = dict(new_orleans_predicted_ft=spread(at(h, NEW_ORLEANS), one), new_orleans_seen_ft=f[y][NEW_ORLEANS], spillway_lowered_ft=spread(at(free, NEW_ORLEANS) - at(h, NEW_ORLEANS), one))
    scale = 3.5 / out['test_1937_spillway_211k']['spillway_lowered_ft'][1] * r.normal(1, .15, n)          # the Corps puts the 1937 effect at 3.5 ft: scale to it, and allow 15 % either way
    days = np.arange(134, 139); lost = np.where(r.random(n) < .5, breach_flow(days).mean(), breach_flow(days, False).mean()) * r.normal(1, .10, n); cut = [(CAERNARVON, lost)]; error = r.normal(0, .3, n); flow = solve(v, {m: f[1927][m] + error for m in (BATON_ROUGE, DONALDSONVILLE)}, cut); h, free = level(v, flow, cut), level(v, flow); drop = lambda m: (at(free, m) - at(h, m)) * scale
    slope = (at(level(v, flow * 1.03), NEW_ORLEANS) - at(free, NEW_ORLEANS)) * scale / (flow * .03 / CFS); day, seen, q, every = daily(v, scale, r); few = np.ones(every.shape[1]) / every.shape[1]; middle = np.median(every, 1); top = every[(day >= 130) & (day <= 145)].max(0); places = (('Donaldsonville', DONALDSONVILLE), ('Baton Rouge', BATON_ROUGE)); upriver = {k: spread(f[1927][m] + drop(m), one) for k, m in places}
    out['test_1927'] = dict(new_orleans_predicted_ft=spread(at(h, NEW_ORLEANS), one), new_orleans_seen_ft=20.5)
    out['without_breach'] = dict(new_orleans_highest_ft=spread(top, few), day_of_highest=int(day[np.argmax(middle)]), new_orleans_from_donaldsonville_ft=gauges_only(f, upriver['Donaldsonville'][1]), upriver_crest_ft=upriver, chance_above_1922_record=float(np.mean(top > RECORD)), chance_above_levee_standard=float(np.mean(top > GRADE[NEW_ORLEANS])), chance_donaldsonville_above_standard=float(np.mean(f[1927][DONALDSONVILLE] + drop(DONALDSONVILLE) > GRADE[DONALDSONVILLE])), days_above_1922_record=int((middle > RECORD).sum()))
    out['breach'] = dict(caernarvon_flow_cfs=spread(lost / CFS, one), river_flow_at_baton_rouge_cfs=spread(flow / CFS, one), lowered_new_orleans_ft=spread(drop(NEW_ORLEANS), one), lowered_donaldsonville_ft=spread(drop(DONALDSONVILLE), one), lowered_baton_rouge_ft=spread(drop(BATON_ROUGE), one), ft_per_100000_cfs=spread(slope * 1e5, one))
    np.savetxt(HERE / 'data' / 'dynamite-daily.csv', np.c_[day, seen, q, np.percentile(every, (5, 50, 95), axis=1).T], fmt=['%d', '%.2f', '%.0f', '%.2f', '%.2f', '%.2f'], delimiter=',', header='day_of_1927,new_orleans_seen_ft,breach_m3s,without_low_ft,without_middle_ft,without_high_ft', comments=''); return out


if __name__ == '__main__':
    out = main(); (HERE / 'dynamite.json').write_text(json.dumps(out, indent=1)); print(json.dumps(out))
