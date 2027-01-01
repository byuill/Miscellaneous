"""Tune friction on ordinary high water, then test on five Bonnet Carre openings the tuning never saw.   python tune.py"""
import csv
import json

import numpy as np
from scipy.optimize import least_squares

from river import CFS, FT, HERE, MILE, PLACES, River

SPILLWAY = 128.


def rows():
    return [dict(case=r['case'], flow=float(r['flow_baton_rouge_m3s']), out=float(r['spillway_m3s']), mile=float(r['river_mile']), ft=float(r['level_ft'])) for r in csv.DictReader(open(HERE / 'data' / 'gauges.csv'))]


def main():
    R = River(); D = [r for r in rows() if r['mile'] < 303]; A = [r for r in D if r['case'] == 'closed' and r['flow'] > 17000 and r['mile'] not in LEFT_OUT]; flows = sorted({r['flow'] for r in A})
    def guess(p, data, flows, fixed=()):
        R.tune(n=list(p[:5]), gulf=p[5], gulf_rise=p[6], ease=p[7]); r = R.solve(np.array(flows), fixed=fixed); return np.array([R.at(r['level'], d['mile'])[flows.index(d['flow'])] / FT - d['ft'] for d in data])
    fit = least_squares(lambda p: np.r_[guess(p, A, flows) * np.array([.5 + d['flow'] / 4e4 for d in A]), (np.array(p[:5]) - .02) / .01], [.02] * 5 + [.4, .1, .2], x_scale=[.002] * 5 + [.1, .1, .1], diff_step=.02); p = fit.x; miss = guess(p, A, flows); print('n', np.round(p[:5], 4), 'gulf', p[5:].round(3).tolist(), 'typical miss', round(float(np.sqrt((miss ** 2).mean())), 2), 'ft')
    out = dict(n=[round(float(k), 5) for k in p[:5]], gulf=round(float(p[5]), 3), gulf_rise=round(float(p[6]), 3), ease=round(float(p[7]), 3)); (HERE / 'data' / 'settings.json').write_text(json.dumps(out, indent=1))
    for g in sorted({d['mile'] for d in A}):
        print(f'mile {g:6.1f}', ' '.join(f'{m:+.1f}' for d, m in zip(A, miss) if d['mile'] == g))
    R = River(**out); year = lambda y: [d for d in D if d['case'] == y and 40 < d['mile'] < 180]; off = {g: np.mean([m for d, m in zip(A, miss) if d['mile'] == g and d['flow'] > 28000]) for g in {d['mile'] for d in D} if any(d['mile'] == g for d in A)}
    def openings(clog, years):
        R.tune(clog=clog); got = {}
        for y in years:
            t = [d for d in D if d['case'] == y]; q, o = t[0]['flow'], t[0]['out']; r = R.solve(np.array([q, q]), fixed=[(SPILLWAY, np.array([0., o]))]); got[y] = {d['mile']: (d['ft'], *(float(k) for k in R.at(r['level'], d['mile']) / FT)) for d in t if not (y == '2011' and d['mile'] < 12)}
        return got
    near = lambda g: np.sqrt(np.mean([(v[2] - v[0]) ** 2 for y in g for k, v in g[y].items() if 40 < k < 180])); tries = np.arange(0, 1.01, .1); cost = [near(openings(c, ('2011', '2016'))) for c in tries]; clog = float(round(tries[int(np.argmin(cost))], 2)); print('clog', clog, np.round(cost, 2)); out['clog'] = clog; (HERE / 'data' / 'settings.json').write_text(json.dumps(out, indent=1)); res = dict(tuned_typical_miss_ft=float(np.sqrt((miss ** 2).mean())), openings={})
    for name, c in (('with clogging', clog), ('fixed riverbed', 0.)):
        for y, g in openings(c, ('2011', '2016', '2018', '2019', '2020')).items():
            e = near({y: g}); res['openings'][f'{y} {name}'] = dict(typical_miss_ft=float(e), lowered_new_orleans_ft=g[103.][1] - g[103.][2], new_orleans=dict(gauge=g[103.][0], model=g[103.][2], model_if_shut=g[103.][1])); print(name, y, 'fitted' if y in ('2011', '2016') and c else 'test', 'miss', round(float(e), 2), {k: [round(a, 1) for a in v] for k, v in g.items()})
    (HERE / 'data' / 'tuning.json').write_text(json.dumps(res, indent=1))


LEFT_OUT = ()
if __name__ == '__main__':
    main()
