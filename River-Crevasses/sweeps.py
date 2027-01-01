"""Where, how many and how big: crevasses compared on the same flood.   python sweeps.py   writes data/sweeps.json"""
import json

import numpy as np

from river import CFS, FT, HERE, MILE, PLACES, River

FLOOD = 1.5e6                                                    # ft3/s at Red River Landing, nothing open upstream or at Bonnet Carre
LOW, HIGH = 45., 229.                                            # miles with levees on both banks


def measure(R, r):
    """For every case: lowered levels (ft), levee room (ft) and miles of river with little room."""
    w, e = R.banks(r); room = np.fmin(R.west[:, None] - w, R.east[:, None] - e) / FT; on = (R.mile > LOW) & (R.mile < HIGH); seg = R.dx / MILE; drop = (r['level'][:, :1] - r['level']) / FT; p = {k: R.at(drop, m) for k, m in PLACES.items()}
    return [dict(taken_cfs=float(r['crevasse'][j].sum() / CFS), lowered_ft={k: round(float(v[j]), 2) for k, v in p.items()}, most_lowered_ft=round(float(drop[:, j].max()), 2), most_lowered_mile=round(float(R.mile[drop[:, j].argmax()]), 1), mean_lowered_ft=round(float(drop[on, j].mean()), 2), miles_under_2ft=round(float((room[on, j] < 2).sum() * seg), 1), miles_over=round(float((room[on, j] < 0).sum() * seg), 1), miles_lowered_1ft=round(float((drop[on, j] > 1).sum() * seg), 1)) for j in range(r['level'].shape[1])]


def spread(n, total, middle, gap, side='east'):
    """n equal crevasses, `total` m wide together, `gap` miles apart, around mile `middle`."""
    return [(middle + (k - (n - 1) / 2) * gap, total / n, side) for k in range(n)]


def main():
    R = River(); q = FLOOD * CFS; out = dict(flood_cfs=FLOOD); base = []
    miles = np.sort(np.r_[np.arange(50, 228.1, 7.5), 101., 104.]); one = [[(float(m), 1000., 'east')] for m in miles]; r = R.solve(q, [base] + one); out['same_width'] = [dict(mile=float(m), **k) for m, k in zip(miles, measure(R, r)[1:])]
    got = []
    for m in miles:          # the same water taken at each place
        r = R.solve(np.array([q, q]), fixed=[(float(m), np.array([0., 250e3 * CFS]))]); got.append(dict(mile=float(m), **measure(R, r)[1]))
    out['same_flow_250k'] = got
    sets, names = [], []
    for total in (500., 1000., 2000.):
        for n in (1, 2, 4, 8):
            sets.append(spread(n, total, 105., 10.)); names.append(dict(total_m=total, count=n, gap_miles=10.))
    for gap in (.5, 1., 2., 5., 10., 20.):
        sets.append(spread(4, 2000., 105., gap)); names.append(dict(total_m=2000., count=4, gap_miles=gap))
    r = R.solve(q, [base] + sets); out['how_many'] = [dict(**a, **k) for a, k in zip(names, measure(R, r)[1:])]
    lay = {'One, downstream': [(60., 2000., 'east')], 'One, middle': [(105., 2000., 'east')], 'One, upstream': [(200., 2000., 'east')], 'Eight, downstream': spread(8, 2000., 65., 5.), 'Eight, middle': spread(8, 2000., 105., 5.), 'Eight, upstream': spread(8, 2000., 200., 5.), 'Eight, whole river': spread(8, 2000., 138., 24.)}
    r = R.solve(q, [base] + list(lay.values())); out['layouts'] = [dict(name=n, crevasses=[c[:2] for c in l], **k) for (n, l), k in zip(lay.items(), measure(R, r)[1:])]; np.savez_compressed(HERE / 'data' / 'profiles.npz', mile=R.mile, names=np.array(['Nothing open', *lay]), level=r['level'].astype('f4'), flow=r['flow'].astype('f4'))
    out['nothing_open'] = measure(R, r)[0]; F = River(clog=0.); r = F.solve(q, [base] + list(lay.values())); out['layouts_fixed_riverbed'] = [dict(name=n, **k) for n, k in zip(lay, measure(F, r)[1:])]
    (HERE / 'data' / 'sweeps.json').write_text(json.dumps(out, indent=1)); return out


if __name__ == '__main__':
    o = main(); print('nothing', o['nothing_open'])
    for k in ('same_width', 'same_flow_250k'):
        print(k); [print(f"{d['mile']:6.1f} {d['taken_cfs']/1e3:6.0f}k  NO {d['lowered_ft']['New Orleans']:.2f} BR {d['lowered_ft']['Baton Rouge']:.2f} Don {d['lowered_ft']['Donaldsonville']:.2f}  most {d['most_lowered_ft']} mean {d['mean_lowered_ft']} <2ft {d['miles_under_2ft']} over {d['miles_over']}") for d in o[k]]
    for k in ('how_many', 'layouts', 'layouts_fixed_riverbed'):
        print(k); [print({a: b for a, b in d.items() if a in ('total_m', 'count', 'gap_miles', 'name')}, f"{d['taken_cfs']/1e3:.0f}k NO {d['lowered_ft']['New Orleans']:.2f} BR {d['lowered_ft']['Baton Rouge']:.2f} most {d['most_lowered_ft']}@{d['most_lowered_mile']} mean {d['mean_lowered_ft']} <2ft {d['miles_under_2ft']} over {d['miles_over']}") for d in o[k]]
