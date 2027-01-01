"""The summary figure.   python figure.py   writes figures/crevasse-location.png"""
import csv
import json

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from river import CFS, FT, HERE, River
from tune import SPILLWAY, rows

INK, SOFT, C = '#191919', '#666666', ('#257de0', '#f47230', '#1c9c74', '#a04bc0')


def main():
    plt.rcParams.update({'font.size': 11.5, 'axes.edgecolor': '#cccccc', 'text.color': INK, 'axes.labelcolor': INK, 'xtick.color': SOFT, 'ytick.color': SOFT}); R = River(); o = json.loads((HERE / 'data' / 'sweeps.json').read_text()); q = o['flood_cfs'] * CFS; f, ax = plt.subplots(2, 2, figsize=(14, 10.5), dpi=150); f.subplots_adjust(hspace=.34, wspace=.2); title = lambda a, t: a.set_title(t, loc='left', weight='bold', fontsize=14)
    a = ax[0, 0]
    for c, m in zip(C, (60., 105., 150., 200.)):
        r = R.solve(np.array([q, q]), fixed=[(m, np.array([0., 250e3 * CFS]))]); d = (r['level'][:, 0] - r['level'][:, 1]) / FT; a.plot(R.mile, d, color=c, lw=2.4); i = R.near(m); a.plot(m, d[i], 'o', color=c, ms=9, mec='white'); a.text(m, np.max(d[i - 12:i + 13]) + .1, f'mile {m:.0f}', ha='center', weight='bold', fontsize=11)
    a.axvline(102.8, color='#bbbbbb', lw=1); a.text(101.5, .06, 'New Orleans', fontsize=10, color=SOFT); a.set(xlim=(232, 0), ylim=(0, 3.9), xlabel='River mile (upstream on the left)', ylabel='River lowered by (ft)'); title(a, 'Same water taken out, four places')
    a = ax[0, 1]; s = o['same_flow_250k']; a.plot([d['mile'] for d in s], [d['lowered_ft']['New Orleans'] for d in s], color=C[0], lw=2.6); a.plot([d['mile'] for d in s], [d['mean_lowered_ft'] for d in s], color=C[1], lw=2.6); a.text(224, 1.8, 'At New Orleans', color=INK, weight='bold'); a.text(224, 2.43, 'Average, miles 45 to 229', color=INK, weight='bold'); a.axvline(102.8, color='#bbbbbb', lw=1); a.text(101.5, .06, 'New Orleans', fontsize=10, color=SOFT); a.set(xlim=(232, 45), ylim=(0, 2.6), xlabel='River mile of the crevasse', ylabel='River lowered by (ft)'); title(a, 'Where to break it, same water taken out')
    a = ax[1, 0]; s = [d for d in o['how_many'] if d['total_m'] == 2000 and d['gap_miles'] == 10]; s = {d['count']: d for d in s}; x = np.arange(len(s)); v = [d['taken_cfs'] / 1e3 for d in s.values()]; a.bar(x, v, .6, color=C[0]); [a.text(i, k + 10, f"{k:.0f}", ha='center', weight='bold') for i, k in enumerate(v)]; [a.text(i, 18, f"{d['lowered_ft']['New Orleans']:.1f} ft", ha='center', color='white', fontsize=12, weight='bold') for i, d in enumerate(s.values())]; a.set_xticks(x, [f"{n} x {2000 / n:,.0f} m" for n in s]); a.set(ylabel='Water taken out (thousand ft³/s)', ylim=(0, 720), xlabel='Same 2,000 m of gap in all, 10 miles apart around mile 105.\nIn white: how far New Orleans drops'); title(a, 'One big crevasse or many small')
    a = ax[1, 1]; D = [d for d in rows() if d['case'] != 'closed' and 40 < d['mile'] < 180]
    for c, y in zip((C[0], C[1]), (('2011', '2016'), ('2018', '2019', '2020'))):
        X, Y = [], []
        for k in y:
            t = [d for d in D if d['case'] == k]; r = R.solve(t[0]['flow'], fixed=[(SPILLWAY, t[0]['out'])]); X += [d['ft'] for d in t]; Y += [float(R.at(r['level'], d['mile'])[0]) / FT for d in t]
        a.plot(X, Y, 'o', ms=8, color=c, mec='white', label=('Used for tuning' if y[0] == '2011' else 'Not used for tuning') + f" ({', '.join(y)})")
    a.plot([5, 34], [5, 34], color='#999999', lw=1); a.legend(frameon=False); a.set(xlabel='Gauge (ft)', ylabel='Model (ft)', xlim=(5, 34), ylim=(5, 34)); title(a, 'Test: five Bonnet Carré openings')
    for a in ax.ravel():
        [a.spines[k].set_visible(False) for k in ('top', 'right')]; a.grid(axis='y', color='#eeeeee'); a.set_axisbelow(True)
    f.text(.125, .93, f"Flood of {o['flood_cfs']:,.0f} ft³/s, today's riverbed, spillways shut", color=SOFT, fontsize=12); f.savefig(HERE / 'figures' / 'crevasse-location.png', bbox_inches='tight')


if __name__ == '__main__':
    main()
