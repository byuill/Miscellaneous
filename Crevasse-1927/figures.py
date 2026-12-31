"""The comparison with the cores and with the 1927 flow record.   python figures.py FOLDER [OTHER-FOLDER ...]"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

import cores
import film
import splay

INK, SOFT, BLUE, ORANGE = '#191919', '#666666', '#257de0', '#f47230'


def main(folder):
    r = splay.result(folder); c = splay.compare(r); m = film.Film(folder); e = film; plt.rcParams.update({'font.size': 11, 'axes.edgecolor': '#cccccc', 'text.color': INK, 'axes.labelcolor': INK, 'xtick.color': SOFT, 'ytick.color': SOFT}); f = plt.figure(figsize=(13, 11.2), dpi=150); g = f.add_gridspec(2, 2, height_ratios=(1.35, 1), hspace=.2, wspace=.2)
    a = f.add_subplot(g[0, :]); im = m.base.copy(); cm = m.big(m.F[-1]['bed'] * m.thick, 2); k = (np.clip(cm / 2, 0, 1) * m.on * .95)[..., None]; im = im * (1 - k) + film.ramp(cm) * k; km = lambda x, y: ((x - e.WEST) / 1000, (y - e.SOUTH) / 1000); a.imshow(im.astype('u1'), extent=(0, e.WIDE / 1000, 0, e.TALL / 1000)); t = cores.table()
    for q in t:
        x, y = km(q['east'], q['north']); a.plot(x, y, 'o', ms=12, mfc='white' if q['thickness_cm'] == 0 else film.ramp(np.array(float(q['thickness_cm']))) / 255, mec='#101418', mew=1.8)
    a.plot(*km(m.breach[:, 0], m.breach[:, 1]), color='#e85c30', lw=4); a.text(*km(798700, 3308500), 'Breach', color='white', ha='center', fontsize=12, weight='bold'); a.text(*km(806400, 3300550), 'Lake Lery', color='white', ha='center', fontsize=12, weight='bold'); a.set(xlabel='km', ylabel='km', xlim=(0, 25), ylim=(0, e.TALL / 1000)); a.set_title('Mud left by the 1927 breach: model (map) and cores (circles; white = none)', loc='left', weight='bold', fontsize=13)
    s = plt.cm.ScalarMappable(plt.Normalize(0, 45), matplotlib.colors.ListedColormap(film.ramp(np.linspace(0, 45, 256)) / 255)); f.colorbar(s, ax=a, label='Thickness (cm)', shrink=.85, pad=.015)
    a = f.add_subplot(g[1, 0]); d = np.array([np.hypot(q['east'] - cores.START[0], q['north'] - cores.START[1]) for q in t]) / 1000; o = np.array(c['core_cm']); q = np.array(c['model_cm']); a.plot([d, d], [o, q], color='#cccccc', lw=1.2, zorder=1); a.plot(d, o, 'o', ms=8, color=ORANGE, mec='white', label='Core'); a.plot(d, q, 's', ms=7, color=BLUE, mec='white', label='Model at the same place'); a.legend(frameon=False); a.set(xlabel="Distance from the paper's starting point (km)", ylabel='Thickness (cm)', ylim=(-1.5, 1.08 * max(o.max(), q.max())), xlim=(0, 12)); a.set_title(f"Core by core: typical miss {c['typical_miss_cm']:.0f} cm", loc='left', weight='bold', fontsize=13)
    a = f.add_subplot(g[1, 1]); w = m.flow; a.plot(w[:, 0], w[:, 1], color=ORANGE, lw=2, label='Measured in 1927'); a.plot(r['log'][:, 0], r['log'][:, 1], color=BLUE, lw=2.4, label='Model'); a.legend(frameon=False); a.set(xlabel='Days after April 29, 1927', ylabel='Flow through the breach (m³/s)', ylim=(0, 10000), xlim=(0, 80)); a.set_title('Breach flow, worked out from the river level', loc='left', weight='bold', fontsize=13)
    for a in f.axes[-2:]:
        [a.spines[k].set_visible(False) for k in ('top', 'right')]; a.grid(axis='y', color='#eeeeee'); a.set_axisbelow(True)
    out = Path(__file__).parent / 'figures' / 'splay-1927.png'; f.savefig(out, bbox_inches='tight'); print(out)


if __name__ == '__main__':
    main(sys.argv[1])
