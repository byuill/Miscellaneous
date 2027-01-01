"""The close-up beside the 100 m run, a cut across the channels, and the flow record.   python fine_figure.py FOLDER PARENT [MIDDLE]

MIDDLE is the same close-up on other cells (50 m here), to see what changes with cell size. Also prints the channel sizes.
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.ndimage import label, map_coordinates

import cores
import film
import fine
import fine_film
import splay

INK, SOFT, BLUE, ORANGE = '#191919', '#666666', '#257de0', '#f47230'
HUB = (798850., 3307700.)                                                                  # middle of the breach: cuts are arcs around it


def arc(r, radius, a=-138., b=-66., step=5.):
    """Distance along an arc south of the breach; new ground minus old, and old ground, in metres."""
    w = np.radians(np.arange(a, b, np.degrees(step / radius))); x, y = HUB[0] + radius * np.cos(w), HUB[1] + radius * np.sin(w); e = r['case']['cell']; q = [(y - r['corner'][1]) / e - .5, (x - r['corner'][0]) / e - .5]; f = lambda k: map_coordinates(r[k], q, order=1); return np.arange(len(w)) * step, f('z'), f('z0')


def channels(r, radius, deep=.25):
    """Channels crossed by the arc: where the ground lies `deep` or more below its surroundings (the upper quarter within 250 m)."""
    s, z, _ = arc(r, radius); n = int(250 / 5); banks = np.array([np.percentile(z[max(0, k - n):k + n + 1], 75) for k in range(len(z))]); low = banks - z; lab, m = label(low > deep); out = [(float((lab == k).sum() * 5), float(low[lab == k].max())) for k in range(1, m + 1) if (lab == k).sum() * 5 >= 15]; return out


def main(folder, parent, middle=None):
    runs = [('100 m', splay.result(parent)), *([('50 m', fine.result(middle))] if middle else []), ('20 m', fine.result(folder))]; r = runs[-1][1]; runs[-1] = (f"{r['case']['cell']:.0f} m", r); sizes = {}
    for name, k in runs:
        sizes[name] = {int(d): dict(count=len(c), width_m=float(np.median([a for a, _ in c])) if c else 0, depth_m=float(np.median([b for _, b in c])) if c else 0, deepest_m=max([b for _, b in c], default=0)) for d in (1500, 2000, 2500, 3000) for c in [channels(k, d)]}
    (Path(folder) / 'channels.json').write_text(json.dumps(sizes, indent=1)); print(json.dumps(sizes)); c = fine.compare(r)
    plt.rcParams.update({'font.size': 11, 'axes.edgecolor': '#cccccc', 'text.color': INK, 'axes.labelcolor': INK, 'xtick.color': SOFT, 'ytick.color': SOFT}); f = plt.figure(figsize=(13, 14), dpi=150); g = f.add_gridspec(3, 2, height_ratios=(1.55, .8, 1), hspace=.26, wspace=.2); P = fine_film.PLAN; km = (0, P[2] / 1000, 0, P[2] * 790 / 900 / 1000)
    where = 2300; w = np.radians(np.linspace(-138, -66, 80)); ax = []
    for n, (name, k) in enumerate((runs[0], runs[-1])):
        a = f.add_subplot(g[0, n]); ax.append(a); a.imshow(fine_film.plan(k, 1800, 1580), extent=km); a.plot((HUB[0] + where * np.cos(w) - P[0]) / 1000, (HUB[1] + where * np.sin(w) - P[1]) / 1000, '--', color='white', lw=1.6); a.set_title(('Before: ' if n == 0 else 'Now: ') + name + ' cells', loc='left', weight='bold', fontsize=13); a.set_xlabel('km')
    s = plt.cm.ScalarMappable(plt.Normalize(0, 2), matplotlib.colors.ListedColormap(film.ramp(np.linspace(0, 45, 256)) / 255)); f.colorbar(s, ax=ax, label='New mud and sand (m)', shrink=.8, pad=.015)
    a = f.add_subplot(g[1, :]); x, z, z0 = arc(r, where); _, zc, _ = arc(runs[0][1], where); a.fill_between(x / 1000, z0, z, where=z > z0, color='#e0b070', lw=0, label='New ground'); a.fill_between(x / 1000, z, z0, where=z < z0, color='#5a4a44', lw=0, label='Cut away'); a.plot(x / 1000, z, color=INK, lw=1.6, label=f'After, {runs[-1][0]} cells'); a.plot(x / 1000, zc, color=BLUE, lw=1.8, label='After, 100 m cells'); a.plot(x / 1000, z0, color=SOFT, lw=1.1, ls=':', label='Before the flood'); a.set(xlim=(0, x[-1] / 1000), xlabel='km along the dashed line, west to east', ylabel='Height (m)', ylim=(min(-.6, z.min() - .2), max(z.max(), zc.max()) + .55)); a.legend(frameon=False, ncol=5, loc='upper left', fontsize=9.5); a.set_title('A cut across the channels, 2.3 km from the breach', loc='left', weight='bold', fontsize=13)
    b = f.add_subplot(g[2, 0]); d = np.array(c['distance_m']) / 1000; o, q = np.array(c['core_cm']), np.array(c['model_cm']); b.plot([d, d], [o, q], color='#cccccc', lw=1.2, zorder=1); b.plot(d, o, 'o', ms=8, color=ORANGE, mec='white', label='Core'); b.plot(d, q, 's', ms=7, color=BLUE, mec='white', label='Model at the same place'); b.legend(frameon=False); b.set(xlabel="Distance from the paper's starting point (km)", ylabel='Thickness (cm)', ylim=(-1.5, 1.08 * max(o.max(), q.max()))); b.set_title(f"{len(o)} cores: typical miss {c['typical_miss_cm']:.0f} cm", loc='left', weight='bold', fontsize=13)
    h = f.add_subplot(g[2, 1]); w = np.load(fine.HERE / 'data' / 'ground-1927.npz')['flow']; h.plot(w[:, 0], w[:, 1], color=ORANGE, lw=2, label='Measured in 1927'); h.plot(r['log'][:, 0], r['log'][:, 1], color=BLUE, lw=2.4, label='Model'); h.legend(frameon=False); h.set(xlabel='Days after April 29, 1927', ylabel='Flow through the breach (m³/s)', ylim=(0, 10000), xlim=(0, 80)); h.set_title('Flow, from the mesh itself', loc='left', weight='bold', fontsize=13)
    for a in (a, b, h):
        [a.spines[k].set_visible(False) for k in ('top', 'right')]; a.grid(axis='y', color='#eeeeee'); a.set_axisbelow(True)
    out = Path(__file__).parent / 'figures' / 'close-up-1927.png'; f.savefig(out, bbox_inches='tight'); print(out)


if __name__ == '__main__':
    main(*sys.argv[1:])
