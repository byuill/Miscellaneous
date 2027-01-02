"""Reading the runs in which the ground washes away: python scour.py FOLDER out.png [n]   quick look

The ground changes speedUp times faster than in reality, and how fast it goes depends on the soil, so time is given as hours in silt. Wear is
close to proportional to erodibility x time, so the same picture comes later in tougher soil: see SOILS.
"""
import json
import sys
from pathlib import Path

import numpy as np

import junior
import scene as S
import view

# Middle erodibilities, (mm/h)/Pa, from Table 2 of Moree (2023), USACE, SEDHYD paper 65
SOILS = {'silty sand': 27.7, 'silt': 4.55, 'silty clay': 1.57, 'lean clay': .63}


def info(folder):
    c = json.loads((Path(folder) / 'try.json').read_text()); w = {**junior.WEAR, **(c.get('wear') or {})}; return c, w


def hours(t, w):
    """Hours in silt since the ground began to wash."""
    return np.maximum(np.asarray(t, float) - w['erodeFrom'], 0) * w['speedUp'] / 3600 * w['erodibility'] / SOILS['silt']


def width(x, y, h, level=0.):
    """Length of levee missing at the water line: along the crown, how much now lies under the level."""
    a = np.arange(-66, 66, .5); j = (S.line(a) - y[0]) / (y[1] - y[0]); i = (a - x[0]) / (x[1] - x[0]); from scipy.ndimage import map_coordinates; z = map_coordinates(h, [j, i], order=1); low = z < level; return float((np.hypot(1, np.gradient(S.line(a), a)) * .5)[low].sum()), (float(a[low].min()) if low.any() else 0., float(a[low].max()) if low.any() else 0.)


def history(folder, every=5):
    c, w = info(folder); q = view.series(folder); out = []
    for m in view.maps(folder)[::every]:
        x, y, a = view.load(m); t = float(m.stem); X, Y = np.meshgrid(x, y); near = (abs(X) < 66) & (Y < 34) & (Y > -51); b, (lo, hi) = width(x, y, a[5]); k = abs(q[:, 0] - t) < 3
        out.append((t, float(hours(t, w)), b, lo, hi, float(np.maximum(S.notch(X, Y) - a[5], 0)[near & (Y < 20)].max()), float(q[k, 14].mean()), float(np.interp(t, q[:, 0], q[:, 3])), float(np.interp(t, q[:, 0], q[:, 18])), float(np.interp(t, q[:, 0], q[:, 1])), float(np.interp(t, q[:, 0], q[:, 2]))))
    return np.array(out)         # time, hours in silt, width, low x, high x, deepest dig, flow, heading, soil lost, ship x, y


if __name__ == '__main__':
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    folder = Path(sys.argv[1]); n = int(sys.argv[3]) if len(sys.argv) > 3 else 3; c, w = info(folder); M = view.maps(folder); q = view.series(folder); pick = np.linspace(len(M) / n - 1, len(M) - 1, n).round().astype(int); f, ax = plt.subplots(3, n, figsize=(7.5 * n, 19), squeeze=False)
    for k, i in enumerate(pick):
        L = [view.load(m)[2] for m in M[max(i - 5, 0):i + 1]]; x, y, _ = view.load(M[i]); a = np.mean(L, 0); t = float(M[i].stem); X, Y = np.meshgrid(x, y); dry = a[5] > a[0] - .1
        for r, (v, lo, hi, cm) in enumerate(((np.where(dry, np.nan, np.hypot(a[1], a[2])), 0, 6, 'turbo'), (np.where(dry, np.nan, a[6] * 100), 0, 120, 'inferno'), (a[5], -10, 1, 'terrain'))):
            m = ax[r, k].pcolormesh(x, y, v, vmin=lo, vmax=hi, cmap=cm); plt.colorbar(m, ax=ax[r, k], shrink=.6); ax[r, k].set_aspect('equal'); ax[r, k].contour(X, Y, a[5], [-6, -4.5, -1.5, 0], colors='w' if r < 2 else 'k', linewidths=.7); ax[r, k].set_xlim(-75, 110); ax[r, k].set_ylim(-60, 75); ax[r, k].set_title(f'{t:.0f} s, {hours(t, w):.0f} h in silt, gap {width(x, y, a[5])[0]:.0f} m')
            if junior.TRIES[c['name']].get('present', True): ax[r, k].plot(*view.outline(junior.TRIES[c['name']]['vessel'], q[np.argmin(abs(q[:, 0] - t))]).T, c='c', lw=2)
    plt.tight_layout(); plt.savefig(sys.argv[2], dpi=50); h = history(folder, max(len(M) // 14, 1)); print('time hours width lo hi dig flow heading lost x y'); print(np.array2string(h, precision=1, suppress_small=True))
