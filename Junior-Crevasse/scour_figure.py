"""One picture comparing the washing ground with and without the ship: python scour_figure.py SHIP_FOLDER NO_SHIP_FOLDER out.png"""
import sys

import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.ndimage import map_coordinates

import junior
import scene as S
import scour
import view
from scour_film import DIG

FT = 3.2808; SHIP, NONE, INK, MUTED = '#eb6834', '#2a78d6', '#0b0b0b', '#52514e'


def main(ship, none, out, at=(6, 16, 26)):
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 11, 'text.color': INK, 'axes.labelcolor': MUTED, 'xtick.color': MUTED, 'ytick.color': MUTED, 'axes.edgecolor': '#c3c2b7'}); fig = plt.figure(figsize=(15, 13.4), facecolor='#fcfcfb'); g = fig.add_gridspec(3, 6, left=.05, right=.985, top=.895, bottom=.085, hspace=.24, wspace=.45, height_ratios=(1, 1, .82)); hist = {}
    fig.text(.05, .965, 'She slowed the break, then turned the water on the downstream bank', fontsize=20, weight='bold'); fig.text(.05, .936, 'Feet of ground washed out around the same 66 ft starting hole, with and without the Inspector. River at the top, land below.', fontsize=12.5, color=MUTED)
    for r, (folder, name) in enumerate(((ship, 'With the ship'), (none, 'No ship'))):
        c, w = scour.info(folder); M = view.maps(folder); H = np.array([scour.hours(float(m.stem), w) for m in M]); q = view.series(folder); hist[name] = scour.history(folder, 2)
        for k, h in enumerate(at):
            i = int(np.argmin(abs(H - h))); x, y, a = view.load(M[i]); X, Y = np.meshgrid(np.arange(-51, 63, .25), np.arange(-53, 41, .25)); d = x[1] - x[0]; z = map_coordinates(a[5], [(Y - y[0]) / d, (X - x[0]) / d], order=1); ax = fig.add_subplot(g[r, 2 * k:2 * k + 2]); dug = np.maximum(S.notch(X, Y) - z, 0); col = DIG(np.clip(dug / 7, 0, 1))[..., :3]; col[dug < .15] = (.80, .76, .68); col[z > 0] = (.44, .50, .28); col[(z < -6) & (dug < .15)] = (.49, .41, .29)
            ax.imshow(col, origin='lower', extent=(-51 * FT, 63 * FT, -53 * FT, 41 * FT), interpolation='bilinear'); ax.set_xlim(-165, 205); ax.set_ylim(-170, 130); ax.set_xticks([]); ax.set_yticks([]); [s.set_visible(False) for s in ax.spines.values()]
            if junior.TRIES[c['name']].get('present', True): ax.fill(*(view.outline(junior.TRIES[c['name']]['vessel'], q[np.argmin(abs(q[:, 0] - float(M[i].stem)))]).T * FT), fc='#1e1b19', ec='w', lw=1.3)
            ax.set_title(f'{name}, {h} hours: {scour.width(x, y, a[5])[0] * FT:.0f} ft missing', fontsize=12.5, loc='left', color=INK)
            if r == 0 and k == 0: ax.annotate('river flows this way', (120, 112), (-150, 112), color='w', va='center', fontsize=10.5, arrowprops=dict(arrowstyle='->', color='w', lw=1.5))
    last = min(h[-1, 1] for h in hist.values())
    for k, (col, title, f) in enumerate(((2, 'Levee missing at the water line, ft', FT), (6, 'Water through the gap, ft³/s', 35.3147), (8, 'Soil washed away, thousand yd³', 1.30795e-3))):
        ax = fig.add_subplot(g[2, 2 * k:2 * k + 2], facecolor='#fcfcfb'); ax.set_title(title, loc='left', fontsize=12.5); ax.grid(axis='y', color='#e1e0d9', lw=.8); ax.set_axisbelow(True); [ax.spines[s].set_visible(False) for s in ('top', 'right', 'left')]; ax.tick_params(length=0); ax.set_xlabel('Hours, if the levee is silt')
        for name, c in (('With the ship', SHIP), ('No ship', NONE)):
            h = hist[name]; m = h[:, 1] > 0; ax.plot(h[m, 1], h[m, col] * f, color=c, lw=2.2); ax.annotate(name, (h[-1, 1], h[-1, col] * f), (-6, 8), textcoords='offset points', ha='right' , color=INK, fontsize=11, weight='bold'); ax.plot(h[-1, 1], h[-1, col] * f, 'o', color=c, ms=8, mec='#fcfcfb', mew=1.5, clip_on=False)
        ax.set_ylim(0, ax.get_ylim()[1] * 1.08); ax.set_xlim(0, 49); ax.yaxis.set_major_formatter(lambda v, _: f'{v:,.0f}')
    cax = fig.add_axes([.80, .944, .16, .010]); cax.imshow(np.linspace(0, 1, 256)[None], aspect='auto', cmap=DIG, extent=(0, 23, 0, 1)); cax.set_yticks([]); cax.set_xticks([0, 23], ['0', '23 ft']); cax.tick_params(length=0, labelsize=10); [s.set_visible(False) for s in cax.spines.values()]
    fig.text(.05, .022, 'OpenFOAM model with washing ground. The soil and the starting hole are guesses, and erosion runs 540 times faster than real. In lean clay the same steps take about 7 times as long.', fontsize=10.5, color=MUTED); fig.savefig(out, dpi=130, facecolor=fig.get_facecolor())


if __name__ == '__main__': main(*sys.argv[1:4])
