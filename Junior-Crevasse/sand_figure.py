"""Maps of where sand settled: python sand_figure.py RUN_FOLDER sand.npz out.png"""
import sys

import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

import junior
import scour
import view

FT, INK, MUTED = 3.2808, '#0b0b0b', '#52514e'
SAND = LinearSegmentedColormap.from_list('sand', ['#cde2fb', '#6da7ec', '#2a78d6', '#184f95', '#0d366b'])
SHOW = (('base', 'Middle guess: fine sand, 30% of the levee'), ('all sand', 'Levee all sand'), ('drops faster', 'Sand drops out much faster'))


def main(folder, sand, out):
    d = np.load(sand, allow_pickle=True); K = list(d['cases']); b = d['beds'][-1]; x, y, z = d['x'] * FT, d['y'] * FT, d['z']; c, _ = scour.info(folder); q = view.series(folder)
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 11, 'text.color': INK}); f, ax = plt.subplots(1, 3, figsize=(17, 6.9), facecolor='#fcfcfb'); f.subplots_adjust(.03, .15, .99, .80, .04)
    f.text(.03, .935, 'Sand settles in the slack corners, not in the gap or under the ship', fontsize=20, weight='bold'); f.text(.03, .885, 'Sand left behind by the time she came to rest. River at the top flowing left to right, flooded land below.', fontsize=12.5, color=MUTED)
    for a, (k, t) in zip(ax, SHOW):
        v = b[K.index(k)]; col = np.ones(z.shape + (3,)) * np.array([.925, .915, .89]); col[z < -6] = (.85, .835, .80); col[z > 0] = (.44, .50, .28); a.imshow(col, origin='lower', extent=(x[0], x[-1], y[0], y[-1])); m = a.pcolormesh(x, y, np.where(v > .1, v * FT, np.nan), vmin=0, vmax=8, cmap=SAND, rasterized=True)
        a.fill(*(view.outline(junior.TRIES[c['name']]['vessel'], q[-1]).T * FT), fc='#1e1b19', ec='w', lw=1.2); a.set_xlim(-230, 480); a.set_ylim(-340, 330); a.set_aspect('equal'); a.set_xticks([]); a.set_yticks([]); [s.set_visible(False) for s in a.spines.values()]; a.set_title(t, loc='left', fontsize=12.5)
    A = dict(fontsize=10.5, color=INK, arrowprops=dict(arrowstyle='-', color=INK, lw=.9), va='center'); ax[0].annotate('bar behind the\nupstream end', (-122, -42), (-215, -170), **A); ax[0].annotate('bar behind the\ndownstream end', (150, -75), (60, -270), **A); ax[0].annotate('darker ground:\nmore than 20 ft deep', (-95, 95), (-215, 210), **A)
    cax = f.add_axes([.74, .09, .22, .018]); cb = f.colorbar(m, cax=cax, orientation='horizontal', extend='max'); cb.set_label('Sand left behind, ft', fontsize=10.5); cb.outline.set_visible(False)
    f.text(.03, .035, 'Sand sent through the saved flow of the OpenFOAM run. It cannot push back on the water or the ship.\nThe amount of sand in the levee and the river is a guess.', fontsize=10.5, color=MUTED); f.savefig(out, dpi=130, facecolor=f.get_facecolor())


if __name__ == '__main__': main(*sys.argv[1:4])
