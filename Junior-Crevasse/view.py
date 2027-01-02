"""Quick looks at a run: the water from above, and how the numbers change with time."""
import sys
from pathlib import Path

import numpy as np

import scene as S


def load(f):
    """One saved map: x, y of the cells, then water height, surface speed (x, y), speed near the bed (x, y) and, in newer runs,
    the ground height and the stress on it (in units of 100 Pa)."""
    b = Path(f).read_bytes(); nx, ny, x0, y0, h = np.frombuffer(b[:20], '<f4'); nx, ny = int(nx), int(ny); a = np.frombuffer(b[20:], '<i2').reshape(-1, ny, nx) / 1000.; return x0 + h * (np.arange(nx) + .5), y0 + h * (np.arange(ny) + .5), a


def maps(folder):
    return sorted((Path(folder) / 'vessel/maps').glob('*.bin'), key=lambda p: float(p.stem))


def series(folder):
    """The vessel's diary; a run that was stopped and carried on is joined up."""
    out = []
    for f in sorted((Path(folder) / 'vessel').glob('vessel-*.dat'), key=lambda p: float(p.stem[7:])):
        a = np.loadtxt(f, ndmin=2); 
        if len(a): out = [q for q in out if q[0] < a[0, 0]] + list(a)
    return np.array(out)


def outline(v, s, level=.5):
    """Hull seen from above at time row s, for vessel sizes v."""
    L, B, b, t = v['length'], v['beam'], v['bow'], v['stern']; x = np.linspace(-L / 2, L / 2, 80); w = B / 2 * np.where(x > L / 2 - b, 1 - np.clip((x - L / 2 + b) / b, 0, 1) ** 1.9, np.where(-x > L / 2 - t, 1 - np.clip((-x - L / 2 + t) / t, 0, 1) ** 2.4, 1)); p = np.concatenate([np.stack([x, w], 1), np.stack([x, -w], 1)[::-1]]); a = np.radians(s[3]); return np.stack([s[1] + np.cos(a) * p[:, 0] - np.sin(a) * p[:, 1], s[2] + np.sin(a) * p[:, 0] + np.cos(a) * p[:, 1]], 1)


if __name__ == '__main__':
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, json, junior
    folder = Path(sys.argv[1]); M = maps(folder); q = series(folder); n = int(sys.argv[3]) if len(sys.argv) > 3 else 1; pick = [M[round(i)] for i in np.linspace(len(M) / n - 1, len(M) - 1, n)]; c = json.loads((folder / 'try.json').read_text()) if (folder / 'try.json').exists() else None
    f, ax = plt.subplots(2, n, figsize=(7.5 * n, 12), squeeze=False)
    for k, m in enumerate(pick):
        x, y, a = load(m); X, Y = np.meshgrid(x, y); dry = S.height(X, Y) > a[0] - .05; t = float(m.stem); sp = np.hypot(a[1], a[2])
        for r, (v, lo, hi, cm) in enumerate(((np.where(dry, np.nan, sp), 0, 7, 'turbo'), (np.where(dry, np.nan, a[0]), -2.2, .4, 'viridis'))):
            i = ax[r, k].pcolormesh(x, y, v, vmin=lo, vmax=hi, cmap=cm); ax[r, k].set_aspect('equal'); ax[r, k].set_title(f'{t:.0f} s'); plt.colorbar(i, ax=ax[r, k], shrink=.6); ax[r, k].contour(X, Y, S.height(X, Y), [0.], colors='k', linewidths=.8)
            if c: ax[r, k].fill(*outline(junior.TRIES[c['name']]['vessel'], q[np.argmin(abs(q[:, 0] - t))]).T, fc='.25', ec='w')
        ax[0, k].quiver(X[::5, ::5], Y[::5, ::5], np.where(dry, np.nan, a[1])[::5, ::5], np.where(dry, np.nan, a[2])[::5, ::5], scale=90, width=.0016)
    plt.tight_layout(); plt.savefig(sys.argv[2], dpi=60)
    print('gap flow', [(round(t), round(float(np.interp(t, q[:, 0], np.convolve(q[:, 14], np.ones(25) / 25, 'same'))))) for t in np.linspace(q[0, 0] + 2, q[-1, 0] - 2, 12)])
    if c: print('\n'.join(' '.join(f'{v:9.2f}' for v in (*q[i, :5], *q[i, 5:14] / 1e6, *q[i, 15:17])) for i in np.linspace(0, len(q) - 1, 16).astype(int)))
