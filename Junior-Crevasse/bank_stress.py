"""Stress on the levee ends with and without the ship, ground held still: python bank_stress.py SHIP_FOLDER NO_SHIP_FOLDER out.png [from seconds]

Both runs need the same hole. Stress is averaged over the time from the given second to the end.
"""
import json
import sys

import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

import scene as S
import view

FT, PSF = 3.2808, 1 / 47.88


def mean(folder, t0):
    L = [view.load(m) for m in view.maps(folder) if float(m.stem) >= t0]; x, y, _ = L[0]; a = np.array([b[2] for b in L]); wet = a[:, 0] - a[:, 5] > .1
    s = np.where(wet, a[:, 6] * 100, 0); return x, y, s.mean(0), np.percentile(s, 95, 0), a[:, 5].mean(0), np.where(wet.mean(0) > .5, np.hypot(a[:, 1], a[:, 2]).mean(0), 0), len(L)


def zones(x, y, z):
    """Sloping ground within 15 m of each levee end, and the floor of the gap between them."""
    X, Y = np.meshgrid(x, y); along = X; off = Y - S.line(X); edge = S.GAP / 2; near = abs(off) < 8; bank = near & (z > -5.2) & (z < .2)
    return {'upstream end': bank & (along < -edge + 7) & (along > -edge - 10), 'downstream end': bank & (along > edge - 7) & (along < edge + 10), 'floor of the gap': near & (abs(along) < edge - 7)}


def main(ship, none, out=None, t0=90.):
    R = {k: mean(f, t0) for k, f in (('With the ship', ship), ('No ship', none))}; res = {}
    for k, (x, y, s, p, z, v, n) in R.items():
        res[k] = {q: dict(mean=float(s[m].mean()), peak=float(np.percentile(s[m], 95)), cells=int(m.sum())) for q, m in zones(x, y, z).items()}; res[k]['maps'] = n
    print(json.dumps(res, indent=1)); return R, res


if __name__ == '__main__': main(*sys.argv[1:4], *(float(v) for v in sys.argv[4:5]))
