"""Where would sand settle? Sends sand through the saved flow of a finished run: python sand.py RUN_FOLDER out.npz

The flow and the washing ground come from the run and are not changed. Sand enters the water from the soil that washes away and from the
river. It is carried by the flow averaged over depth, falls out at its settling speed and is lifted again by the stress on the bed
(Garcia and Parker 1991). Each map is first corrected so that water is neither made nor lost. The bed moves as many times faster than real
as the run's erosion did. One rough answer back to the flow: where sand fills part of the depth, the same water runs faster over it.
"""
import json
import sys
from pathlib import Path

import numpy as np
from matplotlib.path import Path as Shape
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

import junior
import scour
import view

RHO, R, G, NU, POR = 2650., 1.65, 9.81, 1e-6, .4
# name: grain m, share of the soil that is sand, sand in the river kg/m3, factor on the stress felt by the grains, most that the water near the bed can be richer in sand than the average
CASES = {'base': (2e-4, .3, .1, 1, 3), 'all sand': (2e-4, 1, .1, 1, 3), 'fine': (1e-4, .3, .1, 1, 3), 'coarse, all sand': (5e-4, 1, 0, 1, 3), 'no river sand': (2e-4, .3, 0, 1, 3), 'more river sand': (2e-4, .3, .3, 1, 3), 'half the lift': (2e-4, .3, .1, .5, 3), 'drops faster': (2e-4, .3, .1, 1, 200)}


def settle(D):
    """Settling speed, Ferguson and Church (2004)."""
    return R * G * D * D / (18 * NU + np.sqrt(.75 * 1. * R * G * D ** 3))


def flow(f, q, v):
    """Wet cells, depth, flow per metre through the cell sides (made to balance) and stress."""
    x, y, a = view.load(f); X, Y = np.meshgrid(x, y); t = float(Path(f).stem); s = np.array([np.interp(t, q[:, 0], q[:, c]) for c in range(5)]); z = a[5]; top = a[0].copy(); hull = np.zeros(X.shape, bool)
    u, w = (a[1] + a[3]) / 2, (a[2] + a[4]) / 2
    if v: hull = Shape(view.outline(v, s)).contains_points(np.c_[X.ravel(), Y.ravel()]).reshape(X.shape); top[hull] = np.minimum(top[hull], s[4]); u[hull], w[hull] = a[3][hull], a[4][hull]
    h = top - z; wet = h > .15; h = np.where(wet, h, .15); ny, nx = h.shape; n = np.full(h.shape, -1); n[wet] = np.arange(wet.sum())
    hx = np.zeros((ny, nx + 1)); hy = np.zeros((ny + 1, nx)); hx[:, 1:-1] = np.where(wet[:, 1:] & wet[:, :-1], np.minimum(h[:, 1:], h[:, :-1]), 0); hy[1:-1] = np.where(wet[1:] & wet[:-1], np.minimum(h[1:], h[:-1]), 0)
    hx[:, 0], hx[:, -1], hy[0] = h[:, 0] * wet[:, 0], h[:, -1] * wet[:, -1], h[0] * wet[0]                  # open ends; the far river side is closed
    fx = np.zeros_like(hx); fy = np.zeros_like(hy); fx[:, 1:-1] = (u[:, 1:] + u[:, :-1]) / 2; fx[:, 0], fx[:, -1] = u[:, 0], u[:, -1]; fy[1:-1] = (w[1:] + w[:-1]) / 2; fy[0] = w[0]; fx *= hx; fy *= hy
    # smallest change of speed that balances the water: flow = first guess - h grad p
    N = wet.sum(); d = np.zeros(h.shape); I, J, V = [], [], []
    for c, A, B in ((hx[:, 1:-1], n[:, :-1], n[:, 1:]), (hy[1:-1], n[:-1], n[1:])):
        m = c > 0; i, j, k = A[m], B[m], c[m]; I += [i, j]; J += [j, i]; V += [-k, -k]; np.add.at(d, np.where(wet) if False else tuple(np.array(np.where(wet))[:, i]), k); np.add.at(d, tuple(np.array(np.where(wet))[:, j]), k)
    d[:, 0] += 2 * hx[:, 0]; d[:, -1] += 2 * hx[:, -1]; d[0] += 2 * hy[0]; I.append(n[wet]); J.append(n[wet]); V.append(d[wet] + 1e-6)
    div = np.diff(fx, axis=1) + np.diff(fy, axis=0); p = np.zeros(h.shape); p[wet] = splu(coo_matrix((np.concatenate(V), (np.concatenate(I), np.concatenate(J))), (N, N)).tocsc()).solve(-div[wet])
    gx = np.zeros_like(fx); gy = np.zeros_like(fy); gx[:, 1:-1] = np.diff(p, axis=1); gx[:, 0] = 2 * p[:, 0]; gx[:, -1] = -2 * p[:, -1]; gy[1:-1] = np.diff(p, axis=0); gy[0] = 2 * p[0]
    return dict(t=t, x=x, y=y, X=X, Y=Y, z=z, h=h, wet=wet, fx=fx - hx * gx, fy=fy - hy * gy, tau=a[6] * 100, hull=hull, raw=(u, w), left=float(abs(np.diff(fx - hx * gx, axis=1) + np.diff(fy - hy * gy, axis=0))[wet].max()))


def main(folder, out, t0=70., step=1):
    c, wear = scour.info(folder); v = junior.TRIES[c['name']]; v = v['vessel'] if v.get('present', True) else None; q = view.series(folder); fast = wear['speedUp']; M = [m for m in view.maps(folder) if float(m.stem) >= t0][::step]
    K = list(CASES); D, share, river, lift, rich = (np.array([CASES[k][i] for k in K])[:, None, None] for i in range(5)); w = settle(D); rep = np.sqrt(R * G * D ** 3) / NU; skin = lift * (np.log(.6 / .01) / np.log(.6 / (D / 12))) ** 2
    F = flow(M[0], q, v); C = np.where(F['wet'] & (F['z'] < -6), river, 0.) * np.ones_like(D); bed = np.zeros_like(C); start = (C * F['h']).sum((1, 2)); tot = {k: np.zeros(len(K)) for k in ('soil', 'river in', 'out', 'in the water')}; hist = []; snap = []; rate = []
    for k in range(1, len(M)):
        N = flow(M[k], q, v); dt = N['t'] - F['t']; dz = F['z'] - N['z']; loss = np.maximum(dz, 0); loss *= max(dz.sum(), 0) / max(loss.sum(), 1e-9); src = share * loss * (1 - POR) * RHO / fast / dt    # kg/m2/s, in the real rate
        h, wet, fx, fy = N['h'], N['wet'], N['fx'], N['fy']; C = np.where(wet & F['wet'], C * F['h'] / h, 0.); n = max(1, int(np.ceil(dt * ((np.maximum(fx[:, 1:], 0) - np.minimum(fx[:, :-1], 0) + np.maximum(fy[1:], 0) - np.minimum(fy[:-1], 0)) / h)[wet].max() / .9))); s = dt / n; us0 = np.sqrt(N['tau'] / 1000)
        for _ in range(n):
            over = np.clip(h / np.maximum(h - bed, .25), 1, 20); us = us0 * over; hh = h
            P = np.pad(C, ((0, 0), (1, 1), (1, 1))); P[:, 1:-1, 0], P[:, 1:-1, -1] = [np.where(h[:, e] > 6, river[:, 0], 0.) for e in (0, -1)]
            qx = np.where(fx > 0, P[:, 1:-1, :-1], P[:, 1:-1, 1:]) * fx; qy = np.where(fy > 0, P[:, :-1, 1:-1], P[:, 1:, 1:-1]) * fy
            r0 = np.minimum(1 + 31.5 * np.maximum(us / w, .3) ** -1.46, rich); Z5 = (np.sqrt(skin) * us / w * rep ** .6) ** 5; up = np.minimum(w * 1.3e-7 * Z5 / (1 + 1.3e-7 / .3 * Z5) * RHO, bed * (1 - POR) * RHO / (fast * s)) * wet      # what the bed gives up, never more than is there
            base = C + s / hh * (src + up - np.diff(qx, axis=2) - np.diff(qy, axis=1)); base = np.maximum(base, 0) * wet; room = np.maximum(h - .3 - bed, 0) * (1 - POR) * RHO / (fast * s) + up; down = np.minimum(base * (1 - 1 / (1 + s * np.minimum(w * r0, hh / s * 50) / hh)) * hh / s, room); new = base - down * s / hh      # falls out, but cannot fill more than the depth
            tot['soil'] += (src * wet).sum((1, 2)).ravel() * s * fast; tot['river in'] += (np.maximum(qx[:, :, 0], 0).sum(1) - np.minimum(qx[:, :, -1], 0).sum(1)) * s * fast; tot['out'] += (-np.minimum(qx[:, :, 0], 0).sum(1) + np.maximum(qx[:, :, -1], 0).sum(1) - np.minimum(qy[:, 0], 0).sum(1)) * s * fast
            C = new; bed = np.maximum(bed + (down - up) * s * fast / ((1 - POR) * RHO), 0)
        F = N; rate.append(n); hist.append((N['t'], *(bed.sum((1, 2)))))
        if k % 15 == 0 or k == len(M) - 1: snap.append((N['t'], bed.astype('f4'))); print(f"{N['t']:.0f} s, {n} steps, deposit m3", dict(zip(K, bed.sum((1, 2)).round().astype(int).tolist())), 'deepest', bed.max((1, 2)).round(1).tolist(), flush=True)
    tot['in the water'] = ((C * N['h']).sum((1, 2)) - start) * fast
    np.savez_compressed(out, x=N['x'], y=N['y'], z=N['z'], h=N['h'], hull=N['hull'], wet=N['wet'], times=[a for a, _ in snap], beds=np.array([b for _, b in snap]), hist=np.array(hist), cases=K, conc=C.astype('f4'), **{k.replace(' ', '_'): b / ((1 - POR) * RHO) for k, b in tot.items()}); print({k: (b / ((1 - POR) * RHO)).round().tolist() for k, b in tot.items()})


if __name__ == '__main__': main(sys.argv[1], sys.argv[2], *(float(a) for a in sys.argv[3:4]))
