"""A straight 30 km reach with one crevasse in 2D (splay.c, 50 m cells) against the one-dimensional method.   python check2d.py"""
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'Crevasse-1927'))
import splay

NX, NY, DX, WET, BED, N, UP, DOWN, GAP = 604, 22, 50., 16, -15., .025, 5., 3.4, 1000.


def run(gap, hours=14.):
    """Level held at both ends. River in rows 2 to 17; the gap opens onto a low sink. Returns level, speed along and depth on the grid."""
    with tempfile.TemporaryDirectory() as t:
        t = Path(t); z = np.full((NY, NX), 9., 'f4'); live = np.zeros((NY, NX), 'u1'); z[2:2 + WET] = BED; live[2:2 + WET, 1:-1] = 1; live[2:2 + WET, 1] = 3; live[2:2 + WET, -2] = 2; lev = np.where(live > 0, np.linspace(UP, DOWN, NX)[None], 0.).astype('f4'); k = slice(NX // 2 - int(gap / DX / 2), NX // 2 + int(gap / DX / 2))
        if gap:
            z[2 + WET, k] = 1.5; live[2 + WET, k] = 1; lev[2 + WET, k] = 1.5; z[3 + WET, k] = -2.; live[3 + WET, k] = 2; lev[3 + WET, k] = -1.
        with open(t / 's', 'w') as f:
            print(NX, NY, DX, 1, hours / 24, hours / 24, .45, 0, file=f); print(1, 9e-5, 0, file=f); print(1e-3, .2, 0, 1000, 0, file=f); print(1e9, 0, 1000, file=f); print(3, 0, 0, 1, 2, 9, 0, 0, 0, 1.5, 1, file=f); print(*[0] * 14, -99, 0, file=f); print(2, file=f); print(0, 0, UP, 1, file=f); print(99, 0, UP, 1, file=f); print(1, file=f); print(5 * NX + 5, 1e6, file=f); print(1e9, 0, 1000, 999, 99, 50, 0, file=f)
        cells = np.flatnonzero(live == 2).astype('i4')
        with open(t / 'g', 'wb') as f:
            [a.astype('f4').tofile(f) for a in (z, np.full_like(z, N), np.full_like(z, .01), lev)]; [a.astype('u1').tofile(f) for a in (live, np.zeros((NY, NX + 1)), np.zeros((NY + 1, NX)), np.zeros_like(live))]
        with open(t / 'e', 'wb') as f:
            np.array([2, len(cells)], 'i4').tofile(f); np.array([0., 99.]).tofile(f); cells.tofile(f); np.tile(np.where(live.ravel()[cells] == 2, np.where(cells // NX > 1 + WET, -1., DOWN), 0), (2, 1)).astype('f4').tofile(f)
        subprocess.run([str(splay.program()), 's', 'g', 'o', 'e'], cwd=t, check=True, stdout=subprocess.DEVNULL, env=dict(os.environ, OMP_NUM_THREADS='2')); a = np.fromfile(t / 'o.frames', 'u1'); size = 32 + 8 * 4 * NX * NY; b = np.frombuffer(a[-size + 32:].tobytes(), '<f4').reshape(8, NY, NX); return b[0] + b[6], b[1], b[0]


def line(flow_down, taken, gap):
    """One dimension: energy equation upstream from the held level."""
    x = (np.arange(NX) + .5) * DX; h = np.full(NX, np.nan); h[-2] = DOWN; share = np.clip((x - (x[NX // 2] - DX / 2 - gap / 2)) / max(gap, 1), 0, 1); Q = flow_down + taken * (1 - share); w = WET * DX
    for i in range(NX - 3, 0, -1):
        v = Q[i + 1] / w / (h[i + 1] - BED); y = h[i + 1]
        for _ in range(20):
            u = Q[i] / w / (y - BED); d = ((y + h[i + 1]) / 2 - BED); m = (u + v) / 2; y = h[i + 1] + v * v / 19.62 + DX * N * N * m * m / d ** (4 / 3) - u * u / 19.62
        h[i] = y
    return h


def main():
    out = {}
    for gap in (0., GAP):
        L, u, h = run(gap); q = (u * h)[2:2 + WET].sum(0) * DX; mean = L[2:2 + WET].mean(0); near, far = L[1 + WET], L[2]; down, up = q[-60:-10].mean(), q[10:60].mean(); one = line(down, up - down, gap); k = slice(12, -12); e = one - mean; c = NX // 2; n = int(gap / DX / 2)
        out[f'gap {gap:.0f} m'] = dict(flow_up=float(up), flow_down=float(down), typical_miss_m=float(np.sqrt((e[k] ** 2).mean())), largest_miss_m=float(abs(e[k]).max()), where_km_from_gap=float((np.argmax(abs(e[k])) + 12 - c) * DX / 1000), steadiness=float(np.ptp(q[10:60]) / up))
        if gap:
            dip = mean - near; out['near the gap'] = dict(lowest_bank_below_mean_m=float(dip[c - n:c + n].max()), at_500_m_upstream_m=float(dip[c - n - 10]), at_1000_m_upstream_m=float(dip[c - n - 20]), far_bank_above_mean_m=float((far - mean)[c - n:c + n].max())); np.savez_compressed(Path(__file__).parent / 'data' / 'check2d.npz', km=(np.arange(NX) + .5 - c) * DX / 1000, mean=mean, near=near, far=far, line=one)
    (Path(__file__).parent / 'data' / 'check2d.json').write_text(json.dumps(out, indent=1)); print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
