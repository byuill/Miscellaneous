"""A long run that survives being stopped: python long_run.py FOLDER [latest end, s]   Start it again and it goes on from the last good save.

It runs in steps of a minute and ends when she has broken loose and come to rest: under 1 degree and 1 m of movement in 100 s.
"""
import re
import shutil
import sys
from pathlib import Path

import numpy as np

import junior
import view


def good(folder):
    """Throw away saves cut off half way, and keep only the last few copies of the ground."""
    P = [folder / f'processor{i}' for i in (0, 1)]
    if not all(p.exists() for p in P): [shutil.rmtree(p, ignore_errors=True) for p in P]; return 0.
    names = sorted({d.name for p in P for d in p.iterdir() if re.fullmatch(r'[\d.]+', d.name) and float(d.name) > 0}, key=float); ref = None; ok = 0.
    for n in names:
        size = [sum(f.stat().st_size for f in (p / n).rglob('*') if f.is_file()) for p in P]; files = [{'U', 'p_rgh', 'alpha.water', 'phi', 'nut'} <= {f.name for f in (p / n).iterdir()} if (p / n).exists() else False for p in P]; g = folder / 'vessel' / f'ground-{n}.bin'; state = all((p / n / 'uniform/vesselState').exists() for p in P)
        if all(files) and state and g.exists() and g.stat().st_size > 1e5 and (ref is None or min(a / b for a, b in zip(size, ref)) > .9): ref = ref or size; ok = float(n)
        else: print('dropping cut-off save', n, flush=True); [shutil.rmtree(p / n, ignore_errors=True) for p in P]
    for g in sorted((folder / 'vessel').glob('ground-*.bin'), key=lambda f: float(f.stem[7:]))[:-4]:
        if g.stem[7:] not in names: g.unlink()
    return ok


def rest(folder, t):
    q = view.series(folder); then, now = (np.array([np.interp(a, q[:, 0], q[:, c]) for c in (1, 2, 3)]) for a in (t - 100, t)); move = now - then
    print(f'{t:.0f} s: moved {np.hypot(*move[:2]):.2f} m and turned {move[2]:.2f} degrees in 100 s, heading {now[2]:.1f}', flush=True); return now[2] < -118 and abs(move[2]) < 1 and np.hypot(*move[:2]) < 1


if __name__ == '__main__':
    folder = Path(sys.argv[1]); last = float(sys.argv[2]) if len(sys.argv) > 2 else 1500.; t = good(folder)
    while t < last:
        end = (t // 60 + 1) * 60; junior.run(folder, end, keep=10.); new = good(folder)
        if new <= t: raise SystemExit(f'no progress past {t}')
        t = new
        if t > 200 and rest(folder, t): print('AT REST', t, flush=True); break
    print('DONE', t, flush=True)
