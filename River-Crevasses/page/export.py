"""Packs the river for the web page: page/river.json (read by page/solver.js).   python page/export.py"""
import base64
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from river import OUTLETS, River

R = River(); levels = np.arange(-2., 26.01, 1.); pick = lambda t: np.array([np.interp(levels, R.level, r) for r in t]); b = lambda a, k: base64.b64encode(np.asarray(a).astype(k).tobytes()).decode(); K, A, al = pick(R.K), pick(R.A), np.clip(pick(R.alpha), 1, 3.55); ks, As = K.max(1), A.max(1); hole = lambda c: np.where(np.isfinite(c), np.round(c * 100), -32768)
out = dict(n=len(R.mile), dx=R.dx, low=float(levels[0]), levels=len(levels), K=b(np.round(K / ks[:, None] * 65535), '<u2'), A=b(np.round(A / As[:, None] * 65535), '<u2'), alpha=b(np.round((al - 1) * 100), 'u1'), Kmax=b(ks, '<f4'), Amax=b(As, '<f4'), mile=b(R.mile, '<f4'), west=b(hole(R.west), '<i2'), east=b(hole(R.east), '<i2'), landWest=b(R.land['west'], '<f4'), landEast=b(R.land['east'], '<f4'), tilt=b(np.minimum(R.width, 1500) * np.clip(R.curve, -1e-3, 1e-3) / 9.81, '<f4'), lon=b(np.round(R.lon, 4), '<f4'), lat=b(np.round(R.lat, 4), '<f4'), outlets=OUTLETS, set={k: R.set[k] for k in ('gulf', 'gulf_rise', 'ease', 'clog', 'loss', 'weir', 'spread', 'spread_power', 'back', 'apart')})
(Path(__file__).parent / 'river.json').write_text(json.dumps(out)); print(round(len(json.dumps(out)) / 1e3), 'kB')
