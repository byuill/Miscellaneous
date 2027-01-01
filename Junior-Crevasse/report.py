"""Numbers for the guide and the slides: python report.py RUNFOLDER writes results.json."""
import json
import sys
from pathlib import Path

import numpy as np

import junior
import scene as S
import view


def one(folder, full=None):
    q = view.series(folder); c = json.loads((Path(folder) / 'try.json').read_text()) if (Path(folder) / 'try.json').exists() else dict(name='open', begin=0.); t = q[:, 0]; M = view.maps(folder)
    mean = lambda a, b, k: float(np.trapezoid(q[(t >= a) & (t <= b)][:, k], t[(t >= a) & (t <= b)]) / (min(b, t[-1]) - a)); end = t[-1]; out = dict(name=c['name'], flow_m3s=round(mean(end - 40, end, 14)), seconds=round(end - c['begin']))
    # Fastest water within a metre of the bed around the gap: the 99th percentile over the last 40 s
    fast = []
    for m in M[-40::4]:
        x, y, a = view.load(m); X, Y = np.meshgrid(x, y); k = (abs(X) < 45) & (Y > -45) & (Y < 30) & (S.height(X, Y) < a[0] - .3); fast.append(np.percentile(np.hypot(a[3], a[4])[k], 99))
    out['near_bed_ms'] = round(float(np.mean(fast)), 1)
    if c['name'] != 'open':
        v = junior.TRIES[c['name']]; out.update(heading=round(float(q[-1, 3])), x=round(float(q[-1, 1]), 1), y=round(float(q[-1, 2]), 1), keel=round(float(q[-1, 4]), 2), push_MN=round(float(np.hypot(mean(end - 40, end, 5), mean(end - 40, end, 6))) / 1e6, 2))
        if 'sink' in v: a = c['begin'] + v['sink'][0][0]; out['floating'] = dict(flow_m3s=round(mean(a - 30, a, 14)), push_MN=round(float(np.hypot(mean(a - 30, a, 5), mean(a - 30, a, 6))) / 1e6, 2))
    if full: out['share'] = round(out['flow_m3s'] / full, 2); out.update({'floating_share': round(out['floating']['flow_m3s'] / full, 2)} if 'floating' in out else {})
    return out


if __name__ == '__main__':
    root = Path(sys.argv[1]); o = one(root / 'open'); r = {'open': o}
    for n in junior.TRIES:
        if n != 'open' and (root / n / 'vessel').exists(): r[n] = one(root / n, o['flow_m3s'])
    print(json.dumps(r, indent=1)); (junior.HERE / 'results.json').write_text(json.dumps(r, indent=1))
