"""The 1927 clay layer in the marsh cores, read off the figures of Day et al. (2016). The paper gives no table.

Figure 3c: distance and thickness of every core.    Figure 3a: density of the layer in six cores.    Figure 2: where the cores are.
The two sets are not labelled alike, so they are joined by distance. Two problems in the paper had to be worked around:
  * the scale bar on Figure 2 is about 1.5 times too long: Lake Lery, Bonnet Carre and the 2 km breach all fit 28 m a pixel, not 18.4;
  * the distances in Figure 3c do not start at the levee. They fit a point about 2.9 km south-east of it (typical misfit 0.3 km).
So a core's thickness is firm, but its place on the map is a best match.      python cores.py  ->  data/cores.csv
"""
import csv
import math
from pathlib import Path

import numpy as np
from scipy.optimize import linear_sum_assignment

HERE = Path(__file__).parent
MAP = np.array([(287, 140), (347, 138), (255, 204), (210, 255), (290, 286), (347, 302), (238, 353), (308, 380), (397, 405), (463, 446), (489, 380), (544, 430), (630, 409), (487, 271), (503, 132), (553, 204), (597, 237), (648, 194), (711, 156), (728, 220), (817, 393),
                (324, 237), (400, 253), (544, 312), (670, 260), (760, 271), (800, 328)], float)          # pixels; the last six are the cores with density
LAKE_PIXEL, LAKE, PIXEL = np.array([655., 340.]), np.array([805900., 3300500.]), 28.          # middle of Lake Lery in the figure and in UTM 15N; metres a pixel
PLOT = [(286, 628), (422, 242), (461, 353), (564, 520), (579, 76), (595, 353), (644, 408), (656, 506), (682, 437), (700, 493), (703, 353), (761, 534), (804, 548), (806, 660), (849, 548), (905, 576), (910, 520), (948, 618), (969, 660), (986, 576), (1020, 660), (1036, 660), (1058, 660), (1031, 520), (1076, 493), (1126, 660), (1136, 520), (1221, 604), (1326, 660)]
DENSITY = np.array([(3637, .975), (4133, .905), (4716, .885), (6874, .458), (8579, .340), (10090, .238)])          # m, g/cm3
START = np.array([801000., 3305750.])          # where the distances in Figure 3c fit best


def measured():
    """Distance (m) and thickness (cm) of the 29 points in Figure 3c."""
    return np.array([((x - 244) / (1406 - 244) * 12000, round(max(0, (660 - y) / (660 - 34) * 45))) for x, y in PLOT])


def places():
    a = math.radians(-3.1 * math.sin(math.radians(29.85))); v = np.c_[MAP[:, 0] - LAKE_PIXEL[0], LAKE_PIXEL[1] - MAP[:, 1]] * PIXEL          # map north to grid north
    return v @ np.array([[math.cos(a), math.sin(a)], [-math.sin(a), math.cos(a)]]) + LAKE


def density(d):
    """Dry density (kg/m3) of the layer at Figure 3 distance d: their six cores, held at 980 closer in and 238 farther out."""
    k = np.polyfit(DENSITY[2:, 0], np.log(DENSITY[2:, 1]), 1); return np.clip(1000 * np.exp(np.polyval(k, d)), 238, 980)


def mineral(d):
    """Share of the layer that is not plant matter (Figure 3b fit)."""
    return 1 - 4e-9 * np.asarray(d, float) ** 1.9438


def table():
    m, p = measured(), places(); d = np.hypot(*(p - START).T); heavy = [int(np.argmin(abs(m[:, 0] - x) + 1e6 * (m[:, 1] == 0))) for x in DENSITY[:, 0]]; rest = [i for i in range(len(m)) if i not in heavy]; row = np.zeros(len(p), int)
    for a, b in ((np.arange(21, 27), heavy), (np.arange(21), rest)):
        cost = np.minimum(abs(d[a, None] - m[b, 0][None]), 1500) ** 2; i, j = linear_sum_assignment(cost); row[a[i]] = np.array(b)[j]
    return [dict(core=k + 1, east=round(p[k, 0]), north=round(p[k, 1]), distance_m=round(m[row[k], 0]), thickness_cm=int(m[row[k], 1]), density=k > 20, misfit_m=round(d[k] - m[row[k], 0])) for k in range(len(p))]


if __name__ == '__main__':
    t = table()
    with open(HERE / 'data' / 'cores.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, t[0]); w.writeheader(); w.writerows(t)
    print(len(t), 'cores;', sum(r['thickness_cm'] > 0 for r in t), 'with clay; typical misfit', round(np.sqrt(np.mean([r['misfit_m'] ** 2 for r in t]))), 'm')
