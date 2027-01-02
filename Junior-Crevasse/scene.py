"""The place: river, levee, gap and flooded land at Junior, April 1927, as one height map.

x runs downstream, y from the land (-) to the river (+), z is height above the river level that day (0). Metres.
Sizes come from the 1927 air photos, scaled by the known length of the ship, or are marked as guesses in README.md.
"""
import numpy as np

RIVER, LAND_WATER = 0.0, -1.5            # water on the two sides of the levee
CROWN, GROUND, BATTURE, BED, HOLE = 1.0, -2.9, -1.6, -14.0, -6.0
GAP = 32.0                               # m, clear width at the water line
BEND = np.tan(np.radians(25))            # below the gap the levee turns away from the river
LOW, HIGH = (-90.0, -110.0), (180.0, 135.0)


def smooth(t):
    t = np.clip(t, 0, 1); return t * t * (3 - 2 * t)


def line(x):
    """Middle of the levee."""
    return -np.logaddexp(0, (x - GAP / 2 - 6) / 4) * 4 * BEND


def height(x, y, dug=True):
    """The ground. dug=False leaves out the gap and the scour hole: the levee as it was before."""
    x, y = np.broadcast_arrays(np.asarray(x, float), np.asarray(y, float)); d = (y - line(x)) * np.cos(np.arctan(BEND) * smooth((x - GAP / 2) / 12))
    # Land, batture and river bank without the levee
    bank = 13 + 1.5 * np.sin(x / 23.) + 1.0 * np.sin(x / 9. + 1)
    river = np.maximum(BATTURE - np.maximum(y - bank, 0) / 2.6, BED + .5 * np.sin(x / 31) * np.sin(y / 17)); base = np.where(d < 0, GROUND + (BATTURE - GROUND) * smooth((d + 10) / 20), np.minimum(BATTURE, river))
    base = np.where(d >= 0, np.minimum(GROUND + (BATTURE - GROUND) * smooth((d + 10) / 20), river), base)
    levee = np.where(d > 0, CROWN - np.maximum(d - 1.5, 0) / 2.6, CROWN - np.maximum(-d - 1.5, 0) / 2.3)
    if not dug: return np.maximum(base, levee)
    # Cut the gap: sides about 1 in 1.2; the crown line there is uneven
    open_ = (np.abs(x + .8 * np.sin(y / 5.)) - GAP / 2) / 1.2
    levee = np.minimum(levee, open_)
    h = np.maximum(base, levee)
    # Hole dug by the current: deepest just landward of the levee, running out to the river and fading on the land
    across = np.abs(x) / (GAP / 2 + 5 + .15 * np.maximum(-y, 0)); along = np.where(y < -6, (-y - 6) / 42, (y + 6) / 60); r = np.sqrt(across ** 2.6 + along ** 2)
    pit = HOLE * (1 - smooth((r - .35) / .75)) + 6 * smooth((r - .35) / .75)
    return np.minimum(h, np.maximum(pit, -14)) if h.shape else min(float(h), float(pit))


NOTCH, KEEL = 20.0, -3.8                 # first hole: m wide at the water line, and as deep as the ship's keel needs


def notch(x, y):
    """Just after the ship went in: a slot barely wider than her, from the river to her bow, and nothing scoured yet."""
    x, y = np.broadcast_arrays(np.asarray(x, float), np.asarray(y, float)); slot = np.maximum(KEEL + (np.abs(x) - (NOTCH / 2 + KEEL * .8)) / .8 * 1., KEEL); tip = KEEL + np.maximum(-17 - y, 0) / 2.
    return np.minimum(height(x, y, False), np.maximum(slot, tip))


def floor(x, y, start=notch, deep=-11.5, oval=(66., 42., -8.)):
    """How far down the ground may wash away. Equal to the start outside an oval round the gap, so the far ground is fixed."""
    x, y = np.broadcast_arrays(np.asarray(x, float), np.asarray(y, float)); r = np.sqrt((x / oval[0]) ** 2 + ((y - oval[2]) / oval[1]) ** 2); h = start(x, y); w = smooth((1 - r) / .28); return np.minimum(h, h * (1 - w) + deep * w)


def stl(path, step=1.0, height=height):
    """The ground as a surface for the mesher, carried past the edges of the water."""
    x = np.arange(LOW[0] - 4, HIGH[0] + 4 + step, step); y = np.arange(LOW[1] - 4, HIGH[1] + 4 + step, step); X, Y = np.meshgrid(x, y, indexing='ij'); P = np.stack([X, Y, height(X, Y)], -1)
    a, b, c, d = P[:-1, :-1], P[1:, :-1], P[1:, 1:], P[:-1, 1:]; T = np.concatenate([np.stack([a, b, c], 2).reshape(-1, 3, 3), np.stack([a, c, d], 2).reshape(-1, 3, 3)]).astype('<f4')
    n = np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0]); n /= np.linalg.norm(n, axis=1)[:, None]; r = np.zeros(len(T), dtype=[('n', '<3f4'), ('t', '<9f4'), ('a', '<u2')]); r['n'] = n; r['t'] = T.reshape(-1, 9)
    with open(path, 'wb') as f: f.write(b'ground'.ljust(80)); f.write(np.uint32(len(T)).tobytes()); f.write(r.tobytes())


def grid(path, step=1.0, height=height):
    """The same heights as a plain table, for the vessel to run aground on."""
    x = np.arange(LOW[0] - 60, HIGH[0] + 60 + step, step); y = np.arange(LOW[1] - 60, HIGH[1] + 60 + step, step); X, Y = np.meshgrid(x, y)
    with open(path, 'w') as f: f.write(f'{len(x)} {len(y)} {x[0]} {y[0]} {step}\n'); np.savetxt(f, height(X, Y), fmt='%.3f')
