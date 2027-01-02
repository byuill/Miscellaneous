"""Films of the closing attempts, drawn from the saved maps.

python film.py FOLDER out.mp4 [--open OPENFOLDER] [--view land|river|above] [--still 60 still.png]
"""
import argparse
import json
import subprocess
from pathlib import Path

import numpy as np
import pyvista as pv
from PIL import Image, ImageDraw, ImageFont
from scipy.ndimage import distance_transform_edt, gaussian_filter, map_coordinates

import junior
import scene as S
import view

pv.OFF_SCREEN = True
FONT = next((p for p in ('/usr/share/fonts/truetype/inter/Inter.ttc', '/usr/share/fonts/opentype/inter/Inter-Regular.otf', '/usr/share/fonts/truetype/crosextra/Carlito-Regular.ttf') if Path(p).exists()), None)
BOLD = next((p for p in ('/usr/share/fonts/opentype/inter/Inter-SemiBold.otf', '/usr/share/fonts/truetype/crosextra/Carlito-Bold.ttf') if Path(p).exists()), FONT)
font = lambda size, bold=False: ImageFont.truetype(BOLD if bold else FONT, size)
rgb = lambda h: np.array([int(h[i:i + 2], 16) for i in (1, 3, 5)]) / 255.
MUD, DEEP, FOAM = rgb('#a98a62'), rgb('#7f6747'), rgb('#f6f1e8')


def half(v, x, z):
    """The hull shape the water feels (the same lines as in freeVessel.C)."""
    L, B, D = v['length'], v['beam'], v['depth']; up = np.clip(z / D, 0, 1); cut = v['rake'] * (1 - up); front, back = L / 2 - cut, L / 2 - 1.5 * cut; b = np.full(np.broadcast(x, z).shape, B / 2)
    s = np.clip((x - (front - v['bow'])) / v['bow'], 0, 1); t = np.clip((-x - (back - v['stern'])) / v['stern'], 0, 1); b = b * (1 - s ** 1.9) * (1 - t ** 2.4); e = np.clip(v['bilge'] - z, 0, None); return np.maximum(b - (v['bilge'] - np.sqrt(np.maximum(v['bilge'] ** 2 - e ** 2, 0))), 0)


def box(x0, x1, w, z0, z1):
    return pv.Box((x0, x1, -w / 2, w / 2, z0, z1))


def ship(v, kind):
    """Parts of a vessel as (mesh, color), keel at z = 0, bow towards +x."""
    L, B, D = v['length'], v['beam'], v['depth']; x = np.linspace(-L / 2, L / 2, 160); parts = []
    def skin(z0, z1, color, grow=0.):
        z = np.linspace(z0, z1, 14); X, Z = np.meshgrid(x, z, indexing='ij'); Y = half(v, X, np.minimum(Z, D)) + grow
        for sign in (1, -1): parts.append((pv.StructuredGrid(X, sign * Y, Z), color))
    def deck(z, x0, x1, color, grow=0.):
        a = np.linspace(x0, x1, 60); b = half(v, a, D) + grow; parts.append((pv.StructuredGrid(np.stack([a, a], 1), np.stack([b, -b], 1), np.full((60, 2), z)), color))
    def raised(x0, x1, h, color='#1d1b1a', top='#8d7a62'):
        a = np.linspace(x0, x1, 40); b = half(v, a, D)
        for sign in (1, -1): parts.append((pv.StructuredGrid(np.stack([a, a], 1), sign * np.stack([b, b], 1), np.stack([np.full(40, D), np.full(40, D + h)], 1)), color))
        for e in (0, -1): parts.append((pv.Box((a[e] - .05, a[e] + .05, -b[e], b[e], D, D + h)), color))
        parts.append((pv.StructuredGrid(np.stack([a, a], 1), np.stack([b, -b], 1), np.full((40, 2), D + h)), top))
    def stack(xc, r, z0, z1, color, band=None):
        parts.append((pv.Cylinder(center=(xc, 0, (z0 + z1) / 2), direction=(0, 0, 1), radius=r, height=z1 - z0, resolution=28), color))
        if band: parts.append((pv.Cylinder(center=(xc, 0, z0 + .72 * (z1 - z0)), direction=(0, 0, 1), radius=r * 1.03, height=.16 * (z1 - z0), resolution=28), band))
    def mast(xc, z0, z1, boom=9.):
        parts.append((pv.Cylinder(center=(xc, 0, (z0 + z1) / 2), direction=(0, 0, 1), radius=.32, height=z1 - z0), '#b08d57'))
        for s in (1, -1): parts.append((pv.Tube(pointa=(xc + s * 1., 1.5 * s, z0 + 2), pointb=(xc + s * boom, 2.5 * s, z0 + .62 * (z1 - z0)), radius=.2), '#b08d57'))
    if kind == 'ship':
        skin(0, 6.6, '#7d3a2c'); skin(6.6, D, '#1d1b1a', .01); deck(D, -L / 2, L / 2, '#8d7a62'); raised(L / 2 - 15, L / 2 - .3, 2.3); raised(-L / 2 + .8, -L / 2 + 14, 2.2); raised(-20, 20, 2.4)
        for a in (37, 27.5, -28, -37): parts.append((box(a - 3.6, a + 3.6, 6.5, D, D + 1.1), '#5d5348'))
        d = D + 2.4; parts += [(box(-15, 3, 12.5, d, d + 2.6), '#efece4'), (box(8, 17, 13, d, d + 2.6), '#efece4'), (box(9, 16.5, 12, d + 2.6, d + 5), '#efece4'), (box(10, 15.5, 14.5, d + 5, d + 7.2), '#efece4'), (box(9.6, 15.9, 15, d + 7.2, d + 7.4), '#6b6257')]
        for zc in (d + 1.5, d + 3.9, d + 6.1): parts.append((box(15.4, 17.06 if zc < d + 2 else (16.56 if zc < d + 5 else 15.56), 10.5, zc - .35, zc + .35), '#2b3238'))
        stack(-2, 1.9, d, d + 13, '#1d1b1a', '#e7e3da'); mast(32, D, D + 24); mast(-32.5, D, D + 24); stack(21.5, .5, D, D + 5.5, '#c9b48d'); stack(-18, .5, d, d + 5, '#c9b48d')
        for s in (1, -1):
            for a in (-11, -5): parts.append((pv.ParametricEllipsoid(3.4, 1., .8).translate((a, s * 6.3, d + 3.4)), '#e3ded3'))
    elif kind == 'barge':
        skin(0, D, '#4c4f52'); deck(D, -L / 2, L / 2, '#6f6a61'); parts.append((box(-28, 28, 11.3, D, D + 3.4), '#9c3f2e')); parts.append((box(-28.4, 28.4, 11.8, D + 3.4, D + 3.75), '#77716a'))
    else:
        skin(0, 2.9, '#7d3026'); skin(2.9, D, '#23211f', .01); raised(L / 2 - 9, L / 2 - .2, .9); deck(D, -L / 2, L / 2, '#8d7a62'); parts += [(box(-7, 6, 4.2, D, D + 2.5), '#efece4'), (box(1.5, 5.6, 3.6, D + 2.5, D + 4.9), '#efece4'), (box(4.9, 5.66, 3.1, D + 3.5, D + 4.4), '#2b3238'), (box(1.2, 5.9, 4, D + 4.9, D + 5.05), '#6b6257')]; stack(-1.5, .8, D + 2.5, D + 8, '#1d1b1a', '#c23b22')
    return parts


def trees(seed=27, land=S.height, clear=None):
    """Willows on the batture and oaks by the gap, roughly where the photos show them. clear(x, y) leaves trees out."""
    r = np.random.default_rng(seed); spots = [(-27, -17, 9), (-33, 7, 6), (-40, -22, 7)] + [(a, S.line(a) + r.uniform(8, 20), r.uniform(4, 7.5)) for a in np.arange(38, 178, 3.2)] + [(a, r.uniform(7, 11.5), r.uniform(3, 5.5)) for a in np.arange(-88, -38, 4.)] + [(r.uniform(-85, 120), r.uniform(-105, -70), r.uniform(5, 9)) for _ in range(16)]; leaf, wood = pv.MultiBlock(), pv.MultiBlock()
    for a, b, h in spots:
        g = float(land(a, b))
        if clear and clear(a, b): continue
        if b > 12 + 1e-9 and g < -2.4: continue
        wood.append(pv.Cylinder(center=(a, b, g + .3 * h), direction=(0, 0, 1), radius=.05 * h, height=.65 * h, resolution=8))
        for _ in range(11): leaf.append(pv.Icosphere(radius=h * r.uniform(.11, .2), center=(a + r.normal(0, .17 * h), b + r.normal(0, .17 * h), g + h * r.uniform(.5, 1.)), nsub=1))
    return leaf.combine().extract_surface(algorithm='dataset_surface'), wood.combine().extract_surface(algorithm='dataset_surface')


class Film:
    land, clear = staticmethod(S.height), None        # the ground, and where no trees stand

    def sink(self, x, y, z):
        """Room for a picture of the ground that changes: nothing to hide here."""
        return z

    def __init__(self, folder, size=(1920, 1080), look='land', tracers=5200, style='color'):
        self.folder = Path(folder); self.M = view.maps(folder); self.t = np.array([float(m.stem) for m in self.M]); self.q = view.series(folder); self.size = size; self.look = look
        c = json.loads((self.folder / 'try.json').read_text()) if (self.folder / 'try.json').exists() else dict(name='open', begin=self.t[0]); self.name, self.begin = c['name'], c['begin']; self.plan = junior.TRIES[self.name]; self.v = self.plan['vessel']; self.with_ship = self.plan.get('present', True)
        x, y, a = view.load(self.M[0]); self.x, self.y = x, y; self.X, self.Y = np.meshgrid(x, y); self.ground = self.land(self.X, self.Y); self.edge = .07 + np.where(self.X > 128, 1.5, .55) * np.hypot(*np.gradient(self.ground, x[1] - x[0])) + 5 * (self.ground > .2); self.cache = {}
        n = gaussian_filter(np.random.default_rng(9).normal(size=(256, 256)), .8, mode='wrap'); self.noise = n / n.std()
        self.r = np.random.default_rng(4); self.n = tracers; self.p = np.stack([self.r.uniform(x[0], x[-1], tracers), self.r.uniform(y[0], y[-1], tracers)], 1); self.old = [self.p.copy() for _ in range(5)]
        self.set_up()

    def set_up(self):
        p = self.pl = pv.Plotter(off_screen=True, window_size=self.size, lighting='none'); p.set_background('#d9d5ca', top='#eceae4'); p.enable_anti_aliasing('ssaa')
        side = 1 if self.look in ('river', 'april24') else -1; sun = pv.Light(position=(-140, 190 * side, 210), focal_point=(0, 0, 0), intensity=.95, light_type='scene light'); sun.positional = False; p.add_light(sun); fill = pv.Light(position=(150, -200 * side, 160), focal_point=(0, 0, 0), intensity=.38, light_type='scene light'); fill.positional = False; p.add_light(fill); p.add_light(pv.Light(light_type='headlight', intensity=.18))
        gx = np.concatenate([np.arange(-620, S.LOW[0], 5.), np.arange(S.LOW[0], S.HIGH[0], .75), np.arange(S.HIGH[0], 620, 5.)]); gy = np.concatenate([np.arange(-330, S.LOW[1], 5.), np.arange(S.LOW[1], 62, .75)]); GX, GY = np.meshgrid(gx, gy, indexing='ij'); Z = self.sink(GX, GY, self.land(GX, GY)); g = pv.StructuredGrid(GX, GY, Z); rough = gaussian_filter(np.random.default_rng(1).normal(size=Z.shape), 1.3) * 3; crest = np.clip((Z + 2.3) / 1.6, 0, 1)[..., None]; grass, soil, path = rgb('#6f7f45'), rgb('#7a6245'), rgb('#b59a72')
        slope = np.hypot(*np.gradient(Z, gx, gy)); bare = np.clip((slope - .55) / .25, 0, 1)[..., None]; top = np.clip((Z - .78) / .15, 0, 1)[..., None]; col = soil * (1 - crest) + grass * crest; col = col * (1 - bare) + soil * .85 * bare; col = col * (1 - .8 * top) + path * .8 * top; g['c'] = np.clip(col * (1 + .09 * rough[..., None]), 0, 1).reshape(-1, 3, order='F'); p.add_mesh(g, scalars='c', rgb=True, smooth_shading=True, specular=0)
        # Still water beyond the edge of the model, so the river and the flooded fields do not just stop
        for level, cells in ((0., [(-620, S.LOW[0] + 1.5), (S.HIGH[0] - 1.5, 620)]), (S.LAND_WATER, [(-620, S.LOW[0] + 1.5), (S.HIGH[0] - 1.5, 620)])):
            for a0, a1 in cells:
                a = np.linspace(a0, a1, 220); river = level == 0; base = np.concatenate([np.linspace(0, 1, 70) ** 1.6]); A, B = np.meshgrid(a, base, indexing='ij'); mid = S.line(A); Y = mid + 1.2 * (1 if river else -1) + (B * (1100 - mid) if river else -B * (mid + 330)); d = np.clip(-self.land(A, Y) / 9, 0, 1)[..., None] * .55; q = pv.StructuredGrid(A, Y, np.full(A.shape, level - .03)); q['c'] = (MUD * (1 - d) + DEEP * d).reshape(-1, 3, order='F'); p.add_mesh(q, scalars='c', rgb=True, specular=.3, specular_power=25)
        p.add_mesh(pv.Plane(center=((S.LOW[0] + S.HIGH[0]) / 2, 618, -.03), i_size=S.HIGH[0] - S.LOW[0], j_size=970), color=pv.Color((MUD * .45 + DEEP * .55)), specular=.3, specular_power=25)
        a = np.linspace(*[S.LOW[0], S.HIGH[0]], 60); A, B = np.meshgrid(a, np.linspace(-330, S.LOW[1] + 1.5, 20), indexing='ij'); p.add_mesh(pv.StructuredGrid(A, B, np.full(A.shape, S.LAND_WATER - .02)), color=pv.Color(MUD * .92 + DEEP * .08), specular=.3, specular_power=25)
        leaf, wood = trees(land=self.land, clear=self.clear); p.add_mesh(leaf, color='#4b5838', smooth_shading=False); p.add_mesh(wood, color='#5b4936')
        for a, b, d in ((-62, -62, 10), (-45, -80, 30), (70, -85, -15)):
            h = pv.Box((-4.5, 4.5, -3.2, 3.2, 0, 3.4)); roof = pv.PolyData(np.array([(-5, -3.8, 3.4), (5, -3.8, 3.4), (5, 3.8, 3.4), (-5, 3.8, 3.4), (-5, 0, 6), (5, 0, 6)], float), np.array([4, 0, 1, 5, 4, 4, 2, 3, 4, 5, 3, 1, 2, 5, 3, 3, 0, 4])); 
            for m, c in ((h, '#e4dfd2'), (roof, '#7c746a')): p.add_mesh(m.rotate_z(d).translate((a, b, S.GROUND + .5)), color=c)
        self.parts = []
        if self.with_ship:
            for m, c in ship(self.v, {'barge': 'barge', 'tug': 'tug'}.get(self.name, 'ship')): self.parts.append(p.add_mesh(m, color=c, smooth_shading=False, specular=.15))
        self.water = self.lines = None

    def row(self, t):
        return np.array([np.interp(t, self.q[:, 0], self.q[:, k]) for k in range(self.q.shape[1])])

    def map(self, t):
        """Maps between two saved moments."""
        i = int(np.clip(np.searchsorted(self.t, t) - 1, 0, len(self.t) - 2)); f = float(np.clip((t - self.t[i]) / (self.t[i + 1] - self.t[i]), 0, 1))
        for k in (i, i + 1):
            if k not in self.cache: self.cache[k] = view.load(self.M[k])[2]
        for k in [k for k in self.cache if k < i]: del self.cache[k]
        return self.cache[i] * (1 - f) + self.cache[i + 1] * f

    def at(self, a, p):
        h = self.x[1] - self.x[0]; return map_coordinates(a, [(p[:, 1] - self.y[0]) / h, (p[:, 0] - self.x[0]) / h], order=1, mode='nearest')

    def inside(self, X, Y, s, grow=.4):
        """Is a point within the hull, seen from above?"""
        c, d = np.cos(np.radians(s[3])), np.sin(np.radians(s[3])); a, b = X - s[1], Y - s[2]; u, w = c * a + d * b, -d * a + c * b; return (abs(u) < self.v['length'] / 2) & (abs(w) < half(self.v, np.clip(u, -self.v['length'] / 2, self.v['length'] / 2), max(-s[4], .5)) + grow)

    def scene(self, t, dt):
        p = self.pl; a = self.map(t); s = self.row(t); hull = self.inside(self.X, self.Y, s, .9) if self.with_ship and s[4] + self.v['depth'] > .25 else np.zeros(self.X.shape, bool); bank = self.ground > a[0] - self.edge; dry = bank | hull
        # Carry the water level on under the banks and through the hull, so the ground and the ship cut it where they really do
        i = distance_transform_edt(dry, return_distances=False, return_indices=True); z = gaussian_filter(a[0][tuple(i)], .6)
        sp = np.hypot(a[1], a[2]); wet = (~dry).astype(float); flat = gaussian_filter(a[0] * wet, .7) / (gaussian_filter(wet, .7) + 1e-3); churn = gaussian_filter(np.hypot(*np.gradient(np.where(dry, np.nan_to_num(z), flat), 1.25)) * (gaussian_filter(wet, 1.) > .97), .8); foam = np.clip((gaussian_filter(sp, .8) - 3.2) / 4, 0, 1) * .42 + np.clip((churn - .05) / .2, 0, 1) * .8; foam = np.clip(foam, 0, .95)
        # Texture that drifts with the water: one noise picture, carried twice out of step and blended
        grain = np.zeros(sp.shape); T = 2.4
        for k in (0., .5):
            f = (t / T + k) % 1; n = int(t / T + k); grain += (1 - abs(2 * f - 1)) * map_coordinates(self.noise, [(np.arange(sp.shape[0])[:, None] - a[2] * f * T / 1.25 + 37 * n), (np.arange(sp.shape[1])[None, :] - a[1] * f * T / 1.25 + 53 * n)], order=1, mode='grid-wrap')
        foam = np.clip(foam * (1 + .75 * grain), 0, 1)[..., None]; depth = np.clip((z - self.ground) / 9, 0, 1)[..., None]; a = a.copy(); a[1:3] = a[1:3][:, i[0], i[1]]; col = (MUD * (1 - .55 * depth) + DEEP * .55 * depth) * (1 - foam) + FOAM * foam
        w = pv.StructuredGrid(self.X, self.Y, z); w['c'] = np.clip(col, 0, 1).reshape(-1, 3, order='F'); w = w.extract_surface(algorithm='dataset_surface').compute_normals(auto_orient_normals=False, consistent_normals=True)
        if self.water is not None: p.remove_actor(self.water, render=False)
        self.water = p.add_mesh(w, scalars='c', rgb=True, smooth_shading=True, specular=.35, specular_power=25, render=False)
        # Streaks carried by the water at the surface
        for _ in range(2):
            u = np.stack([self.at(a[1], self.p), self.at(a[2], self.p)], 1); self.p = self.p + u * dt / 2
        self.old = self.old[1:] + [self.p.copy()]; gone = (self.p[:, 0] < self.x[0]) | (self.p[:, 0] > self.x[-1]) | (self.p[:, 1] < self.y[0]) | (self.p[:, 1] > self.y[-1]) | (self.at(dry.astype(float), self.p) > .3) | (self.r.random(self.n) < .012)
        k = gone.sum()
        if k:
            new = np.stack([self.r.uniform(self.x[0], self.x[-1], k), self.r.uniform(self.y[0], self.y[-1], k)], 1); pull = self.r.random(k) < .35; new[pull] = np.stack([self.r.uniform(-45, 70, pull.sum()), self.r.uniform(-55, 40, pull.sum())], 1); self.p[gone] = new
            for o in self.old: o[gone] = new
        P = np.stack(self.old, 1); far = np.hypot(*(P[:, -1] - P[:, 0]).T); show = far > .12; P = P[show]; m = P.shape[1]; Zp = self.at(z, P.reshape(-1, 2)) + .1
        if self.lines is not None: p.remove_actor(self.lines, render=False); self.lines = None
        if len(P):
            pts = np.concatenate([P.reshape(-1, 2), Zp[:, None]], 1); cells = np.concatenate([np.full((len(P), 1), m), np.arange(len(P) * m).reshape(-1, m)], 1).ravel(); self.lines = p.add_mesh(pv.PolyData(pts, lines=cells), color='#fffaf0', line_width=1.5, opacity=.42, render=False)
        if self.with_ship:
            R = pv.Transform().rotate_z(s[3]).translate((s[1], s[2], s[4])).matrix
            for q in self.parts: q.user_matrix = R
        return s

    def camera(self, f):
        """f from 0 to 1 through the film; a slow drift."""
        if self.look == 'photo': eye, to, zoom = (-14, -118, 74), (3, 2, -2), 30          # like the 1927 photo from the land side
        elif self.look == 'april24': eye, to, zoom = (-128, 30, 96), (42, 8, 0), 38         # like the photo of April 24, looking down the river
        elif self.look == 'river': eye, to, zoom = (-95 + 30 * f, 150, 78), (14, 6, -2), 33
        elif self.look == 'above': eye, to, zoom = (20, 12, 300), (20, 11.9, 0), 42
        else: eye, to, zoom = (-88 + 46 * f, -128 + 4 * f, 82 - 6 * f), ((6, 2, -2) if self.name in ('tug', 'barge') else (14, 9, -2)), 33
        c = self.pl.camera; c.position = eye; c.focal_point = to; c.up = (0, 0, 1) if self.look != 'above' else (0, 1, 0); c.view_angle = zoom * (.74 if self.name == 'tug' else .88 if self.name == 'barge' else 1.); c.clipping_range = (5, 1900)

    def frame(self, t, dt, f=0.):
        s = self.scene(t, dt); self.camera(f); self.pl.render(); return Image.fromarray(self.pl.screenshot(return_img=True)), s


def panel(im, title, lines, flow, full, caption, scale=1.):
    """Title, what is happening, and how much water still gets through."""
    im = im.convert('RGBA'); o = Image.new('RGBA', im.size); d = ImageDraw.Draw(o); W, H = im.size; k = W / 1920 * scale; x, y, w = 48 * k, 42 * k, 560 * k; h = (212 + 34 * len(lines)) * k; d.rounded_rectangle((x, y, x + w, y + h), 16 * k, fill=(24, 19, 15, 214))
    d.text((x + 26 * k, y + 20 * k), title, font=font(int(33 * k), True), fill='white')
    for i, l in enumerate(lines): d.text((x + 26 * k, y + (70 + 34 * i) * k), l, font=font(int(24 * k)), fill=(235, 226, 212))
    yy = y + (84 + 34 * len(lines)) * k; pct = 100 * flow / full; d.text((x + 26 * k, yy), 'Water through the gap', font=font(int(22 * k)), fill=(205, 192, 172)); d.text((x + w - 26 * k, yy - 6 * k), f'{pct:.0f}%', font=font(int(34 * k), True), fill=(236, 156, 92), anchor='ra')
    d.rounded_rectangle((x + 26 * k, yy + 42 * k, x + w - 26 * k, yy + 62 * k), 9 * k, fill=(92, 80, 68)); d.rounded_rectangle((x + 26 * k, yy + 42 * k, x + 26 * k + (w - 52 * k) * min(max(pct, 2), 100) / 100, yy + 62 * k), 9 * k, fill=(214, 112, 52)); d.text((x + 26 * k, yy + 74 * k), f'100% = open gap, {full * 35.3147 / 1000:.0f},000 cubic feet a second', font=font(int(20 * k)), fill=(190, 178, 160))
    tw = d.textlength(caption, font=font(int(20 * k))); d.rounded_rectangle((34 * k, H - 66 * k, 62 * k + tw, H - 26 * k), 8 * k, fill=(24, 19, 15, 170)); d.text((48 * k, H - 58 * k), caption, font=font(int(20 * k)), fill='white'); return Image.alpha_composite(im, o).convert('RGB')


def smooth_flow(q, t, width=6.):
    k = abs(q[:, 0] - t) < width / 2; return float(q[k, 14].mean()) if k.any() else float(np.interp(t, q[:, 0], q[:, 14]))


# What the panel says, by seconds after the vessel arrives
STORY = {
    'inspector': ('The Inspector, April 1927', [(0, 'Bow in the gap, engines ahead'), (62, 'Engines stop. The river works on the stern'), (150, 'Jammed between firm banks')]),
    'swung': ('The Inspector, April 1927', [(0, 'The pilot drives the bow into the hole'), (14, 'Engines ahead, trying to plug it'), (42, 'The current catches the stern'), (110, 'She swings across the gap')]),
    'scuttled': ('A ship laid across the gap', [(0, 'Tugs ease her in, side on'), (30, 'The gap pulls her onto the bank'), (110, 'Flooded to sink her (sped up)'), (172, 'Sitting on the bottom')]),
    'barge': ('A river barge', [(0, 'Tugs ease a 230 ft barge in'), (30, 'The gap pulls her in'), (100, 'Sunk in the gap (sped up)'), (152, 'Water still runs over the top')]),
    'tug': ('A harbor tug', [(0, 'An 85 ft tug comes too close'), (14, 'The pull beats her engine'), (28, 'Swept through the gap'), (46, 'Stranded on the edge of the hole')]),
}
NOTE = 'OpenFOAM model. Gap size and ground are estimates from 1927 photos. {}x real speed'


def encoder(out, size, fps, crf=19):
    Path(out).parent.mkdir(parents=True, exist_ok=True); return subprocess.Popen(['ffmpeg', '-y', '-loglevel', 'error', '-f', 'rawvideo', '-pix_fmt', 'rgb24', '-s', f'{size[0]}x{size[1]}', '-r', str(fps), '-i', '-', '-c:v', 'libx264', '-crf', str(crf), '-preset', 'veryfast', '-pix_fmt', 'yuv420p', '-movflags', '+faststart', str(out)], stdin=subprocess.PIPE)


def make(folder, out, full, look='land', speed=10., fps=30, size=(1920, 1080), until=None, start=0., story=None, hold=1.5):
    """One attempt from arrival to end."""
    f = Film(folder, size, look); title, lines = (story or STORY)[f.name]; end = min(f.t[-1], f.begin + (until or 1e9)); dt = speed / fps; e = encoder(out, size, fps); n = int((end - f.begin - start) / dt); last = None
    for _ in range(6): f.scene(f.begin + start, dt)
    for i in range(n):
        t = f.begin + start + i * dt; im, s = f.frame(t, dt, i / n); say = [a for b, a in lines if b <= t - f.begin][-1]; last = panel(im, title, [say], smooth_flow(f.q, t), full, NOTE.format(f'{speed:.0f}')); e.stdin.write(np.asarray(last).tobytes())
    for _ in range(int(hold * fps)): e.stdin.write(np.asarray(last).tobytes())
    e.stdin.close(); e.wait(); f.pl.close()


def four(folders, out, full, speed=10., fps=30, size=(1920, 1080), seconds=22, still=None):
    """Four attempts side by side, each with the share of water still getting through."""
    W, H = size[0] // 2 - 4, size[1] // 2 - 4; F = [Film(f, (W, H), 'land', 2600) for f in folders]; names = {'open': 'Nothing in the gap', 'swung': 'Inspector, as it happened', 'inspector': 'Inspector, firm banks', 'scuttled': 'Ship laid across and sunk', 'barge': 'Barge sunk in the gap', 'tug': 'Harbor tug'}; e = None if still else encoder(out, size, fps); n = int(seconds * fps); dt = speed / fps
    span = [f.t[-1] - f.begin for f in F]
    for i in ([still] if still is not None else range(n + 2 * fps)):
        sheet = Image.new('RGB', size, (20, 16, 13)); d = ImageDraw.Draw(sheet)
        for k, f in enumerate(F):
            if i < n or still is not None or i == n: t = f.begin + min(min(i, n) * dt, span[k]); im, s = f.frame(t, dt, .35); f.keep = (im, smooth_flow(f.q, t))
            im, flow = f.keep; x, y = (k % 2) * (W + 8), (k // 2) * (H + 8); sheet.paste(im, (x, y)); pct = 100 * flow / full; d.rounded_rectangle((x + 18, y + 16, x + 462, y + 98), 10, fill=(24, 19, 15)); d.text((x + 34, y + 25), names[f.name], font=font(25, True), fill='white'); d.text((x + 446, y + 23), f'{pct:.0f}%', font=font(27, True), fill=(236, 156, 92), anchor='ra'); d.rounded_rectangle((x + 34, y + 66, x + 446, y + 82), 7, fill=(92, 80, 68)); d.rounded_rectangle((x + 34, y + 66, x + 34 + 412 * min(max(pct, 2), 100) / 100, y + 82), 7, fill=(214, 112, 52))
        t = f'Share of the water still getting through. OpenFOAM model, {speed:.0f}x real speed'; w = d.textlength(t, font=font(19)); d.rounded_rectangle((size[0] / 2 - w / 2 - 16, size[1] - 46, size[0] / 2 + w / 2 + 16, size[1] - 10), 8, fill=(24, 19, 15)); d.text((size[0] / 2, size[1] - 28), t, font=font(19), fill='white', anchor='mm')
        if still is not None: sheet.save(out); return
        e.stdin.write(np.asarray(sheet).tobytes())
    e.stdin.close(); e.wait()


if __name__ == '__main__':
    p = argparse.ArgumentParser(); p.add_argument('folder', nargs='+'); p.add_argument('out'); p.add_argument('--full', type=float, required=True, help='flow through the open gap, m3/s'); p.add_argument('--look', default='land'); p.add_argument('--until', type=float); p.add_argument('--start', type=float, default=0.); p.add_argument('--speed', type=float, default=10.); p.add_argument('--still', type=float); a = p.parse_args()
    if len(a.folder) == 4: four(a.folder, a.out, a.full, a.speed, still=a.still)
    elif a.still is not None:
        f = Film(a.folder[0], look=a.look)
        for k in range(6): im, s = f.frame(f.begin + a.still - 1 + k * .2, .2, .5)
        im.save(a.out)
    else: make(a.folder[0], a.out, a.full, a.look, a.speed, until=a.until, start=a.start)
