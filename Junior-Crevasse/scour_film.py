"""Film of a run in which the ground washes away: python scour_film.py FOLDER out.mp4 [--still 300 out.png]

The 3D view from film.py, with the levee redrawn as it wears, and a small map of how deep the water has dug.
"""
import argparse
import json
import subprocess
from pathlib import Path

import matplotlib
import numpy as np
import pyvista as pv
from PIL import Image, ImageDraw
from scipy.ndimage import gaussian_filter, map_coordinates

import film
import junior
import scene as S
import scour
import view

DIG = matplotlib.colors.LinearSegmentedColormap.from_list('dig', ['#cdbf9f', '#d9a35b', '#b4552d', '#6d1f1a', '#2b0d12'])


class Scour(film.Film):
    land = staticmethod(S.notch)

    def __init__(self, folder, **k):
        self.wear = scour.info(folder)[1]; self.patch = None; c = json.loads((Path(folder) / 'cell.json').read_text()); a, b, m = c.get('oval', (66., 42., -8.)); self.deep = 7 if c.get('deep', -11.5) > -12 else 14
        self.box = (-a - 3.75, a + 7.5, m - b - 2.5, m + b + 2.)          # the part of the ground that is redrawn, x and y
        self.clear = lambda x, y: -a + 4 < x < a and m - b + 2 < y < m + b; super().__init__(folder, **k)

    def sink(self, x, y, z):
        PATCH = self.box
        return np.where((x > PATCH[0] + .8) & (x < PATCH[1] - .8) & (y > PATCH[2] + .8) & (y < PATCH[3] - .8), z - 14, z)

    def set_up(self):
        super().set_up(); PATCH = self.box; x = np.arange(PATCH[0], PATCH[1] + .1, .6); y = np.arange(PATCH[2], PATCH[3] + .1, .6); self.gx, self.gy = np.meshgrid(x, y, indexing='ij'); self.first = S.notch(self.gx, self.gy); self.rough = gaussian_filter(np.random.default_rng(2).normal(size=self.gx.shape), 1.3) * 3

    def scene(self, t, dt):
        a = self.map(t); self.ground = a[5]; gy, gx = np.gradient(a[5], self.y[1] - self.y[0]); self.edge = .07 + np.where(abs(self.X) > 60, 1.5, .55) * np.hypot(gx, gy) + 5 * (a[5] > .2); h = self.x[1] - self.x[0]
        z = map_coordinates(a[5], [(self.gy - self.y[0]) / h, (self.gx - self.x[0]) / h], order=1, mode='nearest'); gone = self.first - z; z = np.where(abs(gone) < .12, self.first, z); g = pv.StructuredGrid(self.gx, self.gy, z)
        crest = np.clip((z + 2.3) / 1.6, 0, 1)[..., None]; raw = np.clip((abs(gone) - .1) / .35, 0, 1); slope = np.hypot(*np.gradient(z, .6)); raw = np.maximum(raw, np.clip((slope - .6) / .25, 0, 1))[..., None]; col = film.rgb('#7a6245') * (1 - crest) + film.rgb('#6f7f45') * crest; top = np.clip((z - .78) / .15, 0, 1)[..., None]; col = col * (1 - .8 * top) + film.rgb('#b59a72') * .8 * top; col = col * (1 - raw) + film.rgb('#5f4229') * raw; g['c'] = np.clip(col * (1 + .09 * self.rough[..., None]), 0, 1).reshape(-1, 3, order='F')
        if self.patch is not None: self.pl.remove_actor(self.patch, render=False)
        self.patch = self.pl.add_mesh(g, scalars='c', rgb=True, smooth_shading=True, specular=0, render=False); return super().scene(t, dt)


def inset(f, t, s, size=430):
    """Map seen from above: metres dug, the water's edge, and the ship."""
    i = int(np.argmin(abs(f.t - t))); a = view.load(f.M[i])[2]; x0, x1, y0, y1 = (-50, 62, -52, 50) if f.deep == 7 else (-58, 72, -62, 56); n = 4; gx, gy = np.meshgrid(np.linspace(x0, x1, (x1 - x0) * n), np.linspace(y1, y0, (y1 - y0) * n)); h = f.x[1] - f.x[0]; at = lambda q: map_coordinates(q, [(gy - f.y[0]) / h, (gx - f.x[0]) / h], order=1, mode='nearest'); z = at(a[5]); dug = np.maximum(S.notch(gx, gy) - z, 0); col = DIG(np.clip(dug / f.deep, 0, 1))[..., :3]; col[dug < .15] = (.80, .76, .68); col[(z > 0)] = (.44, .50, .28); col[(z < -6) & (dug < .15)] = (.49, .41, .29)
    im = Image.fromarray((col * 255).astype('uint8')).resize((size, int(size * (y1 - y0) / (x1 - x0))), Image.LANCZOS); d = ImageDraw.Draw(im); k = size / (x1 - x0)
    if f.with_ship: d.polygon([((a - x0) * k, (y1 - b) * k) for a, b in view.outline(f.v, s)], fill=(30, 27, 25), outline=(255, 255, 255))
    return im


def frame(f, t, dt, i, title, lines, h):
    im, s = f.frame(t, dt, i); W, H = im.size; im = im.convert('RGBA'); o = Image.new('RGBA', im.size); d = ImageDraw.Draw(o); F = film.font; hrs = float(scour.hours(t, f.wear)); get = lambda c: float(np.interp(t, h[:, 0], h[:, c])); say = [a for b, a in lines if b <= t][-1]
    d.rounded_rectangle((48, 42, 640, 330), 16, fill=(24, 19, 15, 218)); d.text((74, 60), title, font=F(33, True), fill='white'); d.text((74, 108), say, font=F(24), fill=(235, 226, 212))
    clock = lambda v: f'{v:.0f} hours' if v < 47.5 else f'{v / 24:.0f} days'
    for k, (n, v) in enumerate((('Time, if the levee is silt', clock(hrs)), ('Time, if it is lean clay', clock(hrs * scour.SOILS['silt'] / scour.SOILS['lean clay'])), ('Levee missing at the water line', f'{get(2) * 3.2808:.0f} ft'), ('Water through the gap', f'{max(get(6), 0) * 35.3147:,.0f} ft\u00b3/s'.replace(f'{max(get(6), 0) * 35.3147:,.0f}', f'{round(max(get(6), 0) * 35.3147, -2):,.0f}')))): d.text((74, 158 + 40 * k), n, font=F(23), fill=(205, 192, 172)); d.text((614, 154 + 40 * k), v, font=F(26, True), fill=(236, 156, 92), anchor='ra')
    m = inset(f, t, s); x, y = W - m.width - 48, H - m.height - 92; d.rounded_rectangle((x - 16, y - 50, W - 32, H - 30), 14, fill=(24, 19, 15, 218)); d.text((x, y - 40), 'How deep the water has dug', font=F(23, True), fill='white'); o.paste(m, (x, y))
    for k in range(200): d.rectangle((x + k, H - 78, x + k + 1, H - 62), fill=tuple(int(255 * c) for c in DIG(k / 200)[:3]))
    d.text((x + 212, H - 82), f'0 to {f.deep * 3.2808:.0f} ft', font=F(19), fill=(205, 192, 172)); note = f'OpenFOAM model. Soil and starting hole are guesses. Erosion is sped up {f.wear["speedUp"]:.0f} times'; w = d.textlength(note, font=F(20)); d.rounded_rectangle((34, H - 66, 62 + w, H - 26), 8, fill=(24, 19, 15, 180)); d.text((48, H - 58), note, font=F(20), fill='white'); return Image.alpha_composite(im, o).convert('RGB')


TITLES = {'dug long': ('The Inspector in the gap', [(0, 'Ground held still while she settles in'), (70, 'The ground starts to wash away'), (135, 'Water digs in past both sides of her'), (300, 'Both banks wash back'), (545, 'The gap outgrows her: she swings'), (745, 'She grounds again and slows'), (880, 'At rest')]), 'bare long': ('The same hole, no ship', [(0, 'Ground held still'), (70, 'The ground starts to wash away'), (130, 'Both banks wash back')]),
          'dug': ('The Inspector in the gap', [(0, 'Ground held still while she settles in'), (70, 'The ground starts to wash away'), (125, 'Water digs in past her bow'), (200, 'The downstream bank goes fastest'), (318, 'The gap outgrows her: she starts to swing')]), 'bare': ('The same hole, no ship', [(0, 'Ground held still'), (70, 'The ground starts to wash away'), (130, 'Both banks wash back')])}


def make(folder, out, speed=12., fps=30, start=55., end=None, still=None, story=None, look='land'):
    f = Scour(folder, look=look); title, lines = story or TITLES.get(f.name + (' long' if f.deep > 7 else '')) or TITLES[f.name]; h = scour.history(folder, 2); end = end or f.t[-1]; dt = speed / fps
    if still is not None:
        for k in range(6): f.scene(still - 1 + k * .2, .2)
        frame(f, still, .2, .5, title, lines, h).save(out); return
    for _ in range(6): f.scene(start, dt)
    e = film.encoder(out, (1920, 1080), fps); n = int((end - start) / dt)
    for i in range(n): last = frame(f, start + i * dt, dt, i / n, title, lines, h); e.stdin.write(np.asarray(last).tobytes())
    for _ in range(2 * fps): e.stdin.write(np.asarray(last).tobytes())
    e.stdin.close(); e.wait()


if __name__ == '__main__':
    p = argparse.ArgumentParser(); p.add_argument('folder'); p.add_argument('out'); p.add_argument('--still', type=float); p.add_argument('--speed', type=float, default=12.); p.add_argument('--look', default='land'); p.add_argument('--start', type=float, default=55.); a = p.parse_args(); make(a.folder, a.out, a.speed, still=a.still, look=a.look, start=a.start)
