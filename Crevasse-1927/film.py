"""Animation of a run.   python film.py FOLDER film.mp4 [--still SECONDS picture.png]

Seconds 0-4: the marsh in 1927. 4-27: the opening, day by day. 27-38: the water leaves, and the mud sheet is set beside the cores.
"""
import argparse
import datetime
import subprocess
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont
from scipy.ndimage import distance_transform_edt, gaussian_filter

import cores
import splay

W, H, FPS = 1920, 1080, 30
WEST, SOUTH, WIDE = 790300., 3294700., 30500.          # view, metres
TALL = WIDE * H / W
START, FLOOD, END = 4., 27., 38.
RAMP = np.array([(0, 246, 232, 195), (5, 236, 200, 130), (10, 224, 156, 82), (20, 190, 98, 48), (30, 135, 52, 38), (45, 70, 22, 34)], float)          # cm, then colour


def font(size, bold=False):
    for f in (f'/usr/share/fonts/opentype/inter/Inter-{"SemiBold" if bold else "Regular"}.otf', f'/usr/share/fonts/truetype/dejavu/DejaVuSans{"-Bold" if bold else ""}.ttf'):
        if Path(f).exists():
            return ImageFont.truetype(f, size)
    return ImageFont.load_default(size)


def spot(e, n):
    return (np.asarray(e) - WEST) / WIDE * W, H - (np.asarray(n) - SOUTH) / TALL * H


def ramp(cm):
    return np.stack([np.interp(cm, RAMP[:, 0], RAMP[:, k]) for k in (1, 2, 3)], -1)


class Film:
    def __init__(self, folder):
        self.c = splay.result(folder); c = self.c['case']; self.cell = c['cell']; g = splay.ground(c); self.live = g['live'] == 1; self.z0 = self.c['z0']; self.swamp = g['swamp']; self.corner = g['corner']; self.breach = g['breach']; self.flow = g['flow']
        self.F = list(splay.frames(folder)); self.day = np.array([f['day'] for f in self.F]); self.q = np.array([f['flow'] for f in self.F]); self.w = np.array([f['width'] for f in self.F]); self.days = self.day[-1]
        e = self.cell; ny, nx = self.z0.shape; X, Y = np.meshgrid(self.corner[0] + (np.arange(nx) + .5) * e, self.corner[1] + (np.arange(ny) + .5) * e); d = np.hypot(X - cores.START[0], Y - cores.START[1]); self.thick = 100 / (cores.density(d) * np.maximum(cores.mineral(d), .7))
        self.box = ((WEST - self.corner[0]) / e, ny - (SOUTH + TALL - self.corner[1]) / e, (WEST + WIDE - self.corner[0]) / e, ny - (SOUTH - self.corner[1]) / e); self.rng = np.random.default_rng(1927); self.base = self.land(g); n = 5200
        self.p = np.c_[self.rng.uniform(0, W, n), self.rng.uniform(0, H, n)]; self.age = self.rng.uniform(0, 60, n); self.trail = np.zeros((H, W), 'f4'); self.table = cores.table()

    def big(self, a, how=Image.BICUBIC):
        return np.asarray(Image.fromarray(np.asarray(a, 'f4')[::-1]).resize((W, H), how, box=self.box))

    def land(self, g):
        z = np.where(self.live, self.z0, 1.5); wild = lambda s: gaussian_filter(self.rng.normal(size=(H, W)), s) * s; grain = np.clip(wild(1.2) * .6 + wild(5) * .5 + wild(18) * .5, -2, 2); zz = self.big(gaussian_filter(z, .6), Image.BILINEAR); on = self.big(self.live.astype('f4'), Image.BILINEAR) > .5; wet = self.big((z < -.6).astype('f4'), Image.BICUBIC)
        marsh, field, trees, water = (np.array(k, float) for k in ((112, 126, 82), (146, 142, 98), (70, 92, 62), (38, 66, 84))); high = np.clip((zz - .5) / .8, 0, 1)[..., None]; im = marsh * (1 - high) + field * high; t = self.big(gaussian_filter(self.swamp.astype('f4'), 1.2), Image.BILINEAR)[..., None] * (1 - high); im = im * (1 - t) + trees * t; im = im * (1 + .07 * grain[..., None])
        k = np.clip((wet - .25) / .3, 0, 1)[..., None]; im = im * (1 - k) + water * k; off = ~on; reach = distance_transform_edt(off) * WIDE / W; x, y = np.meshgrid(np.arange(W), np.arange(H)); river = off & (reach < 850) & (x < spot(self.breach[-1, 0] + 500, 0)[0]); im[off] = np.array([96, 100, 84]) * (1 + .05 * grain[off][:, None]); im[river] = np.array([120, 98, 70]) * (1 + .03 * grain[river][:, None]); bank = river & (reach < 60); im[bank] = (196, 186, 150)
        self.on = on; return np.clip(im, 0, 255).astype('f4')

    def at(self, day):
        k = int(np.clip(np.searchsorted(self.day, day) - 1, 0, len(self.F) - 2)); s = np.clip((day - self.day[k]) / (self.day[k + 1] - self.day[k]), 0, 1); a, b = self.F[k], self.F[k + 1]; return {n: a[n] * (1 - s) + b[n] * s for n in ('h', 'u', 'v', 'mud', 'bed')}

    def tracers(self, f, share):
        """Specks carried by the water leave fading trails."""
        i = np.clip(((self.p[:, 0] / W * WIDE + WEST - self.corner[0]) // self.cell).astype(int), 0, self.z0.shape[1] - 1); j = np.clip((((H - self.p[:, 1]) / H * TALL + SOUTH - self.corner[1]) // self.cell).astype(int), 0, self.z0.shape[0] - 1); wet = f['h'][j, i] > .08; sp = np.hypot(f['u'][j, i], f['v'][j, i]); g = 9. * np.where(sp > 0, (sp + 1e-9) ** -.4, 0); step = np.c_[f['u'][j, i] * g, -f['v'][j, i] * g]
        im = Image.new('F', (W, H), 0); d = ImageDraw.Draw(im); new = self.p + step
        for a, b, w, s in zip(self.p, new, wet, sp):
            if w and s > .02:
                d.line([tuple(a), tuple(b)], fill=float(min(1., .25 + s)), width=2)
        self.trail = np.maximum(self.trail * .9, np.asarray(im) * share); self.p = new; self.age += 1; gone = (self.age > 70) | ~wet | (new[:, 0] < 0) | (new[:, 0] >= W) | (new[:, 1] < 0) | (new[:, 1] >= H); n = gone.sum()
        jj, ii = np.nonzero((f['h'] > .1) & self.live)
        if len(jj) and n:
            k = self.rng.integers(0, len(jj), n); x, y = spot(self.corner[0] + (ii[k] + self.rng.random(n)) * self.cell, self.corner[1] + (jj[k] + self.rng.random(n)) * self.cell); self.p[gone] = np.c_[x, y]; self.age[gone] = self.rng.uniform(0, 40, n)

    def frame(self, t):
        day = np.clip((t - START) / (FLOOD - START), 0, 1) * self.days; f = self.at(day); leave = np.clip((t - FLOOD) / 2.5, 0, 1); im = self.base.copy(); cm = self.big(gaussian_filter(f['bed'] * self.thick, .5), Image.BILINEAR)
        if t > FLOOD - .01:
            k = (np.clip(cm / 2, 0, 1) * leave * self.on * .95)[..., None]; gy, gx = np.gradient(gaussian_filter(np.clip(cm, 0, 60), 2)); light = np.clip(1 + (gx - gy) * .22, .7, 1.25)[..., None]; im = im * (1 - k) + ramp(cm) * light * k
        depth = self.big(np.where(self.z0 < -.6, 1, f['h']), Image.BILINEAR); mud = np.clip(self.big(gaussian_filter(f['mud'], .7), Image.BILINEAR) / .7, 0, 1); a = np.clip(depth / .5, 0, 1) * self.on * (1 - leave) * np.clip((t - START + .6) / .6, 0, 1); wet = np.array([52, 84, 98]) * (1 - mud[..., None]) + np.array([186, 132, 78]) * mud[..., None]; k = (a * .86)[..., None]; im = im * (1 - k) + wet * k
        if START <= t < FLOOD + 2.5:
            self.tracers(f, 1 - leave)
        else:
            self.trail *= .9
        k = np.clip(self.trail * .62, 0, 1)[..., None]; im = im * (1 - k) + np.array([255, 244, 220]) * k; return self.words(Image.fromarray(np.clip(im, 0, 255).astype('u1')), t, day, leave)

    def words(self, im, t, day, leave):
        d = ImageDraw.Draw(im, 'RGBA'); ink, soft = (255, 255, 255, 255), (225, 225, 220, 255); k = int(np.clip(np.searchsorted(self.day, day), 0, len(self.day) - 1)); half = np.interp(day, self.day, self.w) / 2 if t >= START else 0
        s = np.r_[0, np.cumsum(np.hypot(*np.diff(self.breach, axis=0).T))]; line = lambda a, b: [tuple(map(float, spot(np.interp(q, s, self.breach[:, 0]), np.interp(q, s, self.breach[:, 1])))) for q in np.linspace(a, b, 24)]; d.line(line(0, s[-1]), fill=(236, 226, 190, 255), width=7)
        if half:
            d.line(line(max(0, s[1] - half), min(s[-1], s[1] + half)), fill=(232, 92, 48, 255), width=9)
        name = lambda x, y, w, z=25: d.text(spot(x, y), w, font=font(z), fill=(255, 255, 255, 235), stroke_width=3, stroke_fill=(20, 28, 28, 170), anchor='mm'); name(806400, 3300550, 'Lake Lery'); name(798600, 3308600, 'Caernarvon', 27); name(793300, 3309900, 'Mississippi River')
        x = W - 640; d.rounded_rectangle((x, 40, W - 40, 470 if t < FLOOD else 520), 18, fill=(16, 24, 28, 205)); x += 32
        if t < FLOOD:
            date = datetime.date(1927, 4, 29) + datetime.timedelta(days=float(day)); d.text((x, 62), f'{date:%B} {date.day}, 1927', font=font(46, True), fill=ink); d.text((x, 122), 'Before the blast' if t < START else f'Day {day:.0f}', font=font(28), fill=soft)
            a, b, c, e = x, W - 74, 400, 232; top = 10000; X = lambda q: a + (b - a) * q / self.days; Y = lambda q: c - (c - e) * q / top
            d.text((x, 172), 'Flow through the breach', font=font(28, True), fill=ink); d.line((a, c, b, c), fill=(255, 255, 255, 120), width=2); F = self.flow; d.line([(X(p), Y(q)) for p, q in F if p <= self.days], fill=(255, 255, 255, 150), width=3); m = day * 1.0
            if t >= START and k > 0:
                d.line([(X(p), Y(q)) for p, q in zip(self.day[:k], self.q[:k])] + [(X(day), Y(np.interp(day, self.day, self.q)))], fill=(240, 128, 72, 255), width=6)
            q = np.interp(day, self.day, self.q) if t >= START else 0; d.text((a, c + 14), f'Model: {round(q, -2):,.0f} m³/s', font=font(28, True), fill=(250, 158, 108, 255)); d.text((b, c + 14), 'White: measured in 1927', font=font(24), fill=soft, anchor='ra')
        else:
            d.text((x, 62), 'What the flood left behind', font=font(40, True), fill=ink); d.text((x, 120), 'Thickness of the 1927 mud', font=font(28), fill=soft); a, b = x, W - 76
            for q in range(int(b - a)):
                d.line((a + q, 176, a + q, 208), fill=tuple(ramp(np.array(q / (b - a) * 45)).astype(int)) + (255,))
            for q in (0, 10, 20, 30, 40):
                d.text((a + (b - a) * q / 45, 216), f'{q}{" cm" if q == 40 else ""}', font=font(25), fill=soft, anchor='ma')
            n = np.clip((t - FLOOD - 3) / 2.2, 0, 1)
            if n > 0:
                d.text((x, 274), 'Circles: cores from the marsh,', font=font(28, True), fill=ink); d.text((x, 312), 'on the same colors. White: no clay found.', font=font(26), fill=soft); d.text((x, 370), 'Core values: Day et al. 2016. Places matched', font=font(23), fill=soft); d.text((x, 402), 'by distance. 1927 ground: Khalifa 2024.', font=font(23), fill=soft); d.text((x, 446), 'Model: blast to splay, 2D water and mud.', font=font(23), fill=soft)
                for r in sorted(self.table, key=lambda r: r['distance_m'])[:int(np.ceil(n * len(self.table)))]:
                    u, v = map(float, spot(r['east'], r['north'])); fill = (255, 255, 255, 255) if r['thickness_cm'] == 0 else tuple(ramp(np.array(float(r['thickness_cm']))).astype(int)) + (255,); d.ellipse((u - 17, v - 17, u + 17, v + 17), fill=fill, outline=(15, 20, 24, 255), width=4); d.ellipse((u - 19, v - 19, u + 19, v + 19), outline=(255, 255, 255, 255), width=2)
        if t < START + 1.5:
            f = 1 - np.clip((t - START - .5), 0, 1); o = lambda q: int(q * f); d.rounded_rectangle((50, H - 250, 1010, H - 50), 18, fill=(16, 24, 28, o(205))); d.text((84, H - 224), 'Caernarvon, 1927', font=font(62, True), fill=(255, 255, 255, o(255))); d.text((84, H - 138), 'The levee is dynamited to spare New Orleans,', font=font(32), fill=(225, 225, 220, o(255))); d.text((84, H - 98), 'and the river pours into the marsh.', font=font(32), fill=(225, 225, 220, o(255)))
        else:
            a, y = 70, H - 60; b = a + 5000 / WIDE * W; d.line((a, y, b, y), fill=ink, width=5); d.text(((a + b) / 2, y - 12), '5 km (3 miles)', font=font(26), fill=ink, anchor='mb', stroke_width=3, stroke_fill=(20, 28, 28, 170))
        return im


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); p.add_argument('folder'); p.add_argument('film'); p.add_argument('--still', type=float); a = p.parse_args(); m = Film(a.folder)
    if a.still is not None:
        for n in range(45, 0, -1):
            if START <= a.still - n / FPS < FLOOD:
                m.tracers(m.at((a.still - n / FPS - START) / (FLOOD - START) * m.days), 1)
        m.frame(a.still).save(a.film); return
    out = Path(a.film); tmp = out.with_name(out.stem + '-part.mp4'); w = subprocess.Popen(['ffmpeg', '-y', '-loglevel', 'error', '-f', 'rawvideo', '-pix_fmt', 'rgb24', '-s', f'{W}x{H}', '-r', str(FPS), '-i', '-', '-c:v', 'libx264', '-crf', '20', '-preset', 'medium', '-pix_fmt', 'yuv420p', '-movflags', '+faststart', str(tmp)], stdin=subprocess.PIPE)
    for n in range(int(END * FPS)):
        w.stdin.write(m.frame(n / FPS).tobytes())
    w.stdin.close(); assert w.wait() == 0; tmp.rename(out)


if __name__ == '__main__':
    main()
