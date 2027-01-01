"""A 3D film of the close-up run.   python fine_film.py FOLDER PARENT film.mp4 [--still SECONDS]

0-4 s: before the blast. 4-24: the flood, day by day. 24-34: the water drains and the camera flies over the channels. 34-40: 100 m cells beside the close-up.
Heights are drawn 25 times too tall.
"""
import argparse
import datetime
import subprocess
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw
from scipy.ndimage import distance_transform_edt, gaussian_filter, map_coordinates

import fine
import film
import splay

W, H, FPS, TALL = 1920, 1080, 30, 25.
START, FLOOD, DRY, END = 4., 24., 34., 40.
BOX = (792500., 3299000., 16000., 12000.)                                                    # the painted ground: west, south, width, height
PX = 10.                                                                                    # m, size of a painted square
font, ramp = film.font, film.ramp
SHOTS = np.array([(0, 797300, 3310300, 1750, 798950, 3305500), (24, 797900, 3310000, 1900, 798950, 3305400), (29, 797500, 3307700, 1350, 798600, 3305000), (34, 799500, 3307500, 1250, 798250, 3305100)], float)          # second; camera east, north, height; looks at


def smooth(x):
    x = np.clip(x, 0, 1); return x * x * (3 - 2 * x)


class Film:
    def __init__(self, folder, parent):
        r = fine.result(folder); self.c = c = r['case']; self.cell = e = c['cell']; self.r = r; g = fine.ground(c); self.g = g; self.parent = parent; self.z0 = r['z0']; self.live = g['live']
        self.nx, self.ny = int(BOX[2] / PX), int(BOX[3] / PX); X = BOX[0] + (np.arange(self.nx) + .5) * PX; Y = BOX[1] + (np.arange(self.ny) + .5) * PX; self.X, self.Y = np.meshgrid(X, Y); self.ij = np.array([(self.Y - fine.BOX[1]) / e - .5, (self.X - fine.BOX[0]) / e - .5])
        self.F = []
        for f in splay.frames(folder):
            self.F.append({k: f[k].astype('f2') if k not in ('bed', 'soil') else f[k].copy() for k in ('h', 'u', 'v', 'mud', 'bed', 'soil', 'z')} | dict(day=f['day'], flow=f['flow'], width=f['width']))
        self.day = np.array([f['day'] for f in self.F]); self.q = np.array([f['flow'] for f in self.F]); self.w = np.array([f['width'] for f in self.F]); self.days = self.day[-1]; self.rng = np.random.default_rng(1927)
        on = self.big((self.live > 0).astype('f4'), 1) > .5; inside = (self.ij[0] > 0) & (self.ij[0] < r['z'].shape[0] - 1) & (self.ij[1] > 0) & (self.ij[1] < r['z'].shape[1] - 1); self.on = on & inside; s, t = fine.along(self.X, self.Y); off = ~self.on
        self.river = off & (t > 0) & (self.X < 800400) | (off & (self.Y > 3308800)) | (off & (self.X < 796300) & (self.Y > 3306500)); wall = (abs(distance_transform_edt(~self.river) * PX - 30) < 30) & ~self.river & ((abs(s) > c['widest'] / 2) | (t < -400)); self.wall = wall; self.ridge = gaussian_filter(wall.astype('f4'), 2) * 1.3 * ((abs(s) > c['widest'] / 2) | (t < -400)) * ~self.river; self.ridge = np.where(self.ridge > .15, np.clip(self.ridge, 0, 1), 0); self.strip = self.big((self.live == 3).astype('f4'), 1) > .5
        wild = lambda k: gaussian_filter(self.rng.normal(size=self.X.shape), k) * k; self.grain = np.clip(wild(1.) * .5 + wild(4) * .6 + wild(14) * .6, -2, 2)
        n = 9000; self.p = np.c_[self.rng.uniform(0, self.nx, n), self.rng.uniform(0, self.ny, n)]; self.age = self.rng.uniform(0, 50, n); self.trail = np.zeros(self.X.shape, 'f4')
        self.stage = np.loadtxt(Path(folder) / 'out.log')[:, [0, 4]]

    def big(self, a, order=1):
        return map_coordinates(np.asarray(a, 'f4'), self.ij, order=order, mode='nearest')

    def at(self, day):
        k = int(np.clip(np.searchsorted(self.day, day) - 1, 0, len(self.F) - 2)); s = np.clip((day - self.day[k]) / (self.day[k + 1] - self.day[k]), 0, 1); a, b = self.F[k], self.F[k + 1]; return {n: a[n].astype('f4') * (1 - s) + b[n].astype('f4') * s for n in ('h', 'u', 'v', 'mud', 'bed', 'soil', 'z')}

    def specks(self, f, share):
        i = np.clip(((self.p[:, 0] * PX + BOX[0] - fine.BOX[0]) // self.cell).astype(int), 0, f['h'].shape[1] - 1); j = np.clip(((self.p[:, 1] * PX + BOX[1] - fine.BOX[1]) // self.cell).astype(int), 0, f['h'].shape[0] - 1); u, v = f['u'][j, i], f['v'][j, i]; sp = np.hypot(u, v); wet = (f['h'][j, i] > .1) & (self.live[j, i] == 1); k = 3.6 * (sp + 1e-9) ** -.35; new = self.p + np.c_[u * k, v * k]
        im = Image.new('F', (self.nx, self.ny), 0); d = ImageDraw.Draw(im)
        for a, b, w, s in zip(self.p, new, wet, sp):
            if w and s > .04:
                d.line([tuple(a), tuple(b)], fill=float(min(1., .25 + .5 * s)), width=1)
        self.trail = np.maximum(self.trail * .88, np.asarray(im) * share); self.p = new; self.age += 1; gone = (self.age > 60) | ~wet | (new[:, 0] < 0) | (new[:, 0] >= self.nx) | (new[:, 1] < 0) | (new[:, 1] >= self.ny); n = int(gone.sum()); jj, ii = np.nonzero((f['h'] > .15) & (self.live == 1))
        if len(jj) and n:
            k = self.rng.integers(0, len(jj), n); self.p[gone] = np.c_[(fine.BOX[0] + (ii[k] + self.rng.random(n)) * self.cell - BOX[0]) / PX, (fine.BOX[1] + (jj[k] + self.rng.random(n)) * self.cell - BOX[1]) / PX]; self.age[gone] = self.rng.uniform(0, 40, n)

    def paint(self, f, day, leave, level):
        """Colour and height of every painted square."""
        z = self.big(f['z']); z = np.where(self.on & ~self.strip, z, 1.5); z = np.where(self.wall, 6, z); z = np.where(self.ridge > 0, np.maximum(z, 1.5 + 4.5 * self.ridge), z); river = self.river | self.strip; bed = self.big(f['bed']); cut = self.big(f['soil']); grain = self.grain[..., None]
        marsh, field, mud, clay = (np.array(k, float) for k in ((104, 120, 72), (142, 142, 92), (206, 172, 124), (104, 82, 66))); high = smooth((self.big(self.z0) - .5) / .8)[..., None]; im = (marsh * (1 - high) + field * high) * (1 + .09 * grain)
        k = smooth(bed / 260)[..., None] * .95; im = im * (1 - k) + mud * (1 + .03 * grain) * k; k = smooth(cut / 60)[..., None] * (1 - k); im = im * (1 - k) + clay * (1 + .05 * grain) * k; im[self.wall] = (196, 188, 150); w = (self.g['clay'] > 0) & (self.z0 > 4); k = (self.big((w & (f['z'] > 4)).astype('f4')) > .5); im[k] = (196, 188, 150)
        gy, gx = np.gradient(gaussian_filter(z, .8), PX); shade = np.clip(1 + 11 * (gx * .75 + gy * .65) / np.sqrt(1 + 40 * (gx ** 2 + gy ** 2)), .45, 1.5)[..., None]; im = im * shade
        h = self.big(f['h']) * self.on * (1 - leave); still = np.clip(.15 - z, 0, None) * (self.on & ~river); deep = np.maximum(h, still); a = smooth(h / .35)[..., None] * .84; c = np.clip(self.big(f['mud']) / .7, 0, 1)[..., None]; im = im * (1 - a) + (np.array([66, 92, 98]) * (1 - c) + np.array([176, 126, 78]) * c) * (.9 + .1 * shade) * a; b = smooth(still / .5)[..., None] * .85 * (1 - a); im = im * (1 - b) + np.array([44, 84, 104]) * b
        k = np.clip(self.trail * .6 * (1 - leave), 0, 1)[..., None]; im = im * (1 - k) + np.array([255, 242, 214]) * k; im[river] = np.array([138, 106, 72]) * (1 + .03 * grain[river]); return im.astype('f4'), np.where(river, level, z + deep).astype('f4')

    def view(self, t, im, z):
        """Front to back along each column of the screen; the nearest ground hides what is behind."""
        k = [np.interp(smooth_time(t), SHOTS[:, 0], SHOTS[:, n]) for n in range(1, 6)]; eye = np.array(k[:3]); aim = np.array(k[3:]); head = np.arctan2(*(aim - eye[:2])); reach = np.hypot(*(aim - eye[:2])); tilt = np.arctan2(eye[2], reach); focal = 1500.
        d = np.geomspace(500, 13000, 1500)[:, None]; x = (np.arange(W) - W / 2 + .5)[None] / focal; E = eye[0] + d * (np.sin(head) + x * np.cos(head)); N = eye[1] + d * (np.cos(head) - x * np.sin(head)); q = np.array([(N - BOX[1]) / PX - .5, (E - BOX[0]) / PX - .5]); out = (q[0] < 0) | (q[0] > self.ny - 1) | (q[1] < 0) | (q[1] > self.nx - 1)
        hgt = map_coordinates(z, q, order=1, mode='nearest') * TALL; down = eye[2] - hgt; row = H * .5 + focal * np.tan(np.arctan2(down, d) - tilt); low = np.minimum.accumulate(row, 0); where = np.clip(np.ceil(low).astype(int), 0, H); count = np.zeros((H + 1, W), 'i4'); np.add.at(count, (where, np.broadcast_to(np.arange(W), where.shape)), 1); first = len(d) - np.cumsum(count[::1], 0)[:H]          # how many steps lie below this row
        sky = first >= len(d); n = np.clip(first, 0, len(d) - 1); col = np.broadcast_to(np.arange(W), n.shape); p = np.array([q[0][n, col], q[1][n, col]]); pic = np.stack([map_coordinates(im[..., k], p, order=1, mode='nearest') for k in range(3)], -1); far = d[:, 0][n]; haze = np.clip((far - 4000) / 5500, 0, 1); haze = np.maximum(haze, out[n, col] * 1.)[..., None]; fog = np.array([188, 196, 196.]); pic = pic * (1 - haze) + fog * haze; pic = np.where(sky[..., None], fog, pic); self.look = (eye, head, tilt, focal); return pic

    def spot(self, e, n, z):
        eye, head, tilt, focal = self.look; a, b = e - eye[0], n - eye[1]; d = a * np.sin(head) + b * np.cos(head); x = a * np.cos(head) - b * np.sin(head); return W / 2 + focal * x / d, H * .5 + focal * np.tan(np.arctan2(eye[2] - z * TALL, d) - tilt)

    def frame(self, t):
        if t >= DRY:
            return self.pair(t)
        day = np.clip((t - START) / (FLOOD - START), 0, 1) * self.days; f = self.at(day); leave = smooth((t - FLOOD) / 3); f['z'] = np.where((self.g['t'] > 0) & (self.g['t'] <= self.c['levee']) & (self.live == 1), np.maximum(f['z'], self.c['crest'] * (1 - smooth((t - START) / .4))), f['z']) if t < START + .4 else f['z']; level = float(np.interp(day, self.stage[:, 0], self.stage[:, 1]))
        if START <= t < FLOOD + 3:
            self.specks(f, 1)
        else:
            self.trail *= .9
        im, z = self.paint(f, day, leave, level); return self.words(Image.fromarray(np.clip(self.view(t, im, z), 0, 255).astype('u1')), t, day)

    def words(self, im, t, day):
        d = ImageDraw.Draw(im, 'RGBA'); ink, soft = (255, 255, 255, 255), (225, 225, 220, 255); panel = (16, 24, 28, 205); x, y = W - 640, 40
        def name(e, n, z, w, up=60, size=28):
            a, b = self.spot(e, n, z)
            if 80 < a < W - 80 and 60 < b - up < H and not (a > x - 120 and b - up < 480):
                d.line((a, b, a, b - up + 20), fill=(255, 255, 255, 200), width=2); d.text((a, b - up), w, font=font(size, True), fill=ink, anchor='mm', stroke_width=3, stroke_fill=(20, 28, 28, 190))
        if t > START + 1.5:
            name(798720, 3307560, 5, 'Breach'); name(800700, 3304300, 1, 'Old canal')
        if t < 29: name(804000, 3301200, 1, 'Lake Lery', 50)
        if t < 24: name(797600, 3308500, 5, 'Mississippi River', 40)
        if t < FLOOD + 1:
            d.rounded_rectangle((x, y, W - 40, 470), 18, fill=panel); x += 32; date = datetime.date(1927, 4, 29) + datetime.timedelta(days=float(day)); d.text((x, 62), f'{date:%B} {date.day}, 1927', font=font(46, True), fill=ink); wide = np.interp(day, self.day, self.w); d.text((x, 122), 'Before the blast' if t < START else f'Day {day:.0f}. Breach {round(wide, -2) / 1000:.1f} km wide' if wide >= 950 else f'Day {day:.0f}. Breach {round(wide, -1):.0f} m wide', font=font(28), fill=soft)
            a, b, c, e = x, W - 74, 400, 232; X = lambda q: a + (b - a) * q / self.days; Y = lambda q: c - (c - e) * q / 10000; F = self.g['flow']; k = int(np.searchsorted(self.day, day)); d.text((x, 172), 'Flow through the breach', font=font(28, True), fill=ink); d.line((a, c, b, c), fill=(255, 255, 255, 120), width=2); d.line([(X(p), Y(q)) for p, q in F if p <= self.days], fill=(255, 255, 255, 150), width=3); now = np.interp(day, self.day, self.q)
            if t >= START and k > 0:
                d.line([(X(p), Y(q)) for p, q in zip(self.day[:k], self.q[:k])] + [(X(day), Y(now))], fill=(240, 128, 72, 255), width=6)
            d.text((a, c + 14), f'Model: {round(now if t >= START else 0, -2):,.0f} m³/s', font=font(28, True), fill=(250, 158, 108, 255)); d.text((b, c + 14), 'White: 1927 record', font=font(24), fill=soft, anchor='ra')
        elif t > FLOOD + 2:
            d.rounded_rectangle((x, y, W - 40, 262), 18, fill=panel); x += 32; d.text((x, 62), 'After the water leaves', font=font(40, True), fill=ink); d.text((x, 212), 'Channels stay open between ridges of mud.', font=font(26), fill=soft)
            for n, (c, w) in enumerate((((206, 172, 124), 'New mud and sand'), ((44, 84, 104), 'Still under water'))):
                d.rounded_rectangle((x, 124 + 44 * n, x + 40, 154 + 44 * n), 6, fill=c + (255,)); d.text((x + 56, 122 + 44 * n), w, font=font(28), fill=soft)
        if t < START + 1.5:
            f = 1 - np.clip(t - START - .5, 0, 1); o = lambda q: int(q * f); d.rounded_rectangle((50, H - 250, 1040, H - 50), 18, fill=(16, 24, 28, o(205))); d.text((84, H - 224), 'The breach, close up', font=font(62, True), fill=(255, 255, 255, o(255))); d.text((84, H - 138), 'Caernarvon, 1927. The same flood on 20 m squares,' if self.cell == 20 else f'Caernarvon, 1927. The same flood on {self.cell:.0f} m squares,', font=font(32), fill=(225, 225, 220, o(255))); d.text((84, H - 98), 'with the levee and the blasting in the model.', font=font(32), fill=(225, 225, 220, o(255)))
        else:
            d.text((50, H - 40), f'Heights drawn {TALL:.0f} times too tall. Ground in 1927: Khalifa 2024.', font=font(24), fill=ink, anchor='ls', stroke_width=3, stroke_fill=(20, 28, 28, 170))
        return im

    def pair(self, t=99.):
        """The same place on 100 m cells and close up, seen from above."""
        if not hasattr(self, 'both'):
            self.both = [plan(splay.result(self.parent), 900, 790), plan(self.r, 900, 790)]
        im = Image.new('RGB', (W, H), (16, 24, 28)); d = ImageDraw.Draw(im); e = PLAN[2]
        for n, (a, w) in enumerate(zip(self.both, ('100 m squares', f'{self.cell:.0f} m squares'))):
            x = 50 + 920 * n; im.paste(Image.fromarray(a), (x, 190)); d.text((x, 130), w, font=font(40, True), fill='white')
        d.text((50, 44), 'Mud left by the flood, on coarse and fine squares', font=font(52, True), fill='white'); y = 1034
        for q in range(520):
            d.line((50 + q, y - 20, 50 + q, y + 8), fill=tuple(ramp(np.array(q / 520 * 45)).astype(int)))
        d.text((590, y - 6), '0 to 2 m of new mud and sand', font=font(28), fill=(225, 225, 220), anchor='lm'); b = 1000 / e * 900; d.line((1870 - b, y, 1870, y), fill='white', width=5); d.text((1870 - b - 16, y - 2), '1 km', font=font(28), fill='white', anchor='rm'); k = np.clip((t - DRY) / .5, 0, 1); return im if k == 1 else Image.blend(Image.new('RGB', (W, H), (16, 24, 28)), im, k)


PLAN = (795700., 3303450., 5700.)                                                            # west, south, width of the plan views


def plan(r, w, h):
    """Shaded ground from above, coloured by the thickness of new mud; each run keeps its own squares."""
    e = r['case']['cell']; corner = r['corner']; i = ((PLAN[0] + (np.arange(w) + .5) * PLAN[2] / w - corner[0]) // e).astype(int); j = ((PLAN[1] + (h - np.arange(h) - .5) * PLAN[2] / w - corner[1]) // e).astype(int); ix = np.ix_(j, i); z = r['z']; gy, gx = np.gradient(np.where(r['h'] > -1, z, 0), e); shade = np.clip(1 + 16 * (-gx * -.7 + gy * .7) / np.sqrt(1 + 60 * (gx ** 2 + gy ** 2)), .5, 1.45)
    cm = sum(100 * r['bed'][k] / d for k, d in enumerate((1590, 850, 500, 500))); k = np.clip(cm / 3, 0, 1)[..., None]; im = np.where((r['z0'] < -.4)[..., None], np.array([70, 104, 118.]), np.array([148, 158, 128.])); im = im * (1 - k) + ramp(cm * 45 / 200) * k; cut = np.clip((r['soil'] / 152 - .08) / .3, 0, 1)[..., None] * (1 - k); im = im * (1 - cut) + np.array([58, 50, 48.]) * cut; im = im * shade[..., None]
    X, Y = np.meshgrid(corner[0] + (np.arange(z.shape[1]) + .5) * e, corner[1] + (np.arange(z.shape[0]) + .5) * e); s, t = fine.along(X, Y); dry = (t > 0) & (X < 800400); im[dry & (r['z0'] < 4)] = (120, 98, 70); return np.clip(im[ix], 0, 255).astype('u1')


def smooth_time(t):
    """Ease in and out of every shot."""
    a = SHOTS[:, 0]; k = int(np.clip(np.searchsorted(a, t, 'right') - 1, 0, len(a) - 2)); return a[k] + (a[k + 1] - a[k]) * smooth((t - a[k]) / (a[k + 1] - a[k]))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); p.add_argument('folder'); p.add_argument('parent'); p.add_argument('film'); p.add_argument('--still', type=float, nargs='*'); p.add_argument('--part', type=float, nargs=2, default=(0, END), help='seconds, to draw a film in pieces'); a = p.parse_args(); m = Film(a.folder, a.parent)
    if a.still:
        for s in a.still:
            m.trail[:] = 0
            for n in range(40, 0, -1):
                if START <= s - n / FPS < FLOOD:
                    m.specks(m.at((s - n / FPS - START) / (FLOOD - START) * m.days), 1)
            m.frame(s).save(Path(a.film).with_suffix(f'.{s:g}.png'))
        return
    out = Path(a.film); tmp = out.with_name(out.stem + '-part.mp4'); w = subprocess.Popen(['ffmpeg', '-y', '-loglevel', 'error', '-f', 'rawvideo', '-pix_fmt', 'rgb24', '-s', f'{W}x{H}', '-r', str(FPS), '-i', '-', '-c:v', 'libx264', '-crf', '21', '-preset', 'medium', '-pix_fmt', 'yuv420p', '-movflags', '+faststart', str(tmp)], stdin=subprocess.PIPE)
    first, last = (int(round(k * FPS)) for k in a.part)
    for n in range(max(0, first - 40), first):
        t = n / FPS
        if START <= t < FLOOD:
            m.specks(m.at((t - START) / (FLOOD - START) * m.days), 1)
    for n in range(first, last):
        w.stdin.write(m.frame(n / FPS).tobytes())
    w.stdin.close(); assert w.wait() == 0; tmp.rename(out)


if __name__ == '__main__':
    main()
