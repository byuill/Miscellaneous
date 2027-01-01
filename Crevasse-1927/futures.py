"""Three futures for the 1927 breach, side by side, 1927 to 2011.

python futures.py film CLOSED ALONE KEPT film.mp4 [--still SECONDS]     animation
python futures.py figure CLOSED ALONE KEPT                              figures/futures.png and the numbers
"""
import argparse
import json
import subprocess
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw
from scipy.ndimage import gaussian_filter

import splay
from film import font

W, H, FPS = 1920, 1080, 30
NAMES = ('Closed in 1927', 'Left alone', 'Kept open by dredging')
WEST, SOUTH, WIDE, TALL = 790000., 3289000., 22500., 21500.          # view, metres
PW, PH = 620, int(620 * TALL / WIDE)
LEFT, TOP, GAP = 20, 232, 10
START, RUN, END = 3.5, 30., 37.
UPPER = (790000., 812000., 3294000., 3308300.)          # where land is counted: the upper basin, inside the levees


class Future:
    def __init__(self, folder):
        self.c = json.loads((Path(folder) / 'case.json').read_text()); g = splay.ground(self.c); self.live = g['live'] == 1; self.e = self.c['cell']; self.corner = g['corner']; self.breach = g['breach']; self.F = list(splay.frames(folder)); self.day = np.array([f['day'] for f in self.F]); self.log = np.loadtxt(Path(folder) / 'out.log', ndmin=2)
        ny, nx = self.live.shape; X, Y = self.corner[0] + (np.arange(nx) + .5) * self.e, self.corner[1] + (np.arange(ny) + .5) * self.e; self.count = self.live & ((X > UPPER[0]) & (X < UPPER[1]))[None] & ((Y > UPPER[2]) & (Y < UPPER[3]))[:, None]; self.box = ((WEST - self.corner[0]) / self.e, ny - (SOUTH + TALL - self.corner[1]) / self.e, (WEST + WIDE - self.corner[0]) / self.e, ny - (SOUTH - self.corner[1]) / self.e)
        self.land = np.array([self.area(f) for f in self.F]); self.marsh = np.array([(self.count & (f['plant'] > .5)).sum() * self.e ** 2 / 1e6 for f in self.F]); self.mud = np.array([f['bed'][self.count].sum() * self.e ** 2 for f in self.F]); self.height = np.array([f['z'][self.count].mean() - self.c['edge'] for f in self.F])

    def area(self, f):
        """Ground above sea level in the upper basin, km2."""
        return float((self.count & (f['z'] > self.c['edge'])).sum() * self.e ** 2 / 1e6)

    def big(self, a, how=Image.BICUBIC):
        return np.asarray(Image.fromarray(np.asarray(a, 'f4')[::-1]).resize((PW, PH), how, box=self.box))

    def picture(self, day, grain):
        k = int(np.clip(np.searchsorted(self.day, day) - 1, 0, len(self.F) - 2)); s = float(np.clip((day - self.day[k]) / (self.day[k + 1] - self.day[k]), 0, 1)); a, b = self.F[k], self.F[k + 1]; f = {n: a[n] * (1 - s) + b[n] * s for n in ('z', 'bed', 'h', 'speed')}
        on = self.big(self.live.astype('f4'), Image.BILINEAR) > .5; up = self.big(np.where(self.live, f['z'], 1.5) - self.c['edge'], Image.BILINEAR); mix = lambda t, p, q: p + (q - p) * np.clip(t, 0, 1)[..., None]; col = lambda *v: np.array(v, float)
        im = mix((up + 2.5) / 2.1, col(24, 62, 92), col(58, 112, 130)); im = mix((up + .5) / .2, im, col(104, 134, 112)); im = mix((up + .2) / .4, im, col(138, 160, 88)); im = mix((up - .25) / .8, im, col(84, 132, 56)); im = mix((up - 1.2) / 1.5, im, col(186, 176, 112)); mud = self.big(gaussian_filter(f['bed'], .6), Image.BILINEAR); im = mix(np.clip(mud / 500, 0, .55) * (up > -.1), im, col(196, 132, 74)); y, x = np.gradient(gaussian_filter(np.clip(up, -3, 4), 1.2)); im = im * np.clip(1 + (x - y) * 1.6, .7, 1.3)[..., None] * (1 + .05 * grain[..., None])
        wet = self.big(np.where(f['h'] > .1, f['speed'], 0), Image.BILINEAR); im = mix(np.clip((wet - .12) / .8, 0, .8), im, col(226, 190, 140)); im[~on] = col(112, 92, 68); return Image.fromarray(np.clip(im, 0, 255).astype('u1'))


def smooth(d, v, span=365.25):
    return np.array([v[(d >= t - span / 2) & (d <= t + span / 2)].mean() for t in d])


class Film:
    def __init__(self, folders):
        self.f = [Future(k) for k in folders]; self.grain = np.clip(gaussian_filter(np.random.default_rng(3).normal(size=(PH, PW)), 1.1) * 2.2, -2, 2); self.days = min(k.day[-1] for k in self.f)

    def frame(self, t):
        u = np.clip((t - START) / RUN, 0, 1); day = self.days * (.03 * np.clip(u / .12, 0, 1) + .97 * np.clip((u - .12) / .88, 0, 1)); im = Image.new('RGB', (W, H), (16, 24, 28)); d = ImageDraw.Draw(im, 'RGBA'); year = 1927.33 + day / 365.25; d.text((LEFT + 6, 28), f'{int(year)}', font=font(104, True), fill=(255, 255, 255))
        d.text((LEFT + 320, 40), 'What if nobody had closed the 1927 breach?' if t < START + 4 else 'Caernarvon, Louisiana: three futures from one model', font=font(40, True), fill=(255, 255, 255)); d.text((LEFT + 320, 98), 'Green: marsh and land.  Gray-green: marsh sinking below the sea.  Blue: open water.  Brown: river mud.', font=font(28), fill=(205, 212, 210))
        for n, k in enumerate(self.f):
            x = LEFT + n * (PW + GAP); im.paste(k.picture(day, self.grain), (x, TOP)); e, s = (k.breach[:, 0] - WEST) / WIDE * PW + x, PH - (k.breach[:, 1] - SOUTH) / TALL * PH + TOP; flow = np.interp(day, k.log[:, 0], k.log[:, 1]); d.line(list(zip(map(float, e), map(float, s))), fill=(232, 92, 48) if flow > 50 else (240, 232, 205), width=6)
            d.text((x + 6, TOP - 50), NAMES[n], font=font(36, True), fill=(250, 196, 120)); d.text((x + 14, TOP + 12), 'Mississippi River', font=font(23), fill=(225, 205, 175)); y = TOP + PH + 14; high = 100 * np.interp(day, k.day, k.height); d.text((x + 6, y), f'Average ground: {abs(high):.0f} cm {"above" if high >= 0 else "below"} the sea', font=font(32, True), fill=(255, 255, 255)); a, b, r = x + 6, x + PW - 6, y + 52; d.rounded_rectangle((a, r, b, r + 26), 6, fill=(52, 64, 68)); zero = a + (b - a) * 20 / 65; tip = zero + (b - a) * high / 65; d.rectangle((min(zero, tip), r, max(zero, tip), r + 26), fill=(122, 172, 84) if high >= 0 else (82, 142, 176)); d.line((zero, r - 5, zero, r + 31), fill=(255, 255, 255), width=3); q = k.log[abs(k.log[:, 0] - day) < 183, 1]; d.text((x + 6, r + 40), f'Flow through the breach this year: up to {round(q.max(), -2):,.0f} m³/s' if q.max() >= 50 else 'Flow through the breach this year: none', font=font(25), fill=(232, 160, 110) if q.max() >= 50 else (170, 178, 178))
        d.text((W - 24, H - 14), 'River 1927 to 2011 after Day et al. 2016. 1927 ground: Khalifa 2024. An experiment, not a forecast.', font=font(21), fill=(150, 160, 160), anchor='rs'); return im


def figure(folders):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    m = Film(folders); colors = ('#666666', '#257de0', '#f47230'); plt.rcParams.update({'font.size': 11, 'axes.edgecolor': '#cccccc', 'xtick.color': '#666666', 'ytick.color': '#666666'}); f = plt.figure(figsize=(14, 9.4), dpi=150); g = f.add_gridspec(2, 3, height_ratios=(1.25, 1), hspace=.22, wspace=.24); out = {}
    for n, k in enumerate(m.f):
        a = f.add_subplot(g[0, n]); a.imshow(k.picture(m.days, m.grain), extent=(0, WIDE / 1000, 0, TALL / 1000)); a.set_title(f'{NAMES[n]}: 2011', loc='left', weight='bold'); a.set(xlabel='km', ylabel='km' if n == 0 else ''); last = k.log[-1]; out[NAMES[n]] = dict(marsh_2011_km2=float(k.marsh[-1]), above_sea_2011_km2=float(k.land[-1]), mean_ground_2011_m=float(k.height[-1]), mud_in_kg=float(last[8]), mud_kept_upper_basin_kg=float(k.mud[-1]), dredged_kg=float(last[16]), shoal_lower_river_m=float(last[14]))
    yr = lambda d: 1927.33 + d / 365.25
    for q, (title, get) in enumerate((('Highest flow each year (m³/s)', None), ('Mud held in the upper basin (10¹⁰ kg)', 'mud'), ('Average ground above the sea (m)', 'height'))):
        a = f.add_subplot(g[1, q])
        for n, k in enumerate(m.f):
            if get:
                v = getattr(k, get) / (1e10 if get == 'mud' else 1); a.plot(yr(k.day), v, color=colors[n], lw=2.2, label=NAMES[n])
            else:
                y = np.floor(yr(k.log[:, 0])); s = np.unique(y); a.plot(s, [k.log[y == b, 1].max() for b in s], color=colors[n], lw=2.2, label=NAMES[n])
        a.set_title(title, loc='left', weight='bold'); a.grid(axis='y', color='#eeeeee'); a.set_axisbelow(True); [a.spines[b].set_visible(False) for b in ('top', 'right')]
        if q == 0:
            a.legend(frameon=False)
    p = Path(__file__).parent / 'figures' / 'futures.png'; f.savefig(p, bbox_inches='tight'); (Path(__file__).parent / 'futures.json').write_text(json.dumps(out, indent=1)); print(json.dumps(out, indent=1))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); p.add_argument('do', choices=('film', 'figure')); p.add_argument('runs', nargs=3); p.add_argument('out', nargs='?'); p.add_argument('--still', type=float); a = p.parse_args()
    if a.do == 'figure':
        return figure(a.runs)
    m = Film(a.runs)
    if a.still is not None:
        m.frame(a.still).save(a.out); return
    out = Path(a.out); tmp = out.with_name(out.stem + '-part.mp4'); w = subprocess.Popen(['ffmpeg', '-y', '-loglevel', 'error', '-f', 'rawvideo', '-pix_fmt', 'rgb24', '-s', f'{W}x{H}', '-r', str(FPS), '-i', '-', '-c:v', 'libx264', '-crf', '20', '-preset', 'medium', '-pix_fmt', 'yuv420p', '-movflags', '+faststart', str(tmp)], stdin=subprocess.PIPE)
    for n in range(int(END * FPS)):
        w.stdin.write(m.frame(n / FPS).tobytes())
    w.stdin.close(); assert w.wait() == 0; tmp.rename(out)


if __name__ == '__main__':
    main()
