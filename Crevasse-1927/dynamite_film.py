"""Figure and animation for dynamite.py (run that first).

python dynamite_film.py figure                                     figures/dynamite.png
python dynamite_film.py film dynamite.mp4 [--still SECONDS]        animation, or one frame as a picture
"""
import argparse
import datetime
import json
import subprocess
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw

import dynamite as D
from film import font

HERE = Path(__file__).parent
W, H, FPS = 1920, 1080, 30
WATER, GHOST, LEVEE, INK, SOFT, PAPER = (176, 126, 78), (236, 98, 60), (122, 196, 128), (255, 255, 255), (196, 204, 204), (16, 24, 28)
FIRST, LAST, PEAK = 112, 175, 139
DAY = lambda d: datetime.date(1926, 12, 31) + datetime.timedelta(days=int(d))


def clock(t):
    """Day of 1927 at second t: 3 s still, run to the peak, 3.5 s still, run on, 6 s still."""
    return float(np.interp(t, (0, 3, 15, 18.5, 24, 30), (FIRST, FIRST, PEAK, PEAK, LAST, LAST)))


def profiles():
    """Water level from the Gulf to Baton Rouge each day, as it was and without the breach, for the version of the river closest to the middle."""
    v, f, _ = D.rivers(20000, 400); v = D.settle(v, f, count=4000); q = np.loadtxt(HERE / 'data' / 'dynamite-daily.csv', delimiter=',', skiprows=1); peak = q[q[:, 0] == PEAK][0]; cut = [(D.CAERNARVON, peak[2])]; flow = D.solve(v, {D.BATON_ROUGE: 47.28, D.DONALDSONVILLE: 36.01}, cut); i = int(np.argmin(abs(D.at(D.level(v, flow, cut), D.NEW_ORLEANS) - 20.5) + abs(D.at(D.level(v, flow), D.NEW_ORLEANS) - peak[4]))); one = {k: (a[:, [i]] if a.ndim == 2 else a[[i]]) for k, a in v.items()}; out = []
    for row in q:
        cut = [(D.CAERNARVON, row[2])]; flow = D.solve(one, {D.NEW_ORLEANS: row[1]}, cut, 5000.); h, free = D.level(one, flow, cut)[:, 0] / D.FT, D.level(one, flow)[:, 0] / D.FT; now = D.at(free[:, None] * D.FT, D.NEW_ORLEANS)[0] - row[1]; out.append((h, h + (free - h) * ((row[4] - row[1]) / now if now > .01 else 0)))
    return q, np.array(out)


class Film:
    def __init__(self):
        self.q, self.p = profiles(); self.keep = (D.MILES >= 20) & (D.MILES <= 228.4); self.m = D.MILES[self.keep]

    def row(self, day):
        return [np.interp(day, self.q[:, 0], self.q[:, k]) for k in range(1, 6)]

    def frame(self, t):
        day = clock(t); seen, lost, low, mid, high = self.row(day); im = Image.new('RGB', (W, H), PAPER); d = ImageDraw.Draw(im, 'RGBA'); date = DAY(day); d.text((40, 24), f'{date:%B} {date.day}, 1927', font=font(64, True), fill=INK); d.text((700, 30), 'Was the dynamite needed?', font=font(44, True), fill=INK); d.text((700, 88), 'River level at New Orleans, with and without the breach at Caernarvon', font=font(28), fill=SOFT); self.section(d, seen, mid, lost); self.curve(d, day); self.profile(d, day)
        d.text((W - 30, H - 12), 'Gauge and 1912 levels: National Weather Service. Breach flow: Corps, via Khalifa 2024. Levee standard: Corps.', font=font(20), fill=(150, 160, 160), anchor='rs')
        if t > 24:
            a = int(255 * np.clip((t - 24) / .6, 0, 1)); d.rounded_rectangle((330, 330, 1590, 745), 24, fill=(10, 16, 20, a), outline=(255, 255, 255, int(a * .5)), width=2); line = lambda y, s, z, b=False, c=INK: d.text((960, y), s, font=font(z, b), fill=c + (a,), anchor='mm')
            line(392, 'A close call.', 58, True); line(478, 'Without the breach: about 23.4 ft (22.5 to 24.3),', 38); line(530, 'about 2 ft above anything the city had seen,', 38); line(582, 'and probably just under the 24 ft standard for its levees.', 38); line(672, 'How high and sound the levees really were is not known here.', 30, False, SOFT)
        return im

    def section(self, d, seen, mid, lost):
        x0, y0, x1, y1 = 40, 150, 900, 1030; Y = lambda f: y1 - 60 - (f + 6) / 33 * (y1 - y0 - 110); d.rectangle((x0, y0, x1, y1), fill=(38, 54, 66)); bank = 430; crown = D.GRADE[D.NEW_ORLEANS]
        d.rectangle((x0, Y(seen), bank + 60, y1), fill=WATER)
        if mid > seen + .05:
            d.rectangle((x0, Y(mid), bank + 60, Y(seen)), fill=GHOST + (105,))
        ground = [(x0, y1), (x0, Y(-5)), (210, Y(-4)), (bank - 70, Y(8)), (bank + 40, Y(crown)), (bank + 90, Y(crown)), (bank + 210, Y(9)), (700, Y(4)), (x1, Y(-3)), (x1, y1)]; d.polygon(ground, fill=(92, 104, 76)); d.line(ground[1:-1], fill=(150, 166, 118), width=4)
        for hx, g in ((668, 5), (738, 3), (808, 1), (868, -1)):
            b = Y(g) + 6; d.rectangle((hx - 22, b - 44, hx + 22, b), fill=(206, 198, 180)); d.polygon([(hx - 28, b - 44), (hx, b - 70), (hx + 28, b - 44)], fill=(150, 86, 66)); d.rectangle((hx - 6, b - 20, hx + 6, b), fill=(92, 70, 56))
        for f, c, w in ((crown, LEVEE, 'Levee standard: 24 ft'), (D.RECORD, (226, 206, 120), 'Record before 1927: 21.3 ft')):
            for k in range(bank + 46, x1 - 12, 22):
                d.line((k, Y(f), k + 12, Y(f)), fill=c, width=3)
            d.text((x1 - 14, Y(f) - 6), w, font=font(25, True), fill=c, anchor='rs')
        d.line((x0, Y(seen), bank + 20, Y(seen)), fill=(255, 236, 206), width=4); d.text((x0 + 16, Y(seen) + 12), f'As it was: {seen:.1f} ft', font=font(30, True), fill=INK)
        if mid > seen + .05:
            d.line((x0, Y(mid), bank + 30, Y(mid)), fill=GHOST, width=4); d.text((x0 + 16, Y(mid) - 8 if Y(seen) - Y(mid) < 46 else Y(mid) + 6), f'Without the breach: {mid:.1f} ft', font=font(30, True), fill=(255, 176, 146), anchor='ls' if Y(seen) - Y(mid) < 46 else 'la')
        d.text((x0 + 16, y1 - 50), 'Mississippi River', font=font(27, True), fill=(255, 240, 220)); d.text((x1 - 16, y1 - 50), 'New Orleans', font=font(27, True), fill=INK, anchor='ra'); d.text((x1 - 14, y0 + 12), 'Sketch: heights to scale, widths not', font=font(22), fill=SOFT, anchor='ra')

    def curve(self, d, day):
        x0, y0, x1, y1 = 1010, 196, 1880, 590; X = lambda a: x0 + (a - FIRST) / (LAST - FIRST) * (x1 - x0); Y = lambda f: y1 - (f - 15) / 11 * (y1 - y0); d.text((x0 - 50, y0 - 44), 'New Orleans, day by day (ft)', font=font(28, True), fill=INK)
        for f in (15, 18, 21, 24):
            d.line((x0, Y(f), x1, Y(f)), fill=(255, 255, 255, 34), width=1); d.text((x0 - 12, Y(f)), str(f), font=font(23), fill=SOFT, anchor='rm')
        for f, c in ((24.02, LEVEE), (D.RECORD, (226, 206, 120))):
            d.line((x0, Y(f), x1, Y(f)), fill=c, width=3)
        for a, s in ((121, 'May 1'), (135, 'May 15'), (152, 'June 1'), (166, 'June 15')):
            d.text((X(a), y1 + 10), s, font=font(23), fill=SOFT, anchor='ma')
        days = np.arange(FIRST, day + .01, .5); rows = np.array([self.row(a) for a in days])
        if len(days) > 1:
            open_ = days >= 119
            if open_.sum() > 1:
                d.polygon([(X(a), Y(b)) for a, b in zip(days[open_], rows[open_, 4])] + [(X(a), Y(b)) for a, b in zip(days[open_][::-1], rows[open_, 2][::-1])], fill=GHOST + (70,)); d.line([(X(a), Y(b)) for a, b in zip(days[open_], rows[open_, 3])], fill=GHOST, width=5)
            d.line([(X(a), Y(b)) for a, b in zip(days, rows[:, 0])], fill=(240, 214, 176), width=5)
        d.line((X(119), y0, X(119), y1), fill=(255, 255, 255, 110), width=2); d.text((X(119) + 8, y1 - 34), 'First blast', font=font(23), fill=SOFT)

    def profile(self, d, day):
        x0, y0, x1, y1 = 1010, 700, 1880, 985; X = lambda m: x0 + (228.4 - m) / (228.4 - 20) * (x1 - x0); Y = lambda f: y1 - f / 54 * (y1 - y0); d.text((x0 - 50, y0 - 48), 'The river from Baton Rouge to the Gulf (ft)', font=font(28, True), fill=INK); i = np.clip(np.searchsorted(self.q[:, 0], day) - 1, 0, len(self.q) - 2); s = np.clip(day - self.q[i, 0], 0, 1); h, free = (self.p[i, k][self.keep] * (1 - s) + self.p[i + 1, k][self.keep] * s for k in (0, 1))
        for f in (0, 20, 40):
            d.line((x0, Y(f), x1, Y(f)), fill=(255, 255, 255, 34), width=1); d.text((x0 - 12, Y(f)), str(f), font=font(23), fill=SOFT, anchor='rm')
        line = [(X(m), Y(f)) for m, f in zip(self.m, h)]; top = [(X(m), Y(f)) for m, f in zip(self.m, free)]; d.polygon([(X(20), y1)] + line + [(x0, y1)], fill=WATER + (130,)); d.polygon(top + line[::-1], fill=GHOST + (120,)); d.line(top, fill=GHOST, width=4); d.line(line, fill=(240, 214, 176), width=4); d.line([(X(m), Y(f)) for m, f in sorted(D.GRADE.items())], fill=LEVEE, width=3)
        for m, n in ((228.4, 'Baton Rouge'), (175.4, 'Donaldsonville'), (102.8, 'New Orleans'), (81., 'Breach')):
            d.line((X(m), Y(0), X(m), Y(0) + 8), fill=SOFT, width=2); d.text((X(m), Y(0) + 10), n, font=font(22), fill=(255, 176, 146) if m == 81. else SOFT, anchor='la' if m in (228.4, 81.) else 'ma')


def figure():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    o = json.loads((HERE / 'dynamite.json').read_text()); q = np.loadtxt(HERE / 'data' / 'dynamite-daily.csv', delimiter=',', skiprows=1); b, r, g, s = '#257de0', '#f47230', '#008a17', '#666666'; plt.rcParams.update({'font.size': 11, 'axes.edgecolor': '#cccccc', 'xtick.color': s, 'ytick.color': s}); f = plt.figure(figsize=(13.5, 9.6), dpi=150); k = f.add_gridspec(2, 2, height_ratios=(1.15, 1), hspace=.3, wspace=.5)
    a = f.add_subplot(k[0, :]); e = q[:, 0] >= 119; a.fill_between(q[e, 0], q[e, 3], q[e, 5], color=r, alpha=.18, lw=0); a.plot(q[e, 0], q[e, 4], color=r, lw=2.6); a.plot(q[:, 0], q[:, 1], color=b, lw=2.6); a.axhline(24.02, color=g, lw=2); a.axhline(D.RECORD, color=s, lw=1.5, ls='--'); a.axvline(119, color='#bbbbbb', lw=1); a.text(119.5, 15.4, 'First blast, April 29', color=s); a.text(189.5, 24.15, 'Levee standard: 3 ft above 1912', color=g, ha='right', weight='bold'); a.text(189.5, 21.42, 'Record before 1927 (1922)', color=s, ha='right'); a.text(150.5, 22.5, 'Without the breach\n(shaded: likely range)', color=r, weight='bold'); a.text(141, 18.6, 'As it was', color=b, weight='bold', ha='right'); a.set(xlim=(110, 190), ylim=(15, 25.5), ylabel='ft'); a.set_xticks([121, 135, 152, 166, 182], ['May 1', 'May 15', 'June 1', 'June 15', 'July 1']); a.set_title('River level at New Orleans in 1927', loc='left', weight='bold', fontsize=13)
    a = f.add_subplot(k[1, 0]); m = o['without_breach']; m = dict(m['upriver_crest_ft'], **{'New Orleans': m['new_orleans_highest_ft']}); towns = (('New Orleans', 20.5, D.NEW_ORLEANS), ('Donaldsonville', 36.01, D.DONALDSONVILLE), ('Baton Rouge', 47.28, D.BATON_ROUGE)); a.axvline(0, color=g, lw=2)
    for i, (n, seen, mile) in enumerate(towns):
        u = np.array(m[n]) - D.GRADE[mile]; a.plot([u[0], u[2]], [i, i], color=r, lw=3, alpha=.5); a.plot(u[1], i, 'o', ms=11, color=r, mec='white', label='Without the breach' if i == 0 else None); a.plot(seen - D.GRADE[mile], i, 's', ms=10, color=b, mec='white', label='As it was' if i == 0 else None)
    a.set_yticks(range(3), [t[0] for t in towns]); a.set(ylim=(-.6, 2.7), xlim=(-4.2, 3.2), xlabel='ft below (−) or above (+) the levee standard'); a.legend(frameon=False, loc='upper left'); a.set_title('Mid-May crest against the levee standard', loc='left', weight='bold', fontsize=13)
    a = f.add_subplot(k[1, 1]); tests = (('1927, breach open', o['test_1927']), ('1937, spillway open', o['test_1937_spillway_211k']), ('1945, spillway at 200,000 ft³/s', o['test_1945_spillway_200k']), ('1945, spillway at its maximum', o['test_1945_spillway_318k']))
    for i, (n, t) in enumerate(tests):
        u = t['new_orleans_predicted_ft']; a.plot([u[0], u[2]], [-i, -i], color=b, lw=3, alpha=.5); a.plot(u[1], -i, 'o', ms=10, color=b, mec='white', label='Predicted' if i == 0 else None); a.plot(t['new_orleans_seen_ft'], -i, 'D', ms=8, color='#191919', mec='white', label='Gauge' if i == 0 else None)
    a.set_yticks([0, -1, -2, -3], [n for n, _ in tests]); a.set(ylim=(-3.6, .8), xlim=(17, 22), xlabel='New Orleans crest (ft)'); a.legend(frameon=False, loc='lower right'); a.set_title('Fit to crests with water let out', loc='left', weight='bold', fontsize=13)
    for a in f.axes:
        [a.spines[c].set_visible(False) for c in ('top', 'right')]; a.grid(axis='x' if a is not f.axes[0] else 'y', color='#eeeeee'); a.set_axisbelow(True)
    f.savefig(HERE / 'figures' / 'dynamite.png', bbox_inches='tight')


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); p.add_argument('do', choices=('figure', 'film')); p.add_argument('out', nargs='?'); p.add_argument('--still', type=float); a = p.parse_args()
    if a.do == 'figure':
        return figure()
    m = Film()
    if a.still is not None:
        return m.frame(a.still).save(a.out)
    out = Path(a.out); tmp = out.with_name(out.stem + '-part.mp4'); w = subprocess.Popen(['ffmpeg', '-y', '-loglevel', 'error', '-f', 'rawvideo', '-pix_fmt', 'rgb24', '-s', f'{W}x{H}', '-r', str(FPS), '-i', '-', '-c:v', 'libx264', '-crf', '18', '-preset', 'medium', '-pix_fmt', 'yuv420p', '-movflags', '+faststart', str(tmp)], stdin=subprocess.PIPE)
    for n in range(30 * FPS):
        w.stdin.write(m.frame(n / FPS).tobytes())
    w.stdin.close(); assert w.wait() == 0; tmp.rename(out)


if __name__ == '__main__':
    main()
