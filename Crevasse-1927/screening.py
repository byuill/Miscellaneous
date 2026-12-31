"""Quick hand-scale checks for the 1927 Caernarvon crevasse, before building a full model.

Run:  python screening.py      (writes screening.json and figures/settling.png)

1. Do the published flow, load, area and thickness agree with each other?
2. What head over the breach floor does the flow imply, for a 1 km or a 2 km opening?
3. How wide would a Dutch dike breach formula let the opening grow without dynamite?
4. How thick would the deposit be if mud simply settled as the water fanned out?
5. How long would a 2D model take to run?
"""
import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent
G = 9.81
DAY = 86400.0

# Day et al. 2016 (Water 8(2):38)
FLOW = 7800.0            # mean flow through the breach, m3/s
DAYS = 108.0
AREA = 130e6             # splay area, m2
MASS = 2.74e10           # deposit, kg
BULK = 980.0             # dry bulk density of the clay layer, kg/m3
REACH = 12e3             # farthest core with the layer, m
MUD = (0.5, 0.675)       # suspended sediment, kg/m3
TRAPPED = (0.55, 0.75)

# Khalifa et al. 2025 calibrated settling speeds (m/s). The shares are assumed here, for illustration.
CLASSES = {"sand": (6e-3, 0.10), "silt": (5e-4, 0.40), "clumped clay": (1.3e-4, 0.15), "loose clay": (1e-6, 0.35)}


def budget():
    load = [FLOW * DAYS * DAY * c for c in MUD]
    return dict(water_m3=FLOW * DAYS * DAY, load_kg=load, trapped=[MASS / load[1], MASS / load[0]],
                mean_thickness_m=MASS / AREA / BULK,
                settling_needed_mm_s=[-FLOW / AREA * math.log(1 - f) * 1e3 for f in TRAPPED])


def head(width, flow=FLOW):
    """Head above the breach floor for free (undrowned) flow over a broad crest, m."""
    return (flow / width / (G ** 0.5 * (2 / 3) ** 1.5)) ** (2 / 3)


def breach_width(drop, critical, hours):
    """Verheij and van der Knaap (2003) breach width, m. critical: about 0.2 m/s for sand, 0.5 m/s for clay."""
    return 1.3 * G ** 0.5 * drop ** 1.5 / critical * math.log10(1 + 0.04 * G / critical * hours)


def fan(r, concentration=np.mean(MUD), classes=CLASSES):
    """Thickness (m) at distance r if water fans out evenly and each class settles all the way, never picked up again."""
    angle = 2 * AREA / REACH ** 2
    return sum(w * share * concentration * np.exp(-w * angle * r ** 2 / 2 / FLOW) for w, share in classes.values()) * DAYS * DAY / BULK


def run_time(side=25e3, cell=50.0, speed=4.0, depth=3.0, rate=2e7, speedup=(1, 10)):
    """Hours for a 2D model on a square of this side. rate: cells updated per second (assumed)."""
    step = 0.7 * cell / (speed + (G * depth) ** 0.5)
    return [DAYS * DAY / step * (side / cell) ** 2 / rate / 3600 / s for s in speedup]


def results():
    r = np.array([1, 2, 3, 5, 7, 10, 12]) * 1e3
    return dict(budget=budget(), head_m={"1 km": head(1000), "2 km": head(2000)},
                breach_width_m={f"{name}, {drop} m drop": breach_width(drop, c, DAYS * 24) for name, c in (("clay", 0.5), ("sand", 0.2)) for drop in (2, 3, 4)},
                fan_angle_deg=math.degrees(2 * AREA / REACH ** 2),
                settling_only_cm={f"{int(a / 1e3)} km": 100 * float(fan(a)) for a in r}, run_hours=dict(zip(("no speed-up", "bed change sped up 10 times"), run_time())))


def figure(path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ink, soft, blue, orange = "#191919", "#666666", "#257de0", "#f47230"
    r = np.linspace(300, 15e3, 400)
    f, a = plt.subplots(figsize=(9, 5.2), dpi=170)
    a.axhspan(2, 42, color=orange, alpha=0.16, lw=0, xmax=12 / 15)
    a.plot(r / 1e3, 100 * fan(r), color=blue, lw=2)
    a.plot([7], [42], "o", ms=10, color=orange, mec="white", mew=2)
    a.annotate("Thickest core: 42 cm, about 7 km out", (7, 42), (7.4, 58), color=ink, fontsize=11, arrowprops=dict(arrowstyle="-", color=soft))
    a.text(7.6, 27, "Range in the cores: 2–42 cm,\nseen out to 12 km", color=ink, fontsize=11, va="center")
    a.text(2.4, 104, "If mud only settled\n(assumed mix)", color=ink, fontsize=11, va="center")
    a.set(xlim=(0, 15), ylim=(0, 160), xlabel="Distance from the breach (km)", ylabel="Thickness (cm)")
    a.set_title("If the mud only settled, most of it would sit near the breach", loc="left", color=ink, fontsize=13, weight="bold")
    a.grid(axis="y", color="#e6e6e6", lw=0.8); a.set_axisbelow(True)
    for s in ("top", "right", "left"):
        a.spines[s].set_visible(False)
    a.tick_params(colors=soft, length=0)
    f.text(0.01, 0.01, "Blue: hand calculation (screening.py), not a model run. Orange: 23 cores with the layer, Day et al. 2016.", color=soft, fontsize=9)
    f.tight_layout(rect=(0, 0.03, 1, 1)); f.savefig(path); plt.close(f)


if __name__ == "__main__":
    out = results()
    (HERE / "screening.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))
    figure(HERE / "figures" / "settling.png")
