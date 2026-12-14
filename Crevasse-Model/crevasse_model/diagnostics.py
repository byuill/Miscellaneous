"""Diagnostic figures for BRT bifurcation runs.

Figures
-------
* :func:`plot_scenario_timeseries` - multi-panel record of one run
  (flow capture, SWR, bed elevations, width, slope ratio / splay length,
  main-stem bed change).
* :func:`plot_scenario_comparison` - the three LMR regimes side by side.
* :func:`plot_bifurcation_diagram` - pitchfork / imperfect bifurcation
  (beta_a vs equilibrium Q_c/Q_a) and the symmetric growth rate.
* :func:`plot_sensitivity` - alpha x r heat map and sill-elevation sweeps.
* :func:`plot_splay_sensitivity` - Neptune Pass splay vs accommodation.
"""

from __future__ import annotations

import os
from typing import Dict, Optional, Sequence

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from .brt_solver import RunResult  # noqa: E402

# Palette: validated categorical order (slots 1-3 are all-pairs safe), text inks
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
TEXT = "#191919"
TEXT2 = "#666666"
GRID = "#e6e6e6"
SCENARIO_COLOR = {"pre_orcc": SERIES[0], "present_orcc": SERIES[1], "neptune_pass": SERIES[2]}
OBS_COLOR = TEXT

plt.rcParams.update({
    "font.size": 9.5, "axes.titlesize": 10.5, "axes.labelsize": 9.5,
    "axes.edgecolor": "#bdbdbd", "axes.labelcolor": TEXT, "xtick.color": TEXT2,
    "ytick.color": TEXT2, "text.color": TEXT, "axes.titlecolor": TEXT,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "axes.spines.top": False, "axes.spines.right": False,
    "legend.frameon": False, "lines.linewidth": 1.6, "figure.dpi": 110,
    "savefig.dpi": 150, "savefig.bbox": "tight",
})


def _annual(df: pd.DataFrame, col: str, how: str = "mean") -> pd.Series:
    yr = np.floor(df["time"]).astype(int)
    g = df.groupby(yr)
    span = g["time"].max() - g["time"].min()
    out = getattr(g[col], how)()
    return out[span >= 0.5]


def _save(fig, outdir: Optional[str], name: str) -> Optional[str]:
    if outdir is None:
        return None
    os.makedirs(outdir, exist_ok=True)
    path = os.path.join(outdir, name)
    fig.savefig(path)
    plt.close(fig)
    return path


def plot_scenario_timeseries(res: RunResult, outdir: Optional[str] = None) -> Optional[str]:
    """Six-panel time series for one scenario run."""
    cfg, df = res.config, res.df
    c = SCENARIO_COLOR.get(cfg.name, SERIES[0])
    t = df["time"].to_numpy()
    fig, ax = plt.subplots(3, 2, figsize=(11, 9.2), sharex=True)
    fig.suptitle(f"{cfg.label}: quasi-2D BRT bifurcation (synthetic hydrograph)",
                 fontsize=12, x=0.01, ha="left", fontweight="bold")

    # (a) discharge capture
    a = ax[0, 0]
    a.plot(t, df["f"], color=c, lw=0.6, alpha=0.35, label="daily")
    ann = _annual(df, "f")
    a.plot(ann.index + 0.5, ann.values, color=c, lw=2.0, label="annual mean")
    if cfg.observations:
        ob = np.array(cfg.observations)
        a.plot(ob[:, 0], ob[:, 1], "o", ms=7, mfc="white", mec=OBS_COLOR, mew=1.6,
               label=cfg.observation_label or "observed")
    if cfg.gate_control:
        a.axhline(cfg.f_target, color=TEXT2, ls="--", lw=1, label=f"gate target {cfg.f_target:.2f}")
    a.set_ylabel("$Q_c/Q_a$")
    a.set_title("(a) Discharge capture by branch c", loc="left")
    a.legend(fontsize=8, loc="best")

    # (b) SWR
    a = ax[0, 1]
    a.plot(t, df["SWR"], color=c, lw=0.6, alpha=0.35)
    ann = _annual(df, "SWR")
    a.plot(ann.index + 0.5, ann.values, color=c, lw=2.0, label="SWR (annual mean)")
    a.plot(t, df["F_sill"], color=TEXT2, lw=1.0, ls=":", label="Rouse sill factor F")
    a.axhline(1.0, color=TEXT2, lw=0.8)
    a.set_ylabel("ratio (-)")
    a.set_title("(b) Sediment-to-water ratio  $(Q_{sc}/Q_{sa})/(Q_c/Q_a)$", loc="left")
    a.legend(fontsize=8)

    # (c) bed elevations
    a = ax[1, 0]
    a.plot(t, df["eta1"], color=SERIES[0], label=r"$\eta_1$ cell (main-stem side)")
    a.plot(t, df["eta2"], color=SERIES[1], label=r"$\eta_2$ cell (intake / sill)")
    a.plot(t, df["etabar_b"], color=SERIES[0], ls="--", lw=1.2, label=r"$\bar\eta_b$ main-stem reach")
    a.plot(t, df["etabar_c"], color=SERIES[1], ls="--", lw=1.2, label=r"$\bar\eta_c$ branch-c reach")
    a.set_ylabel("bed elevation (m MSL)")
    a.set_title("(c) Bed elevations", loc="left")
    a.legend(fontsize=8, ncol=2, loc="best")

    # (d) width
    a = ax[1, 1]
    a.plot(t, df["Wc"], color=c, lw=2.0, label="$W_c$")
    ann = _annual(df, "W_eq")
    a.plot(ann.index + 0.5, ann.values, color=TEXT2, lw=1.0, ls="--", label=r"$W_{c,eq}=a_w Q_c^{1/2}$ (annual)")
    if cfg.name == "neptune_pass":
        a.plot([2023.0], [259.0], "o", ms=7, mfc="white", mec=OBS_COLOR, mew=1.6, label="~850 ft (2023-25 reports)")
    a.set_ylabel("width (m)")
    a.set_title("(d) Branch-c width", loc="left")
    a.legend(fontsize=8)

    # (e) slope ratio (+ splay length)
    a = ax[2, 0]
    ann = _annual(df, "slope_ratio")
    a.plot(t, df["slope_ratio"], color=c, lw=0.6, alpha=0.35)
    a.plot(ann.index + 0.5, ann.values, color=c, lw=2.0, label="$S_c/S_b$ (water surface)")
    a.set_ylabel("$S_c/S_b$")
    a.set_xlabel("year")
    a.set_title("(e) Slope advantage of branch c", loc="left")
    if cfg.splay:
        a.set_title(f"(e) Slope advantage of branch c  ($L_c$: {cfg.L_c0/1e3:.0f} -> "
                    f"{df['Lc'].iloc[-1]/1e3:.1f} km by splay growth)", loc="left")
    a.legend(fontsize=8)

    # (f) main-stem bed change and rate
    a = ax[2, 1]
    a.plot(t, df["d_eta_b"], color=SERIES[0], lw=2.0, label=r"$\Delta\bar\eta_b$ main stem")
    a.plot(t, df["d_eta_c"], color=SERIES[1], lw=2.0, label=r"$\Delta\bar\eta_c$ branch c")
    a.axhline(0, color=TEXT2, lw=0.8)
    a.set_ylabel("reach-mean bed change (m)")
    a.set_xlabel("year")
    rate = (df["d_eta_b"].iloc[-1]) / (t[-1] - t[0]) * 1e3
    a.set_title(f"(f) Reach aggradation(+)/degradation(-); main stem {rate:+.1f} mm/yr", loc="left")
    a.legend(fontsize=8)
    fig.tight_layout()
    return _save(fig, outdir, f"timeseries_{cfg.name}.png")


def plot_scenario_comparison(results: Dict[str, RunResult], outdir: Optional[str] = None) -> Optional[str]:
    """Compare the three regimes on a common 'years since start' axis."""
    fig, ax = plt.subplots(2, 2, figsize=(11, 7.2), sharex=True)
    fig.suptitle("Three Lower Mississippi bifurcation regimes: synthetic BRT simulations",
                 fontsize=12, x=0.01, ha="left", fontweight="bold")
    panels = [("f", "$Q_c/Q_a$ (annual mean)", "(a) Discharge capture"),
              ("SWR", "SWR (annual mean)", "(b) Sediment-to-water ratio"),
              ("Wc", "$W_c$ (m)", "(c) Branch-c width"),
              ("d_eta_b", r"$\Delta\bar\eta_b$ (m)", "(d) Main-stem reach bed change")]
    for (col, ylab, title), a in zip(panels, ax.ravel()):
        for name, res in results.items():
            df = res.df
            ann = _annual(df, col)
            a.plot(ann.index + 0.5 - res.config.start_year, ann.values,
                   color=SCENARIO_COLOR.get(name, SERIES[3]), lw=2.0, label=res.config.label)
        a.set_ylabel(ylab)
        a.set_title(title, loc="left")
        if col == "SWR":
            a.axhline(1.0, color=TEXT2, lw=0.8)
        if col == "d_eta_b":
            a.axhline(0.0, color=TEXT2, lw=0.8)
    for a in ax[1]:
        a.set_xlabel("years since start of run")
    ax[0, 0].legend(fontsize=8.5)
    fig.tight_layout()
    return _save(fig, outdir, "comparison_three_regimes.png")


def plot_bifurcation_diagram(diag: pd.DataFrame, growth: pd.DataFrame, beta_c_analytic: float,
                             beta_c_numeric: float, outdir: Optional[str] = None) -> Optional[str]:
    """Pitchfork / imperfect bifurcation diagram and symmetric growth rate."""
    fig, ax = plt.subplots(1, 2, figsize=(11.5, 4.6), gridspec_kw=dict(width_ratios=[1.6, 1]))
    a = ax[0]
    for i, sr in enumerate(sorted(diag["slope_ratio"].unique())):
        col = SERIES[i]
        d = diag[diag["slope_ratio"] == sr]
        att = d[d["kind"] == "attractor"]
        a.plot(att["beta"], att["f"], "o", ms=4.5, color=col, mec="white", mew=0.6,
               label=f"stable, $S_c/S_b$={sr:g}")
        cen = d[d["kind"] == "central"]
        st, un = cen[cen["stable"]], cen[~cen["stable"]]
        a.plot(st["beta"], st["f"], "-", color=col, lw=2.0)
        a.plot(un["beta"], un["f"], "o", ms=5, mfc="white", mec=col, mew=1.2,
               label=f"unstable, $S_c/S_b$={sr:g}")
    a.axvline(beta_c_analytic, color=TEXT2, ls="--", lw=1)
    a.text(beta_c_analytic, 0.02, r" $\beta_c$", color=TEXT2, va="bottom", fontsize=9.5,
           transform=a.get_xaxis_transform())
    a.set_xlabel(r"upstream aspect ratio $\beta_a = W_a/(2h_a)$")
    a.set_ylabel("equilibrium $Q_c/Q_a$")
    a.set_ylim(-0.03, 1.03)
    a.set_title("(a) Pitchfork (symmetric) and imperfect (steeper c) bifurcation", loc="left")
    a.legend(fontsize=7.5, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.16))

    a = ax[1]
    a.plot(growth["beta"], growth["lambda"], color=SERIES[0], lw=2.0, label="max eigenvalue (numerical)")
    a.axhline(0, color=TEXT2, lw=0.8)
    a.axvline(beta_c_analytic, color=TEXT2, ls="--", lw=1,
              label=fr"analytic $\beta_c$ = {beta_c_analytic:.3f}")
    a.plot([beta_c_numeric], [0], "o", ms=7, mfc="white", mec=SERIES[1], mew=1.6,
           label=fr"numerical $\beta_c$ = {beta_c_numeric:.3f}")
    a.set_xlabel(r"$\beta_a$")
    a.set_ylabel("growth rate (1/yr)")
    a.set_title("(b) Stability of the symmetric state", loc="left")
    a.legend(fontsize=8)
    fig.tight_layout()
    return _save(fig, outdir, "bifurcation_diagram.png")


def _heat(a, fig, grid: pd.DataFrame, col: str, title: str, cbar: str, fmt: str) -> None:
    piv = grid.pivot(index="r", columns="alpha", values=col)
    v = piv.values
    vmin, vmax = np.nanmin(v), np.nanmax(v)
    im = a.imshow(v, origin="lower", cmap="Blues", aspect="auto", vmin=vmin, vmax=vmax,
                  extent=[piv.columns.min() - 0.25, piv.columns.max() + 0.25,
                          piv.index.min() - 0.05, piv.index.max() + 0.05])
    for i, rr in enumerate(piv.index):
        for j, al in enumerate(piv.columns):
            frac = (v[i, j] - vmin) / (vmax - vmin) if vmax > vmin else 0.0
            a.text(al, rr, format(v[i, j], fmt), ha="center", va="center", fontsize=8,
                   color="white" if frac > 0.55 else TEXT)
    a.set_xticks(piv.columns); a.set_yticks(piv.index)
    a.set_xlabel(r"cell length ratio $\alpha$"); a.set_ylabel("transverse coefficient $r$")
    a.grid(False)
    a.set_title(title, loc="left")
    fig.colorbar(im, ax=a, fraction=0.046, pad=0.03, label=cbar)


def plot_sensitivity(grid: pd.DataFrame, sill_pre: pd.DataFrame, sill_nep: pd.DataFrame,
                     outdir: Optional[str] = None) -> Optional[str]:
    """alpha x r heat maps (Pre-ORCC capture and SWR) and initial-sill sweeps."""
    fig, ax = plt.subplots(2, 2, figsize=(12, 8.6))
    _heat(ax[0, 0], fig, grid, "f_end", r"(a) Pre-ORCC: $Q_c/Q_a$ in 1950 vs $\alpha$, $r$", "$Q_c/Q_a$", ".4f")
    _heat(ax[0, 1], fig, grid, "swr_mean", r"(b) Pre-ORCC: mean SWR 1900-1950 vs $\alpha$, $r$", "SWR", ".3f")
    for a, df, title in ((ax[1, 0], sill_pre, "(c) Pre-ORCC: initial intake perch"),
                         (ax[1, 1], sill_nep, "(d) Neptune Pass: initial intake perch")):
        for i, (dz, d) in enumerate(df.groupby("dz0")):
            a.plot(d["time"], d["f"], color=SERIES[i % len(SERIES)], lw=1.8,
                   label=fr"$\Delta z_{{sill,0}}$ = {dz:.0f} m")
        a.set_xlabel("year"); a.set_ylabel("$Q_c/Q_a$ (annual mean)")
        a.set_title(title, loc="left")
        a.legend(fontsize=8)
    fig.suptitle("Sensitivity of the nodal closure: transverse-transport parameters and initial sill",
                 fontsize=12, x=0.01, ha="left", fontweight="bold")
    fig.tight_layout()
    return _save(fig, outdir, "sensitivity_sweeps.png")


def plot_splay_sensitivity(runs: Dict[str, pd.DataFrame], outdir: Optional[str] = None) -> Optional[str]:
    """Neptune Pass response to splay lengthening and bay accommodation depth."""
    fig, ax = plt.subplots(1, 3, figsize=(14, 4.2))
    for i, (lab, df) in enumerate(runs.items()):
        col = SERIES[i % len(SERIES)]
        ls = ":" if "no splay" in lab else "-"
        f = _annual(df, "f")
        ax[0].plot(f.index + 0.5, f.values, color=col, ls=ls, lw=2, label=lab)
        ax[1].plot(df["time"], df["Lc"] / 1e3, color=col, ls=ls, lw=2, label=lab)
        s = _annual(df, "slope_ratio")
        ax[2].plot(s.index + 0.5, s.values, color=col, ls=ls, lw=2, label=lab)
    ax[0].set_ylabel("$Q_c/Q_a$ (annual mean)"); ax[0].set_title("(a) Capture", loc="left")
    ax[1].set_ylabel("$L_c$ (km)"); ax[1].set_title("(b) Effective crevasse length", loc="left")
    ax[2].set_ylabel("$S_c/S_b$"); ax[2].set_title("(c) Cross-levee slope advantage", loc="left")
    for a in ax:
        a.set_xlabel("year")
    ax[0].legend(fontsize=8, loc="center right", bbox_to_anchor=(1.0, 0.62))
    fig.suptitle("Neptune Pass: splay progradation vs receiving-bay accommodation depth",
                 fontsize=12, x=0.01, ha="left", fontweight="bold")
    fig.tight_layout()
    return _save(fig, outdir, "neptune_splay_accommodation.png")
