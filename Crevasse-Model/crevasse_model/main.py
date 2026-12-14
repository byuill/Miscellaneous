"""Driver: run the three LMR scenarios, analyses, summary table and figures.

Usage
-----
``python -m crevasse_model.main [--outdir outputs] [--quick] [--workers 2]``

``--quick`` shortens the sensitivity sweeps and the bifurcation diagram for
a fast smoke run; scenario runs are always full length.
"""

from __future__ import annotations

import argparse
import os
import time
from concurrent.futures import ProcessPoolExecutor
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd

from . import diagnostics as dg
from .brt_solver import (BRTSolver, RunResult, analytic_beta_c, bifurcation_diagram, numerical_beta_c,
                         symmetric_growth_rate)
from .config import ALL_PRESETS, ScenarioConfig, get_neptune_pass_config, get_pre_orcc_config


# --------------------------------------------------------------------------- #
def _run(cfg: ScenarioConfig) -> RunResult:
    return BRTSolver(cfg).run()


def _run_annual(args: Tuple[str, ScenarioConfig]) -> Tuple[str, pd.DataFrame, float]:
    """Run one sweep member; return (key, record, capture over the final year)."""
    key, cfg = args
    df = BRTSolver(cfg).run().df
    last = df[df["time"] > df["time"].iloc[-1] - 1.0]
    return key, df, float(last["f"].mean())


def summary_table(results: Dict[str, RunResult]) -> pd.DataFrame:
    """Comparative summary including conservation diagnostics."""
    rows = []
    for name, r in results.items():
        df = r.df
        t0, t1 = df["time"].iloc[0], df["time"].iloc[-1]
        first = df[df["time"] < t0 + 1]
        last = df[df["time"] > t1 - 1]
        rows.append({
            "scenario": r.config.label,
            "Qc/Qa start": first["f"].mean(),
            "Qc/Qa end": last["f"].mean(),
            "SWR mean": df["SWR"].mean(),
            "Wc start (m)": df["Wc"].iloc[0],
            "Wc end (m)": df["Wc"].iloc[-1],
            "Sc/Sb end": last["slope_ratio"].mean(),
            "eta2-eta1 end (m)": df["dz_sill"].iloc[-1],
            "main-stem d_eta (m)": df["d_eta_b"].iloc[-1],
            "main-stem rate (mm/yr)": df["d_eta_b"].iloc[-1] / (t1 - t0) * 1e3,
            "branch-c d_eta (m)": df["d_eta_c"].iloc[-1],
            "max |Qa-(Qb+Qc)| (m3/s)": r.max_water_err,
            "max |Qsa-(Qsb+Qsc)| (m3/s)": r.max_sed_err,
            "max node head resid": r.max_head_resid,
            "sediment budget closure (rel)": r.budget["sed_closure_rel"],
            "steps": r.n_steps,
            "wall (s)": r.wall_time,
        })
    return pd.DataFrame(rows).set_index("scenario")


def main(argv: List[str] | None = None) -> Dict[str, RunResult]:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--outdir", default="outputs")
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--workers", type=int, default=min(2, os.cpu_count() or 1))
    args = ap.parse_args(argv)
    out = args.outdir
    os.makedirs(out, exist_ok=True)
    T0 = time.time()

    # ---- 1. scenarios -------------------------------------------------------
    print("Running scenarios ...")
    cfgs = {k: f() for k, f in ALL_PRESETS.items()}
    with ProcessPoolExecutor(args.workers) as ex:
        res_list = list(ex.map(_run, cfgs.values()))
    results = dict(zip(cfgs.keys(), res_list))
    for name, r in results.items():
        r.df.to_csv(os.path.join(out, f"run_{name}.csv"), index=False)
        dg.plot_scenario_timeseries(r, out)
        print(f"  {r.config.label:28s} {r.n_steps:6d} steps  {r.wall_time:6.1f} s")
    dg.plot_scenario_comparison(results, out)

    tab = summary_table(results)
    pd.set_option("display.width", 200, "display.max_columns", 30, "display.float_format", "{:.4g}".format)
    print("\n=== Comparative summary ===")
    print(tab.T.to_string())
    tab.to_csv(os.path.join(out, "summary_table.csv"))
    for name, r in results.items():
        assert r.max_water_err < 1e-6 and r.max_sed_err < 1e-6, f"conservation violated in {name}"

    # ---- 2. stability analysis ---------------------------------------------
    print("\nStability analysis (symmetric benchmark, theta_a=0.3, alpha=2, r=0.5) ...")
    bca = analytic_beta_c(0.3, 2.0, 0.5)
    bcn = numerical_beta_c(0.3, 2.0, 0.5)
    print(f"  beta_c analytic = {bca:.5f}, numerical = {bcn:.5f}, rel. diff = {abs(bcn-bca)/bca:.2e}")
    gb = np.linspace(2.0, 20.0, 60)
    growth = pd.DataFrame(dict(beta=gb, **{"lambda": [symmetric_growth_rate(b)[0] for b in gb]}))
    betas = np.linspace(2.0, 20.0, 13 if args.quick else 37)
    diag = bifurcation_diagram(betas, slope_ratios=(1.0, 1.05, 1.2))
    diag.to_csv(os.path.join(out, "bifurcation_diagram.csv"), index=False)
    dg.plot_bifurcation_diagram(diag, growth, bca, bcn, out)

    # ---- 3. sensitivity sweeps ----------------------------------------------
    print("Sensitivity sweeps ...")
    pre = get_pre_orcc_config().copy(n_years=50.0, dt_days=2.0)
    alphas = [1.0, 2.0, 3.0] if args.quick else [1.0, 1.5, 2.0, 2.5, 3.0]
    rs = [0.3, 0.45, 0.6] if args.quick else [0.3, 0.4, 0.5, 0.6]
    jobs = [(f"a{a}_r{r}", pre.copy(alpha=a, r=r)) for a in alphas for r in rs]
    dz_pre = [0.0, 3.0, 6.0, 9.0]
    jobs += [(f"pre_dz{dz}", pre.copy(eta_2_0=pre.eta_1_0 + dz)) for dz in dz_pre]
    nep = get_neptune_pass_config().copy(n_years=6.0 if args.quick else 10.0)
    dz_nep = [6.0, 12.0, 18.0]
    jobs += [(f"nep_dz{dz}", nep.copy(eta_2_0=nep.eta_1_0 + dz)) for dz in dz_nep]
    splay_cases = {"no splay (L_c fixed)": nep.copy(splay=False),
                   "splay, bay depth 0.75 m": nep.copy(bay_depth=0.75),
                   "splay, bay depth 1.5 m (default)": nep.copy(bay_depth=1.5),
                   "splay, bay depth 3.0 m": nep.copy(bay_depth=3.0)}
    jobs += [(f"splay::{k}", v) for k, v in splay_cases.items()]
    with ProcessPoolExecutor(args.workers) as ex:
        sweep = {k: (df, fe) for k, df, fe in ex.map(_run_annual, jobs)}

    grid = pd.DataFrame([dict(alpha=a, r=r, f_end=sweep[f"a{a}_r{r}"][1],
                              swr_mean=float(sweep[f"a{a}_r{r}"][0]["SWR"].mean()))
                         for a in alphas for r in rs])

    def _ann(key, dz):
        df = sweep[key][0]
        g = df.groupby(np.floor(df["time"]).astype(int))
        keep = (g["time"].max() - g["time"].min()) >= 0.5
        a = g["f"].mean()[keep]
        return pd.DataFrame(dict(time=a.index + 0.5, f=a.values, dz0=dz))

    sill_pre = pd.concat([_ann(f"pre_dz{dz}", dz) for dz in dz_pre])
    sill_nep = pd.concat([_ann(f"nep_dz{dz}", dz) for dz in dz_nep])
    grid.to_csv(os.path.join(out, "sensitivity_alpha_r.csv"), index=False)
    dg.plot_sensitivity(grid, sill_pre, sill_nep, out)
    splay_runs = {k: sweep[f"splay::{k}"][0] for k in splay_cases}
    dg.plot_splay_sensitivity(splay_runs, out)
    splay_tab = pd.DataFrame({k: dict(f_end=sweep[f"splay::{k}"][1], Lc_end_km=v["Lc"].iloc[-1] / 1e3)
                              for k, v in splay_runs.items()}).T
    print("\nNeptune splay / accommodation sensitivity (final-year mean capture):")
    print(splay_tab.to_string())
    splay_tab.to_csv(os.path.join(out, "neptune_splay_sensitivity.csv"))
    print(f"\nDone in {time.time() - T0:.0f} s. Figures and tables in '{out}/'.")
    return results


if __name__ == "__main__":
    main()
