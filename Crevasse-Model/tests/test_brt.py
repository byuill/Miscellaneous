"""Verification tests for the quasi-2D BRT bifurcation model.

(a) symmetric Y-bifurcation reproduces the BRT pitchfork at beta_a = beta_c
(b) Present ORCC holds an exact 30/70 split with zero intake scour
(c) Neptune Pass responds to splay lengthening vs bay accommodation space
plus hydraulics unit checks and strict nodal conservation.
"""

from __future__ import annotations

import math

import numpy as np
import pytest

from crevasse_model.brt_solver import (BRTSolver, ConservationError, analytic_beta_c,
                                       numerical_beta_c, symmetric_growth_rate)
from crevasse_model.config import (get_neptune_pass_config, get_pre_orcc_config,
                                   get_present_orcc_config, get_symmetric_benchmark_config)
from crevasse_model.hydraulics import (Friction, Transport, normal_depth, normal_discharge,
                                       rouse_sill_factor)


# --------------------------------------------------------------------------- #
# (a) BRT pitchfork
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("theta,alpha,r", [(0.3, 2.0, 0.5), (0.6, 1.0, 0.6), (0.15, 3.0, 0.3)])
def test_pitchfork_threshold_matches_analytic(theta, alpha, r):
    """Symmetric state loses stability exactly at beta_c = 24 alpha r / (7 sqrt(theta))."""
    bca = analytic_beta_c(theta, alpha, r)
    bcn = numerical_beta_c(theta, alpha, r, lo=0.3 * bca, hi=3.0 * bca)
    assert abs(bcn - bca) / bca < 1e-4


def test_pitchfork_stability_exchange():
    """Below beta_c the balanced split is stable; above it an asymmetric attractor appears."""
    bca = analytic_beta_c(0.3, 2.0, 0.5)
    lam_lo, _ = symmetric_growth_rate(0.8 * bca)
    lam_hi, _ = symmetric_growth_rate(1.5 * bca)
    assert lam_lo < 0.0 < lam_hi

    for beta, expect_sym in ((0.8 * bca, True), (1.5 * bca, False)):
        cfg = get_symmetric_benchmark_config(beta)
        s = BRTSolver(cfg)
        h = cfg.W_a / (2 * beta)
        e = s.attractor([cfg.eta_1_0 + 0.01 * h, cfg.eta_2_0 - 0.01 * h])
        f = s.split_at(e)
        if expect_sym:
            assert abs(f - 0.5) < 1e-3
        else:
            assert abs(f - 0.5) > 0.05


def test_symmetric_fixed_point_is_balanced():
    cfg = get_symmetric_benchmark_config(5.0)
    s = BRTSolver(cfg)
    fp = s.fixed_point([cfg.eta_1_0 + 0.01, cfg.eta_2_0 - 0.01])
    assert fp is not None
    assert abs(s.split_at(fp) - 0.5) < 1e-8


# --------------------------------------------------------------------------- #
# (b) Present ORCC
# --------------------------------------------------------------------------- #
def test_orcc_exact_split_and_no_intake_scour():
    cfg = get_present_orcc_config().copy(n_years=5.0)
    res = BRTSolver(cfg).run()
    df = res.df
    assert np.max(np.abs(df["f"] - 0.30)) < 1e-12
    assert np.max(np.abs(df["Qc"] / df["Qa"] - 0.30)) < 1e-12
    assert np.all(df["eta2"] == cfg.eta_2_0)          # concrete sill: zero intake scour
    assert np.all(df["Wc"] == cfg.W_c0)                # no bank widening
    assert res.max_water_err < 1e-6 and res.max_sed_err < 1e-6
    # SWR and main-stem response are still computed
    assert df["SWR"].notna().all() and (df["SWR"] > 0).all()
    assert np.isfinite(df["d_eta_b"]).all()


# --------------------------------------------------------------------------- #
# (c) Neptune Pass splay vs accommodation
# --------------------------------------------------------------------------- #
def _neptune_fast(**kw):
    """Neptune preset, shortened and with a single tidal phase for test speed."""
    base = get_neptune_pass_config().copy(n_years=6.0, tide_phases=1, n_gvf=8)
    res = BRTSolver(base.copy(**kw)).run()
    assert res.max_water_err < 1e-6 and res.max_sed_err < 1e-6
    d = res.df
    return res, d[d["time"] > d["time"].iloc[-1] - 1.0]["f"].mean()


def test_neptune_splay_lengthening_reduces_capture():
    """Splay progradation lengthens L_c and lowers capture relative to a fixed L_c."""
    r_off, f_off = _neptune_fast(splay=False)
    r_on, f_on = _neptune_fast(splay=True)
    assert r_off.df["Lc"].iloc[-1] == pytest.approx(6000.0)
    assert r_on.df["Lc"].iloc[-1] > 1.3 * 6000.0
    assert f_on < f_off
    assert (f_off - f_on) / f_off > 0.04


def test_neptune_accommodation_space_sensitivity():
    """Shallower receiving bay (less accommodation) -> less capture, strongly."""
    _, f_shallow = _neptune_fast(splay=True, bay_depth=1.0)
    _, f_mid = _neptune_fast(splay=True, bay_depth=1.5)
    _, f_deep = _neptune_fast(splay=True, bay_depth=2.5)
    assert f_shallow < f_mid < f_deep
    assert (f_deep - f_shallow) / f_mid > 0.5


# --------------------------------------------------------------------------- #
# Conservation & hydraulics
# --------------------------------------------------------------------------- #
def test_pre_orcc_conservation_and_budget():
    res = BRTSolver(get_pre_orcc_config().copy(n_years=3.0)).run()
    assert res.max_water_err < 1e-6
    assert res.max_sed_err < 1e-6
    assert res.max_head_resid < 1e-8
    assert res.budget["sed_closure_rel"] < 1e-10
    assert res.budget["water_closure_rel"] < 1e-12


def test_conservation_assertion_fires():
    s = BRTSolver(get_pre_orcc_config())
    import crevasse_model.brt_solver as bs
    old = bs.WATER_TOL
    try:
        bs.WATER_TOL = -1.0  # impossible tolerance -> must raise
        with pytest.raises(ConservationError):
            s.rhs(1900.0, s.initial_state())
    finally:
        bs.WATER_TOL = old


def test_normal_depth_inverts_discharge():
    fr = Friction(0.025, washout=True)
    for Q in (5e3, 2e4, 4e4):
        h = normal_depth(Q, 1000.0, 2e-5, fr)
        assert normal_discharge(1000.0, h, 2e-5, fr) == pytest.approx(Q, rel=1e-9)


def test_rouse_sill_factor_bounds_and_monotonic():
    vals = [rouse_sill_factor(dz, 20.0, 1.0) for dz in (0.0, 2.0, 5.0, 10.0, 15.0, 19.9)]
    assert vals[0] == 1.0
    assert all(0.0 <= v <= 1.0 for v in vals)
    assert all(a >= b for a, b in zip(vals, vals[1:]))
    # finer (more suspended) load passes a sill more easily
    assert rouse_sill_factor(8.0, 20.0, 0.3) > rouse_sill_factor(8.0, 20.0, 1.5)


def test_transport_laws_positive_and_increasing():
    fr = Friction(0.025)
    for law in ("engelund_hansen", "wright_parker"):
        tr = Transport(0.3e-3, law)
        q1 = tr.capacity(15000.0, 1000.0, 15.0, fr, 2e-5)["Qs"]
        q2 = tr.capacity(30000.0, 1000.0, 15.0, fr, 2e-5)["Qs"]
        assert 0.0 < q1 < q2
