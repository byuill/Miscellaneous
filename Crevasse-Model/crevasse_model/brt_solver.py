"""Quasi-2D Bolla Pittaluga-Repetto-Tubino (2003) bifurcation solver.

The node is a BRT control volume: an upstream channel ``a`` splits into a
main stem ``b`` and a diversion/crevasse ``c``. Two upstream interaction
cells of length ``alpha W_a`` and widths ``phi_b W_a``, ``phi_c W_a``
(``phi_i = W_i / (W_b + W_c)``) form the inlets of b and c and carry the
evolving bed elevations ``eta_1`` and ``eta_2``.

State vector
------------
``y = [eta_1, eta_2, W_c, etabar_b, etabar_c, V_splay]``

* ``eta_1, eta_2``       - inlet-cell bed elevations (m)
* ``W_c``                - diversion width (m)
* ``etabar_b, etabar_c`` - reach-averaged branch bed elevations (m); with
  ``reach_dynamics=True`` they set branch conveyance and evolve by a
  reach-scale Exner balance (cell outflow in, reach capacity out), so the
  fast inlet response (weeks) is separated from the slow branch
  incision/aggradation (decades). With ``reach_dynamics=False`` the classic
  reduced BRT model is recovered (conveyance from the inlet cells).
* ``V_splay``            - deposit volume in the receiving basin (m^3)

Per right-hand-side evaluation the solver
1. evaluates the upstream supply (normal flow on slope ``S_a``),
2. solves the node stage / flow split (normal or backwater branches,
   averaged over tidal phases, or gate-controlled),
3. partitions bed-material load with the BRT transverse closure plus the
   Rouse-profile sill correction,
4. asserts water and sediment conservation at the node,
5. returns Exner rates for the cells and branch reaches, the bank-widening
   rate and the splay growth rate.
"""

from __future__ import annotations

import math
import warnings
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from scipy import optimize
from scipy.integrate import solve_ivp

from .config import (KAPPA, RHO_W, SECONDS_PER_DAY, SECONDS_PER_YEAR, ScenarioConfig,
                     get_symmetric_benchmark_config)
from .hydraulics import (Friction, Transport, normal_depth, rouse_number, rouse_sill_factor,
                         settling_velocity, solve_node_backwater, solve_node_normal)

WATER_TOL = 1e-6      #: |Q_a - (Q_b + Q_c)| tolerance (m^3/s)
SEDIMENT_TOL = 1e-6   #: |Q_sa - (Q_sb + Q_sc)| tolerance (m^3/s)


class ConservationError(AssertionError):
    """Raised when a nodal mass balance exceeds tolerance."""


# --------------------------------------------------------------------------- #
# Hydrographs
# --------------------------------------------------------------------------- #
def synthetic_hydrograph(cfg: ScenarioConfig) -> Tuple[np.ndarray, np.ndarray]:
    """Daily synthetic LMR hydrograph (time in decimal years, Q in m^3/s).

    Seasonal cosine with a spring peak, log-normal interannual flood
    amplitude, AR(1) daily noise and clipping to ``[Q_min, Q_max]``.
    ``cfg.flood_years`` overrides individual years' amplitude multipliers.
    """
    if cfg.hydrograph_csv:
        df = pd.read_csv(cfg.hydrograph_csv)
        return df["time_yr"].to_numpy(float), df["Q"].to_numpy(float)
    rng = np.random.default_rng(cfg.seed)
    nd = int(math.ceil(cfg.n_years * 365.25)) + 2
    t = cfg.start_year + np.arange(nd) / 365.25
    years = np.floor(t).astype(int)
    uy = np.unique(years)
    sig = math.sqrt(math.log(1 + cfg.interannual_cv ** 2)) if cfg.interannual_cv > 0 else 0.0
    amp = dict(zip(uy, rng.lognormal(-0.5 * sig ** 2, sig, uy.size) if sig > 0 else np.ones(uy.size)))
    for yr, mult in cfg.flood_years:
        amp[int(yr)] = mult
    A = np.array([amp[y] for y in years]) * cfg.Q_amp
    doy = (t - years) * 365.25
    Q = cfg.Q_mean + A * np.cos(2 * np.pi * (doy - cfg.peak_doy) / 365.25)
    if cfg.noise_sd > 0:
        e = rng.normal(0, cfg.noise_sd * math.sqrt(1 - cfg.noise_rho ** 2), nd)
        ar = np.zeros(nd)
        for i in range(1, nd):
            ar[i] = cfg.noise_rho * ar[i - 1] + e[i]
        Q = Q + ar
    return t, np.clip(Q, cfg.Q_min, cfg.Q_max)


# --------------------------------------------------------------------------- #
# Solver
# --------------------------------------------------------------------------- #
@dataclass
class RunResult:
    """Container for a transient run."""

    config: ScenarioConfig
    df: pd.DataFrame
    max_water_err: float
    max_sed_err: float
    max_head_resid: float
    budget: Dict[str, float]
    n_steps: int
    n_rejected: int
    wall_time: float = 0.0


class BRTSolver:
    """Quasi-2D BRT bifurcation solver with LMR extensions.

    Parameters
    ----------
    cfg : ScenarioConfig
        Scenario parameters (see :mod:`crevasse_model.config`).
    """

    def __init__(self, cfg: ScenarioConfig) -> None:
        self.cfg = cfg
        self.fr = Friction(cfg.manning_n, cfg.dune_washout, cfg.washout_n_ratio,
                           cfg.washout_depth, cfg.washout_width)
        self.tr = Transport(cfg.D50, cfg.transport_law)
        self.ws = settling_velocity(cfg.D50)
        self.one_minus_p = 1.0 - cfg.porosity
        P = max(int(cfg.tide_phases), 1)
        self.tide = cfg.tide_amplitude * np.sin(2 * np.pi * np.arange(P) / P) if P > 1 else np.zeros(1)
        self._up_cache: Dict[float, dict] = {}
        self._zeta_prev: List[Optional[float]] = [None] * self.tide.size
        self._f_prev: Optional[np.ndarray] = None
        self.max_water_err = 0.0
        self.max_sed_err = 0.0
        self.max_head_resid = 0.0
        self.t_hyd, self.Q_hyd = synthetic_hydrograph(cfg)

    # ------------------------------------------------------------------ #
    def Q_at(self, t: float) -> float:
        """Upstream discharge at time ``t`` (decimal years)."""
        return float(np.interp(t, self.t_hyd, self.Q_hyd))

    def upstream(self, Qa: float) -> dict:
        """Upstream supply-reach state at normal flow (cached on Q_a)."""
        key = round(Qa, 6)
        st = self._up_cache.get(key)
        if st is None:
            cfg = self.cfg
            h = normal_depth(Qa, cfg.W_a, cfg.S_a, self.fr)
            st = self.tr.capacity(Qa, cfg.W_a, h, self.fr, cfg.S_a)
            st["h"] = h
            if len(self._up_cache) > 50000:
                self._up_cache.clear()
            self._up_cache[key] = st
        return st

    def bay_K(self, V_splay: float) -> float:
        """Receiving-bay friction coefficient ``K`` in ``dH_bay = K Q_c^2``.

        Uniform flow across a bay strip of width ``bay_width``, depth
        ``bay_depth`` and length ``bay_length``:
        ``dH = L (n Q / (W h^(5/3)))^2``.
        """
        c = self.cfg
        if not c.bay_friction:
            return 0.0
        return c.bay_length * (c.bay_n / (c.bay_width * c.bay_depth ** (5.0 / 3.0))) ** 2

    def branch_c_length(self, V_splay: float) -> float:
        """Effective branch c length including splay progradation.

        Deposit volume spreads as a semicircular lobe of thickness equal to
        the bay accommodation depth; the lobe radius is added to ``L_c``.
        """
        cfg = self.cfg
        if not cfg.splay or V_splay <= 0:
            return cfg.L_c0
        area = V_splay / max(cfg.bay_depth, 1e-3)
        return cfg.L_c0 + cfg.splay_efficiency * math.sqrt(2.0 * area / math.pi)

    # ------------------------------------------------------------------ #
    def rhs(self, t: float, y: np.ndarray, Qa: Optional[float] = None,
            check: bool = True) -> Tuple[np.ndarray, dict]:
        """Time derivatives of the state (per year) and nodal diagnostics.

        Parameters
        ----------
        t : float
            Time (decimal years).
        y : ndarray
            State ``[eta_1, eta_2, W_c, etabar_b, etabar_c, V_splay]``.
        Qa : float, optional
            Override the hydrograph discharge (steady analyses).
        check : bool
            Enforce nodal conservation assertions.
        """
        cfg = self.cfg
        eta1, eta2, Wc, ebb, ebc, Vs = (float(v) for v in y)
        Wc = max(Wc, 1.0)
        Qa = self.Q_at(t) if Qa is None else Qa
        up = self.upstream(Qa)
        Qsa, theta_a, ustar_a, fs_a = up["Qs"], up["theta"], up["ustar"], up["fs"]
        Lc = self.branch_c_length(Vs)
        dt_yr = t - cfg.start_year
        zbL = cfg.zeta_bL + cfg.rslr_rate * dt_yr + self.tide
        zcL = cfg.zeta_cL + cfg.rslr_rate * dt_yr + self.tide
        gate = cfg.f_target if cfg.gate_control else None
        P = self.tide.size
        reach = cfg.reach_dynamics
        conv_b, conv_c = (ebb, ebc) if reach else (eta1, eta2)
        Wcr = cfg.W_c_reach if (cfg.W_c_reach and reach) else Wc   # branch c reach width

        # ---- node hydraulics (per tidal phase) ------------------------
        if cfg.hydraulic_mode == "backwater":
            sb, sc = 0.5 * cfg.bed_slope_b * cfg.L_b, 0.5 * cfg.bed_slope_c * Lc
            sol = solve_node_backwater(np.full(P, Qa), cfg.W_b, Wcr, conv_b + sb, conv_c + sc,
                                       conv_b - sb, conv_c - sc, zbL, zcL, cfg.L_b, Lc, self.fr,
                                       cfg.n_gvf, cfg.h_min, self._f_prev, gate,
                                       bay_K=self.bay_K(Vs))
            self._f_prev = sol["f"].copy()
            phases = [{k: (float(v[i]) if isinstance(v, np.ndarray) else v) for k, v in sol.items()}
                      for i in range(P)]
        else:
            phases = []
            for i in range(P):
                s = solve_node_normal(Qa, cfg.W_b, Wcr, conv_b, conv_c, float(zbL[i]), float(zcL[i]),
                                      cfg.L_b, Lc, self.fr, cfg.h_min, self._zeta_prev[i], gate,
                                      mean_stage=reach)
                self._zeta_prev[i] = s["zeta"]
                phases.append(s)

        # ---- sediment partition per phase -----------------------------
        phi_b = cfg.W_b / (cfg.W_b + Wc)
        phi_c = 1.0 - phi_b
        grav = 2.0 * cfg.alpha * cfg.r / math.sqrt(max(theta_a, 1e-6)) * (eta1 - eta2) / cfg.W_a
        P_rouse = rouse_number(ustar_a, self.ws)
        keys = ("Qb", "Qc", "Qsb_in", "Qsc_in", "Qsb_cell", "Qsc_cell", "Qsb_reach", "Qsc_reach",
                "zeta", "Sb", "Sc", "tau_c", "F_sill", "hb_cell", "hc_cell", "hbar_b", "hbar_c",
                "theta_c", "resid", "zeta_c0")
        acc = {k: 0.0 for k in keys}
        for s in phases:
            Qb, Qc = s["Qb"], s["Qc"]
            water_err = abs(Qa - (Qb + Qc))
            Qy = Qb - phi_b * Qa
            Qsy = Qsa * (Qy / Qa - grav)
            Qsc_cl = min(max(phi_c * Qsa - Qsy, 0.0), Qsa)
            hb_cell = max(s["zeta"] - eta1, cfg.h_min)
            hc_cell = max(s["zeta"] - eta2, cfg.h_min)
            dz = eta2 - eta1
            F = rouse_sill_factor(dz, hb_cell, P_rouse, cfg.rouse_ref_frac) \
                if (cfg.rouse_sill and dz > 0.0) else 1.0
            Qsc_in = Qsc_cl * ((1.0 - fs_a) + fs_a * F)
            Qsb_in = Qsa - Qsc_in
            sed_err = abs(Qsa - (Qsb_in + Qsc_in))
            self.max_water_err = max(self.max_water_err, water_err)
            self.max_sed_err = max(self.max_sed_err, sed_err)
            self.max_head_resid = max(self.max_head_resid, abs(float(s["resid"])))
            if check and (water_err > WATER_TOL or sed_err > SEDIMENT_TOL):
                raise ConservationError(f"t={t:.4f}: water err {water_err:.3e}, sediment err {sed_err:.3e}")
            cb = self.tr.capacity(Qb, cfg.W_b, hb_cell, self.fr, s["Sfb"])
            cc = self.tr.capacity(Qc, Wc, hc_cell, self.fr, s["Sfc"])
            if reach:
                rb = self.tr.capacity(Qb, cfg.W_b, s["hbar_b"], self.fr, s["Sfb"])
                rc = self.tr.capacity(Qc, Wcr, s["hbar_c"], self.fr, s["Sfc"])
            else:
                rb, rc = cb, cc
            vals = dict(Qb=Qb, Qc=Qc, Qsb_in=Qsb_in, Qsc_in=Qsc_in, Qsb_cell=cb["Qs"], Qsc_cell=cc["Qs"],
                        Qsb_reach=rb["Qs"], Qsc_reach=rc["Qs"], zeta=s["zeta"], Sb=s["Sb"], Sc=s["Sc"],
                        tau_c=rc["tau"], F_sill=F, hb_cell=hb_cell, hc_cell=hc_cell,
                        hbar_b=s["hbar_b"], hbar_c=s["hbar_c"], theta_c=rc["theta"],
                        resid=abs(float(s["resid"])), zeta_c0=s["zeta_c0"])
            for k in keys:
                acc[k] += vals[k] / P

        # flux leaving the c inlet cell: capacity (alluvial) or pass-through (concrete sill)
        Qsc_cellout = acc["Qsc_in"] if cfg.fixed_sill else acc["Qsc_cell"]
        Qsb_cellout = acc["Qsb_cell"]
        Qsb_export = acc["Qsb_reach"] if reach else Qsb_cellout
        Qsc_export = acc["Qsc_reach"] if reach else Qsc_cellout

        # ---- Exner: inlet cells ---------------------------------------
        A1 = cfg.alpha * cfg.W_a * phi_b * cfg.W_a
        A2 = cfg.alpha * cfg.W_a * phi_c * cfg.W_a
        d1 = (acc["Qsb_in"] - Qsb_cellout) / (self.one_minus_p * A1)
        d2 = 0.0 if cfg.fixed_sill else (acc["Qsc_in"] - Qsc_cellout) / (self.one_minus_p * A2)

        # ---- Exner: branch reaches ------------------------------------
        if reach:
            Ab, Ac = cfg.W_b * cfg.L_b, Wcr * Lc
            db = (Qsb_cellout - Qsb_export) / (self.one_minus_p * Ab)
            dc = (Qsc_cellout - Qsc_export) / (self.one_minus_p * Ac)
        else:
            Ab = Ac = 0.0
            db = dc = 0.0

        # ---- bank widening --------------------------------------------
        dW = 0.0
        W_eq = cfg.a_w * math.sqrt(max(acc["Qc"], 0.0))
        if cfg.bank_widening and not cfg.fixed_sill:
            tau_bank = cfg.bank_shear_frac * acc["tau_c"]
            excess = max(tau_bank / cfg.tau_crit_bank - 1.0, 0.0)
            if Wc < W_eq:
                dW = cfg.k_w * excess * (1.0 - Wc / W_eq)
            else:
                dW = -cfg.k_n * min(Wc / max(W_eq, 1.0) - 1.0, 1.0)
            if Wc >= cfg.W_c_max and dW > 0:
                dW = 0.0

        # ---- splay deposit --------------------------------------------
        dV = Qsc_export * (1.0 + cfg.splay_fines_ratio) / self.one_minus_p

        dy = np.array([d1, d2, dW, db, dc, dV]) * SECONDS_PER_YEAR  # per year
        f = acc["Qc"] / Qa
        sfrac = acc["Qsc_in"] / Qsa if Qsa > 0 else 0.0
        storage = self.one_minus_p * (A1 * d1 + A2 * d2 + Ab * db + Ac * dc)
        diag = dict(Qa=Qa, Qb=acc["Qb"], Qc=acc["Qc"], f=f, Qsa=Qsa,
                    Qsb_in=acc["Qsb_in"], Qsc_in=acc["Qsc_in"],
                    Qsb_cellout=Qsb_cellout, Qsc_cellout=Qsc_cellout,
                    Qsb_export=Qsb_export, Qsc_export=Qsc_export,
                    SWR=sfrac / f if f > 1e-9 else np.nan,
                    zeta=acc["zeta"], Sb=acc["Sb"], Sc=acc["Sc"],
                    slope_ratio=acc["Sc"] / acc["Sb"] if acc["Sb"] > 0 else np.nan,
                    theta_a=theta_a, theta_c=acc["theta_c"], tau_c=acc["tau_c"],
                    F_sill=acc["F_sill"], fs=fs_a, hb_cell=acc["hb_cell"], hc_cell=acc["hc_cell"],
                    hbar_b=acc["hbar_b"], hbar_c=acc["hbar_c"], Lc=Lc, W_eq=W_eq,
                    head_resid=acc["resid"], storage_rate=storage,
                    gate_head=acc["zeta"] - acc["zeta_c0"],
                    deta_b_rate=db * SECONDS_PER_YEAR)
        return dy, diag

    # ------------------------------------------------------------------ #
    def initial_state(self) -> np.ndarray:
        """Initial state vector from the configuration."""
        c = self.cfg
        return np.array([c.eta_1_0, c.eta_2_0, c.W_c0, c.eta_b_reach0, c.eta_c_reach0, 0.0], dtype=float)

    def run(self, t_end: Optional[float] = None, y0: Optional[np.ndarray] = None,
            verbose: bool = False) -> RunResult:
        """Unsteady Exner integration over the hydrograph.

        ``integrator='heun'``: adaptive Heun (RK2) with an embedded Euler
        error estimate, a morphodynamic CFL limit (``max_deta`` per step) and
        a width-change limit. ``integrator='rk4'``: fixed-step classical RK4
        with the same CFL check (step halved on violation).
        """
        import time as _time
        cfg = self.cfg
        wall0 = _time.time()
        t = cfg.start_year
        t_end = cfg.start_year + cfg.n_years if t_end is None else t_end
        y = self.initial_state() if y0 is None else np.array(y0, float)
        dt_max = cfg.dt_days / 365.25
        dt = dt_max
        rows: List[dict] = []
        budget = dict(sed_in=0.0, sed_out_b=0.0, sed_out_c=0.0, storage=0.0,
                      water_in=0.0, water_out=0.0, reach_in=0.0, reach_out=0.0, reach_storage=0.0)
        n_acc = n_rej = 0
        k1, d1 = self.rhs(t, y)

        def record(tt, yy, dd):
            row = dict(time=tt, eta1=yy[0], eta2=yy[1], Wc=yy[2], etabar_b=yy[3], etabar_c=yy[4],
                       d_eta_b=yy[3] - cfg.eta_b_reach0, d_eta_c=yy[4] - cfg.eta_c_reach0,
                       V_splay=yy[5], dz_sill=yy[1] - yy[0])
            row.update(dd)
            rows.append(row)

        record(t, y, d1)
        while t < t_end - 1e-12:
            dt = min(dt, t_end - t)
            if cfg.integrator == "rk4":
                k2, d2 = self.rhs(t + dt / 2, y + dt / 2 * k1)
                k3, d3 = self.rhs(t + dt / 2, y + dt / 2 * k2)
                k4, d4 = self.rhs(t + dt, y + dt * k3)
                incr = dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
                stages = [(d1, 1 / 6), (d2, 1 / 3), (d3, 1 / 3), (d4, 1 / 6)]
                err = 0.0
            else:
                k2, d2 = self.rhs(t + dt, y + dt * k1)
                incr = 0.5 * dt * (k1 + k2)
                stages = [(d1, 0.5), (d2, 0.5)]
                err = float(np.max(np.abs(0.5 * dt * (k2[:2] - k1[:2]))))
            deta = float(np.max(np.abs(incr[:2])))
            dWf = abs(incr[2]) / max(y[2], 1.0)
            if (deta > cfg.max_deta or dWf > cfg.max_dW_frac or err > 0.25 * cfg.max_deta) and dt > 1e-7:
                dt *= 0.5
                n_rej += 1
                continue
            # accumulate budgets with the same stage weights as the update
            dts = dt * SECONDS_PER_YEAR
            for dd, w in stages:
                budget["sed_in"] += w * dts * dd["Qsa"]
                budget["sed_out_b"] += w * dts * dd["Qsb_export"]
                budget["sed_out_c"] += w * dts * dd["Qsc_export"]
                budget["storage"] += w * dts * dd["storage_rate"]
                budget["water_in"] += w * dts * dd["Qa"]
                budget["water_out"] += w * dts * (dd["Qb"] + dd["Qc"])
                budget["reach_in"] += w * dts * dd["Qsb_cellout"]
                budget["reach_out"] += w * dts * dd["Qsb_export"]
            budget["reach_storage"] += self.one_minus_p * cfg.W_b * cfg.L_b * incr[3]
            y = y + incr
            y[2] = min(max(y[2], 1.0), cfg.W_c_max)
            t += dt
            n_acc += 1
            k1, d1 = self.rhs(t, y)
            if n_acc % cfg.output_every == 0 or t >= t_end - 1e-12:
                record(t, y, d1)
            if verbose and n_acc % 2000 == 0:
                print(f"  {cfg.name}: t={t:.2f}  f={d1['f']:.3f}  Wc={y[2]:.0f}  dt={dt*365.25:.2f} d")
            dt = min(dt * 1.5, dt_max)
        df = pd.DataFrame(rows)
        df["deta_b_rate_mm_yr"] = df["deta_b_rate"] * 1e3
        sed_closure = budget["sed_in"] - budget["sed_out_b"] - budget["sed_out_c"] - budget["storage"]
        budget["sed_closure_rel"] = abs(sed_closure) / max(budget["sed_in"], 1e-12)
        budget["water_closure_rel"] = abs(budget["water_in"] - budget["water_out"]) / max(budget["water_in"], 1e-12)
        reach_cl = budget["reach_in"] - budget["reach_out"] - budget["reach_storage"]
        budget["reach_closure_rel"] = abs(reach_cl) / max(budget["reach_in"], 1e-12)
        return RunResult(cfg, df, self.max_water_err, self.max_sed_err, self.max_head_resid,
                         budget, n_acc, n_rej, _time.time() - wall0)

    # ------------------------------------------------------------------ #
    # Steady equilibrium / stability analysis
    # ------------------------------------------------------------------ #
    def bed_rates(self, eta: Sequence[float], Qa: Optional[float] = None) -> np.ndarray:
        """``[d eta_1/dt, d eta_2/dt]`` (m/yr) at fixed width and discharge."""
        Qa = self.cfg.Q_mean if Qa is None else Qa
        c = self.cfg
        y = np.array([eta[0], eta[1], c.W_c0, c.eta_b_reach0, c.eta_c_reach0, 0.0])
        return self.rhs(c.start_year, y, Qa=Qa)[0][:2]

    def jacobian(self, eta: Sequence[float], Qa: Optional[float] = None, h: float = 1e-3) -> np.ndarray:
        """Central finite-difference Jacobian of :meth:`bed_rates` (1/yr)."""
        J = np.zeros((2, 2))
        for j in range(2):
            ep = np.array(eta, float); em = np.array(eta, float)
            ep[j] += h; em[j] -= h
            J[:, j] = (self.bed_rates(ep, Qa) - self.bed_rates(em, Qa)) / (2 * h)
        return J

    def fixed_point(self, guess: Sequence[float], Qa: Optional[float] = None) -> Optional[np.ndarray]:
        """Solve ``bed_rates = 0`` with :func:`scipy.optimize.root` (hybr)."""
        scale = 1.0 / max(np.max(np.abs(self.bed_rates(guess, Qa))), 1e-12)
        sol = optimize.root(lambda x: self.bed_rates(x, Qa) * scale, np.asarray(guess, float),
                            method="hybr", options=dict(xtol=1e-11))
        if not sol.success or np.max(np.abs(self.bed_rates(sol.x, Qa))) > 1e-6:
            return None
        return sol.x

    def attractor(self, eta0: Sequence[float], Qa: Optional[float] = None,
                  t_span_yr: float = 2000.0) -> np.ndarray:
        """Integrate the steady-discharge bed ODE to its attractor (LSODA)."""
        sol = solve_ivp(lambda t, x: self.bed_rates(x, Qa), (0.0, t_span_yr), np.asarray(eta0, float),
                        method="LSODA", rtol=1e-8, atol=1e-8)
        return sol.y[:, -1]

    def split_at(self, eta: Sequence[float], Qa: Optional[float] = None) -> float:
        """Diversion fraction ``Q_c/Q_a`` for given inlet beds."""
        Qa = self.cfg.Q_mean if Qa is None else Qa
        c = self.cfg
        y = np.array([eta[0], eta[1], c.W_c0, c.eta_b_reach0, c.eta_c_reach0, 0.0])
        return self.rhs(c.start_year, y, Qa=Qa)[1]["f"]


# --------------------------------------------------------------------------- #
# Stability sweeps
# --------------------------------------------------------------------------- #
def analytic_beta_c(theta_a: float, alpha: float, r: float) -> float:
    """Linear BRT threshold for EH + Manning normal-flow branches.

    Antisymmetric perturbation growth rate is proportional to
    ``(7/12)/h - 4 alpha r / (sqrt(theta) W)``, giving
    ``beta_c = W/(2h) = 24 alpha r / (7 sqrt(theta_a))``.
    """
    return 24.0 * alpha * r / (7.0 * math.sqrt(theta_a))


def symmetric_growth_rate(beta: float, theta_a: float = 0.3, alpha: float = 2.0, r: float = 0.5) -> Tuple[float, float]:
    """Largest Jacobian eigenvalue (1/yr) and h_a at the symmetric equilibrium."""
    cfg = get_symmetric_benchmark_config(beta, theta_a, 1.0, alpha, r)
    s = BRTSolver(cfg)
    eta = [cfg.eta_1_0, cfg.eta_2_0]
    J = s.jacobian(eta, cfg.Q_mean)
    return float(np.max(np.linalg.eigvals(J).real)), cfg.W_a / (2 * cfg.W_a / (2 * beta))


def numerical_beta_c(theta_a: float = 0.3, alpha: float = 2.0, r: float = 0.5,
                     lo: float = 1.0, hi: float = 40.0) -> float:
    """Aspect ratio at which the symmetric state loses stability (numerical)."""
    return optimize.brentq(lambda b: symmetric_growth_rate(b, theta_a, alpha, r)[0], lo, hi, xtol=1e-6)


def bifurcation_diagram(betas: Sequence[float], slope_ratios: Sequence[float] = (1.0, 1.1, 1.3),
                        theta_a: float = 0.3, alpha: float = 2.0, r: float = 0.5) -> pd.DataFrame:
    """Equilibrium ``Q_c/Q_a`` versus ``beta_a`` for several slope ratios.

    For each (beta, S_c/S_b) the routine finds (i) the central fixed point
    by Newton-type root finding from the symmetric guess, classified by its
    Jacobian eigenvalues, and (ii) the stable attractors reached from
    perturbed initial beds (+/- 0.5 % and +/- 30 % of depth, so both basins
    of attraction of an imperfect bifurcation are sampled), including
    branch closure.
    """
    rows = []
    for sr in slope_ratios:
        for b in betas:
            cfg = get_symmetric_benchmark_config(b, theta_a, sr, alpha, r)
            s = BRTSolver(cfg)
            h = cfg.W_a / (2 * b)
            e0 = np.array([cfg.eta_1_0, cfg.eta_2_0])
            fp = s.fixed_point(e0)
            if fp is not None and abs(fp[0] - fp[1]) < 0.9 * h:
                lam = float(np.max(np.linalg.eigvals(s.jacobian(fp)).real))
                rows.append(dict(beta=b, slope_ratio=sr, kind="central", f=s.split_at(fp),
                                 stable=lam < 0, eig=lam))
            for sgn, amp in ((+1, 0.005), (-1, 0.005), (+1, 0.3), (-1, 0.3)):
                d = amp * h * sgn
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    att = s.attractor(e0 + np.array([d, -d]))
                rows.append(dict(beta=b, slope_ratio=sr, kind="attractor", f=s.split_at(att),
                                 stable=True, eig=np.nan))
    return pd.DataFrame(rows)
