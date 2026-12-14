"""Hydraulic resistance, sediment transport and nodal hydraulics.

Contents
--------
* Manning resistance with optional stage-dependent dune washout.
* Uniform-flow (normal) depth and discharge.
* Engelund-Hansen (1967) total bed-material load, Wong-Parker (2006)
  bedload (used to split EH load into bed/suspended fractions), and a
  compact Wright-Parker (2004) total load (skin-friction Shields stress,
  Ashida-Michiue bedload, WP04 entrainment + Rouse-integrated suspended
  load; density-stratification correction omitted).
* Ferguson-Church (2004) settling velocity.
* Rouse-profile intake-sill partitioning factor.
* Steady gradually-varied-flow (GVF / backwater) integrator, vectorised
  over tidal phases.
* Nodal water-surface solvers for normal-flow and backwater branches.

All functions accept NumPy arrays or Python floats unless noted.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Callable, Tuple

import numpy as np
from scipy import optimize

from .config import G, KAPPA, NU, R_SUB, RHO_W

ArrayLike = np.ndarray | float


# --------------------------------------------------------------------------- #
# Resistance
# --------------------------------------------------------------------------- #
@dataclass(frozen=True)
class Friction:
    """Manning resistance with optional stage-dependent dune washout.

    ``n(h) = n0 * [1 - (1 - ratio) * s(h)]`` with
    ``s(h) = 1 / (1 + exp(-(h - h_wo) / dh_wo))`` so n drops from n0 toward
    ``ratio * n0`` as rising stage washes out dunes.
    """

    n0: float = 0.025
    washout: bool = False
    ratio: float = 0.8
    h_wo: float = 22.0
    dh_wo: float = 3.0

    def n(self, h: ArrayLike) -> ArrayLike:
        """Manning n at depth ``h``."""
        if not self.washout:
            return self.n0 + 0.0 * np.asarray(h, dtype=float) if isinstance(h, np.ndarray) else self.n0
        s = 1.0 / (1.0 + np.exp(-(np.asarray(h, dtype=float) - self.h_wo) / self.dh_wo))
        out = self.n0 * (1.0 - (1.0 - self.ratio) * s)
        return out if isinstance(h, np.ndarray) else float(out)

    def cf(self, h: ArrayLike) -> ArrayLike:
        """Dimensionless friction coefficient ``C_f = g n^2 / h^(1/3)``."""
        n = self.n(h)
        return G * n * n / np.cbrt(h)


def normal_discharge(W: ArrayLike, h: ArrayLike, S: ArrayLike, fr: Friction) -> ArrayLike:
    """Uniform-flow discharge ``Q = W h^(5/3) S^(1/2) / n(h)``."""
    return W * h ** (5.0 / 3.0) * np.sqrt(np.maximum(S, 0.0)) / fr.n(h)


def normal_depth(Q: float, W: float, S: float, fr: Friction) -> float:
    """Normal depth for discharge ``Q`` (Brent root of :func:`normal_discharge`)."""
    if Q <= 0.0:
        return 0.0
    h0 = (Q * fr.n0 / (W * math.sqrt(S))) ** 0.6
    if not fr.washout:
        return h0
    f = lambda h: normal_discharge(W, h, S, fr) - Q
    return optimize.brentq(f, 0.2 * h0, 5.0 * h0, xtol=1e-10)


# --------------------------------------------------------------------------- #
# Sediment properties and transport
# --------------------------------------------------------------------------- #
def settling_velocity(D: float, R: float = R_SUB, nu: float = NU) -> float:
    """Ferguson & Church (2004) settling velocity (m/s), natural sand."""
    C1, C2 = 18.0, 1.0
    return R * G * D * D / (C1 * nu + math.sqrt(0.75 * C2 * R * G * D ** 3))


def shields(U: ArrayLike, cf: ArrayLike, D: float, R: float = R_SUB) -> ArrayLike:
    """Shields number ``theta = C_f U^2 / (R g D)``."""
    return cf * U * U / (R * G * D)


def engelund_hansen(theta: ArrayLike, cf: ArrayLike, D: float, R: float = R_SUB) -> ArrayLike:
    """Engelund-Hansen total bed-material load per unit width (m^2/s).

    ``q* = 0.05 / C_f * theta^(5/2)``, ``q = q* sqrt(R g D) D``.
    """
    return 0.05 / cf * np.power(np.maximum(theta, 0.0), 2.5) * math.sqrt(R * G * D) * D


def wong_parker_bedload(theta: ArrayLike, D: float, R: float = R_SUB) -> ArrayLike:
    """Wong & Parker (2006) corrected MPM bedload per unit width (m^2/s)."""
    ex = np.maximum(np.asarray(theta, dtype=float) - 0.0495, 0.0)
    return 3.97 * ex ** 1.5 * math.sqrt(R * G * D) * D


# Rouse integration grid (fixed, log-clustered toward the bed)
_ZETA_GRID = np.concatenate([np.geomspace(1e-3, 0.2, 60), np.linspace(0.2, 0.999, 60)[1:]])


def _rouse_weights(P: float, a_frac: float, zgrid: np.ndarray = _ZETA_GRID) -> Tuple[np.ndarray, np.ndarray]:
    """Return (z/h, c/c_a * u/U) on the integration grid for Rouse number P."""
    z = zgrid[zgrid >= a_frac]
    c = np.power(((1.0 - z) / z) * (a_frac / (1.0 - a_frac)), P)
    u = np.log(z / 1e-3) / math.log(1.0 / 1e-3)  # log profile, z0/h = 1e-3, normalised
    u = np.maximum(u, 0.0)
    return z, c * u


def rouse_number(ustar: float, ws: float) -> float:
    """Rouse number ``P = w_s / (kappa u*)``."""
    return ws / (KAPPA * max(ustar, 1e-9))


def rouse_sill_factor(dz_sill: float, h: float, P: float, a_frac: float = 0.05) -> float:
    """Ratio of suspended-sediment to water flux fraction drawn above a sill.

    The intake draws water from elevations ``z > dz_sill`` above the
    main-channel thalweg. With a Rouse concentration profile and a log
    velocity profile the factor is

    ``F = [int_{dz}^{h} c u dz / int_a^h c u dz] / [int_{dz}^{h} u dz / int_0^h u dz]``

    so ``F = 1`` for an un-perched intake and ``F -> 0`` as the sill rises
    toward the surface or the load becomes bed-hugging (large P).
    """
    if h <= 0.0:
        return 0.0
    zs = dz_sill / h
    if zs <= a_frac:
        return 1.0
    if zs >= 0.999:
        return 0.0
    z, cu = _rouse_weights(P, a_frac)
    zz = _ZETA_GRID
    u_all = np.maximum(np.log(zz / 1e-3) / math.log(1.0 / 1e-3), 0.0)
    num_s = np.trapezoid(np.where(z >= zs, cu, 0.0), z)
    den_s = np.trapezoid(cu, z)
    num_w = np.trapezoid(np.where(zz >= zs, u_all, 0.0), zz)
    den_w = np.trapezoid(u_all, zz)
    if den_s <= 0 or num_w <= 0:
        return 0.0
    return float(np.clip((num_s / den_s) / (num_w / den_w), 0.0, 1.0))


def rouse_depth_integral(P: float, a_frac: float = 0.05) -> float:
    """``(1/h) int_a^h (c/c_a)(u/U) dz`` used by the Wright-Parker suspended load."""
    z, cu = _rouse_weights(P, a_frac)
    zz = _ZETA_GRID
    u_all = np.maximum(np.log(zz / 1e-3) / math.log(1.0 / 1e-3), 0.0)
    ubar = np.trapezoid(u_all, zz)
    return float(np.trapezoid(cu, z) / max(ubar, 1e-12))


def wright_parker(U: float, h: float, S: float, D: float, R: float = R_SUB,
                  D90_ratio: float = 2.0) -> Tuple[float, float, float]:
    """Compact Wright & Parker (2004) total load (q_t, q_b, q_s) per unit width.

    Skin-friction Shields: ``theta_s = 0.05 + 0.7 (theta Fr^0.7)^0.8``;
    bedload: Ashida-Michiue on theta_s; entrainment:
    ``E = A Z^5 / (1 + A/0.3 Z^5)``, ``Z = (u*_s / w_s) Re_p^0.6 S^0.07``,
    ``A = 5.7e-7``; suspended load ``q_s = E U h I_R`` with the Rouse
    integral ``I_R``. The stratification correction of WP04 is omitted.
    """
    h = max(h, 1e-3)
    S = max(S, 1e-9)
    theta = h * S / (R * D)
    Fr = U / math.sqrt(G * h)
    theta_s = 0.05 + 0.7 * (theta * Fr ** 0.7) ** 0.8
    theta_s = min(theta_s, theta)
    qstar_b = 17.0 * max(theta_s - 0.05, 0.0) * (math.sqrt(theta_s) - math.sqrt(0.05)) if theta_s > 0.05 else 0.0
    qb = qstar_b * math.sqrt(R * G * D) * D
    ws = settling_velocity(D, R)
    us_s = math.sqrt(theta_s * R * G * D)
    Rep = math.sqrt(R * G * D) * D / NU
    Z = us_s / ws * Rep ** 0.6 * S ** 0.07
    A = 5.7e-7
    E = A * Z ** 5 / (1.0 + A / 0.3 * Z ** 5)
    ustar = math.sqrt(G * h * S)
    P = rouse_number(ustar, ws)
    qs = E * U * h * rouse_depth_integral(P)
    return qb + qs, qb, qs


@dataclass(frozen=True)
class Transport:
    """Transport-law selector bound to grain size."""

    D: float
    law: str = "engelund_hansen"
    R: float = R_SUB

    def capacity(self, Q: float, W: float, h: float, fr: Friction,
                 S_f: float | None = None) -> dict:
        """Bed-material transport capacity of a channel section.

        Returns a dict with ``Qs`` (m^3/s), ``theta``, ``cf``, ``U``,
        ``ustar``, ``tau`` (Pa) and ``fs`` (suspended fraction of the load).
        """
        h = max(h, 1e-6)
        if Q <= 0.0 or W <= 0.0:
            return dict(Qs=0.0, theta=0.0, cf=fr.cf(h), U=0.0, ustar=0.0, tau=0.0, fs=1.0)
        U = Q / (W * h)
        cf = float(fr.cf(h))
        theta = float(shields(U, cf, self.D, self.R))
        tau = RHO_W * cf * U * U
        ustar = math.sqrt(tau / RHO_W)
        if self.law == "wright_parker":
            S = S_f if S_f is not None else cf * U * U / (G * h)
            qt, qb, qs = wright_parker(U, h, S, self.D, self.R)
            fs = qs / qt if qt > 0 else 1.0
        else:
            qt = float(engelund_hansen(theta, cf, self.D, self.R))
            qb = float(wong_parker_bedload(theta, self.D, self.R))
            fs = float(np.clip(1.0 - qb / qt, 0.0, 1.0)) if qt > 0 else 1.0
        return dict(Qs=W * qt, theta=theta, cf=cf, U=U, ustar=ustar, tau=tau, fs=fs)


# --------------------------------------------------------------------------- #
# Backwater (GVF) integrator
# --------------------------------------------------------------------------- #
def gvf_inlet_stage(Q: np.ndarray, W: np.ndarray, eta_in: np.ndarray, eta_out: np.ndarray,
                    L: np.ndarray, zeta_out: np.ndarray, fr: Friction, nseg: int = 12,
                    h_min: float = 0.05) -> Tuple[np.ndarray, np.ndarray]:
    """Integrate steady GVF upstream from a fixed outlet stage (vectorised).

    ``dh/dx = (S0 - S_f) / (1 - Fr^2)`` with a linear bed between ``eta_in``
    (x = 0) and ``eta_out`` (x = L), integrated from x = L to 0 with Heun's
    method. Subcritical flow is assumed (``1 - Fr^2`` floored at 0.05).

    Returns
    -------
    zeta_in, Sf_in, h_mean : arrays
        Inlet water-surface elevation, inlet friction slope and
        reach-averaged depth (trapezoidal mean over the profile).
    """
    Q = np.maximum(Q, 1e-9)
    S0 = (eta_in - eta_out) / L
    dx = L / nseg
    h = np.maximum(zeta_out - eta_out, h_min)

    def slope(hh: np.ndarray) -> np.ndarray:
        hh = np.maximum(hh, h_min)
        U = Q / (W * hh)
        n = fr.n(hh)
        Sf = (n * U) ** 2 / hh ** (4.0 / 3.0)
        Fr2 = U * U / (G * hh)
        return (S0 - Sf) / np.maximum(1.0 - Fr2, 0.05)

    hsum = 0.5 * h
    for i in range(nseg):
        k1 = slope(h)
        hp = h - dx * k1
        k2 = slope(hp)
        h = np.maximum(h - 0.5 * dx * (k1 + k2), h_min)
        hsum = hsum + (h if i < nseg - 1 else 0.5 * h)
    U = Q / (W * h)
    Sf = (fr.n(h) * U) ** 2 / h ** (4.0 / 3.0)
    return eta_in + h, Sf, hsum / nseg


# --------------------------------------------------------------------------- #
# Nodal water-surface solvers
# --------------------------------------------------------------------------- #
def solve_node_normal(Qa: float, Wb: float, Wc: float, eta1: float, eta2: float,
                      zbL: float, zcL: float, Lb: float, Lc: float, fr: Friction,
                      h_min: float = 0.05, zeta_guess: float | None = None,
                      gate_fraction: float | None = None, mean_stage: bool = False) -> dict:
    """Solve the common node stage zeta for normal-flow branches.

    Branch i carries ``Q_i = W_i h_i^(5/3) S_i^(1/2) / n`` with
    ``S_i = (zeta - zeta_iL)/L_i`` and conveyance depth
    ``h_i = max(zeta - eta_i, h_min)`` (classic BRT: ``eta_i`` is the inlet
    cell) or, with ``mean_stage=True``, ``h_i = (zeta + zeta_iL)/2 - eta_i``
    (``eta_i`` is the reach-averaged bed of a linear water-surface reach).
    Without a gate, ``Q_b(zeta) + Q_c(zeta) = Q_a``. With a gate,
    ``Q_b(zeta) = (1 - f) Q_a`` and ``Q_c = f Q_a`` regardless of head.

    Returns a dict with ``zeta``, ``Qb``, ``Qc`` (exactly conserving
    ``Qb + Qc = Qa``), depths, slopes and the relative hydraulic residual.
    """
    zlo = max(zbL, zcL if gate_fraction is None else zbL) + 1e-9

    wb = 0.5 if mean_stage else 1.0

    def hb_of(z: float) -> float:
        return max(wb * z + (1 - wb) * zbL - eta1, h_min)

    def hc_of(z: float) -> float:
        return max(wb * z + (1 - wb) * zcL - eta2, h_min)

    def qb(z: float) -> float:
        return float(normal_discharge(Wb, hb_of(z), (z - zbL) / Lb, fr))

    def qc(z: float) -> float:
        return float(normal_discharge(Wc, hc_of(z), max(z - zcL, 0.0) / Lc, fr))

    if gate_fraction is None:
        target = Qa
        F: Callable[[float], float] = lambda z: qb(z) + qc(z) - target
    else:
        target = (1.0 - gate_fraction) * Qa
        F = lambda z: qb(z) - target

    # bracket, warm-started around the previous solution
    if zeta_guess is not None and zeta_guess > zlo:
        a, b = max(zlo, zeta_guess - 0.25), zeta_guess + 0.25
    else:
        a, b = zlo, zlo + 5.0
    fa, fb = F(a), F(b)
    it = 0
    while fa > 0 and a > zlo and it < 60:
        a = max(zlo, a - 2.0 * (b - a)); fa = F(a); it += 1
    while fb < 0 and it < 120:
        b = b + 2.0 * (b - a); fb = F(b); it += 1
    zeta = optimize.brentq(F, a, b, xtol=1e-12, rtol=1e-14, maxiter=200)
    Qb_h, Qc_h = qb(zeta), qc(zeta)
    if gate_fraction is None:
        resid = (Qb_h + Qc_h - Qa) / Qa
        fc = Qc_h / (Qb_h + Qc_h)
    else:
        resid = (Qb_h - target) / Qa
        fc = gate_fraction
    Qc = fc * Qa
    Qb = Qa - Qc
    zeta_c0 = zeta
    if gate_fraction is not None:
        # stage just downstream of the gate from branch c's own conveyance
        Fc = lambda z: qc(z) - Qc
        a2, b2 = zcL + 1e-9, max(zeta, zcL + 1.0)
        while Fc(b2) < 0:
            b2 += 2.0 * (b2 - a2)
        zeta_c0 = optimize.brentq(Fc, a2, b2, xtol=1e-12, rtol=1e-14, maxiter=200)
    return dict(zeta=zeta, zeta_c0=zeta_c0, Qb=Qb, Qc=Qc, hb=hb_of(zeta), hc=hc_of(zeta_c0),
                hbar_b=hb_of(zeta), hbar_c=hc_of(zeta_c0),
                Sb=(zeta - zbL) / Lb, Sc=max(zeta_c0 - zcL, 0.0) / Lc,
                Sfb=(zeta - zbL) / Lb, Sfc=max(zeta_c0 - zcL, 0.0) / Lc,
                resid=resid)


def solve_node_backwater(Qa: np.ndarray, Wb: float, Wc: float, eta1: float, eta2: float,
                         eta_bL: float, eta_cL: float, zbL: np.ndarray, zcL: np.ndarray,
                         Lb: float, Lc: float, fr: Friction, nseg: int = 12,
                         h_min: float = 0.05, f_guess: np.ndarray | None = None,
                         gate_fraction: float | None = None, tol: float = 1e-9,
                         bay_K: float = 0.0) -> dict:
    """Node solution with GVF branches, vectorised over tidal phases.

    ``eta1``/``eta2`` are the branch beds at the node (x = 0) and
    ``eta_bL``/``eta_cL`` at the outlets (x = L); the bed is linear between.
    ``bay_K`` adds receiving-basin friction set-up to branch c's outlet stage,
    ``zeta_cL,eff = zeta_cL + bay_K Q_c^2`` (flow spreading through a
    shallow bay).

    Unknown is the diversion fraction ``f`` per phase such that the GVF inlet
    stages match, ``zeta_c(0; f Q_a) = zeta_b(0; (1-f) Q_a)``. Solved with a
    vectorised safeguarded secant/bisection (Illinois) on ``f in (0, 1)``.
    ``Q_b = Q_a - Q_c`` exactly.
    """
    Qa = np.atleast_1d(np.asarray(Qa, dtype=float))
    zbL = np.broadcast_to(np.asarray(zbL, dtype=float), Qa.shape).copy()
    zcL = np.broadcast_to(np.asarray(zcL, dtype=float), Qa.shape).copy()
    P = Qa.size
    Wv = np.concatenate([np.full(P, Wb), np.full(P, Wc)])
    ein = np.concatenate([np.full(P, eta1), np.full(P, eta2)])
    eout = np.concatenate([np.full(P, eta_bL), np.full(P, eta_cL)])
    Lv = np.concatenate([np.full(P, Lb), np.full(P, Lc)])
    zout = np.concatenate([zbL, zcL])

    def stages(f: np.ndarray):
        Qv = np.concatenate([(1.0 - f) * Qa, f * Qa])
        zo = zout if bay_K == 0.0 else np.concatenate([zbL, zcL + bay_K * (f * Qa) ** 2])
        z, Sf, hm = gvf_inlet_stage(Qv, Wv, ein, eout, Lv, zo, fr, nseg, h_min)
        stages.hm = hm
        return z[:P], z[P:], Sf[:P], Sf[P:]

    if gate_fraction is not None:
        f = np.full(P, gate_fraction)
        zb, zc, Sfb, Sfc = stages(f)
        zeta = zb
        resid = np.zeros(P)
    else:
        def R(f):
            zb, zc, _, _ = stages(f)
            return zc - zb

        lo = np.full(P, 1e-7); hi = np.full(P, 1.0 - 1e-7)
        Rlo = R(lo); Rhi = R(hi)
        # if no sign change, branch c is closed (Rlo>0) or captures all (Rhi<0)
        f = np.where(Rlo > 0, lo, np.where(Rhi < 0, hi, np.nan))
        active = np.isnan(f)
        if active.any():
            fa, fb = lo.copy(), hi.copy(); Ra, Rb = Rlo.copy(), Rhi.copy()
            if f_guess is not None:
                g = np.clip(np.broadcast_to(f_guess, Qa.shape), 1e-6, 1 - 1e-6)
                for d in (0.02, 0.1):
                    gl, gh = np.maximum(g * (1 - d), lo), np.minimum(g * (1 + d) + 1e-5, hi)
                    Rgl, Rgh = R(gl), R(gh)
                    ok = (Rgl <= 0) & (Rgh >= 0) & active
                    fa = np.where(ok, gl, fa); Ra = np.where(ok, Rgl, Ra)
                    fb = np.where(ok, gh, fb); Rb = np.where(ok, Rgh, Rb)
                    if ok[active].all():
                        break
            side = np.zeros(P)
            fx = 0.5 * (fa + fb)
            for _ in range(80):
                fx = (fa * Rb - fb * Ra) / (Rb - Ra)
                fx = np.where(np.isfinite(fx), np.clip(fx, fa, fb), 0.5 * (fa + fb))
                Rx = R(fx)
                if np.all(np.abs(Rx[active]) < tol) or np.all((fb - fa)[active] < 1e-14):
                    break
                left = Rx < 0
                # Illinois modification
                Rb = np.where(left & (side == -1), 0.5 * Rb, Rb)
                Ra = np.where(~left & (side == 1), 0.5 * Ra, Ra)
                fa = np.where(left, fx, fa); Ra = np.where(left, Rx, Ra)
                fb = np.where(~left, fx, fb); Rb = np.where(~left, Rx, Rb)
                side = np.where(left, -1, 1)
            f = np.where(active, fx, f)
        zb, zc, Sfb, Sfc = stages(f)
        zeta = np.where(f <= 1e-6, zb, np.where(f >= 1 - 1e-6, zc, 0.5 * (zb + zc)))
        resid = np.where(active, (zc - zb), 0.0)
    Qc = f * Qa
    Qb = Qa - Qc
    return dict(zeta=zeta, zeta_c0=zc, Qb=Qb, Qc=Qc, f=f,
                hb=np.maximum(zb - eta1, h_min), hc=np.maximum(zc - eta2, h_min),
                hbar_b=stages.hm[:P], hbar_c=stages.hm[P:],
                Sb=(zeta - zbL) / Lb, Sc=np.maximum(zc - zcL - bay_K * Qc ** 2, 0.0) / Lc,
                Sfb=Sfb, Sfc=Sfc, resid=resid)
