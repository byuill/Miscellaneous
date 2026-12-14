"""Scenario configuration, physical constants and preset factories.

Three Lower Mississippi River (LMR) bifurcation regimes are provided as
presets:

* :func:`get_pre_orcc_config`      - Mississippi / Old River / Atchafalaya, 1900-1963
* :func:`get_present_orcc_config`  - Old River Control Complex (post-1963)
* :func:`get_neptune_pass_config`  - Neptune Pass crevasse (~RM 24 AHP), 2019 onward

plus an idealised benchmark (:func:`get_symmetric_benchmark_config`) used to
verify the classic Bolla Pittaluga-Repetto-Tubino (2003) pitchfork.

All quantities are SI (m, s, m^3/s). Elevations are referenced to mean sea
level (MSL = 0 m). Several parameters are *illustrative* defaults chosen so
the synthetic runs reproduce documented first-order behaviour (e.g. the
Atchafalaya latitude-flow share of ~13 % in 1900 rising to ~30 % by 1950, and
Neptune Pass carrying ~15-17 % of high flow by 2023); they are not a
calibrated hindcast.
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from typing import List, Optional, Tuple

# --------------------------------------------------------------------------- #
# Physical constants
# --------------------------------------------------------------------------- #
G: float = 9.81                #: gravitational acceleration (m s^-2)
RHO_W: float = 1000.0          #: water density (kg m^-3)
RHO_S: float = 2650.0          #: quartz density (kg m^-3)
R_SUB: float = RHO_S / RHO_W - 1.0  #: submerged specific gravity (-)
NU: float = 1.0e-6             #: kinematic viscosity (m^2 s^-1)
KAPPA: float = 0.41            #: von Karman constant (-)
SECONDS_PER_DAY: float = 86400.0
SECONDS_PER_YEAR: float = 365.25 * SECONDS_PER_DAY


@dataclass
class ScenarioConfig:
    """Complete parameter set for one bifurcation scenario.

    Parameters are grouped as geometry, sediment, resistance, node closure,
    LMR extensions (flags + coefficients), forcing and numerics. See the
    README for the governing equations each parameter enters.
    """

    # ---- identity ---------------------------------------------------------
    name: str = "generic"
    label: str = "Generic bifurcation"

    # ---- geometry ---------------------------------------------------------
    W_a: float = 1000.0            #: upstream channel width (m)
    W_b: float = 1000.0            #: main-stem (branch b) width (m)
    W_c0: float = 150.0            #: initial diversion (branch c) width (m)
    W_c_reach: Optional[float] = None  #: fixed downstream-reach width of branch c (m);
                                       #: None -> reach width = W_c (e.g. ORCC structure vs river)
    L_b: float = 500e3             #: branch b length to base level (m)
    L_c0: float = 225e3            #: initial branch c length to base level (m)
    S_a: float = 2.0e-5            #: upstream (supply-reach) slope (-)

    # ---- initial bed / base level (m, MSL) --------------------------------
    eta_1_0: float = -10.0         #: initial bed of cell 1 (main-stem side)
    eta_2_0: float = -4.0          #: initial bed of cell 2 (diversion side / sill)
    reach_dynamics: bool = True    #: branch conveyance from evolving reach-mean beds
                                   #: (False = classic BRT: conveyance from inlet cells)
    eta_b_reach0: float = -15.0    #: initial reach-mean bed of branch b (m)
    eta_c_reach0: float = -7.0     #: initial reach-mean bed of branch c (m)
    bed_slope_b: float = 0.0       #: imposed bed slope about the reach mean (backwater mode)
    bed_slope_c: float = 0.0       #: imposed bed slope about the reach mean (backwater mode)
    zeta_bL: float = 0.0           #: branch b downstream water-surface (m)
    zeta_cL: float = 0.0           #: branch c downstream water-surface (m)
    rslr_rate: float = 0.0         #: relative sea-level rise of both base levels (m/yr)

    # ---- sediment ---------------------------------------------------------
    D50: float = 0.30e-3           #: median grain size (m)
    porosity: float = 0.4          #: bed porosity (-)
    transport_law: str = "engelund_hansen"  #: 'engelund_hansen' | 'wright_parker'

    # ---- resistance -------------------------------------------------------
    manning_n: float = 0.025       #: base Manning n (s m^-1/3)
    dune_washout: bool = True      #: stage-dependent dune-washout friction
    washout_n_ratio: float = 0.80  #: n_high / n_low after full washout
    washout_depth: float = 22.0    #: depth at mid-washout (m)
    washout_width: float = 3.0     #: logistic width of washout transition (m)

    # ---- BRT nodal closure ------------------------------------------------
    alpha: float = 1.0             #: cell length / W_a (BRT alpha)
    r: float = 0.5                 #: Ikeda-Parker transverse coefficient
    h_min: float = 0.05            #: minimum hydraulic depth (closure) (m)

    # ---- LMR extensions ---------------------------------------------------
    hydraulic_mode: str = "normal"  #: 'normal' (quasi-uniform) | 'backwater' (GVF)
    n_gvf: int = 14                 #: GVF segments per branch
    tide_amplitude: float = 0.0     #: diurnal tidal amplitude at both outlets (m)
    tide_phases: int = 1            #: tidal phases averaged per step

    rouse_sill: bool = True         #: Rouse-profile suspended-load sill partitioning
    rouse_ref_frac: float = 0.05    #: Rouse reference height a/h

    bank_widening: bool = False     #: dynamic W_c(t)
    k_w: float = 5e-7               #: bank erodibility (m s^-1 per unit excess stress)
    k_n: float = 1e-8               #: narrowing rate when W_c > W_eq (m s^-1)
    tau_crit_bank: float = 3.0      #: critical bank shear stress (Pa)
    bank_shear_frac: float = 0.75   #: bank stress / bed stress
    a_w: float = 6.3                #: W_eq = a_w * Q_c^0.5
    W_c_max: float = 2000.0         #: hard cap on W_c (m)

    gate_control: bool = False      #: engineered gate enforcing Q_c/Q_a = f_target
    f_target: float = 0.30          #: target diversion fraction
    fixed_sill: bool = False        #: d(eta_2)/dt = 0 (concrete sill)

    splay: bool = False             #: splay progradation lengthens L_c(t)
    bay_depth: float = 1.5          #: receiving-bay accommodation depth (m)
    splay_fines_ratio: float = 1.0  #: fines (mud) trapped per unit sand volume
    splay_efficiency: float = 1.0   #: fraction of lobe radius added to L_c
    bay_friction: bool = False      #: receiving-basin friction set-up (backwater mode)
    bay_width: float = 3000.0       #: effective spreading width in the bay (m)
    bay_length: float = 4000.0      #: bay flow-path length to open water (m)
    bay_n: float = 0.025            #: bay Manning n


    # ---- forcing (synthetic hydrograph) -----------------------------------
    start_year: float = 1900.0
    n_years: float = 63.0
    Q_mean: float = 23000.0
    Q_amp: float = 8000.0
    Q_min: float = 15000.0
    Q_max: float = 35000.0
    peak_doy: float = 105.0          #: day of year of the seasonal peak (~mid April)
    interannual_cv: float = 0.25     #: CV of annual flood amplitude
    noise_sd: float = 1500.0         #: AR(1) daily noise SD (m^3/s)
    noise_rho: float = 0.97          #: AR(1) lag-1 autocorrelation
    flood_years: Tuple[Tuple[int, float], ...] = ()  #: (year, amplitude multiplier) overrides
    seed: int = 7
    hydrograph_csv: Optional[str] = None  #: optional CSV with 'time_yr','Q' columns

    # ---- numerics ---------------------------------------------------------
    integrator: str = "heun"         #: 'heun' (adaptive) | 'rk4' (fixed)
    dt_days: float = 1.0             #: max time step (days)
    max_deta: float = 0.20           #: morphodynamic CFL: max |d eta| per step (m)
    max_dW_frac: float = 0.05        #: max relative width change per step
    output_every: int = 5            #: store every N accepted steps

    # ---- reference observations (year, Q_c/Q_a) for plotting --------------
    observations: List[Tuple[float, float]] = field(default_factory=list)
    observation_label: str = ""

    def copy(self, **changes) -> "ScenarioConfig":
        """Return a modified copy (thin wrapper over :func:`dataclasses.replace`)."""
        return replace(self, **changes)


# --------------------------------------------------------------------------- #
# Presets
# --------------------------------------------------------------------------- #
def get_pre_orcc_config() -> ScenarioConfig:
    """Mississippi - Old River - Atchafalaya, 1900-1963 (freely evolving).

    Branch c (Old River/Atchafalaya) has a ~2.2x slope advantage
    (225 km vs 500 km to the Gulf), a slightly perched inlet and erodible
    banks. Reference points are the historical Atchafalaya share of
    latitude flow (13 % 1900, 18.1 % 1920, 23.3 % 1940, 30 % 1950).
    """
    return ScenarioConfig(
        name="pre_orcc",
        label="Pre-ORCC (1900-1963)",
        W_a=1000.0, W_b=1000.0, W_c0=150.0,
        L_b=500e3, L_c0=225e3, S_a=2.0e-5,
        eta_1_0=-10.0, eta_2_0=-4.0, eta_b_reach0=-15.0, eta_c_reach0=-9.8,
        D50=0.30e-3,
        hydraulic_mode="normal",
        bank_widening=True, k_w=3.0e-6, tau_crit_bank=3.3, a_w=6.3,
        gate_control=False, fixed_sill=False, splay=False,
        start_year=1900.0, n_years=63.0, seed=11,
        observations=[(1900, 0.13), (1920, 0.181), (1940, 0.233), (1950, 0.30)],
        observation_label="Atchafalaya share of latitude flow (USACE/Fisk)",
    )


def get_present_orcc_config() -> ScenarioConfig:
    """Old River Control Complex, post-1963.

    Fixed concrete sill (cell 2 pinned ~7 m above the main-stem thalweg,
    illustrative of a low-sill crest) and gates enforcing a 30/70 split.
    No bank widening and no intake scour feedback.
    """
    return ScenarioConfig(
        name="present_orcc",
        label="Present ORCC (1963-2025)",
        W_a=1000.0, W_b=1000.0, W_c0=200.0, W_c_reach=500.0,
        L_b=500e3, L_c0=225e3, S_a=2.0e-5,
        eta_1_0=-10.0, eta_2_0=-3.0, eta_b_reach0=-15.0, eta_c_reach0=-9.0,
        D50=0.30e-3,
        hydraulic_mode="normal",
        bank_widening=False,
        gate_control=True, f_target=0.30, fixed_sill=True,
        splay=False,
        start_year=1963.0, n_years=62.0, seed=23,
        observations=[],
    )


def get_neptune_pass_config() -> ScenarioConfig:
    """Mississippi - Neptune Pass - Quarantine Bay (~RM 24 AHP), 2019 onward.

    Backwater/tidal reach: GVF in both branches, diurnal tide averaged over
    phases, a strongly perched initial intake (~18 m above the thalweg),
    rapid widening of weak banks, and splay progradation into a shallow bay.
    Reference: ~15-17 % of Mississippi flow at high flow by ~2023 (Kolker et al.).
    """
    return ScenarioConfig(
        name="neptune_pass",
        label="Neptune Pass (2019-2045)",
        W_a=850.0, W_b=850.0, W_c0=80.0,
        L_b=38e3, L_c0=6e3, S_a=1.5e-5,
        eta_1_0=-22.0, eta_2_0=-4.0, eta_b_reach0=-20.0, eta_c_reach0=-4.0,
        zeta_bL=0.30, zeta_cL=0.20, rslr_rate=0.009,
        D50=0.18e-3,
        washout_depth=20.0,
        hydraulic_mode="backwater", n_gvf=12,
        tide_amplitude=0.18, tide_phases=4,
        bank_widening=True, k_w=8e-6, tau_crit_bank=1.8, a_w=5.4,
        gate_control=False, fixed_sill=False,
        splay=True, bay_depth=1.5, splay_fines_ratio=1.0, splay_efficiency=1.0,
        bay_friction=True, bay_width=3000.0, bay_length=2000.0,
        start_year=2019.0, n_years=26.0, seed=5,
        flood_years=((2019, 1.6), (2020, 1.3)),
        observations=[(2023.3, 0.15), (2023.3, 0.17)],
        observation_label="Neptune Pass share at high flow (Kolker et al.)",
    )


def get_symmetric_benchmark_config(beta_a: float = 8.0, theta_a: float = 0.3,
                                   slope_ratio: float = 1.0, alpha: float = 2.0,
                                   r: float = 0.5) -> ScenarioConfig:
    """Idealised symmetric Y-bifurcation for the BRT pitchfork benchmark.

    Width and discharge are chosen so the upstream channel has aspect ratio
    ``beta_a = W_a / (2 h_a)`` and Shields stress ``theta_a`` at normal flow.
    Branch widths are W_a/2 each; branch c length is ``L_b / slope_ratio``
    (``slope_ratio > 1`` gives branch c a steeper path: imperfect bifurcation).
    Constant Manning n, no dune washout, no sill partitioning, EH transport,
    so the linear threshold is analytic:
    ``beta_c = 24 alpha r / (7 sqrt(theta_a))``.
    """
    D = 0.30e-3
    S = 2.0e-5
    h = theta_a * R_SUB * D / S
    W = 2.0 * beta_a * h
    n = 0.025
    U = h ** (2.0 / 3.0) * S ** 0.5 / n
    Q = W * h * U
    L = 50e3
    zeta_star = S * L  # node stage at symmetric equilibrium (base level 0)
    eta_star = zeta_star - h
    return ScenarioConfig(
        name=f"benchmark_beta{beta_a:.2f}",
        label=f"Symmetric benchmark beta={beta_a:.2f}",
        W_a=W, W_b=W / 2.0, W_c0=W / 2.0,
        L_b=L, L_c0=L / slope_ratio, S_a=S,
        eta_1_0=eta_star, eta_2_0=eta_star,
        D50=D, manning_n=n, dune_washout=False,
        alpha=alpha, r=r,
        hydraulic_mode="normal", rouse_sill=False,
        bank_widening=False, gate_control=False, fixed_sill=False, splay=False,
        reach_dynamics=False,
        Q_mean=Q, Q_amp=0.0, Q_min=Q, Q_max=Q, noise_sd=0.0, interannual_cv=0.0,
        n_years=20.0, seed=1,
    )


ALL_PRESETS = {
    "pre_orcc": get_pre_orcc_config,
    "present_orcc": get_present_orcc_config,
    "neptune_pass": get_neptune_pass_config,
}
