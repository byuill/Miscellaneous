"""
SubArc2026 — Process-Rich 1-D Cross-Valley Alluvial Architecture Simulator
===========================================================================

This model synthesises the capabilities described in:

  [1] Yuill, B., Roig-Silva, C., Walshire, L. (2013). "Application of an
      alluvial architecture model to better understand seepage risk in
      floodplains." Engineering Geology, 163, 74-86.

  [2] Yuill, B.T. & Roig-Silva, C.M. (2013). "A Computational Model to
      Simulate Groundwater Seepage Risk in Support of Geotechnical
      Investigations of Levee and Dam Projects." ERDC/GSL TR-13-10.

Both studies extend the classic Leeder-Allen-Bridge (LAB) family of
alluvial-architecture models (Allen 1978; Bridge & Leeder 1979; Mackey &
Bridge 1995).  The model builds a flood-plain cross-section by simulating:

  * Meander sequences with persistent migration direction, terminated by
    neck cutoffs, chute cutoffs, or probability-based (upstream) avulsions
    (Ref [1] Sec 3.1, Ref [2] Sec Meander sequence selection).

  * Growing channel-belt width -- each deposit starts at one bankfull width
    and increases with elapsed migration time following observed bank-erosion
    relationships (Ref [1] Sec 3.1: "initially sets the channel-deposit width
    to one bankfull channel width but allows it to increase with time").

  * Bank-erosion rate that varies with meander amplitude, calibrated from
    modern river measurements (Ref [2] Figure 3).

  * Process-based avulsions triggered probabilistically as a function of
    channel superelevation above the surrounding floodplain (Ref [2] Fig 6;
    Mohrig et al. 2000; Jerolmack & Mohrig 2007).

  * Upstream (probability-based) avulsions that are independent of local
    superelevation -- the post-avulsion channel location is sampled from the
    full valley at the lowest-elevation level (Ref [2] Sec Channel cutoffs &
    probability-based avulsions).

  * Flood hydrology from a synthetic lognormal probability distribution
    calibrated to recurrence-interval discharge data.  Maximum flood width
    (wMAX) varies with discharge magnitude (Ref [2] Figure 5).

  * Overbank sedimentation rate that decays exponentially away from the
    channel, controlled by exponent *b* and discharge-dependent maximum
    lateral extent wMAX (Ref [2] Sec Channel & floodplain sedimentation).

  * Explicit levee construction concentrated near channel margins.

  * Crevasse splays depositing lobe-shaped bodies on the overbank surface.

  * Non-erodible bedrock base level -- the channel cannot incise below a
    user-defined initial topography that simulates resistant substrate
    (Ref [2] Sec Boundary conditions & Experiments 4/5/9/10 with complex
    initial topography).

  * Subsidence rate proportional to the column of compactable sediment
    and overburden (Ref [2] Sec Subsidence: "subsidence rate is based on two
    criteria: the volume of compactable sediment per unit of floodplain
    width and the total volume of sediment above the compactable sediment").

  * Facies-dependent compaction: mud compacts faster than sand (first-order
    constitutive assumption; Reed & Yuill 2009).

  * Time-dependent channel dimensions and aggradation rates to simulate
    paleoclimate shifts (Ref [1] Experiments 2 & 7; Ref [2] Figure 9).

  * Individual channel-deposit tracking: width, mean thickness, and maximum
    thickness are recorded for each deposit body at the end of the run
    (Ref [1] Sec 3.3 Channel deposit measurement).

  * Monte-Carlo ensemble support -- the model can be run N times with
    different random seeds to produce probabilistic deposit-dimension
    distributions (Ref [1] "run one hundred times"; Ref [2] Sec Description
    of experiments).

  * Oxbow-fill facies representing abandoned-channel mud accumulation.

Scope & limitations
-------------------
  - Cross-valley (1-D) architecture representation; no explicit 2-D channel
    planform is resolved.  This is the standard LAB-model perspective used
    to record and communicate geologic information for engineering projects.
  - Rates are effective parameters requiring calibration for site-specific
    prediction; un-calibrated runs should be treated as conceptual.
  - The model does not explicitly simulate upstream or downstream effects
    on the modelled cross-section (Ref [1] Sec 5.3 limitations discussion).

Usage
-----
  1. Adjust the USER CONTROL PANEL parameters below.
  2. Run this file directly:  python SubArc2026.py
  3. Set PLOT_MODE to "final_only" for a single figure,
     "animation" for a GIF of the time evolution, or "ensemble"
     for a Monte-Carlo batch.
  4. RANDOM_SEED controls reproducibility.

Facies codes
------------
  1  Overbank silt (all floodplain deposits)
  2  Channel sand (deposited within active channel footprint)
"""

from __future__ import annotations

import time
from dataclasses import dataclass, field
from enum import IntEnum
from typing import Dict, List, Optional, Tuple

import matplotlib.animation as animation
import matplotlib.pyplot as plt
import numpy as np


# =====================================================================
# USER CONTROL PANEL
# =====================================================================
#
# Cross-valley geometry  (Ref [2] Table 2, X-sec A calibration)
VALLEY_WIDTH          = 4500.0     # Cross-valley basin width (m)
GRID_RESOLUTION_X     = 10.0       # Horizontal cell width (m)
GRID_RESOLUTION_Z     = 0.10       # Vertical grid cell height (m)
Z_MAX_ESTIMATE        = 50.0       # Max elevation above datum (m) for grid
BANKFULL_WIDTH        = 60.0       # Bankfull channel width (m)
BANKFULL_DEPTH        = 3.0        # Bankfull channel depth (m)
#
# Non-erodible bedrock base level
#   If True, the initial topography acts as a rigid substrate that the
#   channel cannot erode through (Ref [2] Experiments 4/5/9/10 with
#   incised bedrock canyon).
USE_BEDROCK_BASELEVEL = True
#
# Aggradation & hydrology (Ref [2] Sec Flood hydrology & Sedimentation)
CHANNEL_AGGRADATION_RATE = 0.005   # Mean in-channel aggradation (m/yr)
MAX_TIME              = 11000      # Total simulation time (years)
TIME_STEP_YEARS       = 1.0        # Temporal resolution (years)
DISCHARGE_CV          = 0.45       # CV for annual flood intensity
#
# Meander migration (Ref [2] Sec Meander sequence selection & migration)
BASE_MIGRATION_RATE   = 1.0        # Base lateral bank-erosion rate (m/yr)
MAX_MEANDER_AMPLITUDE  = 1000.0    # Max meander half-amplitude before neck cutoff (m)
MEAN_MEANDER_AMPLITUDE = 500.0     # Mean meander half-amplitude (m)
# Snapped to nearest grid cell (auto-computed from GRID_RESOLUTION_X):
MAX_MEANDER_AMPLITUDE_CELLS  = int(round(MAX_MEANDER_AMPLITUDE  / GRID_RESOLUTION_X))
MEAN_MEANDER_AMPLITUDE_CELLS = int(round(MEAN_MEANDER_AMPLITUDE / GRID_RESOLUTION_X))
#
# Meander sequence termination probabilities (Ref [2] Fig 8b)
MEANDER_TERMINATE_PROB    = 0.012  # Base cumulative termination prob
NECK_CUTOFF_FRACTION      = 0.25   # Fraction of terminations -> neck cutoff
CHUTE_CUTOFF_FRACTION     = 0.25   # Fraction -> chute cutoff
PROB_AVULSION_FRACTION    = 0.025  # Fraction -> probability-based avulsion
# (The remainder are silent resets: channel snaps back without special event.)
#
# Overbank & levee deposition (Ref [2] Sec Channel & floodplain sedimentation)
OVERBANK_DECAY_EXPONENT = 1500.0   # Exponent b in d(x)=d0*exp(-x/b)
LEVEE_WIDTH             = 80.0     # Characteristic levee half-zone (m)
LEVEE_FRACTION          = 0.35     # Fraction of overbank load as levee silt
FLOOD_WIDTH_EXPONENT    = 0.60     # wMAX ~ Q^this_exponent (Ref [2] Fig 5)
SPLAY_PROBABILITY       = 0.10     # Annual prob. of crevasse-splay event
#
# Process-based avulsion (Ref [2] Fig 6 -- probability vs superelevation)
PROCESS_AVULSION_PROB    = 0.0003  # Per-year prob of avulsion when locally perched
AVULSION_SEARCH_RADIUS   = 2500.0   # Post-avulsion search radius (m)
#
# Upstream (probability-based) avulsion (Ref [2] Sec Channel cutoffs)
UPSTREAM_AVULSION_PROB   = 0.0005  # Per-year probability of upstream avulsion
#
# Oxbow infill
OXBOW_INFILL_RATE = 0.003          # Mud infill of abandoned belt (m/yr)
#
# Volume-based subsidence (Ref [2] Sec Subsidence)
SUBSIDENCE_COEFF     = 0.000012    # Subsidence coefficient (1/yr)
SUBSIDENCE_MAX_RATE  = 0.0003      # Maximum subsidence rate (m/yr)
SUBSIDENCE_TILT_RATE = 0.000003    # Differential lateral tilt (m/yr)
#
# Facies-dependent compaction
COMPACTION_COEFF_MUD  = 0.000035   # First-order compaction coeff, mud
COMPACTION_COEFF_SAND = 0.000010   # First-order compaction coeff, sand
#
# Hillslope diffusion -- smooths sharp topographic scarps
#   Solves dz/dt = K * d²z/dx².  K units = m²/yr.
#   Moderate values (0.001 – 0.01) produce geologically realistic relief.
#   Set to False to disable entirely.
ENABLE_HILLSLOPE_DIFFUSION = True
HILLSLOPE_K               = 0.1  # Diffusivity (m²/yr)
#
# Paleoclimate / time-dependent parameters (Ref [1] Experiments 2 & 7)
ENABLE_PALEOCLIMATE = False
PALEOCLIMATE_SCHEDULE: List[Dict] = [
    # Ratios are multiplied into the base values for that period.
    {"start_yr": 0,    "end_yr": 4000,  "width_ratio": 1.5,
     "depth_ratio": 1.0, "aggrad_ratio": 1.4},   # wetter early Holocene
    {"start_yr": 4000, "end_yr": 7000,  "width_ratio": 1.0,
     "depth_ratio": 1.0, "aggrad_ratio": 0.7},   # drier mid-Holocene
    {"start_yr": 7000, "end_yr": 11000, "width_ratio": 1.0,
     "depth_ratio": 1.0, "aggrad_ratio": 1.0},   # modern regime
]
#
# Outputs
PLOT_MODE              = "animation"   # "final_only", "animation", "ensemble"
ANIMATION_FILENAME     = "alluvial_architecture.mp4"
FINAL_PLOT_FILENAME    = "alluvial_architecture_output.png"
RANDOM_SEED            = 26
ENSEMBLE_RUNS          = 100           # Number of Monte-Carlo realizations
# =====================================================================


class Facies(IntEnum):
    """Facies identifiers.

    Simplified two-facies scheme:
      Fine-grained (low-K): OVERBANK_SILT (all floodplain deposits)
      Coarse-grained (high-K): CHANNEL_SAND (deposited in channel footprint)
    """

    OVERBANK_SILT   = 1
    CHANNEL_SAND    = 2


@dataclass
class Layer:
    """One depositional increment at one x-column.

    Attributes
    ----------
    facies : Facies
        Categorical depositional environment.
    thickness : float
        Deposited thickness (m) at time of deposition (pre-compaction).
    age_yr : float
        Model time when the layer was deposited.
    """

    facies: Facies
    thickness: float
    age_yr: float


@dataclass
class ChannelDeposit:
    """Individual channel-deposit body tracked for dimension analysis.

    Following Ref [1] Sec 3.3 (Channel deposit measurement):
      Deposit width  = maximum lateral extent of the entire deposit body.
      Mean thickness = sum of sand thickness per grid column / occupied cols.
      Max thickness  = largest computed depth per grid column.

    Attributes
    ----------
    deposit_id : int
        Unique identifier for this deposit within the run.
    start_yr : float
        Model year when the deposit began forming.
    end_yr : float
        Model year when growth ceased (avulsion or cutoff).
    sand_per_column : np.ndarray
        Cumulative sand thickness per column for this deposit body.
    dx : float
        Grid resolution used for width calculation.
    """

    deposit_id: int
    start_yr: float
    end_yr: float = 0.0
    sand_per_column: np.ndarray = field(default_factory=lambda: np.array([]))
    dx: float = 10.0

    @property
    def width_m(self) -> float:
        """Maximum lateral extent of deposit (m)."""
        if self.sand_per_column.size == 0:
            return 0.0
        occupied = np.where(self.sand_per_column > 0.0)[0]
        if occupied.size == 0:
            return 0.0
        return float(occupied[-1] - occupied[0] + 1) * self.dx

    @property
    def mean_thickness(self) -> float:
        """Mean sand thickness over occupied columns (m)."""
        occupied = self.sand_per_column[self.sand_per_column > 0.0]
        return float(np.mean(occupied)) if occupied.size > 0 else 0.0

    @property
    def max_thickness(self) -> float:
        """Maximum sand thickness in any column (m)."""
        if self.sand_per_column.size == 0:
            return 0.0
        return float(np.max(self.sand_per_column))


@dataclass
class ModelConfig:
    """Centralized model parameters.

    All attributes mirror the USER CONTROL PANEL constants.
    """

    # Geometry
    valley_width: float         = VALLEY_WIDTH
    dx: float                   = GRID_RESOLUTION_X
    dz: float                   = GRID_RESOLUTION_Z
    z_max_estimate: float       = Z_MAX_ESTIMATE
    bankfull_width: float       = BANKFULL_WIDTH
    bankfull_depth: float       = BANKFULL_DEPTH
    use_bedrock_baselevel: bool = USE_BEDROCK_BASELEVEL

    # Aggradation & hydrology
    channel_aggradation_rate: float = CHANNEL_AGGRADATION_RATE
    max_time_yr: int          = MAX_TIME
    dt_yr: float              = TIME_STEP_YEARS
    discharge_cv: float       = DISCHARGE_CV

    # Meander migration
    base_migration_rate: float          = BASE_MIGRATION_RATE
    max_meander_amplitude_cells: int    = MAX_MEANDER_AMPLITUDE_CELLS
    mean_meander_amplitude_cells: int   = MEAN_MEANDER_AMPLITUDE_CELLS
    meander_terminate_prob: float   = MEANDER_TERMINATE_PROB
    neck_cutoff_fraction: float     = NECK_CUTOFF_FRACTION
    chute_cutoff_fraction: float    = CHUTE_CUTOFF_FRACTION
    prob_avulsion_fraction: float   = PROB_AVULSION_FRACTION

    # Overbank & levee
    overbank_decay_exponent: float = OVERBANK_DECAY_EXPONENT
    levee_width: float             = LEVEE_WIDTH
    levee_fraction: float          = LEVEE_FRACTION
    flood_width_exponent: float    = FLOOD_WIDTH_EXPONENT
    splay_probability: float       = SPLAY_PROBABILITY

    # Process-based avulsion
    process_avulsion_prob: float  = PROCESS_AVULSION_PROB
    avulsion_search_radius: float = AVULSION_SEARCH_RADIUS

    # Upstream avulsion
    upstream_avulsion_prob: float = UPSTREAM_AVULSION_PROB

    # Oxbow
    oxbow_infill_rate: float = OXBOW_INFILL_RATE

    # Subsidence
    subsidence_coeff: float     = SUBSIDENCE_COEFF
    subsidence_max_rate: float  = SUBSIDENCE_MAX_RATE
    subsidence_tilt_rate: float = SUBSIDENCE_TILT_RATE

    # Compaction
    compaction_coeff_mud: float  = COMPACTION_COEFF_MUD
    compaction_coeff_sand: float = COMPACTION_COEFF_SAND

    # Hillslope diffusion
    hillslope_diffusion: bool = ENABLE_HILLSLOPE_DIFFUSION
    hillslope_K: float        = HILLSLOPE_K

    # Paleoclimate
    enable_paleoclimate: bool = ENABLE_PALEOCLIMATE
    paleoclimate_schedule: List[Dict] = field(
        default_factory=lambda: list(PALEOCLIMATE_SCHEDULE)
    )

    # Outputs
    plot_mode: str           = PLOT_MODE
    animation_filename: str  = ANIMATION_FILENAME
    final_plot_filename: str = FINAL_PLOT_FILENAME
    random_seed: int         = RANDOM_SEED
    ensemble_runs: int       = ENSEMBLE_RUNS
    save_frame_count_target: int = 120


@dataclass
class SimulationHistory:
    """Saved frames for plotting and diagnostics.

    grid_snapshots stores a copy of the 2-D stratigraphic grid (nz x nx int8)
    at each saved time step.  channel_bounds records the (left, right) column
    indices of the active channel at that moment.

    Avulsion tracking
    -----------------
    avulsion_frame_indices : indices into time_yr of frames where the channel
        jumped due to an avulsion (the frame shows the post-jump position).
    avulsion_trigger_cx_m  : cross-valley position (m) of the channel centre
        at the instant the avulsion fired (= old position before the jump).
    avulsion_trigger_elev  : land-surface elevation (m) at that old position.
    """

    time_yr: List[float]                    = field(default_factory=list)
    elevation: List[np.ndarray]             = field(default_factory=list)
    channel_center: List[float]             = field(default_factory=list)
    grid_snapshots: List[np.ndarray]        = field(default_factory=list)
    channel_bounds: List[Tuple[int, int]]   = field(default_factory=list)

    # Avulsion event records.
    avulsion_frame_indices: List[int]       = field(default_factory=list)
    avulsion_trigger_cx_m:  List[float]     = field(default_factory=list)
    avulsion_trigger_elev:  List[float]     = field(default_factory=list)


# =====================================================================
# ALLUVIAL ARCHITECTURE MODEL
# =====================================================================

class AlluvialModel:
    """Process-rich reduced-complexity alluvial architecture model.

    The model builds a floodplain cross-section by iterating through linked
    process modules every time step (Ref [2] Figure 2, model algorithm):

      1.  Paleoclimate parameter update (if enabled)
      2.  Stochastic flood-intensity sampling
      3.  Meander-sequence migration (persistent direction)
      4.  Channel incision (bedrock-limited)
      5.  In-channel aggradation
      6.  Overbank & levee deposition (distance-decay, flood-width-dependent)
      7.  Crevasse-splay events
      8.  Process-based avulsion check (prob = f(superelevation))
      9.  Upstream probability-based avulsion check
     10.  Meander-sequence termination check (neck/chute cutoff or avulsion)
     11.  Volume-based subsidence
     12.  Facies-dependent compaction
     13.  Hillslope diffusion (optional -- smooths topographic scarps)
     14.  Channel-deposit bookkeeping

    Terminology
    -----------
    Meander sequence: a period of sustained lateral migration in one
      direction, analogous to one meander bend developing over time.
      The sequence ends via cutoff or avulsion (Ref [2] Sec Meander).
    Channel belt width (CBW): the total width of channel-sand deposits
      produced during a single meander sequence.  It starts at one bankfull
      width and grows with each time step of migration.
    Superelevation: height of the channel bed above the mean surrounding
      floodplain.  Primary trigger for process-based avulsions in natural
      systems (Mohrig et al. 2000).
    """

    def __init__(self, config: ModelConfig):
        self.cfg = config
        self.rng = np.random.default_rng(self.cfg.random_seed)

        # --- Grid ---
        self.nx = int(self.cfg.valley_width / self.cfg.dx)
        if self.nx <= 2:
            raise ValueError("valley_width / dx must produce at least 3 cells")
        self.x = np.arange(self.nx) * self.cfg.dx
        self.centerline_x = 0.5 * self.cfg.valley_width

        # --- Initial topography ---
        self.elevation = self._initialize_topography()
        # Bedrock = grid boundary (bottom/sides). No internal bedrock array.
        self.bedrock: Optional[np.ndarray] = None

        # --- Active channel state ---
        self.channel_center_idx: int = self.nx // 2
        self.channel_half_width_cells: int = max(
            1, int(0.5 * self.cfg.bankfull_width / self.cfg.dx)
        )

        # --- Time-dependent channel dimensions (paleoclimate) ---
        self._active_bankfull_width: float   = self.cfg.bankfull_width
        self._active_bankfull_depth: float   = self.cfg.bankfull_depth
        self._active_aggradation_rate: float = self.cfg.channel_aggradation_rate

        # --- Meander-sequence state ---
        #   Ref [2]: "direction is selected randomly, and the meandering
        #   channel will migrate in this direction at a defined bank
        #   erosion rate."
        self._meander_direction: int = self.rng.choice([-1, 1])
        self._meander_amplitude_cells: int = 0
        self._meander_origin_idx: int = self.channel_center_idx

        # --- Stratigraphy & facies bookkeeping ---
        self.stratigraphy: List[List[Layer]] = [[] for _ in range(self.nx)]
        self.cumulative_thickness: Dict[Facies, np.ndarray] = {
            f: np.zeros(self.nx, dtype=float) for f in Facies
        }

        self.current_time_yr: float = 0.0

        # --- 2-D stratigraphic grid (nz × nx, int8 facies codes) ---
        #   Each cell stores the facies code of the last sediment deposited
        #   in that (elevation, cross-valley position) cell.
        #   Row 0 = z_datum (lowest); row nz-1 = z_datum + (nz-1)*dz.
        #   Code 0 = no deposit (air or below initial surface).
        self._z_datum: float = 0.0
        self._grid_nz: int = int(self.cfg.z_max_estimate / self.cfg.dz) + 4
        self.strat_grid = np.zeros((self._grid_nz, self.nx), dtype=np.int8)
        self.initial_elevation: np.ndarray = self.elevation.copy()

        # Only track bankfull-depth of initial silt alluvial fill.
        # The 1m of additional substrate is consolidated bedrock.
        self.cumulative_thickness[Facies.OVERBANK_SILT] += self.cfg.bankfull_depth

        # Sub-grid sediment accumulator (rows 1-2 = facies codes).
        # Tracks per-column per-facies thickness not yet committed to grid.
        self._subgrid_accum = np.zeros((3, self.nx), dtype=float)

        # Track the elevation at which uncommitted sub-grid sediment starts
        # (the base of the accumulator column).  Updated when material is
        # flushed to the grid.
        self._subgrid_base_z = self.elevation.copy()

        # --- Channel-deposit tracking (Ref [1] Sec 3.3) ---
        self._deposit_counter: int = 0
        self._active_deposit: Optional[ChannelDeposit] = self._start_new_deposit()
        self.completed_deposits: List[ChannelDeposit] = []
        self.avulsion_count: int = 0  # track total avulsions

        # --- Channel bed reference elevation ---
        # Tracks the current channel floor as a scalar.  Incremented only by
        # CHANNEL_AGGRADATION_RATE so the channel does not runaway upward
        # due to the elevation array being inflated by repeated sand fills.
        self._channel_bed_z: float = 0.0  # set properly by _incise_channel()

        # Sub-cell lateral migration surplus (m).  Accumulates the fractional
        # part of migration distance that did not complete a full cell width
        # in the previous time step, preventing quantization stall when the
        # annual rate is smaller than one grid cell width.
        self._migration_surplus_m: float = 0.0

        # Pending avulsion record: set inside _execute_avulsion* before the
        # channel moves; consumed by _save_frame into SimulationHistory.
        self._pending_avulsion: Optional[dict] = None

        # Incise the initial channel to bankfull depth below surface.
        self._incise_channel()

    # -----------------------------------------------------------------
    # 2-D grid painter (vectorized)
    # -----------------------------------------------------------------

    def _paint_grid_batch(
        self, col_indices: np.ndarray,
        z_bot: np.ndarray, z_top: np.ndarray, facies_code: int
    ):
        """Paint a batch of columns in the 2-D stratigraphic grid.

        Parameters
        ----------
        col_indices : (N,) int array -- x column indices to paint.
        z_bot : (N,) float array -- bottom elevation of the new layer per column.
        z_top : (N,) float array -- top elevation of the new layer per column.
        facies_code : int -- Facies code to stamp into the painted cells.

        The method is fully vectorised using numpy fancy indexing so the inner
        loop iterates only over the small vertical extent of a single time-step
        layer (typically 1-2 cells at dz = 0.10 m).
        """
        if col_indices.size == 0:
            return
        iz0 = np.maximum(
            0,
            np.floor((z_bot - self._z_datum) / self.cfg.dz).astype(np.intp),
        )
        iz1 = np.minimum(
            self._grid_nz,
            np.ceil((z_top - self._z_datum) / self.cfg.dz).astype(np.intp) + 1,
        )
        max_delta = int(np.max(iz1 - iz0)) if col_indices.size else 0
        for delta in range(max_delta):
            valid = (iz0 + delta) < iz1
            if not np.any(valid):
                break
            self.strat_grid[iz0[valid] + delta, col_indices[valid]] = facies_code

    # -----------------------------------------------------------------

    def _initialize_topography(self) -> np.ndarray:
        """Flat valley-floor initial condition.

        Returns a flat surface at bankfull_depth above the grid datum,
        representing an initial alluvial fill of floodplain sediment.
        Bedrock is the grid boundary (bottom at z_datum, sides at
        valley edges) rather than an internal surface.
        """
        return np.full(self.nx, self.cfg.bankfull_depth + 1.0)

    def _start_new_deposit(self) -> ChannelDeposit:
        """Initiate a fresh channel-deposit body and assign a new ID."""
        self._deposit_counter += 1
        return ChannelDeposit(
            deposit_id=self._deposit_counter,
            start_yr=self.current_time_yr,
            sand_per_column=np.zeros(self.nx, dtype=float),
            dx=self.cfg.dx,
        )

    # -----------------------------------------------------------------
    # Channel geometry helpers
    # -----------------------------------------------------------------

    def _channel_bounds(self) -> Tuple[int, int]:
        """Return (left, right) column indices of the active channel."""
        left  = max(0, self.channel_center_idx - self.channel_half_width_cells)
        right = min(self.nx, self.channel_center_idx + self.channel_half_width_cells + 1)
        return left, right

    def _distance_to_channel(self) -> np.ndarray:
        """Absolute distance (m) from every column to the channel centre."""
        return np.abs(self.x - self.channel_center_idx * self.cfg.dx)

    # -----------------------------------------------------------------
    # Paleoclimate module (Ref [1] Experiments 2 & 7; Ref [2] Fig 9)
    # -----------------------------------------------------------------

    def _update_paleoclimate(self):
        """Update time-dependent channel dimensions and aggradation rate.

        When enable_paleoclimate is True, the model looks up the current
        model year in the paleoclimate schedule and multiplies base values
        by the specified ratios.

        Scientific basis (Ref [2] Figure 9):
          During wetter climate periods, discharge increases, leading to
          wider channels and higher aggradation rates.  During drier
          periods, channels narrow and aggradation slows.  Temporally
          averaged rates match the steady-state scenario so total
          floodplain aggradation is conserved.

        To replicate a shift from braided to meandering channel during
        climate change, the width-to-depth ratio can evolve through
        the schedule (Ref [2]: "channel width-to-depth ratio was set
        to evolve from 90:3 to 50:3").
        """
        if not self.cfg.enable_paleoclimate:
            return

        for entry in self.cfg.paleoclimate_schedule:
            if entry["start_yr"] <= self.current_time_yr < entry["end_yr"]:
                self._active_bankfull_width   = self.cfg.bankfull_width  * entry["width_ratio"]
                self._active_bankfull_depth   = self.cfg.bankfull_depth  * entry["depth_ratio"]
                self._active_aggradation_rate = self.cfg.channel_aggradation_rate * entry["aggrad_ratio"]
                self.channel_half_width_cells = max(
                    1, int(0.5 * self._active_bankfull_width / self.cfg.dx)
                )
                return

    # -----------------------------------------------------------------
    # Stochastic flood hydrology (Ref [2] Sec Flood hydrology)
    # -----------------------------------------------------------------

    def _sample_flood_intensity(self) -> float:
        """Sample annual flood-intensity multiplier from a lognormal pdf.

        The lognormal distribution is positive-valued and reproduces the
        right-skewed flood frequency curves observed in natural rivers.
        The coefficient of variation (CV) is tuneable; higher CV produces
        occasional very large floods.

        Ref [2]: "The magnitude of the regime is sampled randomly from a
        synthetic probability distribution."

        The parameters mu and sigma are chosen so that E[X] = 1.0 and
        Var[X] = CV^2, ensuring the mean flood intensity equals 1.
        """
        cv = max(1e-6, self.cfg.discharge_cv)
        sigma2 = np.log(1.0 + cv * cv)
        sigma = np.sqrt(sigma2)
        mu = -0.5 * sigma2  # ensures E[X] = 1.0
        return float(self.rng.lognormal(mean=mu, sigma=sigma))

    # -----------------------------------------------------------------
    # Meander sequence with persistent direction (Ref [2] Sec Meander
    # sequence selection and lateral migration)
    # -----------------------------------------------------------------

    def _bank_erosion_rate(self) -> float:
        """Bank-erosion rate that increases with meander amplitude.

        Larger meanders migrate faster: the rate ramps linearly from
        0.5x base rate at zero amplitude to 2.0x at the maximum
        cutoff amplitude.
        """
        max_amp = max(1, self.cfg.max_meander_amplitude_cells)
        a_norm = min(self._meander_amplitude_cells / max_amp, 1.0)
        factor = 0.5 + 1.5 * a_norm
        return self.cfg.base_migration_rate * factor

    def _migrate_channel(self, flood_intensity: float):
        """Migrate the channel in the current meander-sequence direction.

        Migration distance scales with bank-erosion rate, flood intensity,
        and the time step.  The direction persists for the entire meander
        sequence (Ref [2]: "the direction is selected randomly, and the
        meandering channel will migrate in this direction").

        As the channel translates laterally, newly-swept columns are
        eroded down to channel bed and then filled with CHANNEL_SAND
        across the full bankfull depth (point-bar / lateral accretion).
        This matches the MATLAB original: x(z-cD+1:z, counterW-1) = 2.
        """
        rate = self._bank_erosion_rate()
        migration_m = rate * flood_intensity * self.cfg.dt_yr + self._migration_surplus_m
        migration_cells = int(migration_m / self.cfg.dx)          # floor (directional)
        self._migration_surplus_m = migration_m - migration_cells * self.cfg.dx  # carry remainder

        if migration_cells == 0:
            return

        old_left, old_right = self._channel_bounds()

        new_idx = self.channel_center_idx + self._meander_direction * migration_cells
        new_idx = int(np.clip(
            new_idx,
            self.channel_half_width_cells,
            self.nx - self.channel_half_width_cells - 1,
        ))
        self.channel_center_idx = new_idx

        new_left, new_right = self._channel_bounds()

        # Identify columns swept by migration (entered channel belt).
        swept = []
        for c in range(new_left, new_right):
            if c < old_left or c >= old_right:
                swept.append(c)

        if swept:
            # Use the tracked channel-bed scalar (not the elevation array)
            # so that repeatedly sweeping the same column does not compound
            # sand fills on top of each other, causing elevation runaway.
            channel_bed = self._channel_bed_z
            bank_top = channel_bed + self._active_bankfull_depth

            for c in swept:
                # Erode column down to channel bed (like MATLAB).
                self.elevation[c] = channel_bed
                # Clear any stale sub-grid accumulation from prior overbank
                # deposition.  _add_col_layer only resets _subgrid_base_z
                # when the accumulator is empty; if any silt residual remains
                # the base_z stays at the old floodplain level and sand gets
                # painted at the wrong (too-high) elevation in strat_grid.
                self._subgrid_accum[:, c] = 0.0
                # Fill with sand from channel bed to bank-top at bankfull depth.
                self._add_col_layer(c, Facies.CHANNEL_SAND, self._active_bankfull_depth)
                # Record swept columns in the active deposit body so that
                # width_m spans the full meander belt, not just the current
                # channel footprint.
                if self._active_deposit is not None:
                    self._active_deposit.sand_per_column[c] += self._active_bankfull_depth

        # Track how far this meander has moved from its origin.
        self._meander_amplitude_cells = abs(
            self.channel_center_idx - self._meander_origin_idx
        )

    def _add_col_layer(self, col: int, facies: Facies, thickness: float):
        """Add a layer of given facies to a single column."""
        if thickness <= 0.0:
            return
        if np.sum(self._subgrid_accum[1:, col]) < 1e-9:
            self._subgrid_base_z[col] = self.elevation[col]
        self.elevation[col] += thickness
        self.cumulative_thickness[facies][col] += thickness
        self.stratigraphy[col].append(
            Layer(facies=facies, thickness=thickness, age_yr=self.current_time_yr)
        )
        self._subgrid_accum[int(facies), col] += thickness

    # -----------------------------------------------------------------
    # Channel incision (only at avulsion / new location)
    # -----------------------------------------------------------------

    def _incise_channel(self):
        """Incise channel to bankfull depth below the local surface.

        Called only when the channel arrives at a new location
        (avulsion).  Sets the channel bed to bankfull_depth below the
        mean surface elevation of the channel columns themselves
        (i.e. the local floodplain the channel just landed on).
        This avoids deep incision when the channel moves to a low
        area far from high-elevation flanks.
        """
        left, right = self._channel_bounds()

        # Reference = local surface where the channel now sits.
        ref_elev = float(np.mean(self.elevation[left:right]))

        target_bed = ref_elev - self._active_bankfull_depth
        if self.cfg.use_bedrock_baselevel:
            target_bed = max(target_bed, self._z_datum)

        self.elevation[left:right] = np.minimum(
            self.elevation[left:right], target_bed
        )
        # Reset the sub-grid accumulator for all incised columns so that
        # subsequent sand (from channel aggradation) is painted starting at
        # the correct (incised) elevation, not at the stale floodplain base_z.
        self._subgrid_accum[:, left:right] = 0.0
        self._subgrid_base_z[left:right] = self.elevation[left:right]
        # Record the new channel-bed reference elevation.
        self._channel_bed_z = target_bed

    def _deposit_channel_aggradation(self, flood_intensity: float):
        """Deposit channel-belt sand in the active channel zone.

        Ref [2] Sec Channel & floodplain sedimentation: "The vertical
        distance the channel is aggraded during a single time interval is
        a linear function of the number of floods for that interval."
        """
        left, right = self._channel_bounds()
        deposit = self._active_aggradation_rate * flood_intensity * self.cfg.dt_yr
        self._add_uniform_layer(left, right, Facies.CHANNEL_SAND, deposit)
        # Advance the channel-bed reference so lateral sweeps use the
        # correct current bed level rather than re-reading the elevation array.
        self._channel_bed_z += deposit

        # Update the active channel-deposit body.
        if self._active_deposit is not None:
            self._active_deposit.sand_per_column[left:right] += deposit

    # -----------------------------------------------------------------
    # Overbank & levee deposition (Ref [2] Sec Channel & floodplain
    # sedimentation, Figure 5)
    # -----------------------------------------------------------------

    def _compute_max_flood_width(self, flood_intensity: float) -> float:
        """Maximum lateral flood extent as a function of discharge.

        Ref [2] Figure 5: "The relationship between relative flood
        discharge and flood width."  Larger floods inundate wider areas.
        Power-law relationship:
            wMAX = VALLEY_WIDTH * min(1, Q^exponent)
        So an average flood (Q ~ 1) produces wMAX ~ valley_width, while
        smaller floods restrict deposition to a narrower zone.
        """
        relative_q = max(flood_intensity, 0.01)
        w_frac = min(1.0, relative_q ** self.cfg.flood_width_exponent)
        return self.cfg.valley_width * w_frac

    def _deposit_overbank_and_levees(self, flood_intensity: float):
        """Deposit overbank mud (exponential decay) and levee silt.

        Theory (Ref [2] Sec Channel & floodplain sedimentation):
          The deposition rate decays exponentially with distance from the
          channel, controlled by exponent b.  The maximum lateral extent
          of deposition varies with flood discharge (wMAX).

        Overbank equation:
          d(x) = d0 * exp(-x / b)    for  x <= wMAX/2
          d(x) = 0                    for  x >  wMAX/2

        Levee deposition is partitioned from the overbank profile using
        an additional exponential weight concentrated near the channel
        margins.
        """
        left, right = self._channel_bounds()
        dist = self._distance_to_channel()

        # Flood-width-dependent maximum lateral deposition extent.
        w_max = self._compute_max_flood_width(flood_intensity)
        half_w_max = 0.5 * w_max

        # Overbank deposition rate matches channel aggradation rate near
        # the channel and decays into the floodplain.  This ensures the
        # floodplain surface keeps pace with channel-bed rise, producing
        # 10-20 m of net aggradation over 10 kyr as observed in nature.
        base_overbank = (
            1.0 * self._active_aggradation_rate * flood_intensity * self.cfg.dt_yr
        )
        overbank_profile = base_overbank * np.exp(
            -dist / self.cfg.overbank_decay_exponent
        )

        # Truncate deposition beyond maximum flood width.
        overbank_profile[dist > half_w_max] = 0.0

        # No overbank within the active channel.
        overbank_profile[left:right] = 0.0

        # Partition into levee silt and floodplain mud.
        levee_weight = np.exp(-dist / max(self.cfg.levee_width, self.cfg.dx))
        levee_profile = self.cfg.levee_fraction * overbank_profile * levee_weight
        mud_profile = np.maximum(overbank_profile - levee_profile, 0.0)

        # All overbank deposits are silt (combined levee + floodplain).
        self._add_spatial_layer(Facies.OVERBANK_SILT, mud_profile + levee_profile)

    # -----------------------------------------------------------------
    # Crevasse splays
    # -----------------------------------------------------------------

    def _deposit_crevasse_splay(self, flood_intensity: float):
        """Stochastic crevasse event; deposits a lobe on one overbank side.

        Splays produce a Gaussian-shaped deposit centred on the levee
        fringe.  Thickness scales with flood magnitude.
        """
        if self.rng.random() > self.cfg.splay_probability:
            return

        center = self.channel_center_idx
        side = self.rng.choice([-1, 1])

        splay_center = center + side * max(2, self.channel_half_width_cells + 1)
        splay_center = int(np.clip(splay_center, 0, self.nx - 1))

        sigma_cells = max(1.5, 0.25 * self.cfg.levee_width / self.cfg.dx)
        idx = np.arange(self.nx)
        shape = np.exp(-0.5 * ((idx - splay_center) / sigma_cells) ** 2)

        peak = 0.6 * self._active_aggradation_rate * flood_intensity * self.cfg.dt_yr
        splay_profile = peak * shape

        left, right = self._channel_bounds()
        splay_profile[left:right] = 0.0

        self._add_spatial_layer(Facies.OVERBANK_SILT, splay_profile)

    # -----------------------------------------------------------------
    # Process-based avulsion (Ref [2] Fig 6, Sec Process-based avulsions)
    # -----------------------------------------------------------------

    def _compute_superelevation(self) -> float:
        """Channel-bed elevation above mean nearby floodplain surface.

        Compares the channel bed to the mean floodplain elevation within
        a local neighbourhood (±500 m) rather than the global minimum.
        This prevents distant low-lying valley margins from dominating,
        which would make the channel appear permanently perched.
        """
        left, right = self._channel_bounds()
        channel_bed = float(np.mean(self.elevation[left:right]))

        chan_centre = (left + right) // 2
        half_win = max(1, int(round(500.0 / self.cfg.dx)))
        lo = max(self.channel_half_width_cells, chan_centre - half_win)
        hi = min(self.nx - self.channel_half_width_cells, chan_centre + half_win)

        fp_left  = self.elevation[lo:left]
        fp_right = self.elevation[right:hi]
        fp_near  = np.concatenate([fp_left, fp_right])

        if fp_near.size == 0:
            return 0.0

        return channel_bed - float(np.mean(fp_near))

    def _check_process_based_avulsion(self, flood_intensity: float) -> bool:
        """Avulsion when the channel bed is locally perched above nearby floodplain.

        Triggers only when the local superelevation (channel bed minus mean
        floodplain within ±500 m) exceeds one bankfull depth, indicating the
        channel is genuinely elevated above its immediate surroundings.  The
        annual probability scales with flood magnitude so large floods are more
        likely to drive the belt to a new position.
        """
        superelev = self._compute_superelevation()
        if superelev <= self.cfg.bankfull_depth:
            return False

        # Find lowest floodplain point, excluding a buffer around the
        # current channel so the avulsion actually relocates the river.
        margin = self.channel_half_width_cells
        left, right = self._channel_bounds()
        buffer_cells = max(margin * 3, int(200.0 / self.cfg.dx))
        fp_elev = np.full(self.nx, np.inf)
        fp_elev[margin:self.nx - margin] = self.elevation[margin:self.nx - margin]
        exclude_l = max(0, left - buffer_cells)
        exclude_r = min(self.nx, right + buffer_cells)
        fp_elev[exclude_l:exclude_r] = np.inf
        if not np.any(fp_elev < np.inf):
            return False
        lowest_idx = int(np.argmin(fp_elev))

        # Annual probability scales with flood intensity.
        flood_factor = float(np.clip(flood_intensity, 0.0, 5.0))
        prob = self.cfg.process_avulsion_prob * flood_factor * self.cfg.dt_yr
        if self.rng.random() > prob:
            return False

        self._execute_avulsion_to_lowest(lowest_idx)
        return True

    # -----------------------------------------------------------------
    # Upstream probability-based avulsion (Ref [2] Sec Channel cutoffs
    # and probability-based avulsions)
    # -----------------------------------------------------------------

    def _check_upstream_avulsion(self) -> bool:
        """Upstream avulsion independent of local superelevation.

        Ref [2]: "Probability-based avulsions simulate those that occur
        upstream of the modelled cross-section and are not influenced by
        the local environment.  In this case, the post-avulsion location
        is selected randomly from any position along the lowest elevation
        level at the time the avulsion is triggered."
        """
        if self.rng.random() > self.cfg.upstream_avulsion_prob * self.cfg.dt_yr:
            return False

        self._execute_avulsion(avulsion_type="upstream")
        return True

    # -----------------------------------------------------------------
    # Avulsion execution helpers
    # -----------------------------------------------------------------

    def _execute_avulsion_to_lowest(self, target_idx: int):
        """Relocate channel to the lowest floodplain point.

        Used by process-based avulsions: the channel incises at the
        globally lowest floodplain location.
        """
        old_left, old_right = self._channel_bounds()
        fill = self.cfg.oxbow_infill_rate * self.cfg.dt_yr
        self._add_uniform_layer(old_left, old_right, Facies.OVERBANK_SILT, fill)

        self._finalise_active_deposit()

        margin = self.channel_half_width_cells
        target_idx = int(np.clip(target_idx, margin, self.nx - margin - 1))
        if abs(target_idx - self.channel_center_idx) > self.channel_half_width_cells:
            # Record trigger location before the channel moves.
            self._pending_avulsion = {
                "trigger_cx_m": self.channel_center_idx * self.cfg.dx,
                "trigger_elev": float(self.elevation[self.channel_center_idx]),
            }
            self.channel_center_idx = target_idx

        self._initiate_meander_sequence()
        self._incise_channel()
        self._active_deposit = self._start_new_deposit()
        self.avulsion_count += 1

    def _execute_avulsion(self, avulsion_type: str = "process-based"):
        """Relocate the channel after an avulsion event.

        For process-based avulsions, the new location is the nearest
        topographic low within the search radius.  For upstream avulsions,
        it is sampled from the full valley at the lowest elevation band.

        In both cases:
          1. Mark the old channel belt with oxbow-mud infill.
          2. Finalise the current channel deposit.
          3. Start a new meander sequence at the new location.
        """
        # Mark old belt as abandoned (oxbow).
        old_left, old_right = self._channel_bounds()
        fill = self.cfg.oxbow_infill_rate * self.cfg.dt_yr
        self._add_uniform_layer(old_left, old_right, Facies.OVERBANK_SILT, fill)

        # Finalise the current deposit.
        self._finalise_active_deposit()

        # Select new channel position.
        margin = self.channel_half_width_cells
        if avulsion_type == "process-based":
            # Nearest topographic low within search radius.
            search_cells = max(
                3, int(0.5 * self.cfg.avulsion_search_radius / self.cfg.dx)
            )
            s0 = max(margin, self.channel_center_idx - search_cells)
            s1 = min(self.nx - margin - 1, self.channel_center_idx + search_cells)
            target = int(np.argmin(self.elevation[s0:s1]) + s0)
        elif avulsion_type == "upstream":
            # Random position at the lowest-elevation band.
            elev_min = np.min(self.elevation)
            low_band = np.where(self.elevation <= elev_min + 1.0)[0]
            if low_band.size == 0:
                low_band = np.arange(margin, self.nx - margin)
            target = int(self.rng.choice(low_band))
        else:
            target = self.channel_center_idx

        margin = self.channel_half_width_cells
        target = int(np.clip(target, margin, self.nx - margin - 1))
        if abs(target - self.channel_center_idx) <= self.channel_half_width_cells:
            self._initiate_meander_sequence()
            return

        # Record trigger location before the channel moves.
        self._pending_avulsion = {
            "trigger_cx_m": self.channel_center_idx * self.cfg.dx,
            "trigger_elev": float(self.elevation[self.channel_center_idx]),
        }
        self.channel_center_idx = target
        self._initiate_meander_sequence()
        self._incise_channel()
        self._active_deposit = self._start_new_deposit()
        self.avulsion_count += 1

    # -----------------------------------------------------------------
    # Meander-sequence termination (cutoffs & probability; Ref [2] Fig 8)
    # -----------------------------------------------------------------

    def _check_meander_termination(self) -> bool:
        """Evaluate whether the current meander sequence should end.

        Termination probability increases as meander amplitude approaches
        the MEAN meander size.  On neck or chute cutoff the channel snaps
        back to its position at the start of the meander (meander origin).
        """
        mean_amp = max(1, self.cfg.mean_meander_amplitude_cells)
        a_ratio = min(self._meander_amplitude_cells / mean_amp, 2.0)

        # Neck cutoff: probability ramps as amplitude approaches mean.
        neck_prob = (
            self.cfg.meander_terminate_prob
            * self.cfg.neck_cutoff_fraction
            * (a_ratio ** 2)  # quadratic ramp peaking near mean
        )

        # Chute cutoff: modest baseline probability.
        chute_prob = (
            self.cfg.meander_terminate_prob * self.cfg.chute_cutoff_fraction
        )

        # Probability-based avulsion component (explicit fraction, independent
        # of neck/chute).  The remainder of meander terminations are simple
        # resets with no deposit split.
        avulsion_prob = (self.cfg.meander_terminate_prob
                         * self.cfg.prob_avulsion_fraction)

        total_prob = neck_prob + chute_prob + avulsion_prob

        if self.rng.random() > total_prob:
            return False

        # Determine which termination mode fired.
        r = self.rng.random() * total_prob
        if r < neck_prob:
            mode = "neck_cutoff"
        elif r < neck_prob + chute_prob:
            mode = "chute_cutoff"
        else:
            mode = "prob_avulsion"

        if mode == "prob_avulsion":
            self._execute_avulsion(avulsion_type="upstream")
        else:
            # Cutoff: mark old belt as oxbow, snap channel back to
            # meander origin.  The deposit remains continuous — only
            # avulsions split deposits.  No incision at cutoff.
            old_left, old_right = self._channel_bounds()
            fill = self.cfg.oxbow_infill_rate * self.cfg.dt_yr
            self._add_uniform_layer(old_left, old_right, Facies.OVERBANK_SILT, fill)
            margin = self.channel_half_width_cells
            origin = int(np.clip(
                self._meander_origin_idx, margin, self.nx - margin - 1
            ))
            self.channel_center_idx = origin
            self._initiate_meander_sequence()

        return True

    def _initiate_meander_sequence(self):
        """Begin a new meander sequence with random direction.

        Ref [2]: "The meander direction is selected randomly."
        """
        self._meander_direction = self.rng.choice([-1, 1])
        self._meander_amplitude_cells = 0
        self._meander_origin_idx = self.channel_center_idx
        self._migration_surplus_m = 0.0  # reset surplus on new sequence

    # -----------------------------------------------------------------
    # Volume-based subsidence (Ref [2] Sec Subsidence)
    # -----------------------------------------------------------------

    def _apply_subsidence(self):
        """Apply accommodation by volume-based subsidence + lateral tilt.

        Ref [2] Sec Subsidence: "The subsidence rate is based on two
        criteria: the volume of compactable sediment per unit of floodplain
        width and the total volume of sediment above the compactable
        sediment."

        Implementation:
          subsidence_rate = coeff * total_compactable_thickness
          rate capped at subsidence_max_rate (0.5 mm/yr in Ref [2]).

        Plus a differential tilt component that creates asymmetric
        accommodation (e.g., tectonic tilting of the basin).
        """
        dt = self.cfg.dt_yr

        # Use the effective compactable column: the lesser of current column
        # height and total cumulative thickness (substrate below the fill
        # is consolidated and does not contribute to compaction).
        mud_cum = self.cumulative_thickness[Facies.OVERBANK_SILT]
        sand_cum = self.cumulative_thickness[Facies.CHANNEL_SAND]
        total_cum = np.maximum(mud_cum + sand_cum, 1e-6)
        column_height = np.maximum(self.elevation - self._z_datum, 0.0)
        effective_column = np.minimum(column_height, total_cum)

        # Weight mud at 1.0, sand at 0.3 (sand is less compactable).
        mud_frac = mud_cum / total_cum
        sand_frac = sand_cum / total_cum
        compactable = effective_column * (mud_frac + 0.3 * sand_frac)

        rate = self.cfg.subsidence_coeff * compactable
        rate = np.minimum(rate, self.cfg.subsidence_max_rate)

        self.elevation -= rate * dt

        # Differential tilt.
        x_norm = (self.x - self.centerline_x) / max(self.centerline_x, self.cfg.dx)
        self.elevation -= self.cfg.subsidence_tilt_rate * x_norm * dt

    # -----------------------------------------------------------------
    # Facies-dependent compaction
    # -----------------------------------------------------------------

    def _apply_compaction(self):
        """First-order facies-dependent compaction.

        Uses the effective column (min of height above datum and total
        cumulative thickness) partitioned by facies ratios.  Self-limiting:
        as compaction reduces the column, the rate decreases naturally.
        """
        mud_cum = self.cumulative_thickness[Facies.OVERBANK_SILT]
        sand_cum = self.cumulative_thickness[Facies.CHANNEL_SAND]
        total_cum = np.maximum(mud_cum + sand_cum, 1e-6)
        column_height = np.maximum(self.elevation - self._z_datum, 0.0)
        effective_column = np.minimum(column_height, total_cum)

        mud_effective = effective_column * (mud_cum / total_cum)
        sand_effective = effective_column * (sand_cum / total_cum)

        dt = self.cfg.dt_yr
        compaction = (
            self.cfg.compaction_coeff_mud  * mud_effective
            + self.cfg.compaction_coeff_sand * sand_effective
        ) * dt

        self.elevation -= compaction

    # -----------------------------------------------------------------
    # Hillslope diffusion (optional relief smoothing)
    # -----------------------------------------------------------------

    def _apply_hillslope_diffusion(self):
        """Smooth topographic scarps via linear hillslope diffusion.

        Solves the 1-D diffusion equation  dz/dt = K * d²z/dx²  using an
        explicit forward-difference scheme with zero-flux (Neumann) boundary
        conditions at both valley walls.  The active channel footprint is
        shielded -- its geometry is controlled by hydraulic processes, not
        hillslope creep.

        Numerical stability
        -------------------
        The explicit scheme requires the diffusion number  r = K*dt/dx² ≤ 0.5.
        Rather than asking the user to worry about this, the method auto-computes
        the minimum number of internal sub-steps so that r_sub ≤ 0.45 for any K
        the user supplies.  For the target range K = 0.001-0.01 with dx = 10 m
        and dt = 1 yr, r ≈ 1e-5 – 1e-4, so a single sub-step always suffices.

        Facies simplification
        ---------------------
        Material diffusing downslope is classified as OVERBANK_SILT regardless
        of the donor facies (reworked sediment loses its original identity).
        Donor columns have their cumulative_thickness reduced proportionally
        across the two facies.  Previously committed strat_grid cells are
        intentionally not un-painted; the renderer already clips anything above
        the current surface to white, so eroded cells simply disappear from view.
        """
        if not self.cfg.hillslope_diffusion or self.cfg.hillslope_K <= 0.0:
            return

        dx2   = self.cfg.dx ** 2
        dt    = self.cfg.dt_yr

        # Sub-steps: keep r = K*dt_sub/dx² ≤ 0.45 for unconditional stability.
        r_full = self.cfg.hillslope_K * dt / dx2
        n_sub  = max(1, int(np.ceil(r_full / 0.45)))
        dt_sub = dt / n_sub
        r_sub  = self.cfg.hillslope_K * dt_sub / dx2

        # Shield active channel columns -- hydraulics, not hillslope creep.
        left_ch, right_ch = self._channel_bounds()
        shield = np.zeros(self.nx, dtype=bool)
        shield[left_ch:right_ch] = True

        elev_start = self.elevation.copy()

        for _ in range(n_sub):
            z = self.elevation
            # Central-difference Laplacian; zero-flux ghost cells at walls.
            lap = np.empty(self.nx)
            lap[0]    = z[1]  - z[0]                        # left wall
            lap[1:-1] = z[:-2] - 2.0 * z[1:-1] + z[2:]    # interior
            lap[-1]   = z[-2] - z[-1]                       # right wall

            dz = r_sub * lap
            dz[shield] = 0.0

            self.elevation = np.maximum(self.elevation + dz, self._z_datum)

        # Net change over all sub-steps.
        net_dz = self.elevation - elev_start
        gains  = np.maximum( net_dz, 0.0)   # receiver columns
        losses = np.maximum(-net_dz, 0.0)   # donor columns

        # -- Receiver columns: register gained material as OVERBANK_SILT -----
        gain_mask  = gains > 1e-9
        empty_accum = np.sum(self._subgrid_accum[1:], axis=0) < 1e-9
        # For empty accumulators, anchor base_z to the pre-gain surface so
        # the next flush paints cells starting at the correct depth.
        anchor = gain_mask & empty_accum
        self._subgrid_base_z[anchor] = elev_start[anchor]
        # Add gains to the silt accumulator and cumulative tracker.
        self._subgrid_accum[int(Facies.OVERBANK_SILT)] += gains
        self.cumulative_thickness[Facies.OVERBANK_SILT] += gains

        # -- Donor columns: reduce cumulative thickness proportionally --------
        loss_mask = losses > 1e-9
        silt_cum  = self.cumulative_thickness[Facies.OVERBANK_SILT]
        sand_cum  = self.cumulative_thickness[Facies.CHANNEL_SAND]
        total_cum = np.maximum(silt_cum + sand_cum, 1e-12)
        frac = np.where(loss_mask, np.minimum(losses / total_cum, 1.0), 0.0)
        self.cumulative_thickness[Facies.OVERBANK_SILT] = np.maximum(
            0.0, silt_cum * (1.0 - frac)
        )
        self.cumulative_thickness[Facies.CHANNEL_SAND] = np.maximum(
            0.0, sand_cum * (1.0 - frac)
        )

        # Scale back any pending (un-flushed) accumulator material in donor
        # columns so the next flush does not paint material that was eroded.
        pending = np.sum(self._subgrid_accum[1:], axis=0)  # (nx,)
        for c in np.where(loss_mask & (pending > 1e-9))[0]:
            reduction = min(losses[c], pending[c])
            scale = max(0.0, 1.0 - reduction / pending[c])
            self._subgrid_accum[1:, c] *= scale

        # Clamp _subgrid_base_z to the current surface for all eroded columns.
        # Prevents the next flush from painting strat_grid cells above the
        # newly lowered surface.
        self._subgrid_base_z[loss_mask] = np.minimum(
            self._subgrid_base_z[loss_mask], self.elevation[loss_mask]
        )

    # -----------------------------------------------------------------
    # Channel-deposit finalisation (Ref [1] Sec 3.3)
    # -----------------------------------------------------------------

    def _finalise_active_deposit(self):
        """Close out the current deposit and record it."""
        if self._active_deposit is None:
            return
        self._active_deposit.end_yr = self.current_time_yr
        if self._active_deposit.max_thickness > 0.0:
            self.completed_deposits.append(self._active_deposit)
        self._active_deposit = None

    # -----------------------------------------------------------------
    # Layer bookkeeping
    # -----------------------------------------------------------------

    def _add_uniform_layer(
        self, left: int, right: int, facies: Facies, thickness: float
    ):
        """Add constant-thickness deposit across [left, right) columns."""
        if thickness <= 0.0 or right <= left:
            return
        # Record base-z for columns that had no prior pending sediment.
        cols = np.arange(left, right)
        empty = np.sum(self._subgrid_accum[1:, left:right], axis=0) < 1e-9
        self._subgrid_base_z[cols[empty]] = self.elevation[cols[empty]]

        self.elevation[left:right] += thickness
        self.cumulative_thickness[facies][left:right] += thickness
        for i in range(left, right):
            self.stratigraphy[i].append(
                Layer(facies=facies, thickness=thickness, age_yr=self.current_time_yr)
            )
        # Sub-grid accumulation (painting deferred to _flush_subgrid).
        self._subgrid_accum[int(facies), left:right] += thickness

    def _add_spatial_layer(self, facies: Facies, thickness_profile: np.ndarray):
        """Add spatially variable layer wherever thickness > 0."""
        pos = np.where(thickness_profile > 0.0)[0]
        if pos.size == 0:
            return
        t = thickness_profile[pos]

        # Record base-z for columns that had no prior pending sediment.
        empty = np.sum(self._subgrid_accum[1:, pos], axis=0) < 1e-9
        self._subgrid_base_z[pos[empty]] = self.elevation[pos[empty]]

        self.elevation[pos] += t
        self.cumulative_thickness[facies][pos] += t
        for i in pos:
            self.stratigraphy[i].append(
                Layer(
                    facies=facies,
                    thickness=float(thickness_profile[i]),
                    age_yr=self.current_time_yr,
                )
            )
        # Sub-grid accumulation (painting deferred to _flush_subgrid).
        self._subgrid_accum[int(facies), pos] += t

    # -----------------------------------------------------------------
    # Sub-grid accumulator flush
    # -----------------------------------------------------------------

    def _flush_subgrid(self):
        """Flush sub-grid accumulator: paint cells where total >= dz.

        Uses the tracked base elevation (_subgrid_base_z) to position
        cells correctly in the fixed-z stratigraphic grid.  After
        flushing, the base-z advances upwards.
        """
        dz = self.cfg.dz
        total = np.sum(self._subgrid_accum[1:], axis=0)  # (nx,)

        for c in np.where(total >= dz)[0]:
            base_z = self._subgrid_base_z[c]
            while total[c] >= dz:
                dominant = 1 + int(np.argmax(self._subgrid_accum[1:, c]))
                iz = max(0, int(np.floor((base_z - self._z_datum) / dz)))
                if iz < self._grid_nz:
                    self.strat_grid[iz, c] = dominant
                base_z += dz
                scale = max(0.0, 1.0 - dz / max(total[c], dz))
                self._subgrid_accum[1:, c] *= scale
                total[c] -= dz
            self._subgrid_base_z[c] = base_z

    # -----------------------------------------------------------------
    # Frame capture for animation
    # -----------------------------------------------------------------

    def _save_frame(self, history: SimulationHistory):
        left, right = self._channel_bounds()
        # Consume any pending avulsion record: tag this frame as a post-avulsion
        # frame and store the trigger location captured before the channel moved.
        if self._pending_avulsion is not None:
            history.avulsion_frame_indices.append(len(history.time_yr))
            history.avulsion_trigger_cx_m.append(self._pending_avulsion["trigger_cx_m"])
            history.avulsion_trigger_elev.append(self._pending_avulsion["trigger_elev"])
            self._pending_avulsion = None
        history.time_yr.append(self.current_time_yr)
        history.elevation.append(self.elevation.copy())
        history.channel_center.append(self.channel_center_idx * self.cfg.dx)
        history.grid_snapshots.append(self.strat_grid.copy())
        history.channel_bounds.append((left, right))

    # -----------------------------------------------------------------
    # Main time-step
    # -----------------------------------------------------------------

    def step(self):
        """Execute one model time step.

        Process ordering:
          1.  Paleoclimate update
          2.  Flood-intensity sampling
          3.  Meander-sequence migration (point-bar sand at bankfull depth)
          4.  Channel aggradation (sand lifts channel bed upward)
          5.  Overbank + levee deposition (flood-width-dependent)
          6.  Crevasse splay
          7.  Flush sub-grid accumulator to paint grid cells
          8.  Compaction & subsidence
          9.  Process-based avulsion check (superelevation + distance + flood)
         10.  Upstream avulsion check
         11.  Meander-termination check (cutoffs snap back to origin)

        Channel incision occurs only at avulsion or meander-sequence
        initiation -- not every time step.  The channel is the primary
        driver of aggradation, building up with sand while overbank
        deposits keep pace.
        """
        self._update_paleoclimate()
        flood = self._sample_flood_intensity()

        self._migrate_channel(flood)
        # No per-step erosion: channel aggrades upward.  Incision
        # occurs only at avulsion / meander-sequence initiation.
        self._deposit_channel_aggradation(flood)
        self._deposit_overbank_and_levees(flood)
        self._deposit_crevasse_splay(flood)

        # Flush sub-grid accumulator after all deposition.
        self._flush_subgrid()

        # Compaction and subsidence (after deposition, before avulsion).
        self._apply_compaction()
        self._apply_subsidence()
        # Prevent surface from going below grid datum (bedrock floor).
        self.elevation = np.maximum(self.elevation, self._z_datum)

        # Hillslope diffusion: smooth sharp scarps created by channel
        # migration and avulsion before avulsion checks read the topography.
        self._apply_hillslope_diffusion()

        # Avulsion hierarchy: process-based first, then upstream, then
        # meander termination check.
        avulsed = self._check_process_based_avulsion(flood)
        if not avulsed:
            avulsed = self._check_upstream_avulsion()
        if not avulsed:
            self._check_meander_termination()

        self.current_time_yr += self.cfg.dt_yr

    # -----------------------------------------------------------------
    # Simulation driver
    # -----------------------------------------------------------------

    def run(self) -> SimulationHistory:
        """Run the full simulation and return frame history."""
        history = SimulationHistory()

        save_interval = max(
            self.cfg.dt_yr,
            self.cfg.max_time_yr / max(1, self.cfg.save_frame_count_target),
        )
        next_save = 0.0

        while self.current_time_yr < self.cfg.max_time_yr:
            self.step()

            if self.cfg.plot_mode == "animation" and self.current_time_yr >= next_save:
                self._save_frame(history)
                next_save += save_interval

        # Finalise last active deposit.
        self._finalise_active_deposit()

        # Always capture the very last state so the animation finishes at
        # max_time_yr regardless of where the save-interval clock landed.
        if self.cfg.plot_mode == "animation":
            self._save_frame(history)

        return history


# =====================================================================
# POST-PROCESSING & ANALYSIS
# =====================================================================

def compute_grouped_thickness(
    cumulative_thickness: Dict[Facies, np.ndarray],
) -> Dict[str, np.ndarray]:
    """Group facies into coarse vs fine for first-order seepage analysis.

    Ref [1] Introduction: "two significantly different types of deposits:
    fine-grained floodplain ones composed of clays and silts and coarse-
    grained channel ones composed of sands and gravels."
    """
    mud = cumulative_thickness[Facies.OVERBANK_SILT]
    sand = cumulative_thickness[Facies.CHANNEL_SAND]
    return {
        "mud": mud,
        "sand": sand,
        "channel": cumulative_thickness[Facies.CHANNEL_SAND].copy(),
    }


def summarise_deposits(deposits: List[ChannelDeposit]) -> Dict[str, float]:
    """Compute summary statistics for deposit dimensions.

    Ref [1] Sec 3.3: At the conclusion of each experiment, the
    distributions of each deposit dimension are recorded and summary
    statistics produced.
    """
    if not deposits:
        return {
            "n_deposits": 0,
            "mean_width_m": 0.0, "std_width_m": 0.0,
            "mean_thickness_m": 0.0, "std_thickness_m": 0.0,
            "mean_max_thickness_m": 0.0,
        }
    widths = np.array([d.width_m for d in deposits])
    mean_t = np.array([d.mean_thickness for d in deposits])
    max_t  = np.array([d.max_thickness for d in deposits])
    return {
        "n_deposits": len(deposits),
        "mean_width_m": float(np.mean(widths)),
        "std_width_m": float(np.std(widths)),
        "mean_thickness_m": float(np.mean(mean_t)),
        "std_thickness_m": float(np.std(mean_t)),
        "mean_max_thickness_m": float(np.mean(max_t)),
    }


def fraction_sand_underlain(model: AlluvialModel) -> float:
    """Volumetric fraction of total sediment that is channel sand.

    Computed as:  total channel-sand volume / total sediment volume.
    """
    sand_vol = float(np.sum(
        model.cumulative_thickness[Facies.CHANNEL_SAND]
    ))
    total_vol = float(np.sum(sum(model.cumulative_thickness.values())))
    if total_vol <= 0.0:
        return 0.0
    return sand_vol / total_vol


# =====================================================================
# PLOTTING -- stratigraphic grid renderer
# =====================================================================
#
# Facies colour palette
# ---------------------
# The colour scheme follows standard geological convention:
#   White       -- air / empty cells above the land surface
#   Warm gray   -- below-bedrock (initial substrate)
#   Brown       -- overbank silt (fine-grained floodplain deposits)
#   Orange      -- channel sand (high hydraulic conductivity; seepage risk)
#   Blue        -- active channel position (sand under water)

_FACIES_COLORS = {
    # code : (R, G, B, A)  all in [0, 1]
    0:                          (0.62, 0.46, 0.31, 1.0),  # unfilled sediment fallback -> silt
    int(Facies.OVERBANK_SILT):  (0.55, 0.37, 0.24, 1.0),  # brown
    int(Facies.CHANNEL_SAND):   (0.91, 0.47, 0.13, 1.0),  # orange
}

_BEDROCK_COLOR  = np.array([0.85, 0.83, 0.79, 1.0], dtype=np.float32)
_BLUE_CH_COLOR  = np.array([0.12, 0.44, 0.85, 1.0], dtype=np.float32)


def make_rgba_image(
    grid: np.ndarray,
    elevation: np.ndarray,
    initial_elevation: np.ndarray,
    dz: float,
    z_datum: float,
    channel_left: Optional[int] = None,
    channel_right: Optional[int] = None,
    bankfull_depth: float = 3.0,
) -> Tuple[np.ndarray, float, float]:
    """Convert a 2-D stratigraphic grid into a float32 RGBA image.

    Parameters
    ----------
    grid : (nz, nx) int8 -- facies codes stamped by ``_paint_grid_batch``.
    elevation : (nx,) -- current land-surface elevation (may be below
        initial_elevation if subsidence exceeds aggradation).
    initial_elevation : (nx,) -- initial valley-floor topography = bedrock.
    dz : float -- vertical cell height (m).
    z_datum : float -- elevation at grid row 0 (m).
    channel_left, channel_right : int or None -- active channel column range.
    bankfull_depth : float -- channel depth for the blue overlay (m).

    Returns
    -------
    rgba : (nz, nx, 4) float32 -- ready for ``imshow(origin='lower')``.
    y_min : float -- suggested lower y-axis limit (m).
    y_max : float -- suggested upper y-axis limit (m).

    Masking logic (lower priority overridden by higher):
      1. Default: white (air / above any deposits).
      2. Below grid datum (z_datum): not present in grid.
      3. Between grid bottom and top-of-deposit, code == 0: mud-fallback
         colour (represents fill not yet explicitly tagged in the grid).
      4. Code > 0: facies colour from ``_FACIES_COLORS``.
      5. Crevasse-splay cells: orange/brown checkerboard overrides code-4.
      6. Active channel zone: blue (overrides everything).

    Clipping at the TOP uses the highest cell with code > 0 per column
    (not the current surface elevation), so deposited facies remain visible
    even after strong subsidence lowers the nominal surface below them.
    """
    nz, nx = grid.shape

    # -- Bedrock is the grid boundary (below z_datum). No bedrock inside grid. --
    iz_bedrock = np.zeros(nx, dtype=np.intp)

    # -- Top of deposits per column (highest iz with code > 0) ------------------
    iz_top = np.zeros(nx, dtype=np.intp)
    has_any = np.any(grid > 0, axis=0)  # (nx,) bool
    for ix in np.where(has_any)[0]:
        locs = np.where(grid[:, ix] > 0)[0]
        if locs.size:
            iz_top[ix] = int(locs[-1])

    # Substrate extends up to the initial elevation even where no
    # explicit deposits exist (unfilled cells show the GAP background colour).
    iz_init = np.minimum(
        np.floor((initial_elevation - z_datum) / dz).astype(np.intp),
        nz - 1,
    )
    iz_top = np.maximum(iz_top, iz_init)

    # -- 2-D index masks (broadcastable) ----------------------------------------
    iz_range = np.arange(nz, dtype=np.intp)[:, np.newaxis]  # (nz, 1)
    iz_bed2d = iz_bedrock[np.newaxis, :]                     # (1, nx)
    iz_top2d = iz_top[np.newaxis, :]                         # (1, nx)

    below_bedrock   = iz_range < iz_bed2d                    # (nz, nx) bedrock zone
    above_deposits  = iz_range > iz_top2d                    # (nz, nx) true air
    in_column       = ~below_bedrock & ~above_deposits        # (nz, nx) sediment col

    # -- Build RGBA array -------------------------------------------------------
    # Default: white (air above the deposit column)
    rgba = np.ones((nz, nx, 4), dtype=np.float32)

    # Bedrock zone: warm gray
    rgba[below_bedrock] = _BEDROCK_COLOR

    # Unfilled cells inside the sediment column (code == 0 between bedrock and
    # topmost deposit) represent floodplain sediment not explicitly painted --
    # use the floodplain-mud colour as a background.
    GAP = np.array([0.62, 0.46, 0.31, 1.0], dtype=np.float32)
    rgba[in_column & (grid == 0)] = GAP

    # Explicit-facies cells
    for code, color in _FACIES_COLORS.items():
        if code == 0:
            continue
        mask = in_column & (grid == code)
        rgba[mask] = np.array(color, dtype=np.float32)

    # Active channel: blue, positioned at the *current* elevation so the water
    # surface is always shown correctly (overrides all other colours).
    if channel_left is not None and channel_right is not None:
        for k, ix in enumerate(range(channel_left, channel_right)):
            z_ch_top = float(elevation[ix])
            z_ch_bot = z_ch_top - bankfull_depth
            iz0 = max(0, int((z_ch_bot - z_datum) / dz))
            iz1 = min(nz, int((z_ch_top - z_datum) / dz) + 2)
            if iz1 > iz0:
                rgba[iz0:iz1, ix] = _BLUE_CH_COLOR

    # Clip cells above the current land surface to white (air).
    # Keeps a small margin (+2 cells) so the surface and channel top
    # remain visible despite sub-cell rounding.
    iz_surf = np.minimum(
        nz - 1,
        np.ceil((elevation - z_datum) / dz).astype(np.intp) + 2,
    )
    for ix in range(nx):
        if iz_surf[ix] < nz:
            rgba[iz_surf[ix]:, ix] = [1.0, 1.0, 1.0, 1.0]

    # -- Y-axis extents ---------------------------------------------------------
    y_min = float(np.min(elevation)) - 1.0
    y_max = float(np.max(elevation)) + 3.0

    return rgba, y_min, y_max


def _legend_patches():
    """Return legend handles for the stratigraphic colour legend."""
    import matplotlib.patches as mpatches
    from matplotlib.lines import Line2D
    handles = [
        mpatches.Patch(color="#1C70D9", label="Active channel (sand)"),
        mpatches.Patch(color="#E87822", label="Channel sand"),
        mpatches.Patch(color="#8B5E3C", label="Overbank silt"),
        Line2D([0], [0], linestyle="--", color="black", linewidth=0.9,
               label="Migration path"),
        Line2D([0], [0], linestyle="--", color="#999999", linewidth=0.9,
               label="Avulsion jump"),
        Line2D([0], [0], marker="o", color="black", linewidth=0,
               markersize=6, markerfacecolor="none", markeredgewidth=1.5,
               label="Avulsion trigger"),
    ]
    return handles


def _apply_grid_axes(
    ax,
    rgba: np.ndarray,
    y_min: float,
    y_max: float,
    elevation: np.ndarray,
    initial_elevation: np.ndarray,
    x: np.ndarray,
    dz: float,
    z_datum: float,
    valley_width: float,
    bedrock: Optional[np.ndarray],
    title: str,
):
    """Render a stratigraphic-grid RGBA image onto *ax*.

    Places the image, draws the land surface in black, draws the bedrock
    line (dashed) if present, and applies axis labels and limits.
    """
    nz = rgba.shape[0]
    y_extent_top = z_datum + nz * dz

    ax.imshow(
        rgba,
        origin="lower",
        extent=(0.0, valley_width, z_datum, y_extent_top),
        aspect="auto",
        interpolation="nearest",
    )

    # Land surface -- solid black line.
    ax.plot(x, elevation, color="black", linewidth=1.4, label="Land surface", zorder=5)

    # Bedrock -- dashed gray.
    if bedrock is not None:
        ax.plot(
            x, bedrock, color="#555555", linewidth=0.9,
            linestyle="--", label="Bedrock", zorder=4,
        )

    ax.set_xlim(0.0, valley_width)
    ax.set_ylim(y_min, y_max)
    ax.set_xlabel("Cross-valley distance (m)", fontsize=10)
    ax.set_ylabel("Valley elevation (m)", fontsize=10)
    ax.set_title(title, fontsize=11)

    # Faint computational-grid overlay.
    from matplotlib.ticker import MultipleLocator
    # Vertical lines every dx (horizontal cell width).
    ax.xaxis.set_minor_locator(MultipleLocator(10.0))
    # Horizontal lines every dz (vertical cell height).
    ax.yaxis.set_minor_locator(MultipleLocator(dz))
    # Major ticks at labelled intervals.
    ax.xaxis.set_major_locator(MultipleLocator(500))
    ax.yaxis.set_major_locator(MultipleLocator(2.0))
    # Draw the computational grid very faintly so it does not obscure facies.
    ax.grid(True, which="minor", linewidth=0.15, color="#000000", alpha=0.08)
    ax.grid(True, which="major", linewidth=0.4,  color="#555555", alpha=0.35)


def save_final_plot(model: AlluvialModel):
    """Save the final stratigraphic architecture as a labelled grid figure."""
    stats = summarise_deposits(model.completed_deposits)
    frac  = fraction_sand_underlain(model)

    ch_left, ch_right = model._channel_bounds()
    rgba, y_min, y_max = make_rgba_image(
        grid              = model.strat_grid,
        elevation         = model.elevation,
        initial_elevation = model.initial_elevation,
        dz                = model.cfg.dz,
        z_datum           = model._z_datum,
        channel_left      = ch_left,
        channel_right     = ch_right,
        bankfull_depth    = model._active_bankfull_depth,
    )

    fig, axes = plt.subplots(
        2, 1, figsize=(14, 9), gridspec_kw={"height_ratios": [4, 1]}
    )

    _apply_grid_axes(
        ax                = axes[0],
        rgba              = rgba,
        y_min             = y_min,
        y_max             = y_max,
        elevation         = model.elevation,
        initial_elevation = model.initial_elevation,
        x                 = model.x,
        dz                = model.cfg.dz,
        z_datum           = model._z_datum,
        valley_width      = model.cfg.valley_width,
        bedrock           = model.bedrock,
        title             = (
            f"Alluvial Architecture -- {model.current_time_yr:.0f} yr  "
            f"(seed={model.cfg.random_seed})"
        ),
    )
    axes[0].legend(
        handles=_legend_patches(), loc="upper right",
        fontsize=8, framealpha=0.85,
    )

    # Stats panel.
    ax2 = axes[1]
    ax2.axis("off")
    info = (
        f"Deposits: {stats['n_deposits']}   |   "
        f"Mean width: {stats['mean_width_m']:.0f} m (s={stats['std_width_m']:.0f} m)   |   "
        f"Mean thickness: {stats['mean_thickness_m']:.2f} m   |   "
        f"Max thickness: {stats['mean_max_thickness_m']:.2f} m\n"
        f"Fraction of floodplain underlain by channel sand: {frac:.1%}"
    )
    ax2.text(
        0.03, 0.65, info, transform=ax2.transAxes, fontsize=9,
        verticalalignment="top", fontfamily="monospace",
    )

    fig.tight_layout()
    fig.savefig(model.cfg.final_plot_filename, dpi=160)
    print(f"Saved output plot -> {model.cfg.final_plot_filename}")


def save_animation(model: AlluvialModel, history: SimulationHistory):
    """Save a GIF animation of the evolving stratigraphic architecture.

    Each frame renders the 2-D stratigraphic grid with the active channel
    highlighted in blue.  Visual enhancements:
      - Progress bar along the bottom tracks elapsed simulation time.
      - Large time counter overlay in the top-centre of the plot.
      - Channel migration trail shows recent belt positions as fading dots.
      - Vertical-exaggeration label and L-shaped scale bar help the reader
        interpret the strongly exaggerated cross-section geometry.
    X axis = cross-valley distance (m); Y axis = valley elevation (m).
    """
    if not history.time_yr:
        print("No animation frames captured; skipping animation export.")
        return

    from matplotlib.patches import Rectangle

    n_frames  = len(history.time_yr)
    total_yr  = float(model.cfg.max_time_yr)
    valley_w  = model.cfg.valley_width
    dx        = model.cfg.dx
    dz        = model.cfg.dz

    # Fixed Y limits: datum (0 m) to just above the final surface peak.
    y_min_fixed    = model._z_datum
    final_max_elev = float(np.max(history.elevation[-1]))
    y_max_fixed    = final_max_elev + 3.0
    y_disp_m       = y_max_fixed - y_min_fixed

    # --- Figure layout -------------------------------------------------
    # Main axes + thin progress-bar strip at the bottom.
    FIG_W, FIG_H = 14.0, 7.5
    AX_L, AX_B, AX_W, AX_H = 0.07, 0.10, 0.88, 0.83
    PB_L, PB_B, PB_W, PB_H = 0.07, 0.025, 0.88, 0.040

    # Vertical exaggeration: ratio of m-per-inch in x vs y direction.
    data_w_in = FIG_W * AX_W
    data_h_in = FIG_H * AX_H
    ve_raw    = (valley_w / data_w_in) / (y_disp_m / data_h_in)
    ve_label  = f"V.E. \u2248 {int(round(ve_raw / 10)) * 10}\u00d7"

    # L-shaped scale bar data coordinates (lower-right of plot).
    # Horizontal leg = 500 m; vertical leg = 5 m.
    SB_X0  = valley_w * 0.80          # start x (m)
    SB_DX  = 500.0                    # horizontal span (m)
    SB_Y0  = y_min_fixed + 0.6        # base y (m)
    SB_DY  = 5.0                      # vertical span (m)

    fig = plt.figure(figsize=(FIG_W, FIG_H))
    fig.patch.set_facecolor("white")

    ax    = fig.add_axes([AX_L, AX_B, AX_W, AX_H])
    ax_pb = fig.add_axes([PB_L, PB_B, PB_W, PB_H])
    ax_pb.set_xlim(0.0, total_yr)
    ax_pb.set_ylim(0.0, 1.0)
    ax_pb.axis("off")

    # Progress-bar background track.
    ax_pb.add_patch(Rectangle((0, 0.1), total_yr, 0.8,
                              color="#dddddd", zorder=1, clip_on=False))
    prog_rect = Rectangle((0, 0.1), 0.0, 0.8, color="#2a7ed3",
                          zorder=2, clip_on=False)
    ax_pb.add_patch(prog_rect)
    ax_pb.text(0,        -0.25, "0 yr",
               va="top", ha="left",  fontsize=7, color="#555555")
    ax_pb.text(total_yr, -0.25, f"{int(total_yr):,} yr",
               va="top", ha="right", fontsize=7, color="#555555")

    # Extra frames that hold the final state so the completed simulation
    # is clearly visible before the GIF loops.
    N_HOLD = 20   # ≈ 5 s at fps=4

    # ------------------------------------------------------------------
    # Pre-compute smoothed per-frame migration rate for the dial.
    # Rate for frame fi = |Δchannel_centre| / Δtime since previous frame,
    # zeroed on avulsion frames (jumps ≠ migration).  A weighted 5-point
    # kernel smooths frame-interval noise without distorting trends.
    # ------------------------------------------------------------------
    _cx_arr    = np.array(history.channel_center)  # (n_frames,) m
    _t_arr     = np.array(history.time_yr)          # (n_frames,) yr
    _av_fset   = set(history.avulsion_frame_indices)
    _raw_rates = np.zeros(n_frames)
    for _fi in range(1, n_frames):
        _dt_f = _t_arr[_fi] - _t_arr[_fi - 1]
        if _fi in _av_fset or _dt_f <= 0.0:
            _raw_rates[_fi] = 0.0
        else:
            _raw_rates[_fi] = abs(_cx_arr[_fi] - _cx_arr[_fi - 1]) / _dt_f
    _kern         = np.array([0.05, 0.20, 0.50, 0.20, 0.05])
    _smooth_rates = np.convolve(_raw_rates, _kern, mode="same")
    _smooth_rates[0] = 0.0   # no prior for the first frame

    # Dial max: 99th-percentile of non-zero rates × 1.1, rounded up to 5.
    _nz = _smooth_rates[_smooth_rates > 0.5]
    _dial_max = float(
        max(5.0, np.ceil((
            float(np.percentile(_nz, 99)) * 1.1 if _nz.size else
            model.cfg.base_migration_rate * 2.5
        ) / 5.0) * 5.0)
    )

    # ------------------------------------------------------------------
    # Gauge axes — small persistent overlay, top-right of main axes area.
    # ------------------------------------------------------------------
    _GAUGE_L = AX_L + AX_W - 0.20
    _GAUGE_B = AX_B + AX_H - 0.30
    ax_gauge = fig.add_axes([_GAUGE_L, _GAUGE_B, 0.18, 0.275])

    def _draw_gauge(rate_val: float):
        """Clear and redraw the migration-rate speedometer for one frame."""
        import matplotlib.patches as _mp

        ax_gauge.clear()
        ax_gauge.set_aspect("equal")
        ax_gauge.axis("off")
        ax_gauge.set_xlim(-1.45, 1.45)
        ax_gauge.set_ylim(-0.70, 1.55)
        ax_gauge.set_zorder(15)

        # Rounded white background box.
        ax_gauge.add_patch(_mp.FancyBboxPatch(
            (-1.40, -0.65), 2.80, 2.10,
            boxstyle="round,pad=0.05",
            facecolor="white", edgecolor="#aaaaaa",
            alpha=0.92, linewidth=0.8, zorder=1,
        ))

        _R_OUT = 1.00
        _R_IN  = 0.66

        # Three coloured arc band sections: green / yellow / red.
        def _arc_band(th0: float, th1: float, colour: str) -> None:
            _th  = np.linspace(th0, th1, max(2, int(abs(th1 - th0) * 90)))
            _xs  = np.concatenate([_R_OUT * np.cos(_th),
                                   (_R_IN  * np.cos(_th))[::-1]])
            _ys  = np.concatenate([_R_OUT * np.sin(_th),
                                   (_R_IN  * np.sin(_th))[::-1]])
            ax_gauge.fill(_xs, _ys, color=colour, zorder=2)

        _arc_band(np.pi,           np.pi * 2 / 3, "#3dad3a")   # green  0 – 33 %
        _arc_band(np.pi * 2 / 3,   np.pi / 3,     "#f0b429")   # yellow 33 – 67 %
        _arc_band(np.pi / 3,       0.0,            "#e03d2a")   # red   67 – 100 %

        # Arc outlines and end caps.
        _th_full = np.linspace(np.pi, 0.0, 220)
        ax_gauge.plot(_R_OUT * np.cos(_th_full), _R_OUT * np.sin(_th_full),
                      "-", color="#444444", lw=1.0, zorder=3)
        ax_gauge.plot(_R_IN  * np.cos(_th_full), _R_IN  * np.sin(_th_full),
                      "-", color="#444444", lw=0.7, zorder=3)
        for _te in (0.0, np.pi):
            ax_gauge.plot(
                [_R_IN * np.cos(_te), _R_OUT * np.cos(_te)],
                [_R_IN * np.sin(_te), _R_OUT * np.sin(_te)],
                "-", color="#444444", lw=0.7, zorder=3,
            )

        # Tick marks and labels at 0 %, 25 %, 50 %, 75 %, 100 %.
        for _frac in (0.0, 0.25, 0.50, 0.75, 1.0):
            _tt = np.pi * (1.0 - _frac)          # theta for this fraction
            ax_gauge.plot(
                [_R_OUT * np.cos(_tt), 1.14 * np.cos(_tt)],
                [_R_OUT * np.sin(_tt), 1.14 * np.sin(_tt)],
                "-", color="#333333", lw=0.9, zorder=4,
            )
            _lbl = f"{_dial_max * _frac:.0f}"
            # Nudge the labels at far ends inward so they stay inside xlim.
            _lx = 1.30 * np.cos(_tt)
            _ly = 1.30 * np.sin(_tt)
            ax_gauge.text(_lx, _ly, _lbl,
                          ha="center", va="center",
                          fontsize=5.5, color="#222222", zorder=4)

        # Needle.
        _rfrac    = float(np.clip(rate_val / _dial_max, 0.0, 1.0))
        _needle_th = np.pi * (1.0 - _rfrac)
        ax_gauge.plot(
            [0.0, 0.84 * np.cos(_needle_th)],
            [0.0, 0.84 * np.sin(_needle_th)],
            "-", color="#111111", lw=2.4, solid_capstyle="round", zorder=5,
        )
        # Hub.
        ax_gauge.add_patch(_mp.Circle((0.0, 0.0), 0.075, color="#222222", zorder=6))

        # Numeric readout below the dial.
        ax_gauge.text(0.0, -0.38, f"{rate_val:.1f} m/yr",
                      ha="center", va="center",
                      fontsize=8, fontweight="bold", color="#111111", zorder=6)
        # Title above the arc.
        ax_gauge.text(0.0, 1.50, "Migration Rate",
                      ha="center", va="top",
                      fontsize=7, color="#333333", zorder=6)

    def update(frame_idx: int):
        # Clamp to last real frame for the hold period.
        fi = min(frame_idx, n_frames - 1)
        ax.clear()
        grid      = history.grid_snapshots[fi]
        elev      = history.elevation[fi]
        t_yr      = history.time_yr[fi]
        ch_left, ch_right = history.channel_bounds[fi]

        rgba, _, _ = make_rgba_image(
            grid=grid, elevation=elev,
            initial_elevation=model.initial_elevation,
            dz=dz, z_datum=model._z_datum,
            channel_left=ch_left, channel_right=ch_right,
            bankfull_depth=model.cfg.bankfull_depth,
        )

        _apply_grid_axes(
            ax=ax, rgba=rgba,
            y_min=y_min_fixed, y_max=y_max_fixed,
            elevation=elev, initial_elevation=model.initial_elevation,
            x=model.x, dz=dz, z_datum=model._z_datum,
            valley_width=valley_w, bedrock=model.bedrock,
            title="",
        )

        # ---- Channel path history ------------------------------------
        # Draw the full accumulated channel path from the start of the
        # simulation to the current frame:
        #   - Thin black dashed line for continuous migration segments.
        #   - Thin gray  dashed line for each avulsion jump.
        #   - Open black circle at each avulsion trigger location.
        n_pts = min(fi + 1, len(history.channel_center))

        def _path_y(k: int) -> float:
            """Surface elevation (m) at the channel centre for saved frame k."""
            cx = history.channel_center[k]
            col = min(int(cx / dx), len(history.elevation[k]) - 1)
            return float(history.elevation[k][col])

        # Build O(1) lookup: frame_index -> (trigger_cx_m, trigger_elev).
        _av_info: Dict[int, Tuple[float, float]] = {
            fi_a: (cx_m, tz)
            for fi_a, cx_m, tz in zip(
                history.avulsion_frame_indices,
                history.avulsion_trigger_cx_m,
                history.avulsion_trigger_elev,
            )
        }
        _av_set = set(history.avulsion_frame_indices)

        # Walk through every saved frame up to fi, grouping consecutive
        # migration steps into polylines and splitting at avulsion frames.
        seg_x: List[float] = []
        seg_y: List[float] = []
        for k in range(n_pts):
            cx = history.channel_center[k]
            y  = _path_y(k)

            if k > 0 and k in _av_set:
                # --- Avulsion jump at frame k ---
                # Flush the outgoing migration segment.
                if len(seg_x) >= 2:
                    ax.plot(seg_x, seg_y, "--", color="black",
                            linewidth=0.8, zorder=6, alpha=0.55,
                            solid_capstyle="round")
                # Gray dashed jump line: old surface position -> new position.
                if seg_x:
                    ax.plot([seg_x[-1], cx], [seg_y[-1], y], "--",
                            color="#999999", linewidth=0.9, zorder=6, alpha=0.85,
                            solid_capstyle="round")
                # Open black circle at the avulsion trigger point.
                t_cx, t_y = _av_info[k]
                ax.plot(t_cx, t_y, "o", color="black", markersize=6,
                        zorder=8, markerfacecolor="none", markeredgewidth=1.5)
                # Begin a new migration segment from the post-avulsion position.
                seg_x = [cx]
                seg_y = [y]
            else:
                seg_x.append(cx)
                seg_y.append(y)

        # Draw the final (in-progress) migration segment.
        if len(seg_x) >= 2:
            ax.plot(seg_x, seg_y, "--", color="black",
                    linewidth=0.8, zorder=6, alpha=0.55,
                    solid_capstyle="round")

        # Current channel position: filled black circle.
        if n_pts > 0:
            ax.plot(history.channel_center[n_pts - 1], _path_y(n_pts - 1),
                    "o", color="black", markersize=4, zorder=9)

        # ---- L-shaped scale bar (lower-right) ------------------------
        # Horizontal 500 m leg.
        ax.plot([SB_X0, SB_X0 + SB_DX], [SB_Y0, SB_Y0],
                "-", color="#222222", linewidth=2.0, zorder=8, solid_capstyle="butt")
        # Vertical 5 m leg.
        ax.plot([SB_X0, SB_X0], [SB_Y0, SB_Y0 + SB_DY],
                "-", color="#222222", linewidth=2.0, zorder=8, solid_capstyle="butt")
        # Labels.
        ax.text(SB_X0 + SB_DX / 2, SB_Y0 - 0.35, "500 m",
                ha="center", va="top", fontsize=7.5, color="#222222",
                fontweight="bold", zorder=8)
        ax.text(SB_X0 - 55, SB_Y0 + SB_DY / 2, "5 m",
                ha="right", va="center", fontsize=7.5, color="#222222",
                fontweight="bold", zorder=8, rotation=90)

        # ---- VE + seed annotation (bottom-left inside axes) ----------
        ax.text(
            0.005, 0.012, f"{ve_label}   seed = {model.cfg.random_seed}",
            transform=ax.transAxes, fontsize=8, color="#444444",
            va="bottom", ha="left", fontfamily="monospace", alpha=0.85,
        )

        # ---- Migration rate dial -------------------------------------
        _cur_rate = (
            float(_smooth_rates[fi]) if fi < n_frames else float(_smooth_rates[-1])
        )
        _draw_gauge(_cur_rate)

        # ---- Legend --------------------------------------------------
        ax.legend(
            handles=_legend_patches(), loc="upper left",
            fontsize=7, framealpha=0.85,
        )

        # ---- Large time overlay (top-centre) -------------------------
        ax.text(
            0.5, 0.976,
            f"{t_yr:>8,.0f} yr",
            transform=ax.transAxes,
            fontsize=16, fontweight="bold", fontfamily="monospace",
            ha="center", va="top", color="#111111",
            bbox=dict(boxstyle="round,pad=0.35", fc="white",
                      ec="#aaaaaa", alpha=0.88, lw=0.8),
            zorder=10,
        )

        # ---- Progress-bar update -------------------------------------
        # Turn the bar green during the hold period so it is obvious the
        # simulation has finished.
        prog_rect.set_width(t_yr)
        prog_rect.set_color("#2a9e4e" if frame_idx >= n_frames else "#2a7ed3")
        return []

    anim = animation.FuncAnimation(
        fig, update, frames=n_frames + N_HOLD, repeat=False
    )
    anim.save(model.cfg.animation_filename, writer="ffmpeg", fps=4)
    plt.close(fig)
    print(f"Saved animation -> {model.cfg.animation_filename}")


# =====================================================================
# ENSEMBLE (MONTE-CARLO) MODE  (Ref [1] "run one hundred times")
# =====================================================================

def run_ensemble(cfg: ModelConfig) -> List[Dict[str, float]]:
    """Run the model N times with distinct seeds; return deposit stats.

    Ref [1]: "The alluvial architecture model was run one hundred times
    for each experiment."  This produces distributional estimates of
    deposit width, thickness, and abundance for probabilistic seepage-risk
    assessment.
    """
    all_stats: List[Dict[str, float]] = []

    for i in range(cfg.ensemble_runs):
        run_cfg = ModelConfig(
            valley_width=cfg.valley_width,
            dx=cfg.dx,
            bankfull_width=cfg.bankfull_width,
            bankfull_depth=cfg.bankfull_depth,
            use_bedrock_baselevel=cfg.use_bedrock_baselevel,
            channel_aggradation_rate=cfg.channel_aggradation_rate,
            max_time_yr=cfg.max_time_yr,
            dt_yr=cfg.dt_yr,
            discharge_cv=cfg.discharge_cv,
            base_migration_rate=cfg.base_migration_rate,
            max_meander_amplitude_cells=cfg.max_meander_amplitude_cells,
            mean_meander_amplitude_cells=cfg.mean_meander_amplitude_cells,
            meander_terminate_prob=cfg.meander_terminate_prob,
            neck_cutoff_fraction=cfg.neck_cutoff_fraction,
            chute_cutoff_fraction=cfg.chute_cutoff_fraction,
            prob_avulsion_fraction=cfg.prob_avulsion_fraction,
            overbank_decay_exponent=cfg.overbank_decay_exponent,
            levee_width=cfg.levee_width,
            levee_fraction=cfg.levee_fraction,
            flood_width_exponent=cfg.flood_width_exponent,
            splay_probability=cfg.splay_probability,
            process_avulsion_prob=cfg.process_avulsion_prob,
            avulsion_search_radius=cfg.avulsion_search_radius,
            upstream_avulsion_prob=cfg.upstream_avulsion_prob,
            oxbow_infill_rate=cfg.oxbow_infill_rate,
            subsidence_coeff=cfg.subsidence_coeff,
            subsidence_max_rate=cfg.subsidence_max_rate,
            subsidence_tilt_rate=cfg.subsidence_tilt_rate,
            compaction_coeff_mud=cfg.compaction_coeff_mud,
            compaction_coeff_sand=cfg.compaction_coeff_sand,
            enable_paleoclimate=cfg.enable_paleoclimate,
            paleoclimate_schedule=cfg.paleoclimate_schedule,
            plot_mode="none",
            random_seed=cfg.random_seed + i,
        )

        model = AlluvialModel(run_cfg)
        model.run()

        stats = summarise_deposits(model.completed_deposits)
        stats["sand_fraction"] = fraction_sand_underlain(model)
        all_stats.append(stats)

        if (i + 1) % 10 == 0 or i == 0:
            print(f"  Ensemble run {i + 1}/{cfg.ensemble_runs} complete.")

    return all_stats


def plot_ensemble_results(
    all_stats: List[Dict[str, float]], cfg: ModelConfig
):
    """Plot histograms of deposit dimensions from the ensemble.

    Ref [1] Figure 8 / Ref [2] Figure 11: "Histogram of the computed
    deposit widths for each experiment."
    """
    widths = [s["mean_width_m"] for s in all_stats if s["n_deposits"] > 0]
    thicks = [s["mean_thickness_m"] for s in all_stats if s["n_deposits"] > 0]
    n_deps = [s["n_deposits"] for s in all_stats]
    fracs  = [s["sand_fraction"] for s in all_stats]

    fig, axes = plt.subplots(2, 2, figsize=(12, 8))

    axes[0, 0].hist(widths, bins=20, color="#e58b2a", edgecolor="black", alpha=0.8)
    axes[0, 0].set_xlabel("Mean deposit width (m)")
    axes[0, 0].set_ylabel("Count")
    axes[0, 0].set_title("Deposit Width Distribution")

    axes[0, 1].hist(thicks, bins=20, color="#b9976b", edgecolor="black", alpha=0.8)
    axes[0, 1].set_xlabel("Mean deposit thickness (m)")
    axes[0, 1].set_ylabel("Count")
    axes[0, 1].set_title("Deposit Thickness Distribution")

    max_n = int(max(n_deps)) + 2 if n_deps else 2
    axes[1, 0].hist(
        n_deps, bins=range(0, max_n),
        color="#5a8a6a", edgecolor="black", alpha=0.8,
    )
    axes[1, 0].set_xlabel("Deposits per cross-section")
    axes[1, 0].set_ylabel("Count")
    axes[1, 0].set_title("Deposit Abundance")

    axes[1, 1].hist(fracs, bins=20, color="#4a7aaa", edgecolor="black", alpha=0.8)
    axes[1, 1].set_xlabel("Fraction of width underlain by sand")
    axes[1, 1].set_ylabel("Count")
    axes[1, 1].set_title("Sand-Underlain Fraction")

    fig.suptitle(
        f"Ensemble Results ({cfg.ensemble_runs} runs)",
        fontsize=13,
    )
    fig.tight_layout()

    ensemble_filename = cfg.final_plot_filename.replace(".png", "_ensemble.png")
    fig.savefig(ensemble_filename, dpi=160)
    print(f"Saved ensemble plot -> {ensemble_filename}")


# =====================================================================
# REPORTING
# =====================================================================

def print_model_notes(cfg: ModelConfig):
    """Print model assumptions and configuration summary."""
    notes = [
        "",
        "=== SubArc2026 -- Alluvial Architecture Model ===",
        "",
        "Scientific basis:",
        "  Based on the LAB (Leeder-Allen-Bridge) family of alluvial",
        "  architecture models as extended by Yuill & Roig-Silva (2013).",
        "",
        "Key processes:",
        "  - Meander sequences with persistent migration direction",
        "  - Termination via neck cutoff, chute cutoff, or prob. avulsion",
        "  - Growing channel-belt width (starts at 1 bankfull width)",
        "  - Bank-erosion rate varies with meander amplitude",
        "  - Probabilistic process-based avulsion (f(superelevation))",
        "  - Upstream probability-based avulsions",
        "  - Flood-width-dependent overbank silt deposition (wMAX ~ Q^exp)",
        "  - Exponential overbank decay + levee-weighted silt construction",
        "  - Crevasse-splay silt events",
        "  - Non-erodible bedrock base level",
        "  - Volume-based subsidence + differential tilt",
        "  - Facies-dependent compaction",
        f"  - Hillslope diffusion: {'ENABLED (K=' + str(cfg.hillslope_K) + ' m²/yr)' if cfg.hillslope_diffusion else 'OFF'}",
        "  - Individual channel-deposit tracking",
        "  - Monte-Carlo ensemble mode (N runs)",
        "  - Paleoclimate time-dependent parameter evolution",
        "",
        "Assumptions:",
        "  - 1-D cross-valley perspective (no 2-D planform).",
        "  - Lognormal flood-intensity distribution.",
        "  - Effective parameters; calibration needed for prediction.",
        f"  - Paleoclimate: {'ENABLED' if cfg.enable_paleoclimate else 'OFF'}",
        f"  - Random seed: {cfg.random_seed}",
        "",
    ]
    print("\n".join(notes))


def print_deposit_summary(model: AlluvialModel):
    """Print deposit dimension summary at the end of a run."""
    stats = summarise_deposits(model.completed_deposits)
    frac = fraction_sand_underlain(model)

    lines = [
        "",
        "--- Deposit Dimension Summary ---",
        f"  Total deposits formed:     {stats['n_deposits']}",
        f"  Mean width:                {stats['mean_width_m']:.0f} m  "
        f"(s = {stats['std_width_m']:.0f} m)",
        f"  Mean thickness:            {stats['mean_thickness_m']:.2f} m  "
        f"(s = {stats['std_thickness_m']:.2f} m)",
        f"  Mean max thickness:        {stats['mean_max_thickness_m']:.2f} m",
        f"  Floodplain sand fraction:  {frac:.1%}",
        f"  Total avulsions:           {model.avulsion_count}",
        "",
    ]
    print("\n".join(lines))


# =====================================================================
# MAIN
# =====================================================================

def main():
    cfg = ModelConfig()
    print_model_notes(cfg)

    if cfg.plot_mode == "ensemble":
        # -- Monte-Carlo ensemble --
        print(f"Running {cfg.ensemble_runs}-member ensemble...")
        t0 = time.time()
        all_stats = run_ensemble(cfg)
        elapsed = time.time() - t0
        print(f"Ensemble completed in {elapsed:.1f} s.\n")

        # Print aggregate summary.
        widths = [s["mean_width_m"] for s in all_stats if s["n_deposits"] > 0]
        thicks = [s["mean_thickness_m"] for s in all_stats if s["n_deposits"] > 0]
        fracs  = [s["sand_fraction"] for s in all_stats]
        print("--- Ensemble Aggregate ---")
        if widths:
            print(f"  Mean deposit width:      {np.mean(widths):.0f} m  "
                  f"(s = {np.std(widths):.0f} m)")
        if thicks:
            print(f"  Mean deposit thickness:  {np.mean(thicks):.2f} m  "
                  f"(s = {np.std(thicks):.2f} m)")
        print(f"  Mean sand fraction:      {np.mean(fracs):.1%}")

        plot_ensemble_results(all_stats, cfg)

    else:
        # -- Single run --
        model = AlluvialModel(cfg)
        print(f"Running simulation for {cfg.max_time_yr} years...")
        t0 = time.time()
        history = model.run()
        elapsed = time.time() - t0
        print(f"Simulation completed in {elapsed:.2f} s.")

        print_deposit_summary(model)

        if cfg.plot_mode == "final_only":
            save_final_plot(model)
        elif cfg.plot_mode == "animation":
            print("Generating animation...")
            save_animation(model, history)
            save_final_plot(model)
        else:
            print(f"Unknown plot_mode '{cfg.plot_mode}'; skipping output.")


if __name__ == "__main__":
    main()
