# Crevasse Model

A quasi-2D **Bolla Pittaluga–Repetto–Tubino (BRT, 2003)** morphodynamic bifurcation model. It is extended to compare three Lower Mississippi River (LMR) bifurcation regimes:

| Regime | Branch *c* | Control |
|---|---|---|
| **Pre-ORCC (1900–1963)** | Old River → Atchafalaya | Free alluvial, 2.2× slope advantage, bank widening |
| **Present ORCC (1963–2025)** | Old River Control Complex → Atchafalaya | Fixed concrete sill + gates enforcing a 30/70 split |
| **Neptune Pass (2019–2045)** | Neptune Pass → Quarantine Bay (~RM 24 AHP) | Free alluvial crevasse, perched intake, backwater + tide, splay progradation |

All three runs use **synthetic** hydrographs (15,000–35,000 m³/s). Several parameters are illustrative and were tuned so the model reproduces first-order observed behaviour. This is a process model for comparing regimes, not a calibrated hindcast.

![comparison](outputs/comparison_three_regimes.png)

---

## Quick start

```bash
pip install -r requirements.txt
python -m crevasse_model.main            # full run (~4 min on 2 cores) -> outputs/
python -m crevasse_model.main --quick    # coarser sweeps
python -m pytest -q                      # 13 verification tests
```

```python
from crevasse_model import BRTSolver, get_neptune_pass_config
res = BRTSolver(get_neptune_pass_config().copy(bay_depth=2.0)).run()
res.df[["time", "f", "SWR", "Wc", "Lc"]]
```

## Package layout

| File | Contents |
|---|---|
| `crevasse_model/config.py` | `ScenarioConfig` dataclass, constants, presets `get_pre_orcc_config()`, `get_present_orcc_config()`, `get_neptune_pass_config()`, plus `get_symmetric_benchmark_config()` |
| `crevasse_model/hydraulics.py` | Manning resistance with stage-dependent dune washout, Engelund–Hansen and Wright–Parker transport, Ferguson–Church settling, Rouse sill factor, vectorised GVF (backwater) integrator, nodal stage solvers |
| `crevasse_model/brt_solver.py` | `BRTSolver`: unsteady Exner integration (adaptive Heun or RK4 with a morphodynamic CFL), fixed points, Jacobians and eigenvalues, attractors, β-sweeps, bifurcation diagrams |
| `crevasse_model/diagnostics.py` | All figures |
| `crevasse_model/main.py` | Driver: scenarios, summary table with conservation checks, stability analysis, sensitivity sweeps |
| `tests/test_brt.py` | pytest suite |

---

## Governing equations

**Node (BRT control volume).** Upstream channel *a* (width *W_a*) splits into main stem *b* and diversion *c*. Two inlet cells of length α*W_a* have bed elevations η₁ (feeding *b*) and η₂ (feeding *c*).

- Water: *Q_a = Q_b + Q_c*, *Q_y = Q_b − φ_b Q_a*
- Sediment: *Q_sb = φ_b Q_sa + Q_sy*, *Q_sc = φ_c Q_sa − Q_sy*
- Transverse closure: *Q_sy/Q_sa = Q_y/Q_a − (2αr/√θ_a)(η₁ − η₂)/W_a*
- Cell Exner: (1−p) α*W_a*·φ_i*W_a* ∂η_i/∂t = *Q_s,in,i − Q_s,cap,i*

Here φ_i = *W_i/(W_b+W_c)* (see improvement 1).

**Extensions (each controlled by a config flag)**

1. **Asymmetric slopes and backwater.** The node stage ζ is shared by both branches, and each branch drains to a fixed base level ζ_iL over length L_i. With `hydraulic_mode="normal"` the branches use quasi-uniform reaches with a linear water surface. With `"backwater"` the model integrates steady GVF, dh/dx = (S₀−S_f)/(1−Fr²), upstream from the outlet stage in both branches. The flow split *f* then comes from matching inlet stages, with a vectorised Illinois solver. Tide enters as a diurnal outlet-stage oscillation. Transport is **averaged over tidal phases**, which keeps the tide's nonlinear effect without aliasing the daily step.
2. **Sand-bed transport and Rouse sill partitioning.** Total load uses Engelund–Hansen by default; a compact Wright–Parker (2004) option is included. The suspended fraction comes from EH total load versus Wong–Parker bedload. When η₂ > η₁ the intake draws only from above the sill. The suspended part of *Q_sc* is then scaled by *F* = (sediment flux fraction above the sill)/(water flux fraction above the sill), from Rouse and log-law profiles. The rejected sediment is returned to *b*.
3. **Bank widening.** ∂W_c/∂t = k_w (τ_bank/τ_cb − 1)₊ (1 − W_c/W_eq), with *W_eq = a_w Q_c^½*. Slow narrowing applies when W_c > W_eq.
4. **Splay progradation.** Sand delivered to the bay, plus trapped fines, builds a semicircular lobe of thickness equal to the bay depth (the accommodation). L_c(t) = L_c0 + R_lobe, so the cross-levee slope S_c = ΔH/L_c falls as the splay grows.
5. **Engineered gate and fixed sill (ORCC).** ∂η₂/∂t = 0 and *Q_c = f_target Q_a*. The head dropped across the structure is computed from branch *c*'s own conveyance. SWR and main-stem ∂η_b/∂t are still computed.

## Improvements over the original specification

1. **Consistent sediment partition.** The spec's *Q_sb = Q_sa W_b/W_a + Q_sy* conserves mass only if W_b+W_c = W_a, and that fails in every LMR preset (e.g. 850 + 80 ≠ 850). The model replaces W_i/W_a with φ_i = W_i/(W_b+W_c), so *Q_sa = Q_sb + Q_sc* holds exactly. It reduces to the spec when W_b+W_c = W_a.
2. **Reach-scale branch dynamics (`reach_dynamics=True`).** In the classic reduced BRT model, branch conveyance is set by the inlet-cell depth. With that version, the whole 225 km Atchafalaya "incised" in weeks, and capture ran away to 90% in two years. The model now carries reach-mean bed elevations η̄_b and η̄_c. These set conveyance and evolve by a reach Exner balance (cell outflow in, reach capacity out). The fast inlet response (weeks) is thereby separated from slow branch incision and aggradation (decades). This is what reproduces the observed decadal Atchafalaya capture. Setting `reach_dynamics=False` recovers the classic model, which the pitchfork benchmark uses.
3. **Receiving-basin friction (Neptune Pass).** Without it, the model's Neptune Pass captured 100% within six years. Flow spreading across shallow Quarantine Bay adds an outlet set-up, ΔH_bay = L_bay (n Q_c / (W_bay h_bay^{5/3}))². This couples bay accommodation depth to both friction and splay geometry.
4. **Gate head loss (ORCC).** Branch *c*'s stage downstream of the gates comes from its own conveyance rather than the river stage. The Atchafalaya reach width (500 m) is kept separate from the structure width (200 m).
5. **Main-stem aggradation output.** This falls out naturally from the η̄_b reach balance.
6. **Analytic benchmark.** For EH + Manning, the linearised BRT growth rate gives β_c = 24αr / (7√θ_a). The numerical Jacobian reproduces it to about 10⁻⁷.

---

## Results

### Comparative summary (from `outputs/summary_table.csv`)

| | Pre-ORCC | Present ORCC | Neptune Pass |
|---|---|---|---|
| Q_c/Q_a, first → last year | 0.114 → 0.301 | 0.300 → 0.300 | 0.081 → 0.152 |
| Mean SWR | 0.97 | 0.30 | 0.54 |
| W_c (m) | 150 → 388 | 200 (fixed) | 80 → 300 |
| S_c/S_b at end | 2.22 | 1.82 | 0.99 |
| Main-stem reach aggradation | +0.61 m (9.7 mm/yr) | +0.96 m (15.5 mm/yr) | +0.76 m (29 mm/yr) |
| Branch-c reach bed change | −2.0 m | −1.7 m | −9.1 m |
| max \|Q_a − (Q_b+Q_c)\| | 3.6e-12 m³/s | 3.6e-12 | 7.3e-12 |
| max \|Q_sa − (Q_sb+Q_sc)\| | 5.6e-17 m³/s | 5.6e-17 | 1.1e-16 |
| Sediment budget closure | 5e-14 (rel.) | 2e-14 | 2e-14 |

### Pre-ORCC
![pre](outputs/timeseries_pre_orcc.png)

- Capture rises from 11% to 30% over the run. The historical latitude-flow shares are 13% (1900), 18.1% (1920), 23.3% (1940) and 30% (1950); the model gives about 11%, 20%, 25% and 27% for those years.
- Widening and incision of the Atchafalaya reach drive the rise.
- The perched Old River intake scours below the main-stem cell by about 1940, and SWR rises toward 1 as the Rouse sill penalty disappears.
- S_c/S_b stays fixed at L_b/L_c = 2.22 because both base levels are at sea level in normal-flow mode.

### Present ORCC
![orcc](outputs/timeseries_present_orcc.png)

- The 30/70 split is held to machine precision, with zero intake scour.
- The perched concrete sill passes about 30% of the proportional sand (SWR ≈ 0.3).
- The starved Atchafalaya reach degrades about 1.7 m, while the main stem aggrades about 1 m in 60 years.
- *Caveat:* Red River sediment entering the Atchafalaya is not modelled, and the sill crest is illustrative.

### Neptune Pass
![neptune](outputs/timeseries_neptune_pass.png)

- Width reaches about 255–265 m during 2023, matching the ~850 ft reported.
- Capture in 2023 averages about 14% (15.5% at peak flow) and plateaus at about 15%. Kolker et al. report 15–17% at high flow.
- The perched intake (SWR ≈ 0.35 → 0.55) drives rapid incision of the pass (about 9 m).
- The cross-levee slope advantage collapses from about 5× to about 1× as the splay lengthens the path from 6 to 12 km and the bay sets up.

### Bifurcation stability
![bif](outputs/bifurcation_diagram.png)

- In the symmetric benchmark, the balanced state loses stability at β_c. Past that point, two stable asymmetric states branch off (a pitchfork).
- A steeper branch *c* (S_c/S_b > 1) unfolds this into an imperfect bifurcation. The favoured branch is the connected one, and the disfavoured asymmetric state appears only at larger β.
- LMR channels have β ≈ 20–30, which is ≫ β_c. The node is therefore strongly unstable, so what limits capture is the reach-scale conveyance and the receiving basin, not the nodal closure.

### Sensitivity
![sens](outputs/sensitivity_sweeps.png)

- α ∈ [1, 3] and r ∈ [0.3, 0.6] change 1950 capture by under 0.1 percentage point, but change SWR by about 1.5%.
- The initial sill height is forgotten within months at Old River, and within a few years at Neptune Pass.
- These results confirm the point above: in the large-β regime, the nodal closure parameters matter much less than branch conveyance and widening.

![splay](outputs/neptune_splay_accommodation.png)

- Bay accommodation depth is the most sensitive Neptune Pass control. Final-year capture after 10 years is about 5% for a 0.75 m bay, 15% for 1.5 m and 38% for 3 m.
- With a fixed bay depth, splay lengthening alone reduces capture by about 7% relative.

---

## Verification (`pytest`)

1. **(a) BRT pitchfork.** The numerical β_c matches 24αr/(7√θ) to <10⁻⁴ for three (θ, α, r) sets. A balanced attractor exists below β_c and an asymmetric one above it.
2. **(b) ORCC.** |Q_c/Q_a − 0.30| < 10⁻¹² at every output, with η₂ and W_c constant and conservation holding.
3. **(c) Neptune Pass.** Splay lengthening reduces capture by more than 4%. Capture increases monotonically with bay accommodation depth, with a span greater than 50% of the default.
4. **Strict conservation.** It is asserted inside every RHS evaluation (|ΔQ| and |ΔQ_s| < 10⁻⁶ m³/s), and a test checks that the assertion fires. The integrated sediment budget closes to < 10⁻¹⁰. Further unit tests cover normal-depth inversion, the Rouse factor's bounds and monotonicity, and transport monotonicity.

## Limitations

- Hydrographs are synthetic. Pass a CSV (`time_yr`, `Q`) through `hydrograph_csv` to use gauged data.
- Red River inflow, dredging, revetments and the 1973 ORCC near-failure are not represented. Latitude flow is approximated as Mississippi flow.
- Bank-eroded sediment is not added to the load. Kolker's group finds part of the Quarantine Bay delta came from the excavated pass.
- Reaches are lumped (one bed state per branch) rather than 1D-resolved, and the Wright–Parker option omits stratification.

## References

- Bolla Pittaluga, M., Repetto, R., Tubino, M. (2003). Channel bifurcation in braided rivers: Equilibrium configurations and stability. *Water Resources Research*, 39(3).
- Engelund, F., Hansen, E. (1967). *A Monograph on Sediment Transport in Alluvial Streams.*
- Wright, S., Parker, G. (2004). Flow resistance and suspended load in sand-bed rivers. *J. Hydraulic Eng.*, 130(8).
- Wong, M., Parker, G. (2006). Reanalysis and correction of bed-load relation of Meyer-Peter and Müller. *J. Hydraulic Eng.*, 132(11).
- Ferguson, R., Church, M. (2004). A simple universal equation for grain settling velocity. *J. Sedimentary Research*, 74(6).
- Fisk, H.N. (1952). *Geological Investigation of the Atchafalaya Basin and the Problem of Mississippi River Diversion.* USACE/MRC.
- Kolker, A.S., Weathers, H.D., et al. Neptune Pass and Quarantine Bay delta studies (2023–2025).
