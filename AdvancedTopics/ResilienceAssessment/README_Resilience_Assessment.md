# Resilience Assessment of Interdependent Power & Natural Gas Systems

Companion Julia suite for the graduate/senior-undergraduate course module **Resilience Assessment of Power & Interdependent Energy Systems** (`ResilienceAssessment.tex` / `ResilienceAssessment.pdf`) at Xi'an Jiaotong University (XJTU).

---

## 1. Overview & Motivation

Classical Billinton & Li adequacy evaluation assumes stationary, independent component failures under normal or two-state Markov weather. Under **High-Impact, Low-Probability (HILP)** extreme weather events such as moving hurricanes, power transmission networks experience spatially and temporally correlated multi-component failures that propagate across bidirectional couplings into the natural gas infrastructure:

$$\text{Hurricane Wind/Rain} \;\longrightarrow\; \text{Line Outages} \;\longrightarrow\; \text{Electric Compressor Trip} \;\longrightarrow\; \text{Gas Pressure Drop} \;\longrightarrow\; \text{GFG Fuel Starvation} \;\longrightarrow\; \text{Cascading Load Shedding}$$

However, compressible natural gas transmission pipelines store significant mass (**Dynamic Line Pack**), buffering pressure drop for several hours before Gas-Fired Generators (GFGs) experience fuel curtailment—and creating a post-repair **repressurization lag** once electric compressors re-energize.

This module implements the complete spatial-temporal resilience assessment pipeline in idiomatic Julia (`JuMP` + `HiGHS`) and compares three modeling regimes:
- **Case (A) Isolated Power Grid**: DC-OPF load-shedding evaluation assuming unlimited gas fuel for GFGs.
- **Case (B) Coupled Power–Gas (Steady-State / No Line Pack)**: Coupled MILP with steady-state Weymouth gas flow ($q_k^{+,t} = q_k^{-,t}$); exhibits instantaneous GFG fuel starvation upon compressor trip.
- **Case (C) Coupled Power–Gas with Dynamic Line Pack**: Full compressible mass balance $M_k^t = M_k^{t-1} + \Delta t(q_k^{+,t} - q_k^{-,t})$ with real-gas storage $M_k^t = C_{1,k}\bar{v}_k^t$, check-valve + passive bypass compressor physics, and locally ideal Incremental Piecewise-Linear (PWL) Weymouth MILP.

---

## 2. File Inventory & Theory-to-Code Mapping

| File | Role | Slide Sections Covered |
| :--- | :--- | :--- |
| `Hurricane_Fragility_and_IEF.jl` | Complete spatial-temporal hurricane field, component fragility, causal sequential dynamic line-pack IEF MILP, $\Phi\Lambda E\Pi$ metrics, SMCS driver, and publication plots | Sections 2, 3, 4, 5, 6 |
| `Resilience_Tutorial_StepByStep.jl` | 5-step classroom walkthrough from Holland wind/rain fields to PWL error analysis, line-pack depletion, and mini-SMCS | Sections 2–5 (classroom live coding) |
| `README_Resilience_Assessment.md` | Documentation, theory-to-code map, verified benchmark tables, and homework projects | Section 6 |

### Theory-to-Code Function Map (`Hurricane_Fragility_and_IEF.jl`)

| Mathematical Model / Equation | Literature Citation | Julia Function |
| :--- | :--- | :--- |
| Moving hurricane eye $(x_H(t), y_H(t))$ & filling-rate decay $\Delta p(t)$ | Vickery (2005); Zhang et al. (2019) §II-A | `hurricane_eye(hurr, t_hr)` |
| Holland gradient wind $V_g(r,t)$ & radial rainband $Rf(r,t)$ | Holland (1980), *Mon. Wea. Rev.*, eq. (4); WMO (2010) | `weather_at_point(hurr, x, y, t)` |
| Equivalent wind speed $\mathcal{V}_{\text{tw}}^{*t} = \mathcal{V} + a_{\text{tw}} Rf^{b_{\text{tw}}} e^{c_{\text{tw}}\mathcal{V}}$ | Zhang et al. (2019), *IEEE TSG*, eq. (2) | `equiv_wind_speed(frag, V, Rf)` |
| Lognormal tower fragility CDF $\pi_{\text{tw},k}^t = \Phi((\ln \mathcal{V}^* - \mu)/\alpha)$ | Zhang et al. (2019), eq. (3); Panteli et al. (2017) | `tower_fragility(frag, V, Rf, V50)` |
| Conductor Poisson rate $\lambda_{\text{cs}}^t$ & non-stationary recursion $\pi_{\text{cs}}^t$ | Zhang et al. (2019), eqs. (5)–(6) | `conductor_lambda`, `compute_hourly_line_hazard` |
| Series line failure probability $\pi_{ij}^t = 1 - \prod_k(1-\pi_{\text{tw},k}^t)\prod_l(1-\pi_{\text{cs},l}^t)$ | Zhang et al. (2019), eq. (7) | `compute_hourly_line_hazard(sys; T=48)` |
| Real-gas line-pack constant $C_{1,k} = \frac{\pi D_k^2 L_k}{4 Z p_{\text{std}}}$ & Chebyshev $v(\pi)$ fit | Correa-Posada & Sánchez-Martín (2015), eq. (5) | `compute_linepack_C1`, `chebyshev_sqrt_fit` |
| Incremental PWL Weymouth MILP, check-valve/bypass compressor & dynamic line pack | Correa-Posada & Sánchez-Martín (2015), eqs. (15)–(19) | `solve_ief_step(sys, status_t; mode, M_prev)` |
| Causal sequential $T$-hour IEF horizon simulation | Zhang et al. (2019/2020) | `simulate_horizon(sys, line_status; mode)` |
| Operational trapezoid metrics $\Phi, \Lambda, E, \Pi$ & EENS | Panteli et al. (2017), *IEEE TPWRS*, §III | `compute_phi_lambda_e_pi(DNS_e)` |
| Spatial-Temporal SMCS with safe-wind repair gating & CoV stopping rule | Billinton & Li (1994), Ch. 5–7; Zhang et al. (2019) | `sample_line_trajectories`, `run_spatial_temporal_smcs` |

---

## 3. Environment Setup & Execution

Requires **Julia 1.9+ / 1.10+**. Install dependencies once in the Julia REPL:

```julia
using Pkg
Pkg.add(["JuMP", "HiGHS", "Distributions", "Plots"])
```

Run the 5-step classroom tutorial (fast, ~15–30 s):

```bash
julia Resilience_Tutorial_StepByStep.jl
```

Run the full deterministic + 250-scenario Spatial-Temporal SMCS benchmark and generate `resilience_ief_results.png`:

```bash
julia Hurricane_Fragility_and_IEF.jl
```

---

## 4. Verified Benchmark Results (6-Bus Power + 6-Node Gas System)

All parameters match `ResilienceAssessment.tex` (Category 3–4 hurricane: $\Delta p_0 = 68\,\text{hPa}$, $R_{\max} = 35\,\text{km}$, $v_T = 18\,\text{km/h}$, $\theta_H = -8^\circ$, $T = 48\,\text{h}$, $P_{\text{load}} = 520\,\text{MW}$, $P_{\text{gen}} = 580\,\text{MW}$ with 51.7% GFG share, $P=4$ PWL segments, $w_{\text{elec}} = 1.0$, $w_{\text{gas}} = 10.0\,\text{MW-eq/kSm}^3$, $\omega_{\text{LP}} = 0.25\,\text{MW-eq/kSm}^3$).

### 4.1 Deterministic Canonical Scenario (Bus-2 Compressor C1 Isolation $t=9\text{–}19\,\text{h}$ + Line L5 Outage)

| Case | $\text{EENS}_e$ (MWh) | Peak $\Lambda$ (MW) | $\Phi$ (MW/h) | Plateau $E$ (h) | $\Pi$ (MW/h) | Physical Behavior |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **(A) Isolated Power** | `550.0` | `50.0` | `-50.00` | `11.0` | `50.00` | Only Bus 2 direct local load shed |
| **(B) Coupled (No Line Pack)** | `2,436.4` | `221.5` | `-221.49` | `11.0` | `221.49` | Immediate GFG starvation at $t=9$ (+343.0% vs A) |
| **(C) Coupled + Line Pack** | `1,828.8` | `220.2` | `-36.70` | `6.0` | `110.09` | **4 h zero-GFG-shedding buffer** ($t=9\text{–}12$); recovers 32.2% of coupling penalty; 1 h repressurization lag at $t=20$ |

### 4.2 Spatial-Temporal Sequential MCS ($N = 250$ Scenarios, `seed = 202505`)

- **Infrastructure Resilience Indices**: $\mathbb{E}[\text{FL}] = 6.42\text{ lines}$, $\mathbb{E}[\text{RC}] = \$2{,}706.2\text{ kUSD}$, Bus-2 compressor isolation frequency $= 76.4\%$ ($191/250$ scenarios).
- **Operational Resilience Indices** (expected resilience trapezoid):

| Case | $\text{EENS}_e$ (MWh) | CoV (%) | Peak $\Lambda$ (MW) | $\Phi$ (MW/h) | Plateau $E$ (h) | $\Pi$ (MW/h) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **(A) Isolated Power** | `2,578.4` | `2.39%` | `140.1` | `-12.73` | `8.0` | `7.00` |
| **(B) Coupled (No Line Pack)** | `4,830.3` | `2.35%` | `292.7` | `-29.27` | `9.0` | `13.94` |
| **(C) Coupled + Line Pack** | `4,270.6` | `2.30%` | `290.7` | `-22.36` | `6.0` | `13.84` |

Strict ordering $\text{EENS}_e(\text{A}) < \text{EENS}_e(\text{C}) < \text{EENS}_e(\text{B})$ holds with CoV $< 2.4\%$: ignoring power–gas coupling underestimates EENS by **39.6%** ($2{,}578.4$ vs $4{,}270.6\,\text{MWh}$), whereas neglecting dynamic line pack overestimates EENS by **13.1%** ($4{,}830.3$ vs $4{,}270.6\,\text{MWh}$) and overstates degradation steepness $|\Phi|$ by **30.9%**.

---

## 5. Homework & Coding Exercises

1. **Tower Hardening vs. Compressor Backup Investment (Planning Trade-Off)**:
   Modify `build_default_system()` to compare two resilience hardening strategies: (i) upgrading the three Bus-2 feeder lines (L1, L3, L4) from $V_{50}=68\text{–}69\,\text{m/s}$ to hardened $V_{50}=80\,\text{m/s}$, versus (ii) installing a $12\,\text{MW}$ on-site diesel/battery backup generator directly at Bus 2 to keep Compressor C1 energized during grid islanding. Quantify $\Delta \text{EENS}_e$, $\Delta \Lambda$, $\Delta \mathbb{E}[\text{FL}]$, and cost-effectiveness ($\text{MWh saved per M\$}$).
2. **Pre-Storm Proactive Line-Pack Pre-Pressurization**:
   Before hurricane landfall ($t=1\text{–}6\,\text{h}$), operators can proactively raise discharge pressure from $v_3 = 58\,\text{bar}$ to $v_3 = 62\,\text{bar}$ (raising downstream `v_init` by $+3\,\text{bar}$). Compute how many additional hours of GFG buffering are gained in the deterministic scenario and how much $\text{EENS}_e(\text{C})$ drops in the 250-scenario SMCS.
3. **Incremental PWL Resolution Sensitivity**:
   Sweep `P_seg` $\in \{2, 4, 6, 8\}$ in `simulate_horizon` on the deterministic scenario. Report the resulting $\text{EENS}_e(\text{C})$, maximum Weymouth residual $|\pi_u - \pi_v - K_k \bar{q}_k|\bar{q}_k||$, and wall-clock MILP runtime per scenario.
4. **Priority Weight Inversion Sensitivity ($w_{\text{gas}}$ vs. $w_{\text{elec}}$)**:
   Re-run the deterministic scenario with $w_{\text{gas}} \in \{2.0, 5.0, 10.0, 20.0\}\,\text{MW-eq/kSm}^3$. Verify the critical analytical threshold $w_{\text{gas}}^* = 1/\phi_{\text{gfg}} \approx 5.26\,\text{MW-eq/kSm}^3$ where the optimal curtailment switches from firm city gas load shedding to interruptible GFG fuel curtailment.

---

## 6. Key References

1. Panteli, M., & Mancarella, P. (2015). *The grid: Stronger, bigger, smarter? Presenting a conceptual framework of power system resilience.* IEEE Power and Energy Magazine, 13(3), 58–66.
2. Panteli, M., Mancarella, P., Trakas, D. N., Kyriakides, E., & Hatziargyriou, N. D. (2017). *Metrics and quantification of operational and infrastructure resilience in power systems.* IEEE Trans. Power Syst., 32(6), 4732–4742.
3. Zhang, H., Cheng, L., Yao, S., Zhao, T., & Wang, P. (2019). *Spatial-temporal reliability and damage assessment of transmission networks under hurricanes.* IEEE Trans. Smart Grid, 11(2), 1044–1054.
4. Correa-Posada, C. M., & Sánchez-Martín, P. (2015). *Integrated power and natural gas model for energy adequacy in short-term operation.* IEEE Trans. Power Syst., 30(6), 3347–3355.
5. Holland, G. J. (1980). *An analytic model of the wind and pressure profiles in hurricanes.* Monthly Weather Review, 108(8), 1212–1218.
6. Billinton, R., & Li, W. (1994). *Reliability Assessment of Electric Power Systems Using Monte Carlo Methods.* Plenum Press, New York.
