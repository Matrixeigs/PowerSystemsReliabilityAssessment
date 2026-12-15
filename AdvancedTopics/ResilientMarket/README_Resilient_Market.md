# Resilient Management of Electricity Spot Markets Under Extreme Weather Events

Companion Julia (`JuMP` + `HiGHS`) optimization suite for the XJTU graduate course **Electric Power System Reliability Assessment** — Extension Chapter: *Resilience Management of Spot Markets Under Extreme Weather Events* (`Resilient Management Power Market.tex`).

## Files in This Directory

| File | Mathematical Formulation | Core Algorithm |
|---|---|---|
| `TwoStage_Robust_UC_CCG.jl` | Two-Stage Hurricane-Aware Robust Unit Commitment (RUC) over dynamic uncertainty set $\mathcal{U}(\Pi, K_t)$ + Sequential MCS Intra-Day RAC | Column-and-Constraint Generation (C&CG) with Strong LP Duality & exact Big-$M$ MILP linearization |
| `MESS_TimeSpace_Restoration.jl` | Compact Multi-Layer Time-Space Network (TSN) MESS Fleet Routing & Microgrid Service Restoration | Two-Stage Stochastic Rolling-Horizon Model Predictive Control (MPC) |

## Prerequisites

Install Julia 1.9+ / 1.10+ and add the required packages:

```julia
using Pkg
Pkg.add(["JuMP", "HiGHS", "Plots"])
```

Run either benchmark directly from the terminal:

```bash
julia TwoStage_Robust_UC_CCG.jl
julia MESS_TimeSpace_Restoration.jl
```

---

## Theory-to-Code Mapping

### 1. Two-Stage Hurricane-Aware Robust Unit Commitment (`TwoStage_Robust_UC_CCG.jl`)

1. **Physics-Informed Hurricane Fragility** (`build_ruc_system`):
   - Evaluates a moving Holland-like radial wind field over a 6-bus, 8-line, 4-generator coastal corridor (`T = 12 h`) and maps local wind speeds to time-varying line failure probabilities $\pi_{l,t}$ via a lognormal fragility curve (Zhang et al., *IEEE TSG*, 2019).
2. **Dynamic Uncertainty Set $\mathcal{U}(\Pi, K_t)$** (`solve_dual_subproblem`):
   - Monotone line failure without intra-storm repair ($\kappa_{l,t} = 0$): $I_{l,t} - I_{l,t-1} = -\chi_{l,t}$ (Van Hentenryck & Coffrin, *Math. Prog.*, 2015).
   - Probabilistic chance-threshold filtering: $\mathbb{P}(\chi_{l,t} \ge 1) \ge \Pi \iff \chi_{l,t}(\pi_{l,t} - \Pi) \ge 0$ (Zhao et al., 2019, eq. (8)).
   - Spatial-temporal outage cardinality budget: $\sum_{l \in \mathcal{E}} I_{l,t} \ge |\mathcal{E}| - K_t$ with $K_t = [0,0,0,1,2,2,3,3,3,3,3,3]$.
3. **Relatively Complete Recourse & Over-Generation Curtailment** (`solve_primal_recourse`):
   - Recourse LP $\mathcal{Q}(\mathbf{x}, \mathbf{I})$ includes both load shedding $\text{LS}_{b,t} \in [0, D_{b,t}]$ (VoLL = $\$1000/\text{MWh}$) and over-generation curtailment $\text{GC}_{b,t} \ge 0$ (VoGC = $\$500/\text{MWh}$).
   - **Why $\text{GC}$ is indispensable**: When bus 1 (where $G_1$ has $P_{\min} = 45\text{ MW} > D_{1,t} \approx 25\text{ MW}$) is islanded during hours $t=6\text{--}8$, $\text{GC} = 374.50\text{ MWh}$ prevents recourse infeasibility (infinite dual ray).
4. **Exact Linear Dualization of the Inner $\max_{\mathbf{I} \in \mathcal{U}} \min_{\mathbf{y}} \mathbf{d}^\top \mathbf{y}$ Subproblem** (`solve_dual_subproblem`):
   - By eliminating failed line flows $f_{l,t} = 0$ directly through dual decoupling:
     - $-\!M_\psi I_{l,t} \le \psi_{l,t} \le M_\psi I_{l,t}$ (phase-angle KCL dual drops out when $I_{l,t}=0$),
     - $-M_\phi (1 - I_{l,t}) \le -\lambda_{i,t} + \lambda_{j,t} - \bar{\phi}_{l,t} + \underline{\phi}_{l,t} - \psi_{l,t} \le M_\phi (1 - I_{l,t})$,
   - the dual objective contains **zero bilinear products** and matches the primal recourse LP to machine precision ($< 10^{-9}$) at every C&CG iteration.
5. **C&CG Convergence & Out-of-Sample RAC Benchmark** (`run_ccg`, `evaluate_rac_mcs`):
   - Verified benchmark numbers (HiGHS, 1,000-scenario Sequential MCS RAC, seed 42):

| Model | C&CG Iters | DA Cost (\$) | Expected Recourse (\$) | TCOST (\$) | EENS (MWh) | LOLP (%) |
|---|---:|---:|---:|---:|---:|---:|
| Deterministic UC | 1 | 77,433.7 | 481,510.0 | 558,943.7 | 320.79 | 81.6 |
| Static $N-1$ RUC | 2 | 80,613.0 | 412,185.0 | 492,798.0 | 277.40 | 66.6 |
| Hurricane RUC ($\Pi=0.35$) | 4 | 90,432.3 | 81,170.1 | 171,602.4 | 64.45 | 44.0 |
| **Hurricane RUC ($\Pi=0.20$)** | **4** | **90,857.2** | **78,729.4** | **169,586.6** | **61.42** | **39.6** |
| Static $N-3$ RUC | 6 | 99,606.9 | 79,702.1 | 179,309.1 | 63.76 | 35.0 |

---

### 2. Compact Multi-Layer TSN MESS Fleet Restoration (`MESS_TimeSpace_Restoration.jl`)

1. **Compact Multi-Layer Time-Space Network** (`solve_tsn_window`):
   - Collapses intermediate road transit nodes into direct time-stamped travel arcs $(i, k) \to (j, k + \tau_{ij})$, cutting binary routing variables to 438 per 6-hour rolling window (vs. $>1{,}100$ in node-expanded TSNs) (Yao et al., *IEEE TSG*, 2020).
2. **Two-Stage Stochastic Rolling-Horizon MPC** (`simulate_mess_rolling`):
   - First-stage routing arcs $\zeta_a \in \{0,1\}$ and here-and-now step-1 charge/discharge schedules satisfy non-anticipativity across Nominal, High-Surge, and Mild load/PV scenarios, while dynamically updating road travel times during congested hours $t \in [5, 9]$.
3. **Verified Benchmark Results** (5 nodes, 3 MESS trucks, 12 h, realized load $+12\%$, PV $-30\%$):

| Strategy | Restored (MWh) | Unweighted (%) | Priority-Weighted (%) | Shedding Cost (\$) | Transit Cost (\$) |
|---|---:|---:|---:|---:|---:|
| Static ESS (no mobility) | 5.80 / 25.51 | 22.7% | 24.8% | 69,318.7 | 0.0 |
| Deterministic Rolling TSN | 8.87 / 25.51 | 34.8% | 45.2% | 50,535.4 | 960.0 |
| **Stochastic Rolling TSN** | **9.52 / 25.51** | **37.3%** | **47.9%** | **47,983.9** | **800.0** |

---

## Homework Coding Projects

1. **Project 1 — Sensitivity of Hurricane-Aware RUC to $(\Pi, K_t)$ and VoLL Scarcity Pricing**:
   - Sweep $\Pi \in \{0.05, 0.15, 0.25, 0.40, 0.60\}$ and $\text{VoLL} \in \{500, 1000, 3000\}\,\$/\text{MWh}$ in `TwoStage_Robust_UC_CCG.jl`.
   - Plot the Pareto frontier of Day-Ahead Commitment Cost vs. Out-of-Sample EENS and compute the implied uplift (make-whole payment) required to keep coastal peaker $G_4$ revenue-adequate when the hurricane veers offshore (intact grid realization).
2. **Project 2 — Multi-Depot & Repair-Crew Co-Optimization in the Compact TSN**:
   - Extend `MESS_TimeSpace_Restoration.jl` by adding a second recharging depot at Node 4 (Water station grid tie restored at $t = 7$) and compare weighted restoration on MG3 and MG4 against the single-depot baseline.

## Key References

- B. Zeng and L. Zhao, *Operations Research Letters*, 41(5):457–461, 2013.
- T. Zhao, H. Zhang, X. Liu, S. Yao, and P. Wang, *arXiv:1911.07599*, 2019.
- H. Zhang, L. Cheng, S. Yao, T. Zhao, and P. Wang, *IEEE Trans. Smart Grid*, 2019.
- S. Yao, P. Wang, X. Liu, H. Zhang, and T. Zhao, *IEEE Trans. Smart Grid*, 11(2):1030–1043, 2020.
- M. Panteli et al., *IEEE Trans. Power Systems*, 32(6):4732–4742, 2017.
- P. Van Hentenryck and C. Coffrin, *Mathematical Programming*, 151(1):347–373, 2015.
- Q. P. Zheng, J. Wang, and A. L. Liu, *IEEE Trans. Power Systems*, 30(4):1913–1924, 2015.
