# Non-Simulation Linear Programming Distribution Reliability Assessment & Planning MILP

Companion Julia suite for the XJTU graduate course chapter **`LP Reliability Assessment.tex`** (*Non-Simulation Linear Programming Distribution Reliability Assessment: Total Unimodularity, Interruption Decomposition & Planning MILP*).

---

## 1. Module Files

| File | Purpose |
| :--- | :--- |
| `reliability_assessment_linear_programming.jl` | Totally Unimodular (TU) network-flow LP for supply-path identification, exact Type I / Type II reliability indices, 6-bus 2-feeder and IEEE 33-bus benchmarks, independent analytical FMEA cross-check (`< 1e-12`), and stacked reliability plots. |
| `lp_reliability_planning_milp.jl` | Endogenous reliability-constrained **Optimal Sectionalizing Switch Placement MILP** (`JuMP` + `HiGHS`) using exact Big-$M$-free logical-OR isolability constraints. Computes the IEEE 33-bus Pareto frontier ($K = 0,\dots,6, 32$), regulatory compliance plans ($\text{SAIDI} \le \overline{\text{SAIDI}}$), and economic VoLL co-optimization. |
| `README_LP_Reliability.md` | Theory-to-code mapping, TU integrality summary, bug-fix audit notes, verified benchmark tables, and homework exercises. |

---

## 2. Theory-to-Code Mapping

| Lecture Section & Formula | Implementation Location |
| :--- | :--- |
| **Sec. 2.2–2.5:** TU Path LP $\min \mathbf{c}^\top \mathbf{x}$ s.t. $[\mathbf{C}_{ft}^\top, -\mathbf{C}_{ft}^\top, -\mathbf{C}_g]\mathbf{x} = -\mathbf{e}_b$, $0 \le \mathbf{x} \le 1$ | `reliability_assessment_linear_programming.jl` (`Aeq_span`, `P_all`, `max_integrality_err`) |
| **Sec. 2.7:** Exact Branch-to-Feeder Membership $F_{f,k} = P^{\text{all}}_{v_k, e_f}$ | `reliability_assessment_linear_programming.jl` (`child_bus`, `F_feeder`) |
| **Sec. 3.2:** Type I Repair-and-Switching $\mathbf{N}^{RP} = \mathbf{P}\boldsymbol{\lambda}$, $\mathbf{D}^{RP} = \mathbf{P}(\boldsymbol{\lambda}\odot\boldsymbol{\tau}^{RP})$ | `reliability_assessment_linear_programming.jl` (`Ns_RP`, `Ds_RP`) |
| **Sec. 3.3:** Type II Switching-Only $N_s^{SW} = N_{f(s)}^T - N_s^{RP}$, $D_s^{SW} = D_{f(s)}^T - D_s^{WW}$ with $D_s^{WW} = \mathbf{P}_{s:}(\boldsymbol{\lambda}\odot\boldsymbol{\tau}^{SW})$ | `reliability_assessment_linear_programming.jl` (`Nf_T`, `Df_T`, `Ds_WW`, `Ns_SW`, `Ds_SW`) |
| **Sec. 3.4:** IEEE Std 1366 System Indices (SAIFI, SAIDI, CAIDI, exact $\text{ASAI} = 1 - \text{SAIDI}/8760$, EENS) | `reliability_assessment_linear_programming.jl` (`SAIFI_sys`, `SAIDI_sys`, `ASAI_sys`, `EENS`) |
| **Sec. 3.8:** Independent Analytical FMEA Verification ($\max|\text{LP}-\text{FMEA}| < 10^{-12}$) | `reliability_assessment_linear_programming.jl` (`analytical_fmea_crosscheck`, `verify_lp_against_fmea`) |
| **Sec. 4.6–4.8:** Optimal Switch Placement MILP with $\mathcal{Q}(s,k) = \mathcal{P}(v_k)\setminus\mathcal{P}(s)$ and exact logical-OR constraints $w_{s,k} \le \sum_{m\in\mathcal{Q}} z_m$, $w_{s,k} \ge z_m$ | `lp_reliability_planning_milp.jl` (`solve_switch_placement_milp`, `compute_switch_pareto_frontier`) |

---

## 3. Why Continuous LP Guarantees Binary Paths (TU Proof Summary)

Let $\mathbf{A} = [\mathbf{C}_{ft}^\top,\; -\mathbf{C}_{ft}^\top,\; -\mathbf{C}_g] \in \{-1,0,+1\}^{n_b \times (2n_l + n_g)}$. Under the **Heller–Tompkins (1956) / Ghouila-Houri (1962)** sufficient condition, partitioning rows into $R_1 = \{1,\dots,n_b\}$ and $R_2 = \emptyset$:
- Every column of $\pm\mathbf{C}_{ft}^\top$ has exactly one $+1$ and one $-1$ in $R_1$ (opposite signs in the same partition).
- Every column of $-\mathbf{C}_g$ has a single $-1$ in $R_1$.

Hence $\mathbf{A}$ is **Totally Unimodular (TU)**. By the **Hoffman–Kruskal (1956) Theorem**, because $\mathbf{b}_s = -\mathbf{e}_s$ and variable bounds $\mathbf{0}, \mathbf{1}$ are integral, every extreme point of $\{\mathbf{x}: \mathbf{A}\mathbf{x} = -\mathbf{e}_s,\; \mathbf{0}\le\mathbf{x}\le\mathbf{1}\}$ is binary $\mathbf{x}^* \in \{0,1\}^{2n_l+n_g}$. Minimizing $\sum_k (f_{ij,k} + f_{ji,k})$ eliminates opposing flows and returns the unique supply path on a radial forest.

---

## 4. Bugs Fixed in `reliability_assessment_linear_programming.jl`

1. **Bus-Index vs Demand-Row Misalignment:** The previous version wrote `path_set_T[index_child[f], index_ss[f]] = 1`, indexing rows of `path_set_T` (demand order `1:nd`) with an internal bus index (e.g., bus `2` instead of demand index `1`). Now uses explicit `bus_to_demand` lookup and full `P_all`.
2. **Branch Double-Counting in Feeder Totals:** The previous inner product `path_set[:, index_ss[f]]' * (path_set_T * lambda_ij)` multiplied every branch's failure rate $\lambda_k$ by its number of downstream load buses (inflating IEEE 33-bus $N_1^T$ from `3.60` to `24.70` f/yr). Replaced with exact linear membership $F_{f,k} = P^{\text{all}}_{v_k, e_f}$ via each branch's unique downstream child bus $v_k$.
3. **ASAI Aggregation Error:** The previous code computed `mean(1.0 .- SAIDI_contrib ./ 8760.0)`, erroneously dividing system unavailability by $n_d = 32$. Fixed to `ASAI_sys = 1.0 - sum(SAIDI_contrib) / 8760.0`.

---

## 5. Verified Benchmark Results (Exact FMEA Cross-Check)

### A. Baseline LP Reliability Assessment (All Branches Switched)

| Metric | 6-Bus 2-Feeder | IEEE 33-Bus | Units |
| :--- | :---: | :---: | :--- |
| Total Customers / Peak Load | 500 / 500 | 3,715 / 3,745 | cust / kW |
| Total Feeder Length | 6.5 | 18.0 | km |
| **SAIFI** | **0.6600** | **3.6000** | int./cust./yr |
| **SAIDI** | **1.4400** | **5.1690** | hr/cust./yr |
| **CAIDI** | **2.1818** | **1.4358** | hr/int. |
| **ASAI** | **0.999836** | **0.999410** | --- |
| **EENS** ($\bar{\mu} = 0.819726$) | **0.5902** | **15.8461** | MWh/yr |
| Max TU Integrality Error | `0.00e+00` | `0.00e+00` | --- |
| Max $\|\text{CID}_{\text{LP}} - \text{CID}_{\text{FMEA}}\|$ | `2.22e-16` | `6.22e-15` | hr/yr |

### B. IEEE 33-Bus Optimal Sectionalizing Switch Placement Pareto Frontier

| $K$ | SAIDI (hr/yr) | % Max Reduction | EENS (MWh/yr) | ASAI | FMEA Err | Optimal Switch Branches $(u \to v)$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| 0 | 10.8000 | 0.00% | 33.1546 | 0.998767 | `0.0e+00` | None (feeder-head CB only) |
| 1 | 8.5604 | 39.77% | 26.3345 | 0.999023 | `6.2e-15` | `(4->5)` |
| 2 | 7.3055 | 62.06% | 22.4638 | 0.999166 | `8.9e-15` | `(6->7), (6->26)` |
| 3 | 6.5830 | 74.89% | 20.2440 | 0.999249 | `1.2e-14` | `(6->7), (2->19), (6->26)` |
| 4 | 6.1332 | 82.88% | 18.8594 | 0.999300 | `1.3e-14` | `(6->7), (2->19), (3->23), (6->26)` |
| 5 | 5.8167 | 88.50% | 17.8954 | 0.999336 | `1.3e-14` | `(3->4), (7->8), (2->19), (3->23), (6->26)` |
| 6 | **5.6423** | **91.60%** | **17.3643** | **0.999356** | `1.3e-14` | `(3->4), (6->7), (10->11), (2->19), (3->23), (6->26)` |
| 32 | 5.1690 | 100.00% | 15.8461 | 0.999410 | `1.4e-14` | All 32 branches switched |

---

## 6. Prerequisites & How to Run

Install Julia 1.9+ / 1.10+ and the required packages once:

```julia
using Pkg
Pkg.add(["JuMP", "HiGHS", "Plots"])
```

Run the baseline LP reliability assessment + FMEA cross-check:

```bash
julia reliability_assessment_linear_programming.jl
```

Run the Optimal Sectionalizing Switch Placement MILP (Mode A Pareto + Mode B compliance targets):

```bash
julia lp_reliability_planning_milp.jl
```

---

## 7. Homework Exercises

1. **Tie-Switch Backfeed on the 6-Bus 2-Feeder Benchmark:** Add a normally-open tie switch between Bus 3 (Feeder 1) and Bus 6 (Feeder 2) allowing Bus 3 to be restored in $\tau^{SW} = 1.0$ hr upon faults on $(1,2)$ or $(2,3)$. Compute the new $\text{CID}_2, \text{CID}_3, \text{CID}_4$, SAIDI, ASAI, and EENS by hand and verify in `reliability_assessment_linear_programming.jl`.
2. **Economic Switch CAPEX vs VoLL Co-Optimization on IEEE 33-Bus:** Call `solve_switch_placement_milp(create_test_case_33(); objective=:ECONOMIC, c_sw=1500.0, voll=v)` for $\text{VoLL} \in \{2000, 5000, 10000\}$ USD/MWh. Compare optimal $K^*$, switch locations, total annualized cost, SAIDI, and EENS, and verify every solution with `analytical_fmea_crosscheck`.

---

## 8. Key References

1. G. Muñoz-Delgado, J. Contreras, and J. M. Arroyo, "Reliability Assessment for Distribution Optimization Models: A Non-Simulation-Based Linear Programming Approach," *IEEE Transactions on Smart Grid*, vol. 9, no. 4, pp. 3048–3059, Jul. 2018.
2. R. Billinton and R. N. Allan, *Reliability Evaluation of Power Systems*, 2nd ed., Plenum Press, 1996, Ch. 7.
3. W. Li, *Risk Assessment of Power Systems: Models, Methods, and Applications*, IEEE Press / Wiley, 2005.
4. A. J. Hoffman and J. B. Kruskal, "Integral Boundary Points of Convex Polyhedra," in *Linear Inequalities and Related Systems*, Princeton Univ. Press, 1956, pp. 223–246.
5. IEEE Std 1366-2012, *IEEE Guide for Electric Power Distribution Reliability Indices*.
