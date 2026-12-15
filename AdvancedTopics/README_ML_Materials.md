# Machine Learning Enhanced Power System Reliability Assessment — Course Materials

This directory contains the complete companion Julia suite and documentation for the **`MachineLearning.tex`** extension chapter of *Electric Power System Reliability Assessment* (Xi'an Jiaotong University).

## File Map

| File | Pillar Coverage | Role & Description |
|---|---|---|
| **`ML_Tutorial_StepByStep.jl`** | Pillars I, II, III | **Start here.** 6 self-contained beginner steps: DBBN inverse-CDF sampling, Weibull PHM stress curves, coupled dispatch-PHM-repair loop, RH-UC foresight comparison, authentic Bernoulli CoV convergence, and a 4-unit Cross-Entropy IS preview. Generates 3 PNG plots. |
| **`ML_OPF_Surrogate_and_IS.jl`** | **Pillars I & II** | **HL2 Composite Adequacy Suite.** 6-bus, 8-generator (240 MW), 9-line RBTS-inspired DC-OPF LP (`JuMP`+`HiGHS`), pure-Julia 19→48→24→2 MLP surrogate with analytical backpropagation + Adam, Two-Stage Hybrid State Screening (Mode A safe-filter & Mode B uncertainty band), and Cross-Entropy Optimal Importance Sampling (CE-IS) with CoV/VRF plots. |
| **`ML_Reliability_Examples.jl`** | **Pillar III** | **Sequential MCS Coupling Suite (Lin & Shang, IEEE TPWRS 2021).** Full Markov DBBN MLE training + exponential tilting, Weibull PHM stress-dependent aging, Day-Ahead double-layer ESS SOC reference, and outage-aware Big-$M$ Rolling-Horizon MILP/LP Unit Commitment in Sequential MCS. |
| **`ML_Reliability_Guide.md`** | All 3 Pillars | Detailed lecture-to-code mapping, exact test-system parameter tables, verified oracle benchmarks, 4 hands-on Julia exercises, and troubleshooting. |
| **`README_ML_Materials.md`** | All 3 Pillars | Quick-start instructions, package setup, and recommended study sequence (this file). |

---

## Quick Start

### 1. Install Julia Dependencies (Julia 1.9 / 1.10+)

```julia
using Pkg
Pkg.add(["JuMP", "HiGHS", "LinearAlgebra", "Random", "Statistics", "Distributions", "Printf", "Plots"])
```

### 2. Recommended Execution Order

```bash
# Step 1: 6-step guided tutorial (~1 minute)
julia ML_Tutorial_StepByStep.jl

# Step 2: Pillars I & II — 6-bus HL2 OPF Surrogate Screening & Cross-Entropy IS (~2-4 minutes)
julia ML_OPF_Surrogate_and_IS.jl

# Step 3: Pillar III — DBBN + PHM + Outage-Aware Rolling-Horizon MILP UC SMC (~3-8 minutes)
julia ML_Reliability_Examples.jl
```

---

## Generated Figures

- From `ML_Tutorial_StepByStep.jl`:
  - `step1_dbbn_samples.png` — DBBN inverse-CDF wind power histogram
  - `step2_phm_loading.png` — Weibull PHM hazard sensitivity across loading $Z_2$ and temperature $Z_1$
  - `step5_convergence.png` — Standard MCS $O(1/\sqrt{N})$ CoV decay
- From `ML_OPF_Surrogate_and_IS.jl`:
  - `hl2_surrogate_and_ce_is.png` — Two-panel benchmark: Standard MCS vs. CE-IS CoV convergence (log-log) and Hybrid Screening LP call rate vs. margin $\tau$
- From `ML_Reliability_Examples.jl`:
  - `reliability_convergence.png` — Three-panel Sequential MCS convergence (LOLP, CoV, and EENS)

---

## Verified Benchmark Expectations

1. **6-Bus HL2 Composite System (`ML_OPF_Surrogate_and_IS.jl`):**
   - Exact DC-OPF MCS ($N=100{,}000$): $\text{LOLP} \approx 0.00593$, $\text{EENS} \approx 706.7\text{ MWh/yr}$.
   - Two-Stage Hybrid Screening (Mode A safe-filter, $\tau = 0.45$): $<1\%$ online LP solves ($21\times$ total LP reduction including training) with $<1\%$ relative error in LOLP and $<0.2\%$ in EENS.
   - Cross-Entropy IS: $\sim 10\times$ VRF on LOLP and $\sim 24\times$ VRF on EENS; reaches $\text{CoV} \le 0.05$ in $\sim 3{,}100$ main samples vs. $\sim 67{,}800$ for Standard MCS.
2. **3-Unit + ESS Coupled Sequential MCS (`ML_Reliability_Examples.jl`):**
   - Enabling PHM thermal/loading stress coupling increases aged-fleet outages from $\sim 0.48$ to $\sim 0.79$ per scenario and raises daily EENS from $\sim 90$ to $\sim 204\text{ MWh/day}$ under $m=6\text{ h}$ MILP RH-UC.

---

## Course Connection

- **Builds on:** HL1 (COPT/LOLE), HL2 (DC-OPF composite adequacy), Non-Sequential & Sequential MCS, and Markov models (Billinton & Li 1994).
- **Pairs with:** `MachineLearning.tex` / `MachineLearning.pdf` in the lecture slides repository.
- **Leads into:** Resilience Assessment, Resilient Power Markets, and LP-based Distribution Reliability Assessment.
