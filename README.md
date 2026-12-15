# Power Systems Reliability Assessment

Companion computational repository for the **Electric Power System Reliability Assessment** graduate course at **Xi'an Jiaotong University (XJTU)**. The repository spans classical **Hierarchical Levels I, II, and III (HL1–HL3)** adequacy evaluation (Billinton & Allan; Billinton & Li) as well as four modern research-grade extension modules written in **Julia (`JuMP` + `HiGHS`)** and **MATLAB (`MATPOWER`)**.

---

## Repository Map

```text
PowerSystemsReliabilityAssessment/
├── GeneratingAdequacy/                       # HL1 Generation Adequacy (Julia)
├── Montecarlo_nsq_single/                    # HL2 Non-Sequential MCS with DC-OPF (MATLAB)
├── Montecarlo_seq/                           # HL2 Sequential Chronological MCS (MATLAB)
├── DistributionAdequacy/                     # HL3 LP Reliability & Switch-Placement MILP (Julia)
│   ├── reliability_assessment_linear_programming.jl
│   ├── lp_reliability_planning_milp.jl
│   └── README_LP_Reliability.md
├── AdvancedTopics/
│   ├── ML_Tutorial_StepByStep.jl             # ML-Enhanced Reliability (Julia): 6-step tutorial
│   ├── ML_Reliability_Examples.jl            # DBBN + Weibull PHM + RH-UC Sequential MCS
│   ├── ML_OPF_Surrogate_and_IS.jl            # Hybrid MLP DC-OPF Screening & Cross-Entropy IS
│   ├── ML_Reliability_Guide.md               # Comprehensive ML reliability theory-to-code guide
│   ├── README_ML_Materials.md                # ML module overview & setup
│   ├── ResilienceAssessment/                 # Power–Natural Gas Extreme-Weather Resilience (Julia)
│   │   ├── Hurricane_Fragility_and_IEF.jl    # Holland hurricane, fragility & PWL dynamic line-pack IEF
│   │   ├── Resilience_Tutorial_StepByStep.jl # 5-step classroom tutorial (fragility -> ΦΛΕΠ trapezoid)
│   │   └── README_Resilience_Assessment.md
│   └── ResilientMarket/                      # Resilient Spot Markets & Mobile Restoration (Julia)
│       ├── TwoStage_Robust_UC_CCG.jl         # Two-Stage Hurricane-Aware Robust UC via C&CG
│       ├── MESS_TimeSpace_Restoration.jl     # Compact Multi-Layer Time-Space Network MESS MILP
│       └── README_Resilient_Market.md
└── README.md
```

---

## Modules Overview

### 1. HL1 — Generating System Adequacy (`GeneratingAdequacy/`)
* **Language:** Julia
* **Scope:** Capacity Outage Probability Tables (COPT), Markov birth–death models, and generation-only adequacy indices (**LOLE**, **LOLP**, **EENS**) under the copper-sheet assumption.

### 2. HL2 — Composite System Adequacy via Monte Carlo Simulation (`Montecarlo_nsq_single/` & `Montecarlo_seq/`)
* **Language:** MATLAB + MATPOWER (IEEE RTS-24 bus test system)
* **Non-Sequential MCS (`Montecarlo_nsq_single/`):** State-sampling reliability evaluation using DC-OPF minimum load shedding (`nsqMain.m`, `mc_sampling.m`, `mc_simulation.m`, `case24_ieee_rts.m`).
* **Sequential MCS (`Montecarlo_seq/`):** Chronological hourly simulation using TTF/TTR state transitions and the IEEE RTS-79 8,736-hour load curve (`seqMain.m`, `seq_mcsampling.m`, `seq_mcsimulation.m`, `anloducurve.m`), capturing frequency and duration indices alongside nodal EENS/LOLE.

### 3. HL3 — Non-Simulation LP Distribution Reliability & Planning MILP (`DistributionAdequacy/`)
* **Language:** Julia (`JuMP`, `HiGHS`, `SparseArrays`, `LinearAlgebra`, `Plots`, `Printf`, `Statistics`)
* **Files:**
  * `DistributionAdequacy/reliability_assessment_linear_programming.jl` — Totally Unimodular (TU) network-flow LP for exact binary supply paths, exact Type I (repair-and-switching) & Type II (switching-only) interruption decomposition, 6-bus 2-feeder and IEEE 33-bus benchmarks, and analytical FMEA cross-check (`< 1e-12`).
  * `DistributionAdequacy/lp_reliability_planning_milp.jl` — Endogenous reliability-constrained **Optimal Sectionalizing Switch Placement MILP** (Muñoz-Delgado, Contreras & Arroyo, *IEEE TSG* 2018), computing the IEEE 33-bus Pareto frontier ($K = 0,\dots,6, 32$) and regulatory minimum-switch compliance plans ($\text{SAIDI} \le \overline{\text{SAIDI}}$).
  * `DistributionAdequacy/README_LP_Reliability.md` — Theory-to-code mapping, TU proof summary, and homework exercises.

### 4. Machine Learning Enhanced Reliability Assessment (`AdvancedTopics/`)
* **Language:** Julia (`JuMP`, `HiGHS`, `Plots`, `Distributions`, `LinearAlgebra`, `Random`, `Statistics`, `Printf`)
* **Files:**
  * `AdvancedTopics/ML_OPF_Surrogate_and_IS.jl` — Two-stage hybrid MLP DC-OPF screening with uncertainty margin $\tau$ and Cross-Entropy optimal Importance Sampling (CE-IS) for HL2 Non-Sequential MCS variance reduction.
  * `AdvancedTopics/ML_Reliability_Examples.jl` — Probabilistic renewables (DBBN), equipment aging (Weibull Proportional Hazards Model), and Rolling-Horizon MILP Unit Commitment coupled inside Sequential MCS (Lin & Shang, *IEEE TPWRS* 2021).
  * `AdvancedTopics/ML_Tutorial_StepByStep.jl` — 6-step hands-on classroom tutorial covering all three pillars.
  * `AdvancedTopics/ML_Reliability_Guide.md` & `AdvancedTopics/README_ML_Materials.md` — Theory guide, parameter reference, and exercises.

### 5. Resilience Assessment of Interdependent Power–Gas Systems (`AdvancedTopics/ResilienceAssessment/`)
* **Language:** Julia (`JuMP`, `HiGHS`, `Distributions`, `Random`, `Statistics`, `Printf`, `Plots`)
* **Files:**
  * `AdvancedTopics/ResilienceAssessment/Hurricane_Fragility_and_IEF.jl` — Moving Holland hurricane wind/rainfall field, coupled tower/conductor fragility, incremental piecewise-linear (PWL) Weymouth dynamic line-pack Integrated Energy Flow (IEF) MILP, and Spatial-Temporal Sequential MCS quantifying $\Phi\Lambda E\Pi$ resilience metrics (Panteli et al., *IEEE TPWRS* 2017; Correa-Posada & Sánchez-Martín, *IEEE TPWRS* 2015).
  * `AdvancedTopics/ResilienceAssessment/Resilience_Tutorial_StepByStep.jl` — 5-step guided tutorial from fragility curves to line-pack depletion and resilience trapezoids.
  * `AdvancedTopics/ResilienceAssessment/README_Resilience_Assessment.md` — Full documentation and exercises.

### 6. Resilient Spot Market Management & Mobile Restoration (`AdvancedTopics/ResilientMarket/`)
* **Language:** Julia (`JuMP`, `HiGHS`, `Plots`, `LinearAlgebra`, `Printf`, `Statistics`)
* **Files:**
  * `AdvancedTopics/ResilientMarket/TwoStage_Robust_UC_CCG.jl` — Two-Stage Hurricane-Aware Robust Unit Commitment over dynamic uncertainty sets $\mathcal{U}(\Pi, K_t)$, solved via Column-and-Constraint Generation (C&CG) with strong LP duality and Big-$M$ linearization (Zeng & Zhao, *ORL* 2013; Zhao et al., 2019).
  * `AdvancedTopics/ResilientMarket/MESS_TimeSpace_Restoration.jl` — Compact Multi-Layer Time-Space Network (TSN) Rolling-Horizon MILP for Mobile Energy Storage System (MESS) routing, SOC scheduling, and critical load restoration (Yao et al., *IEEE TSG* 2019).
  * `AdvancedTopics/ResilientMarket/README_Resilient_Market.md` — Theory-to-code mapping, C&CG duality notes, and homework projects.

---

## Prerequisites & Quick Start

### Julia Modules (HL1, HL3 LP/MILP, ML, Resilience, Resilient Market)
1. Install **Julia 1.9+ / 1.10+**.
2. Install core packages once in the Julia REPL:
   ```julia
   using Pkg
   Pkg.add(["JuMP", "HiGHS", "Plots", "Distributions"])
   ```
   *(Standard library packages `SparseArrays`, `LinearAlgebra`, `Random`, `Statistics`, `Printf` ship with Julia.)*
3. Run any script from its module folder, e.g.:
   ```bash
   julia DistributionAdequacy/reliability_assessment_linear_programming.jl
   julia DistributionAdequacy/lp_reliability_planning_milp.jl
   julia AdvancedTopics/ML_OPF_Surrogate_and_IS.jl
   julia AdvancedTopics/ResilienceAssessment/Hurricane_Fragility_and_IEF.jl
   julia AdvancedTopics/ResilientMarket/TwoStage_Robust_UC_CCG.jl
   ```

### MATLAB Modules (HL2 Non-Sequential & Sequential MCS)
* **MATLAB** (R2020b+) with **[MATPOWER](https://matpower.org/)** installed (MIPS default solver; CPLEX or Gurobi recommended for large Sequential MCS runs).
* Run `nsqMain` inside `Montecarlo_nsq_single/` or `seqMain` inside `Montecarlo_seq/`.

---

## Core Course References

1. R. Billinton and R. N. Allan, *Reliability Evaluation of Power Systems*, 2nd ed., Plenum Press, 1996.
2. R. Billinton and W. Li, *Reliability Assessment of Electric Power Systems Using Monte Carlo Methods*, Plenum Press, 1994.
3. W. Li, *Risk Assessment of Power Systems: Models, Methods, and Applications*, IEEE Press / Wiley, 2005.
4. G. Muñoz-Delgado, J. Contreras, and J. M. Arroyo, "Reliability Assessment for Distribution Optimization Models: A Non-Simulation-Based Linear Programming Approach," *IEEE Trans. Smart Grid*, vol. 9, no. 4, pp. 3048–3059, 2018.
5. M. Panteli, P. Mancarella, D. N. Trakas, E. Kyriakides, and N. D. Hatziargyriou, "Metrics and Quantification of Operational and Infrastructure Resilience in Power Systems," *IEEE Trans. Power Syst.*, vol. 32, no. 6, pp. 4732–4742, 2017.
6. C. Lin and C. Shang, "Machine Learning Enhanced Sequential Monte Carlo for Power System Reliability," *IEEE Trans. Power Syst.*, 2021.
7. B. Zeng and L. Zhao, "Solving Two-Stage Robust Optimization Problems Using a Column-and-Constraint Generation Method," *Operations Research Letters*, vol. 41, no. 5, pp. 457–461, 2013.
8. IEEE Std 1366-2012, *IEEE Guide for Electric Power Distribution Reliability Indices*.

---

## License

This repository is developed for academic instruction and research at Xi'an Jiaotong University.
