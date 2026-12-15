# Machine Learning Enhanced Power System Reliability Assessment — Code Guide

This guide accompanies **`MachineLearning.tex`** in the *Electric Power System Reliability Assessment* course (Xi'an Jiaotong University) and maps all three methodological pillars directly to the companion Julia suite.

## Overview of the Three Pillars

Modern power system reliability assessment extends Billinton & Li's HL1/HL2/MCS foundations along three complementary ML-enabled directions:

| Pillar | Reliability Bottleneck | ML / Statistical Method | Companion Julia File |
|---|---|---|---|
| **Pillar I** | $10^5$–$10^6$ HL2 DC-OPF LP evaluations in Non-Sequential MCS | Multi-task MLP OPF Surrogate + **Two-Stage Hybrid Screening** with uncertainty margin $\tau$ | `ML_OPF_Surrogate_and_IS.jl` |
| **Pillar II** | $O(1/\sqrt{N \cdot \text{LOLP}})$ rare-event CoV explosion in MCS | **Cross-Entropy Optimal Importance Sampling (CE-IS)** with analytical Bernoulli tilting & likelihood ratio $W(x)$ | `ML_OPF_Surrogate_and_IS.jl` |
| **Pillar III** | Coupled non-parametric renewables, stress-accelerated aging, & chronological UC | **DBBN + Weibull PHM + Outage-Aware RH-UC + Double-Layer ESS** in Sequential MCS (Lin & Shang, IEEE TPWRS 2021) | `ML_Reliability_Examples.jl` |
| **Tutorial** | Guided onboarding across all 3 pillars | 6 self-contained mini-experiments (inverse-CDF, PHM, coupling, RH-UC, CoV, CE-IS) | `ML_Tutorial_StepByStep.jl` |

---

## Prerequisites & Setup

Tested with **Julia 1.9 / 1.10+**. Install dependencies once:

```julia
using Pkg
Pkg.add(["JuMP", "HiGHS", "LinearAlgebra", "Random", "Statistics", "Distributions", "Printf", "Plots"])
```

---

## Pillar I: HL2 OPF Surrogate & Two-Stage Hybrid State Screening

**File:** `ML_OPF_Surrogate_and_IS.jl` (Sections 1–3)

### 6-Bus, 8-Generator, 9-Line RBTS-Inspired Test System
- **Installed Capacity:** 240 MW across Bus 1 (G1–G3: 40, 40, 30 MW) and Bus 2 (G4–G8: 40, 30, 20, 20, 20 MW).
- **Peak Bus Loads:** $[0, 20, 85, 40, 20, 20]$ MW (total 185 MW), scaled by truncated normal load factor $L \sim \mathcal{N}(0.90, 0.07^2)$ on $[0.70, 1.08]$.
- **Network:** 9 lines including parallel corridors (1–3, 2–4) and the single radial feeder L9 (Bus 5–6, FOR = 0.0020).
- **Reference Exact DC-OPF MCS ($N = 100{,}000$):** $\text{LOLP} = 0.00593 \pm 0.00024$, $\text{EENS} = 706.72 \pm 34.56\text{ MWh/yr}$.

### Key Functions
- `build_rbts_6bus_system()` — Constructs the exact 6-bus `CompositeSystem`.
- `solve_dc_opf_min_shed(sys, x_state, load_factor)` — Exact JuMP/HiGHS DC-OPF minimum load-shedding LP (Billinton & Li 1994, Ch. 6).
- `generate_outage_enriched_training_set(sys, rng; n_per_tier=1000)` — Samples across $1\times, 4\times, 8\times, 14\times$ base FOR tiers so the MLP sees rich boundary/failure coverage.
- `init_mlp`, `forward_mlp`, `train_mlp!` — Pure-Julia `LinearAlgebra` 19→48→24→2 MLP (classification logit + softplus DNS regression) trained with analytical backpropagation and Adam.
- `evaluate_hybrid_screening(probs, dns_pred, dns_exact, tau; mode)` — Implements both:
  - **Mode A (`:safe_filter`, recommended):** Invoke exact DC-OPF LP whenever $\hat{p}(x) \ge 0.5 - \tau$; skip LP only for confidently safe states ($\hat{p}(x) < 0.5 - \tau$). Guarantees **zero false positives** and exact DNS on all verified failures.
  - **Mode B (`:uncertainty_band`):** Invoke exact LP only inside $|\hat{p}(x) - 0.5| < \tau$; use $\widehat{\text{DNS}}(x)$ for confident failure states.

### Verified Benchmark Summary ($N_{\text{test}} = 100{,}000$, $N_{\text{train}} = 4{,}000$)
- Pure MLP (`0` test LPs) achieves **99.91% accuracy**, yet still suffers **+10.62% LOLP bias** due to rare-event false positives.
- Mode A Hybrid Screening at $\tau = 0.45$ requires only **737 online LP solves (0.74%, 135.7× online reduction; 21.1× total including training)** while achieving **-0.67% LOLP error** and **-0.09% EENS error** (`706.12` vs `706.72 MWh/yr`).

---

## Pillar II: Cross-Entropy Optimal Importance Sampling (CE-IS)

**File:** `ML_OPF_Surrogate_and_IS.jl` (Section 4)

### Mathematical Pipeline
1. **Zero-variance target density:** $q^*(x) = \mathbb{I}(H(x) > 0)\,p(x) / \text{LOLP}$.
2. **Closed-form KL-minimization update** (Rubinstein & Kroese 2004, Eq. 3.16; Gonzalez-Fernandez et al. 2013, Eq. 13):
   $$\tilde{u}_i^{(k+1)} = \frac{\sum_{s=1}^{N_{\text{pre}}} \mathbb{I}(H(x^{(s)}) > 0)\, W(x^{(s)}; u, \tilde{u}^{(k)})\, (1 - x_i^{(s)})}{\sum_{s=1}^{N_{\text{pre}}} \mathbb{I}(H(x^{(s)}) > 0)\, W(x^{(s)}; u, \tilde{u}^{(k)})}$$
   with target event threshold strictly clamped at $\gamma^* = 10^{-4}\text{ MW}$ to prevent weight degeneracy across multimodal failure modes (generation deficits vs. radial line L9).
3. **Likelihood-ratio weight:**
   $$W(x; u, \tilde{u}) = \prod_{i=1}^{m} \left(\frac{u_i}{\tilde{u}_i}\right)^{1-x_i}\left(\frac{1-u_i}{1-\tilde{u}_i}\right)^{x_i}$$

### Key Functions & Verified Results
- `likelihood_ratio_bernoulli(x_state, u_base, u_tilde)` — Log-space stable weight computation.
- `run_cross_entropy_is(sys, rng; n_pre=1000, n_iter=4, n_main=10000, alpha=0.70)` — Automatically discovers the critical bottlenecks: 40 MW units G1/G2/G4 tilted $11\times$–$13\times$ and radial feeder L9 tilted **$158\times$** ($\tilde{u}_{L9}^* \approx 0.316 \approx P(x_{L9}=0 \mid H > 0)$).
- **Variance Reduction:** Achieves **10.6× VRF for LOLP** and **24.7× VRF for EENS**, reaching LOLP $\text{CoV} \le 0.05$ in **3,100 main samples** versus **67,800 samples** for Standard MCS (**21.9× fewer main samples**).

---

## Pillar III: DBBN + Weibull PHM + Outage-Aware RH-UC in Sequential MCS

**File:** `ML_Reliability_Examples.jl`

### Unified 3-Unit Thermal + Storage Benchmark (Aligned with Slides)
| Unit | $P_{\max}$ (MW) | $P_{\min}$ (MW) | Ramp (MW/h) | $TU/TD$ (h) | $C_{\text{fix}}$ (\$/h) | $C_{\text{start}}$ (\$) | $C_{\text{var}}$ (\$/MWh) | PHM $a$ (h) |
|---|---|---|---|---|---|---|---|---|
| G1 (Coal) | 600 | 150 | 200 | 8 | 400 | 5000 | 25 | 5000 |
| G2 (Gas Interm.) | 350 | 50 | 100 | 4 | 200 | 2000 | 45 | 4000 |
| G3 (Gas Peaking) | 200 | 20 | 60 | 1 | 100 | 500 | 75 | 3000 |

- **ESS:** $E_{\text{cap}} = 300\text{ MWh}$, $P_c^{\max} = P_d^{\max} = 60\text{ MW}$, $\eta_c = \eta_d = 0.95$, $\text{SOC} \in [0.10, 0.90]$, tracking tolerance $\alpha = 0.20$.
- **PHM Hazard Formula:** $h(t, Z) = a^{-b} b t^{b-1} \exp(\gamma_1 Z_1 + \gamma_2 Z_2^2)$ with $b = 3.0$, $\gamma_1 = 0.5$, $\gamma_2 = 1.0$. For G1 at $t = 1000\text{ h}$, baseline $h_0 = 2.40 \times 10^{-5}\text{ h}^{-1}$, rising to $1.61 \times 10^{-4}\text{ h}^{-1}$ ($6.70\times$) under severe stress ($Z_1=2, Z_2=0.95$).

### Key Functions
- `train_dbbn`, `sample_dbbn`, `twist_dbbn`, `sample_dbbn_with_likelihood` — Markov DBBN MLE training, sampling, and exponential tilting.
- `compute_hazard_rate`, `update_outage_probability` — Weibull PHM hazard and recursive failure probability $F(t) = 1 - R(t\mid t-1)(1 - F(t-1))$.
- `solve_day_ahead_soc_reference` — Upper-layer 24h cyclic storage dispatch generating `soc_ref`.
- `solve_rh_uc_milp`, `solve_rh_uc_linear`, `solve_rh_uc` — Outage-aware MILP (with Big-$M$ relaxed ramp-down & outage-relaxed minimum up-time) and linear relaxation modes, both returning `(p_opt, u_opt, soc_opt, shed_opt)`.

---

## Hands-On Julia Exercises

1. **Hybrid Screening Margin Trade-Off (Pillar I):** In `ML_OPF_Surrogate_and_IS.jl`, sweep $\tau \in \{0.0, 0.15, 0.30, 0.40, 0.45, 0.48\}$ under both `:safe_filter` and `:uncertainty_band`. Plot online LP call rate vs. $|\text{EENS relative error}|$ and explain why `:safe_filter` eliminates false-positive LOLP bias.
2. **CE-IS Multimodal Robustness (Pillar II):** Modify `build_rbts_6bus_system()` to add a second parallel line between Bus 5 and Bus 6 (eliminating the radial bottleneck). Re-run `run_cross_entropy_is` and compare the learned $\tilde{u}_{L9}^*$, LOLP, and VRF before and after grid reinforcement.
3. **PHM Stress Sensitivity (Pillar III):** In `ML_Reliability_Examples.jl`, toggle `use_phm = false` vs. `use_phm = true` and vary $\gamma_2 \in \{0.5, 1.0, 1.5, 2.0\}$. Quantify how thermal loading coupling increases outages/scenario and EENS.
4. **Rolling-Horizon Window Study (Pillar III):** Run `run_reliability_evaluation(m_roll = m)` for $m \in \{1, 3, 6, 12\}$ and compare hourly LOLP, EENS, and MILP runtime.

---

## Troubleshooting

- **Slow MILP execution in Pillar III:** Set `use_milp = false` for rapid exploration, or reduce `max_samples = 50` during debugging before running full 200-scenario MILP sweeps.
- **Plots not showing in headless terminals:** All scripts save PNG figures directly (`hl2_surrogate_and_ce_is.png`, `reliability_convergence.png`, `step1_dbbn_samples.png`, `step2_phm_loading.png`, `step5_convergence.png`). Set `ENV["GKSwstype"] = "100"` if running on a headless server.

---

## Key References

1. Billinton, R., & Li, W. (1994). *Reliability Assessment of Electric Power Systems Using Monte Carlo Methods*. Springer.
2. Billinton, R., et al. (1989). "A reliability test system for educational purposes—Basic data." *IEEE TPWRS*, 4(3), 1238–1244.
3. Rubinstein, R. Y., & Kroese, D. P. (2004). *The Cross-Entropy Method*. Springer.
4. Gonzalez-Fernandez, R. A., et al. (2013). "Composite systems reliability evaluation based on Monte Carlo simulation and cross-entropy methods." *IEEE TPWRS*, 28(2), 1880–1888.
5. Lin, Y., & Shang, C. (2021). "Reliability evaluation on a joint machine learning and optimization framework." *IEEE TPWRS*, 36(4), 3421–3434.
6. Bugaje, A.-A. B., Cremer, J. L., & Strbac, G. (2023). "Split-based sequential sampling for real-time security assessment." *Int. J. Electr. Power Energy Syst.*, 145, 108627.
