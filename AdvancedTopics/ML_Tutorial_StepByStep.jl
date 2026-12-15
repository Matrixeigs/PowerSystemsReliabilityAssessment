"""
Step-by-Step Tutorial: Machine Learning Enhanced Reliability Assessment
=======================================================================

Self-contained beginner walkthrough covering all three pillars of
`MachineLearning.tex`:
  - Step 1: DBBN Discrete Non-Parametric Renewable Sampling (Inverse-CDF)
  - Step 2: Weibull Proportional Hazard Model (PHM) Stress-Dependent Failures
  - Step 3: Bidirectional Coupling Loop (Dispatch <-> PHM <-> Repair Timer)
  - Step 4: Rolling-Horizon vs. Myopic vs. Day-Ahead UC Foresight Trade-off
  - Step 5: Monte Carlo Convergence Monitoring via CoV (Billinton & Li 1994)
  - Step 6: HL2 OPF Surrogate Screening & Cross-Entropy Importance Sampling Preview

References:
  - Billinton & Li (1994), Reliability Assessment of Electric Power Systems
    Using Monte Carlo Methods, Ch. 2, 6, 8.
  - Rubinstein & Kroese (2004), The Cross-Entropy Method, Ch. 3.
  - Gonzalez-Fernandez et al. (2013), IEEE TPWRS 28(2), 1880-1888.
  - Lin & Shang (2021), IEEE TPWRS 36(4), 3421-3434.

Course: Electric Power System Reliability Assessment (XJTU)
"""

using Random
using Distributions
using Statistics
using Printf
using Plots

Random.seed!(42)

println("="^72)
println("ML-Enhanced Reliability Assessment Tutorial — 6 Steps Across 3 Pillars")
println("="^72)

# =============================================================================
# STEP 1: DBBN — Discrete Non-Parametric Renewable Sampling (Pillar III)
# Reference: Lin & Shang (2021), Sec. II-A & III-B
# =============================================================================

println("\n### STEP 1: DBBN Discrete Renewable Sampling (Inverse-CDF) ###\n")

wind_bins = [0.0, 20.0, 40.0, 60.0, 80.0, 100.0]           # MW
wind_probs = [0.05, 0.10, 0.20, 0.35, 0.25, 0.05]          # sum = 1.0

function sample_discrete_cdf(bins::Vector{Float64}, probs::Vector{Float64}; u::Float64=rand())
    cdf = cumsum(probs)
    cdf[end] = 1.0
    idx = findfirst(c -> c >= u, cdf)
    return bins[idx], idx
end

# Exact worked example from MachineLearning.tex (u = 0.652 -> bin 4 -> 60 MW)
val_ex, idx_ex = sample_discrete_cdf(wind_bins, wind_probs; u=0.652)
@printf("Worked Example (u = 0.652): bin %d -> P_wind = %.0f MW\n", idx_ex, val_ex)

samples_step1 = [sample_discrete_cdf(wind_bins, wind_probs)[1] for _ in 1:1000]
@printf("1000 DBBN samples: empirical mean = %.2f MW (exact mean = %.2f MW)\n",
        mean(samples_step1), sum(wind_bins .* wind_probs))

histogram(samples_step1; bins=-10:20:110, xlabel="Wind Power (MW)", ylabel="Frequency",
          title="Step 1: DBBN Inverse-CDF Samples (1000 draws)", legend=false)
savefig("step1_dbbn_samples.png")
println("Saved plot: step1_dbbn_samples.png")

# =============================================================================
# STEP 2: WEIBULL PHM — Stress-Dependent Failure Rates (Pillar III)
# Reference: Cox (1972); Lin & Shang (2021), Eq. (2)
# Exact parameters match MachineLearning.tex G1 table: a=5000, b=3.0, g1=0.5, g2=1.0
# =============================================================================

println("\n### STEP 2: Weibull PHM Stress-Dependent Hazard Rate ###\n")

function phm_hazard(t_hours::Float64, z1_temp::Int, z2_load::Float64;
                    a::Float64=5000.0, b::Float64=3.0, g1::Float64=0.5, g2::Float64=1.0)
    # Lin & Shang (2021), Eq. (2): h(t, Z) = a^(-b) * b * t^(b-1) * exp(g1*Z1 + g2*Z2^2)
    h0 = (a^(-b)) * b * (t_hours^(b - 1.0))
    return h0 * exp(g1 * z1_temp + g2 * z2_load^2)
end

h_base = phm_hazard(1000.0, 0, 0.00)
scenarios_p2 = [
    ("Baseline (Z1=0, Z2=0.00)", 0, 0.00),
    ("Low      (Z1=0, Z2=0.50)", 0, 0.50),
    ("Medium   (Z1=1, Z2=0.75)", 1, 0.75),
    ("High     (Z1=1, Z2=0.95)", 1, 0.95),
    ("Severe   (Z1=2, Z2=0.95)", 2, 0.95),
]
println("Generator G1 at t = 1000 h (a = 5000 h, b = 3.0, g1 = 0.5, g2 = 1.0):")
for (label, z1, z2) in scenarios_p2
    h = phm_hazard(1000.0, z1, z2)
    @printf("  %-26s -> h = %.3e /h (%.2fx baseline)\n", label, h, h / h_base)
end

loadings = collect(0.0:0.05:1.0)
h_z0 = [phm_hazard(1000.0, 0, l) * 1e5 for l in loadings]
h_z1 = [phm_hazard(1000.0, 1, l) * 1e5 for l in loadings]
h_z2 = [phm_hazard(1000.0, 2, l) * 1e5 for l in loadings]

plot(loadings, h_z0; label="Normal (Z1=0)", lw=2, xlabel="Loading Fraction Z2",
     ylabel="Hazard Rate (1e-5 /h)", title="Step 2: Weibull PHM Stress Sensitivity (G1, t=1000h)")
plot!(loadings, h_z1; label="Hot (Z1=1)", lw=2)
plot!(loadings, h_z2; label="Severe Heat (Z1=2)", lw=2)
savefig("step2_phm_loading.png")
println("Saved plot: step2_phm_loading.png")

# =============================================================================
# STEP 3: BIDIRECTIONAL COUPLING LOOP (DISPATCH <-> PHM <-> REPAIR TIMER)
# =============================================================================

println("\n### STEP 3: Dispatch <-> PHM <-> Repair Timer Coupling Loop ###\n")

struct SimpleGen
    id::Int
    pmax::Float64
    cost::Float64
    scale_a::Float64
end

fleet = [
    SimpleGen(1, 600.0, 25.0, 5000.0),
    SimpleGen(2, 350.0, 45.0, 4000.0),
    SimpleGen(3, 200.0, 75.0, 3000.0),
]

function merit_order_dispatch(gens::Vector{SimpleGen}, load::Float64, repair_timers::Vector{Int})
    dispatch = zeros(Float64, length(gens))
    rem = load
    for idx in sortperm([g.cost for g in gens])
        if repair_timers[idx] == 0 && rem > 0.0
            p = min(gens[idx].pmax, rem)
            dispatch[idx] = p
            rem -= p
        end
    end
    return dispatch, max(0.0, rem)
end

# 24-hour chronological run with active repair timer (T_r = 6 hours)
ages = [3500.0, 3000.0, 2500.0]
F_cum = zeros(Float64, 3)
repair_timers = zeros(Int, 3)
T_r_step3 = 6
n_fail_events = 0
total_shed_step3 = 0.0

for hr in 1:24
    load_hr = 1000.0 * (0.62 + 0.38 * sin((hr - 8) * pi / 12.0))
    z1 = (11 <= hr <= 17) ? 2 : 0
    disp, shed = merit_order_dispatch(fleet, load_hr, repair_timers)
    total_shed_step3 += shed

    for i in eachindex(fleet)
        if repair_timers[i] > 0
            repair_timers[i] -= 1
            if repair_timers[i] == 0
                F_cum[i] = 0.0  # restored to fresh hazard state after repair
            end
        else
            z2 = disp[i] / fleet[i].pmax
            h = phm_hazard(ages[i] + hr, z1, z2; a=fleet[i].scale_a)
            F_cum[i] = 1.0 - exp(-h) * (1.0 - F_cum[i])
            if rand() < F_cum[i]
                repair_timers[i] = T_r_step3
                n_fail_events += 1
                @printf("  Hour %2d: G%d failed at %.0f%% loading (down for %d h)\n",
                        hr, fleet[i].id, 100.0 * z2, T_r_step3)
            end
        end
    end
end
@printf("24h coupled loop complete: %d failure(s), total load shed = %.1f MWh\n",
        n_fail_events, total_shed_step3)

# =============================================================================
# STEP 4: ROLLING-HORIZON FORESIGHT COMPARISON (CONCEPTUAL SUMMARY)
# =============================================================================

println("\n### STEP 4: Rolling-Horizon UC Foresight vs. Adaptability ###\n")
println("  Horizon m=1  (Myopic):     Exact current state, but blind to ramp-up peaks.")
println("  Horizon m=6  (RH-UC):      Captures multi-hour ramps & min up/down while")
println("                             updating hourly with realized DBBN renewables.")
println("  Horizon m=24 (Day-Ahead):  Global daily foresight, but exposed to 24h")
println("                             forecast errors; ideal for ESS SOC reference.")

# =============================================================================
# STEP 5: MONTE CARLO CONVERGENCE & COEFFICIENT OF VARIATION (CoV)
# Reference: Billinton & Li (1994), Eq. (2.27): beta = s_N / (mu_N * sqrt(N))
# =============================================================================

println("\n### STEP 5: Authentic Bernoulli MCS Convergence & CoV ###\n")

# Simulate N = 5000 independent Bernoulli adequacy trials with exact LOLP = 0.02
true_lolp_demo = 0.02
N_demo = 5000
trials = Float64.(rand(N_demo) .< true_lolp_demo)
chk_pts = collect(200:100:N_demo)
cov_vals = [std(@view(trials[1:n]); corrected=true) / (mean(@view(trials[1:n])) * sqrt(n))
            for n in chk_pts]

for n in [200, 500, 1000, 2000, 5000]
    m = mean(@view(trials[1:n]))
    c = std(@view(trials[1:n]); corrected=true) / (m * sqrt(n))
    @printf("  N = %4d | Est. LOLP = %.4f | CoV = %.4f (theory sqrt((1-p)/(Np)) = %.4f)\n",
            n, m, c, sqrt((1.0 - true_lolp_demo) / (n * true_lolp_demo)))
end

plot(chk_pts, cov_vals; lw=2, label="Empirical CoV", xlabel="Samples N",
     ylabel="Coefficient of Variation", title="Step 5: Standard MCS CoV Decay ~ 1/sqrt(N)")
hline!([0.05]; linestyle=:dash, lw=2, color=:red, label="Target CoV = 0.05")
savefig("step5_convergence.png")
println("Saved plot: step5_convergence.png")

# =============================================================================
# STEP 6: PILLARS I & II PREVIEW — HYBRID SCREENING & CROSS-ENTROPY IS
# References: Rubinstein & Kroese (2004) Eq. (3.16); Gonzalez-Fernandez (2013)
# =============================================================================

println("\n### STEP 6: Pillars I & II Preview (CE-IS & Surrogate Screening) ###\n")

# Analytical 4-generator HL1 mini-system: each 40 MW (FOR = 0.03), load = 100 MW.
# Failure occurs iff >= 2 units are out (available <= 80 MW < 100 MW).
# Exact LOLP = 1 - (0.97)^4 - 4*(0.03)*(0.97)^3 = 0.00518643.
u_mini = fill(0.03, 4)
exact_lolp_mini = 1.0 - 0.97^4 - 4 * 0.03 * 0.97^3
@printf("4-Unit Mini-System (4x40 MW, Load=100 MW): Exact LOLP = %.6f\n", exact_lolp_mini)

# Standard MCS with N = 2000 samples
N_mini = 2000
X_mc = Float64.(rand(N_mini, 4) .>= u_mini')
fail_mc = Float64.(vec(sum(X_mc; dims=2)) .<= 2.0)
lolp_mc_mini = mean(fail_mc)
cov_mc_mini = lolp_mc_mini > 0.0 ? std(fail_mc; corrected=true) / (lolp_mc_mini * sqrt(N_mini)) : NaN

# 2-Iteration Cross-Entropy IS tilting (Rubinstein & Kroese 2004, Eq. 3.16)
u_tilde = fill(0.20, 4)
for iter in 1:2
    Xk = Float64.(rand(1000, 4) .>= u_tilde')
    fk = vec(sum(Xk; dims=2)) .<= 2.0
    wk = [prod((u_mini[j] / u_tilde[j])^(1.0 - Xk[s, j]) *
               ((1.0 - u_mini[j]) / (1.0 - u_tilde[j]))^Xk[s, j] for j in 1:4) for s in 1:1000]
    denom = sum(wk[fk])
    if denom > 0.0
        u_hat = [sum(wk[fk] .* (1.0 .- Xk[fk, j])) / denom for j in 1:4]
        u_tilde .= 0.7 .* u_hat .+ 0.3 .* u_tilde
    end
end

X_is = Float64.(rand(N_mini, 4) .>= u_tilde')
y_is = zeros(Float64, N_mini)
for s in 1:N_mini
    if sum(@view(X_is[s, :])) <= 2.0
        w_s = prod((u_mini[j] / u_tilde[j])^(1.0 - X_is[s, j]) *
                   ((1.0 - u_mini[j]) / (1.0 - u_tilde[j]))^X_is[s, j] for j in 1:4)
        y_is[s] = w_s
    end
end
lolp_is_mini = mean(y_is)
cov_is_mini = std(y_is; corrected=true) / (lolp_is_mini * sqrt(N_mini))
vrf_mini = var(fail_mc; corrected=true) / var(y_is; corrected=true)

@printf("  Standard MCS (N=%d): LOLP = %.6f, CoV = %.4f\n", N_mini, lolp_mc_mini, cov_mc_mini)
@printf("  Cross-Entropy IS (N=%d, u_tilde=%.3f): LOLP = %.6f, CoV = %.4f (VRF = %.1fx)\n",
        N_mini, mean(u_tilde), lolp_is_mini, cov_is_mini, vrf_mini)

println("\nNext Steps:")
println("  1. Pillars I & II full 6-bus HL2 DC-OPF surrogate + CE-IS: julia ML_OPF_Surrogate_and_IS.jl")
println("  2. Pillar III full DBBN + PHM + RH-UC Sequential MCS:      julia ML_Reliability_Examples.jl")
println("  3. Detailed lecture-to-code mapping & exercises:           ML_Reliability_Guide.md")
