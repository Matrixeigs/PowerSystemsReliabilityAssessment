"""
Machine Learning Enhanced Sequential Reliability Evaluation — Complete Implementation
=====================================================================================

Companion Julia implementation for Pillar III of `MachineLearning.tex`.
Implements the joint ML + optimization + aging-aware Sequential Monte Carlo
(SMC) framework of Lin & Shang (IEEE TPWRS, 2021):

  1. Dynamic Bayesian Belief Network (DBBN) for non-parametric temporal
     renewable prediction (CPT MLE learning + inverse-CDF sampling +
     exponentially twisted importance sampling option)
  2. Weibull Proportional Hazard Model (PHM) for stress-dependent generator
     aging and recursive hourly outage probabilities
  3. Outage-aware Rolling-Horizon Unit Commitment (RH-UC) in both full MILP
     (with binary u/v/w, Big-M outage-relaxed ramping, and minimum up/down
     time constraints) and linear-relaxation educational modes
  4. Double-layer Energy Storage System (ESS) dispatch: Day-Ahead 24-hour UC
     generates the SOC reference trajectory followed by RH-UC SOC tracking
  5. Sequential Monte Carlo (SMC) loop with CoV convergence monitoring

For Pillars I & II (HL2 DC-OPF Neural Surrogate Screening and Cross-Entropy
Importance Sampling), see `ML_OPF_Surrogate_and_IS.jl`.

References:
  - Lin, Y., & Shang, C. (2021). "Reliability evaluation on a joint machine
    learning and optimization framework." IEEE Trans. Power Systems,
    36(4), 3421-3434.
  - Billinton, R., & Li, W. (1994). Reliability Assessment of Electric Power
    Systems Using Monte Carlo Methods. Springer, Ch. 2 & Ch. 7.
  - Cox, D. R. (1972). "Regression models and life-tables." J. Royal Stat.
    Soc. Series B, 34(2), 187-220.

Course: Electric Power System Reliability Assessment (XJTU)
"""

using Random
using Distributions
using Statistics
using Printf
using JuMP
using HiGHS
using Plots

# Configuration flags (matching MachineLearning.tex Pillar III slides)
const USE_MILP = true                 # Full MILP UC (true) vs. linear relaxation (false)
const USE_IMPORTANCE_SAMPLING = false # Exponentially twisted DBBN IS option
const USE_DBBN_TRAINING = true        # MLE Markov DBBN (true) vs. parametric Beta demo (false)
const USE_PHM_STRESS = true           # Stress-dependent PHM (true) vs. baseline-only (false)

# =============================================================================
# PART 1: DBBN — DYNAMIC BAYESIAN BELIEF NETWORK FOR RENEWABLES
# Reference: Lin & Shang (2021), IEEE TPWRS 36(4), Sec. II-A & Eq. (1)
# =============================================================================

"""
    DiscreteRenewableDistribution

Discrete predictive probability distribution p(t, v_i) at a single hour t.
"""
struct DiscreteRenewableDistribution
    bins::Vector{Float64}           # Discretized power output levels v_i (MW)
    probabilities::Vector{Float64}  # Discrete probabilities p(t, i), sum = 1
end

"""
    DiscreteDBBN

First-order Markov Dynamic Bayesian Belief Network storing discretized state
centers, transition probability matrix P(x_t | x_{t-1}), and initial state
distribution P(x_0) (Lin & Shang 2021, Eq. 1).
"""
struct DiscreteDBBN
    state_centers::Vector{Float64}      # Physical value of each discrete bin
    transition_matrix::Matrix{Float64}  # Row-stochastic CPT: P(S_t = j | S_{t-1} = i)
    initial_dist::Vector{Float64}       # Initial marginal probability P(S_1 = i)
end

"""
    sample_renewable(dist::DiscreteRenewableDistribution, rng::AbstractRNG)

Inverse-CDF transform sampling from a discrete DBBN output distribution
(Lin & Shang 2021, Sec. III-B): draws u ~ Uniform(0,1) and returns v_i with
P(t, v_{i-1}) < u <= P(t, v_i).
"""
function sample_renewable(dist::DiscreteRenewableDistribution, rng::AbstractRNG=Random.default_rng())
    cdf = cumsum(dist.probabilities)
    cdf[end] = 1.0  # guard against floating-point rounding below 1.0
    u = rand(rng)
    idx = findfirst(c -> c >= u, cdf)
    return dist.bins[idx]
end

"""
    create_example_wind_distribution(hour::Int)

Constructs a time-varying discrete wind distribution on [0, 100] MW for
educational single-hour sampling demonstrations.
"""
function create_example_wind_distribution(hour::Int)
    time_factor = 0.7 + 0.3 * cos(2pi * (hour - 3) / 24)
    bins = collect(0.0:10.0:100.0)
    n_bins = length(bins)
    alpha_shape = 2.0 + time_factor * 3.0
    beta_shape = 3.0 - time_factor * 1.5
    # Evaluate interior bin midpoints to avoid Beta endpoint singularities at 0 or 1
    probs = [pdf(Beta(alpha_shape, beta_shape), (i - 0.5) / n_bins) for i in 1:n_bins]
    probs ./= sum(probs)
    return DiscreteRenewableDistribution(bins, probs)
end

"""
    generate_historical_weather_data(n_hours::Int, rng::AbstractRNG)

Synthesizes `n_hours` of autocorrelated hourly wind speed (AR(1), m/s) and
diurnal solar irradiance (sinusoidal clear-sky * Beta cloud factor, W/m^2)
for MLE CPT training of the wind and solar DBBNs.
"""
function generate_historical_weather_data(n_hours::Int, rng::AbstractRNG)
    wind_speed = zeros(Float64, n_hours)
    wind_speed[1] = 5.0
    for t in 2:n_hours
        noise = rand(rng, Normal(0.0, 1.5))
        wind_speed[t] = clamp(0.9 * wind_speed[t - 1] + 0.1 * 7.0 + noise, 0.0, 25.0)
    end

    solar_irrad = zeros(Float64, n_hours)
    for t in 1:n_hours
        hour = (t - 1) % 24
        if 6 <= hour <= 18
            max_solar = 1000.0 * sin((hour - 6) * pi / 12.0)
            cloud_factor = rand(rng, Beta(2.0, 1.0))
            solar_irrad[t] = max_solar * cloud_factor
        else
            solar_irrad[t] = 0.0
        end
    end
    return wind_speed, solar_irrad
end

"""
    discretize_data(data::Vector{Float64}, n_states::Int)

Uniformly discretizes continuous historical series into `n_states` bins
and returns the discrete state sequence and bin centers.
"""
function discretize_data(data::Vector{Float64}, n_states::Int)
    min_val, max_val = minimum(data), maximum(data)
    edges = collect(range(min_val, max_val; length=n_states + 1))
    state_centers = [(edges[i] + edges[i + 1]) / 2.0 for i in 1:n_states]

    discrete_seq = Vector{Int}(undef, length(data))
    for k in eachindex(data)
        idx = searchsortedlast(edges, data[k])
        discrete_seq[k] = clamp(idx, 1, n_states)
    end
    return discrete_seq, state_centers
end

"""
    train_dbbn(data::Vector{Float64}, n_states::Int=10)

Maximum Likelihood Estimation (MLE) of DBBN transition CPT P(S_t | S_{t-1})
and initial state marginal P(S_1) from historical time series
(Lin & Shang 2021, Sec. II-A).
"""
function train_dbbn(data::Vector{Float64}, n_states::Int=10)
    seq, centers = discretize_data(data, n_states)
    counts = zeros(Float64, n_states, n_states)
    state_counts = zeros(Float64, n_states)

    for t in 2:length(seq)
        prev_s = seq[t - 1]
        curr_s = seq[t]
        counts[prev_s, curr_s] += 1.0
        state_counts[prev_s] += 1.0
    end
    state_counts[seq[end]] += 1.0

    trans_mat = zeros(Float64, n_states, n_states)
    for i in 1:n_states
        row_sum = sum(@view counts[i, :])
        if row_sum > 0.0
            trans_mat[i, :] .= counts[i, :] ./ row_sum
        else
            trans_mat[i, i] = 1.0
        end
    end

    init_dist = state_counts ./ sum(state_counts)
    return DiscreteDBBN(centers, trans_mat, init_dist)
end

"""
    sample_dbbn(model::DiscreteDBBN, n_steps::Int, rng::AbstractRNG)

Generates a chronological trajectory of length `n_steps` from the trained DBBN.
"""
function sample_dbbn(model::DiscreteDBBN, n_steps::Int, rng::AbstractRNG)
    trajectory = zeros(Float64, n_steps)
    current_state = rand(rng, Categorical(model.initial_dist))
    trajectory[1] = model.state_centers[current_state]

    for t in 2:n_steps
        probs = model.transition_matrix[current_state, :]
        probs = probs ./ sum(probs)
        next_state = rand(rng, Categorical(probs))
        trajectory[t] = model.state_centers[next_state]
        current_state = next_state
    end
    return trajectory
end

"""
    wind_power_curve(speed_ms::Float64; p_rated::Float64=250.0)

Standard cubic wind turbine power curve (Billinton & Li 1994, Ch. 5):
cut-in = 3 m/s, rated = 12 m/s, cut-out = 25 m/s, rated fleet = 250 MW.
"""
function wind_power_curve(speed_ms::Float64; p_rated::Float64=250.0)
    v_in, v_rated, v_out = 3.0, 12.0, 25.0
    if speed_ms < v_in || speed_ms > v_out
        return 0.0
    elseif speed_ms >= v_rated
        return p_rated
    else
        return p_rated * ((speed_ms - v_in) / (v_rated - v_in))^3
    end
end

"""
    twist_dbbn(model::DiscreteDBBN, twisting_factor::Float64)

Exponentially tilts the DBBN Markov transition kernel toward low-output
states (stress testing) for sequential Importance Sampling.
Reference: Rubinstein & Kroese (2004), Ch. 3.
"""
function twist_dbbn(model::DiscreteDBBN, twisting_factor::Float64)
    n_states = length(model.state_centers)
    new_trans = zeros(Float64, n_states, n_states)
    biases = [exp(-twisting_factor * (j / n_states)) for j in 1:n_states]

    for i in 1:n_states
        row_w = model.transition_matrix[i, :] .* biases
        denom = sum(row_w)
        if denom > 0.0
            new_trans[i, :] .= row_w ./ denom
        else
            new_trans[i, i] = 1.0
        end
    end

    new_init = model.initial_dist .* biases
    new_init ./= sum(new_init)
    return DiscreteDBBN(model.state_centers, new_trans, new_init)
end

"""
    sample_dbbn_with_likelihood(original, biased, n_steps, rng)

Samples a trajectory from the tilted DBBN and returns `(trajectory, weight)`
where `weight = P_orig(S_{1:T}) / P_bias(S_{1:T})` preserves unbiasedness.
"""
function sample_dbbn_with_likelihood(
    original::DiscreteDBBN,
    biased::DiscreteDBBN,
    n_steps::Int,
    rng::AbstractRNG
)
    trajectory = zeros(Float64, n_steps)
    log_w = 0.0

    current_state = rand(rng, Categorical(biased.initial_dist))
    trajectory[1] = biased.state_centers[current_state]
    log_w += log(original.initial_dist[current_state]) - log(biased.initial_dist[current_state])

    for t in 2:n_steps
        probs_bias = biased.transition_matrix[current_state, :]
        next_state = rand(rng, Categorical(probs_bias))
        p_orig = original.transition_matrix[current_state, next_state]
        p_bias = biased.transition_matrix[current_state, next_state]
        log_w += log(p_orig) - log(p_bias)
        trajectory[t] = biased.state_centers[next_state]
        current_state = next_state
    end
    return trajectory, exp(log_w)
end

# =============================================================================
# PART 2: WEIBULL PROPORTIONAL HAZARD MODEL (PHM)
# Reference: Cox (1972); Lin & Shang (2021), IEEE TPWRS 36(4), Eqs. (2)-(6)
# =============================================================================

"""
    PHMParameters

Weibull Proportional Hazard Model parameters:
    h(t, Z) = a^(-b) * b * t^(b-1) * exp(gamma1 * Z1 + gamma2 * Z2^2)
"""
struct PHMParameters
    a::Float64      # Weibull scale parameter (hours)
    b::Float64      # Weibull shape parameter (b > 1 => wear-out aging)
    gamma1::Float64 # Ambient temperature stress coefficient
    gamma2::Float64 # Squared loading stress coefficient
end

"""
    compute_hazard_rate(phm, t, temp_category, loading_rate)

Instantaneous hazard rate h(t, Z(t)) (Lin & Shang 2021, Eq. 2):
    h(t, Z) = a^(-b) * b * t^(b-1) * exp(gamma1 * Z1 + gamma2 * Z2^2).
"""
function compute_hazard_rate(
    phm::PHMParameters,
    t::Float64,
    temp_category::Int,
    loading_rate::Float64
)::Float64
    baseline = (phm.a^(-phm.b)) * phm.b * (t^(phm.b - 1.0))
    stress_mult = exp(phm.gamma1 * temp_category + phm.gamma2 * (loading_rate^2))
    return baseline * stress_mult
end

"""
    update_outage_probability(F_prev, phm, t, temp_category, loading_rate; dt=1.0)

Recursive cumulative outage probability update (Lin & Shang 2021, Eqs. 4-6):
    R(t | t-1) = exp(-h(t, Z(t)) * dt)
    F(t) = 1 - R(t | t-1) * (1 - F(t-1)).
"""
function update_outage_probability(
    F_prev::Float64,
    phm::PHMParameters,
    t::Float64,
    temp_category::Int,
    loading_rate::Float64;
    dt::Float64=1.0
)
    h = compute_hazard_rate(phm, t, temp_category, loading_rate)
    survival_prob = exp(-h * dt)
    F_new = 1.0 - survival_prob * (1.0 - F_prev)
    return F_new, h
end

# =============================================================================
# PART 3: GENERATOR FLEET & STORAGE PARAMETERS (ALIGNED WITH SLIDES)
# =============================================================================

"""
    Generator

Conventional thermal unit with complete UC cost/ramping/min-up-down data
and Weibull PHM aging parameters. Exact match with `MachineLearning.tex`.
"""
struct Generator
    id::Int
    Pmax::Float64        # Max active output (MW)
    Pmin::Float64        # Min stable output (MW)
    RD::Float64          # Ramp-down rate (MW/h)
    RU::Float64          # Ramp-up rate (MW/h)
    TU::Int              # Minimum up-time (hours)
    TD::Int              # Minimum down-time (hours)
    Cost_fix::Float64    # No-load fixed cost ($/h)
    Cost_start::Float64  # Cold start-up cost ($)
    Cost_var::Float64    # Marginal fuel cost ($/MWh)
    phm::PHMParameters   # Aging-aware hazard parameters
end

"""
    Storage

Energy Storage System (ESS) parameters for double-layer dispatch
(Lin & Shang 2021, Sec. IV-B).
"""
struct Storage
    Ecap::Float64     # Energy capacity (MWh)
    Pc_max::Float64   # Max charging power (MW)
    Pd_max::Float64   # Max discharging power (MW)
    eta_c::Float64    # Charging efficiency
    eta_d::Float64    # Discharging efficiency
    SOC_min::Float64  # Min SOC fraction
    SOC_max::Float64  # Max SOC fraction
    alpha::Float64    # RH-UC SOC tracking tolerance (+/- alpha * Ecap)
end

"""
    init_generators()

3-unit thermal fleet (1150 MW total capacity, matching MachineLearning.tex):
  - G1 (Coal baseload):     600 MW, C_fix=400 $/h, C_start=5000 $, C_var=25 $/MWh, a=5000 h
  - G2 (Gas intermediate):  350 MW, C_fix=200 $/h, C_start=2000 $, C_var=45 $/MWh, a=4000 h
  - G3 (Gas peaking):       200 MW, C_fix=100 $/h, C_start=500 $,  C_var=75 $/MWh, a=3000 h
"""
function init_generators()
    return [
        Generator(1, 600.0, 150.0, 200.0, 200.0, 8, 8, 400.0, 5000.0, 25.0,
                  PHMParameters(5000.0, 3.0, 0.5, 1.0)),
        Generator(2, 350.0,  50.0, 100.0, 100.0, 4, 4, 200.0, 2000.0, 45.0,
                  PHMParameters(4000.0, 3.0, 0.5, 1.0)),
        Generator(3, 200.0,  20.0,  60.0,  60.0, 1, 1, 100.0,  500.0, 75.0,
                  PHMParameters(3000.0, 3.0, 0.5, 1.0)),
    ]
end

# System Constants (aligned with MachineLearning.tex Pillar III)
const ESS = Storage(300.0, 60.0, 60.0, 0.95, 0.95, 0.10, 0.90, 0.20)
const T_HORIZON = 24
const T_ROLL = 6
const T_REPAIR = 6
const LOAD_PEAK = 1000.0
const WIND_RATED = 250.0
const SOLAR_RATED = 200.0
const VOLL = 10000.0
const CV_THRESHOLD = 0.05
const MAX_SAMPLES = 200

# =============================================================================
# PART 4: DOUBLE-LAYER STORAGE & OUTAGE-AWARE ROLLING-HORIZON UC
# Reference: Lin & Shang (2021), IEEE TPWRS 36(4), Eqs. (15)-(27)
# =============================================================================

"""
    solve_day_ahead_soc_reference(gens, ess, load_forecast, re_forecast)

Upper layer of the double-layer storage strategy (Lin & Shang 2021, Sec. IV-B):
solves a 24-hour economic dispatch with cyclic SOC boundary soc_24 == soc_0
to produce the coarse reference trajectory `soc_ref` (MWh) tracked by RH-UC.
"""
function solve_day_ahead_soc_reference(
    gens::Vector{Generator},
    ess::Storage,
    load_forecast::Vector{Float64},
    re_forecast::Vector{Float64}
)::Vector{Float64}
    T = length(load_forecast)
    n_gen = length(gens)
    soc_init = 0.50 * ess.Ecap

    model = Model(HiGHS.Optimizer)
    set_silent(model)

    @variable(model, 0.0 <= p[g=1:n_gen, t=1:T] <= gens[g].Pmax)
    @variable(model, 0.0 <= p_ch[t=1:T] <= ess.Pc_max)
    @variable(model, 0.0 <= p_dis[t=1:T] <= ess.Pd_max)
    @variable(model, ess.SOC_min * ess.Ecap <= soc[t=1:T] <= ess.SOC_max * ess.Ecap)
    @variable(model, 0.0 <= ls[t=1:T] <= load_forecast[t])
    @variable(model, 0.0 <= curt[t=1:T] <= re_forecast[t])

    for t in 1:T
        @constraint(model, sum(p[g, t] for g in 1:n_gen) + (re_forecast[t] - curt[t]) +
                           p_dis[t] - p_ch[t] + ls[t] == load_forecast[t])
        if t == 1
            @constraint(model, soc[1] == soc_init + p_ch[1] * ess.eta_c - p_dis[1] / ess.eta_d)
        else
            @constraint(model, soc[t] == soc[t - 1] + p_ch[t] * ess.eta_c - p_dis[t] / ess.eta_d)
        end
    end
    # Daily energy-neutral cycle condition (Lin & Shang 2021, Eq. 26)
    @constraint(model, soc[T] == soc_init)

    @objective(model, Min,
        sum(gens[g].Cost_var * p[g, t] for g in 1:n_gen, t in 1:T) +
        sum(VOLL * ls[t] for t in 1:T)
    )
    optimize!(model)

    if termination_status(model) != MOI.OPTIMAL
        error("Day-ahead SOC reference optimization failed: $(termination_status(model))")
    end
    return [value(soc[t]) for t in 1:T]
end

"""
    solve_rh_uc_linear(...)

Educational linear-relaxation Rolling-Horizon UC (no binary variables).
Returns `(p_first, u_inferred, soc_first, shed_first)` matching the MILP signature.
"""
function solve_rh_uc_linear(
    gens::Vector{Generator},
    ess::Storage,
    load_profile::Vector{Float64},
    wind_profile::Vector{Float64},
    solar_profile::Vector{Float64},
    t_start::Int,
    t_end::Int,
    prev_power::Vector{Float64},
    prev_soc::Float64,
    gen_availability::Matrix{Int},
    day_ahead_soc_ref_mwh::Vector{Float64}
)
    model = Model(HiGHS.Optimizer)
    set_silent(model)

    H = t_end - t_start + 1
    n_gen = length(gens)

    @variable(model, p[1:n_gen, 1:H] >= 0.0)
    @variable(model, 0.0 <= p_ch[1:H] <= ess.Pc_max)
    @variable(model, 0.0 <= p_dis[1:H] <= ess.Pd_max)
    @variable(model, ess.SOC_min * ess.Ecap <= soc[1:H] <= ess.SOC_max * ess.Ecap)
    @variable(model, load_shed[1:H] >= 0.0)
    @variable(model, p_curtail[1:H] >= 0.0)

    for t in 1:H
        abs_t = t_start + t - 1
        net_re = wind_profile[abs_t] + solar_profile[abs_t]

        @constraint(model, sum(p[g, t] for g in 1:n_gen) + (net_re - p_curtail[t]) +
                           p_dis[t] - p_ch[t] + load_shed[t] == load_profile[abs_t])
        @constraint(model, p_curtail[t] <= net_re)
        @constraint(model, load_shed[t] <= load_profile[abs_t])

        if t == 1
            @constraint(model, soc[1] == prev_soc + p_ch[1] * ess.eta_c - p_dis[1] / ess.eta_d)
        else
            @constraint(model, soc[t] == soc[t - 1] + p_ch[t] * ess.eta_c - p_dis[t] / ess.eta_d)
        end

        # SOC reference tracking band (Lin & Shang 2021, Eq. 27)
        ref_mwh = day_ahead_soc_ref_mwh[abs_t]
        @constraint(model, soc[t] - ref_mwh <= ess.alpha * ess.Ecap)
        @constraint(model, soc[t] - ref_mwh >= -ess.alpha * ess.Ecap)

        for g in 1:n_gen
            if gen_availability[g, abs_t] == 0
                @constraint(model, p[g, t] == 0.0)
            else
                @constraint(model, p[g, t] <= gens[g].Pmax)
                if t == 1 && prev_power[g] > 0.0
                    @constraint(model, p[g, 1] - prev_power[g] <= gens[g].RU)
                    @constraint(model, prev_power[g] - p[g, 1] <= gens[g].RD)
                elseif t > 1 && gen_availability[g, abs_t - 1] == 1
                    @constraint(model, p[g, t] - p[g, t - 1] <= gens[g].RU)
                    @constraint(model, p[g, t - 1] - p[g, t] <= gens[g].RD)
                end
            end
        end
    end

    @objective(model, Min,
        sum(gens[g].Cost_var * p[g, t] for g in 1:n_gen, t in 1:H) +
        sum(VOLL * load_shed[t] for t in 1:H)
    )
    optimize!(model)

    if termination_status(model) != MOI.OPTIMAL
        error("Linear RH-UC failed at hour $t_start: $(termination_status(model))")
    end

    p_first = [value(p[g, 1]) for g in 1:n_gen]
    u_inferred = [p_first[g] > 1e-3 ? 1 : 0 for g in 1:n_gen]
    return p_first, u_inferred, value(soc[1]), max(0.0, value(load_shed[1]))
end

"""
    solve_rh_uc_milp(...)

Full outage-aware MILP Rolling-Horizon Unit Commitment with:
  - Forced unavailability:       u_{g,t} <= avail_{g,t}
  - Big-M relaxed ramp-down:     p_{g,t-1} - p_{g,t} <= RD_g + Pmax_g * (w_{g,t} + out_{g,t})
  - Outage-relaxed min up-time:  sum_{i=t-TU+1}^t v_{g,i} <= u_{g,t} + TU * sum_{i=t-TU+1}^t out_{g,i}
  - Double-layer SOC tracking:   |soc_t - soc_ref_t| <= alpha * E_cap
Reference: Lin & Shang (2021), IEEE TPWRS 36(4), Eqs. (15)-(27).
"""
function solve_rh_uc_milp(
    gens::Vector{Generator},
    ess::Storage,
    load_profile::Vector{Float64},
    wind_profile::Vector{Float64},
    solar_profile::Vector{Float64},
    t_start::Int,
    t_end::Int,
    prev_status::Vector{Int},
    prev_power::Vector{Float64},
    prev_soc::Float64,
    gen_availability::Matrix{Int},
    day_ahead_soc_ref_mwh::Vector{Float64}
)
    model = Model(HiGHS.Optimizer)
    set_silent(model)

    H = t_end - t_start + 1
    n_gen = length(gens)

    @variable(model, p[1:n_gen, 1:H] >= 0.0)
    @variable(model, u[1:n_gen, 1:H], Bin)
    @variable(model, v[1:n_gen, 1:H], Bin)
    @variable(model, w[1:n_gen, 1:H], Bin)
    @variable(model, 0.0 <= p_ch[1:H] <= ess.Pc_max)
    @variable(model, 0.0 <= p_dis[1:H] <= ess.Pd_max)
    @variable(model, ess.SOC_min * ess.Ecap <= soc[1:H] <= ess.SOC_max * ess.Ecap)
    @variable(model, load_shed[1:H] >= 0.0)
    @variable(model, p_curtail[1:H] >= 0.0)

    for t in 1:H
        abs_t = t_start + t - 1
        net_re = wind_profile[abs_t] + solar_profile[abs_t]

        # System active power balance
        @constraint(model, sum(p[g, t] for g in 1:n_gen) + (net_re - p_curtail[t]) +
                           p_dis[t] - p_ch[t] + load_shed[t] == load_profile[abs_t])
        @constraint(model, p_curtail[t] <= net_re)
        @constraint(model, load_shed[t] <= load_profile[abs_t])

        # Storage dynamics & double-layer SOC reference tracking (Lin & Shang 2021, Eq. 27)
        if t == 1
            @constraint(model, soc[1] == prev_soc + p_ch[1] * ess.eta_c - p_dis[1] / ess.eta_d)
        else
            @constraint(model, soc[t] == soc[t - 1] + p_ch[t] * ess.eta_c - p_dis[t] / ess.eta_d)
        end
        ref_mwh = day_ahead_soc_ref_mwh[abs_t]
        @constraint(model, soc[t] - ref_mwh <= ess.alpha * ess.Ecap)
        @constraint(model, soc[t] - ref_mwh >= -ess.alpha * ess.Ecap)

        for g in 1:n_gen
            gd = gens[g]
            out_t = 1 - gen_availability[g, abs_t]

            # Forced unavailability (Lin & Shang 2021, Eq. 20)
            if out_t == 1
                @constraint(model, u[g, t] == 0)
                @constraint(model, p[g, t] == 0.0)
            else
                @constraint(model, p[g, t] <= gd.Pmax * u[g, t])
                @constraint(model, p[g, t] >= gd.Pmin * u[g, t])
            end

            # Commitment state transition logic
            if t == 1
                @constraint(model, u[g, 1] - prev_status[g] == v[g, 1] - w[g, 1])
                # Big-M outage-relaxed ramping (Lin & Shang 2021, Eq. 21)
                @constraint(model, p[g, 1] - prev_power[g] <= gd.RU + gd.Pmax * v[g, 1])
                @constraint(model, prev_power[g] - p[g, 1] <= gd.RD + gd.Pmax * (w[g, 1] + out_t))
            else
                @constraint(model, u[g, t] - u[g, t - 1] == v[g, t] - w[g, t])
                @constraint(model, p[g, t] - p[g, t - 1] <= gd.RU + gd.Pmax * v[g, t])
                @constraint(model, p[g, t - 1] - p[g, t] <= gd.RD + gd.Pmax * (w[g, t] + out_t))
            end

            # Outage-relaxed minimum up-time within rolling window (Lin & Shang 2021, Eq. 22)
            win_start = max(1, t - gd.TU + 1)
            out_in_win = sum(1 - gen_availability[g, t_start + k - 1] for k in win_start:t)
            @constraint(model, sum(v[g, k] for k in win_start:t) <= u[g, t] + gd.TU * out_in_win)
        end
    end

    @objective(model, Min,
        sum(gens[g].Cost_fix * u[g, t] + gens[g].Cost_start * v[g, t] +
            gens[g].Cost_var * p[g, t] for g in 1:n_gen, t in 1:H) +
        sum(VOLL * load_shed[t] for t in 1:H)
    )
    optimize!(model)

    if termination_status(model) != MOI.OPTIMAL
        error("MILP RH-UC failed at hour $t_start: $(termination_status(model))")
    end

    p_first = [value(p[g, 1]) for g in 1:n_gen]
    u_first = [round(Int, value(u[g, 1])) for g in 1:n_gen]
    return p_first, u_first, value(soc[1]), max(0.0, value(load_shed[1]))
end

"""
    solve_rh_uc(...)

Unified dispatcher selecting either full MILP or linear-relaxation RH-UC.
Always returns a 4-tuple `(p_opt, u_opt, soc_opt, shed_opt)`.
"""
function solve_rh_uc(
    gens::Vector{Generator},
    ess::Storage,
    load_profile::Vector{Float64},
    wind_profile::Vector{Float64},
    solar_profile::Vector{Float64},
    t_start::Int,
    t_end::Int,
    prev_status::Vector{Int},
    prev_power::Vector{Float64},
    prev_soc::Float64,
    gen_availability::Matrix{Int},
    day_ahead_soc_ref_mwh::Vector{Float64};
    use_milp::Bool=USE_MILP
)
    if use_milp
        return solve_rh_uc_milp(
            gens, ess, load_profile, wind_profile, solar_profile,
            t_start, t_end, prev_status, prev_power, prev_soc,
            gen_availability, day_ahead_soc_ref_mwh
        )
    else
        return solve_rh_uc_linear(
            gens, ess, load_profile, wind_profile, solar_profile,
            t_start, t_end, prev_power, prev_soc,
            gen_availability, day_ahead_soc_ref_mwh
        )
    end
end

# =============================================================================
# PART 5: SEQUENTIAL MONTE CARLO INTEGRATION (LIN & SHANG 2021, ALGORITHM 1)
# =============================================================================

mutable struct SimulationResults
    lolp_history::Vector{Float64}
    eens_history::Vector{Float64}
    cv_iters::Vector{Int}
    cv_history::Vector{Float64}
    outages_per_scenario::Float64
    convergence_iteration::Int
end

"""
    run_reliability_evaluation(; max_samples=MAX_SAMPLES, m_roll=T_ROLL, use_milp=USE_MILP, use_phm=USE_PHM_STRESS)

Executes the integrated DBBN + PHM + RH-UC Sequential Monte Carlo loop on the
aged 3-unit + ESS benchmark system until CoV <= CV_THRESHOLD or `max_samples`.
"""
function run_reliability_evaluation(;
    max_samples::Int=MAX_SAMPLES,
    m_roll::Int=T_ROLL,
    use_milp::Bool=USE_MILP,
    use_phm::Bool=USE_PHM_STRESS,
    seed::Int=42
)
    rng = MersenneTwister(seed)
    gens = init_generators()
    n_gen = length(gens)
    # Representative aged thermal fleet operating hours (aligned with MachineLearning.tex)
    gen_base_ages = [3500.0, 3000.0, 2500.0]

    # Train wind & solar DBBNs from 8760h historical weather record
    hist_wind, hist_solar = generate_historical_weather_data(8760, rng)
    wind_dbbn = train_dbbn(hist_wind, 15)
    solar_dbbn = train_dbbn(hist_solar, 10)
    wind_dbbn_biased = twist_dbbn(wind_dbbn, 0.05)
    solar_dbbn_biased = twist_dbbn(solar_dbbn, 0.05)

    # Base diurnal load forecast & mean renewable profile for Day-Ahead SOC reference
    base_load = [LOAD_PEAK * (0.62 + 0.38 * sin((t - 8) * pi / 12.0)) for t in 1:T_HORIZON]
    mean_re_forecast = fill(65.0, T_HORIZON)
    day_ahead_soc_ref_mwh = solve_day_ahead_soc_reference(gens, ESS, base_load, mean_re_forecast)

    lolp_weighted_samples = Float64[]
    eens_weighted_samples = Float64[]
    results = SimulationResults(Float64[], Float64[], Int[], Float64[], 0.0, 0)
    total_outages = 0

    println("="^70)
    println("Pillar III Sequential MCS: DBBN + Weibull PHM + Outage-Aware RH-UC")
    @printf("Mode: %s | PHM Stress: %s | Horizon m = %d h | Max Scenarios = %d\n",
            use_milp ? "MILP" : "Linear Relax", use_phm ? "ON" : "OFF", m_roll, max_samples)
    println("="^70)

    for n_sim in 1:max_samples
        # 1. Sample renewable trajectories from DBBN
        if USE_DBBN_TRAINING && USE_IMPORTANCE_SAMPLING
            wind_speed, w_w = sample_dbbn_with_likelihood(wind_dbbn, wind_dbbn_biased, T_HORIZON, rng)
            solar_irrad, w_s = sample_dbbn_with_likelihood(solar_dbbn, solar_dbbn_biased, T_HORIZON, rng)
            scenario_weight = w_w * w_s
        elseif USE_DBBN_TRAINING
            wind_speed = sample_dbbn(wind_dbbn, T_HORIZON, rng)
            solar_irrad = sample_dbbn(solar_dbbn, T_HORIZON, rng)
            scenario_weight = 1.0
        else
            wind_speed = [sample_renewable(create_example_wind_distribution(h), rng) for h in 1:T_HORIZON]
            solar_irrad = zeros(Float64, T_HORIZON)
            scenario_weight = 1.0
        end

        wind_prof = USE_DBBN_TRAINING ? [wind_power_curve(v; p_rated=WIND_RATED) for v in wind_speed] : wind_speed
        solar_prof = [((t - 1) % 24 >= 6 && (t - 1) % 24 <= 18) ? (solar_irrad[t] / 1000.0) * SOLAR_RATED : 0.0
                      for t in 1:T_HORIZON]
        load_prof = [max(200.0, base_load[t] + rand(rng, Normal(0.0, 25.0))) for t in 1:T_HORIZON]

        # 2. Initialize hourly chronological state
        current_status = [1, 1, 0]
        current_power = [400.0, 150.0, 0.0]
        current_soc = 0.50 * ESS.Ecap
        gen_F = zeros(Float64, n_gen)
        gen_availability = ones(Int, n_gen, T_HORIZON)

        shed_hours = 0
        total_load_shed = 0.0

        # 3. Hourly coupled PHM <-> RH-UC loop
        for t in 1:T_HORIZON
            # Ambient temperature stress: severe (2) during midday heat hours 11..17
            temp_cond = (t >= 11 && t <= 17) ? 2 : 0

            for g in 1:n_gen
                if gen_availability[g, t] == 1
                    load_ratio = use_phm ? (current_power[g] / gens[g].Pmax) : 0.0
                    z1_eff = use_phm ? temp_cond : 0
                    effective_age = gen_base_ages[g] + Float64(t)

                    gen_F[g], _ = update_outage_probability(
                        gen_F[g], gens[g].phm, effective_age, z1_eff, load_ratio
                    )

                    if rand(rng) < gen_F[g]
                        repair_end = min(T_HORIZON, t + T_REPAIR - 1)
                        gen_availability[g, t:repair_end] .= 0
                        gen_F[g] = 0.0  # reset cumulative failure probability upon repair
                        total_outages += 1
                    end
                end
            end

            t_end = min(T_HORIZON, t + m_roll - 1)
            p_opt, u_opt, soc_opt, shed_opt = solve_rh_uc(
                gens, ESS, load_prof, wind_prof, solar_prof,
                t, t_end, current_status, current_power, current_soc,
                gen_availability, day_ahead_soc_ref_mwh;
                use_milp=use_milp
            )

            current_power = p_opt
            current_status = u_opt
            current_soc = soc_opt
            if shed_opt > 1e-3
                shed_hours += 1
                total_load_shed += shed_opt
            end
        end

        # 4. Scenario reliability indices (Billinton & Li 1994, Ch. 7; Lin & Shang 2021)
        scenario_lolp = (shed_hours / T_HORIZON) * scenario_weight
        scenario_eens = total_load_shed * scenario_weight  # MWh/day
        push!(lolp_weighted_samples, scenario_lolp)
        push!(eens_weighted_samples, scenario_eens)

        est_lolp = mean(lolp_weighted_samples)
        est_eens = mean(eens_weighted_samples)
        push!(results.lolp_history, est_lolp)
        push!(results.eens_history, est_eens)

        if n_sim >= 10 && est_lolp > 0.0
            cv = std(lolp_weighted_samples; corrected=true) / (est_lolp * sqrt(n_sim))
            push!(results.cv_iters, n_sim)
            push!(results.cv_history, cv)
            if n_sim % 25 == 0
                @printf("  Scenario %3d: LOLP = %.4f, EENS = %6.2f MWh/day, CoV = %.3f\n",
                        n_sim, est_lolp, est_eens, cv)
            end
            if cv <= CV_THRESHOLD
                results.convergence_iteration = n_sim
                println("  Converged at scenario $n_sim (CoV <= $CV_THRESHOLD)")
                break
            end
        end
    end

    results.outages_per_scenario = total_outages / length(lolp_weighted_samples)
    println("\n" * "="^70)
    @printf("FINAL METRICS (%d scenarios): LOLP = %.4f | EENS = %.2f MWh/day | Outages/scen = %.2f\n",
            length(lolp_weighted_samples), results.lolp_history[end],
            results.eens_history[end], results.outages_per_scenario)
    println("="^70)
    return results
end

"""
    plot_results(results::SimulationResults)

Generates a 3-panel convergence summary figure (`reliability_convergence.png`).
"""
function plot_results(results::SimulationResults)
    n_iters = length(results.lolp_history)
    p1 = plot(1:n_iters, results.lolp_history;
        title="LOLP Convergence", xlabel="Scenario", ylabel="LOLP",
        lw=2, legend=false, color=:blue)

    p2 = if !isempty(results.cv_history)
        plt = plot(results.cv_iters, results.cv_history;
            title="Coefficient of Variation (LOLP)", xlabel="Scenario", ylabel="CoV",
            lw=2, label="CoV", color=:red)
        hline!(plt, [CV_THRESHOLD]; linestyle=:dash, color=:black, label="Target (5%)")
        plt
    else
        plot(title="CoV (Insufficient Failure Samples)")
    end

    p3 = plot(1:n_iters, results.eens_history;
        title="EENS Convergence", xlabel="Scenario", ylabel="EENS (MWh/day)",
        lw=2, legend=false, color=:green)

    final_plot = plot(p1, p2, p3; layout=(3, 1), size=(800, 960))
    savefig(final_plot, "reliability_convergence.png")
    println("Saved convergence figure: reliability_convergence.png")
end

if abspath(PROGRAM_FILE) == @__FILE__
    res = run_reliability_evaluation()
    plot_results(res)
end
