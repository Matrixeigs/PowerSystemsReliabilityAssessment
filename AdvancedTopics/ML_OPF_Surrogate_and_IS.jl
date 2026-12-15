"""
ML-Enhanced HL2 Composite System Reliability Assessment:
OPF Neural Surrogate Screening & Cross-Entropy Importance Sampling
===================================================================

Companion Julia implementation for Pillars I & II of `MachineLearning.tex`.
Implements an exact 6-bus, 8-generator, 9-line RBTS-inspired HL2 composite
power system adequacy study with:
  1. Exact DC-OPF minimum load-shedding LP oracle (JuMP + HiGHS)
  2. Pure-Julia Multi-Layer Perceptron (MLP) classifier + DNS regressor with
     analytical backpropagation and Adam optimization (zero external ML deps)
  3. Two-Stage Hybrid State Screening (Mode A conservative safe-filter and
     Mode B symmetric uncertainty band |p_hat(x) - 0.5| < tau)
  4. Cross-Entropy Optimal Importance Sampling (CE-IS) with analytical
     KL-divergence tilting updates and likelihood-ratio weighting W(x)
  5. Standard MCS vs. CE-IS CoV convergence and hybrid screening plots

References:
  - Billinton, R., Kumar, S., Chowdhury, N., Chu, K., Debnath, K., Goel, L.,
    Khan, E., Kos, P., Nourbakhsh, G., & Oteng-Adjei, J. (1989). "A reliability
    test system for educational purposes—Basic data." IEEE TPWRS, 4(3), 1238-1244.
  - Billinton, R., & Li, W. (1994). Reliability Assessment of Electric Power
    Systems Using Monte Carlo Methods. Springer, Chapters 6-8.
  - Rubinstein, R. Y., & Kroese, D. P. (2004). The Cross-Entropy Method: A
    Unified Approach to Combinatorial Optimization, Monte-Carlo Simulation,
    and Machine Learning. Springer, Chapters 3-4.
  - Gonzalez-Fernandez, R. A., Leite da Silva, A. M., Resende, L. C., &
    Schilling, M. T. (2013). "Composite systems reliability evaluation based on
    Monte Carlo simulation and cross-entropy methods." IEEE TPWRS, 28(2), 1880-1888.
  - Bugaje, A.-A. B., Cremer, J. L., & Strbac, G. (2023). "Split-based
    sequential sampling for real-time security assessment." Int. J. Electr.
    Power Energy Syst., 145, 108627.

Course: Electric Power System Reliability Assessment (XJTU)
"""

using JuMP
using HiGHS
using LinearAlgebra
using Random
using Statistics
using Distributions
using Printf
using Plots

# =============================================================================
# 1. HL2 COMPOSITE SYSTEM DATA STRUCTURES (6-BUS RBTS-INSPIRED SYSTEM)
#    Matches Table in MachineLearning.tex (Pillar I & Pillar II)
# =============================================================================

"""
    CompositeGenerator

Thermal/hydro generating unit in the HL2 composite network.
"""
struct CompositeGenerator
    id::Int
    bus::Int          # 1-based bus index (1..6)
    pmax::Float64     # Rated maximum output (MW)
    for_rate::Float64 # Forced Outage Rate u_i = P(x_i = 0)
end

"""
    TransmissionLine

Transmission branch with DC reactance, thermal rating, and outage rate.
"""
struct TransmissionLine
    id::Int
    from_bus::Int     # 1-based sending bus
    to_bus::Int       # 1-based receiving bus
    x_pu::Float64     # Series reactance (p.u. on S_base = 100 MVA)
    fmax::Float64     # Thermal transfer limit (MW)
    for_rate::Float64 # Unavailability u_l = P(x_l = 0)
end

"""
    CompositeSystem

Complete 6-bus, 8-generator, 9-line HL2 composite adequacy test system
inspired by RBTS (Billinton et al., IEEE TPWRS 1989, Tables I-III).
Total installed capacity = 240 MW; peak bus demand = 185 MW.
"""
struct CompositeSystem
    n_bus::Int
    slack_bus::Int
    s_base::Float64
    bus_load_peak::Vector{Float64}
    gens::Vector{CompositeGenerator}
    lines::Vector{TransmissionLine}
    u_base::Vector{Float64}  # Concatenated FOR vector [gen FORs; line FORs]
end

function build_rbts_6bus_system()
    # Bus peak demands (MW): exact RBTS 6-bus distribution, sum = 185 MW
    # Reference: Billinton et al. (1989), IEEE TPWRS 4(3), Table III.
    bus_load_peak = [0.0, 20.0, 85.0, 40.0, 20.0, 20.0]

    # 8 Generators across Bus 1 (110 MW) and Bus 2 (130 MW) -> 240 MW total
    gens = [
        CompositeGenerator(1, 1, 40.0, 0.030),
        CompositeGenerator(2, 1, 40.0, 0.030),
        CompositeGenerator(3, 1, 30.0, 0.025),
        CompositeGenerator(4, 2, 40.0, 0.025),
        CompositeGenerator(5, 2, 30.0, 0.020),
        CompositeGenerator(6, 2, 20.0, 0.020),
        CompositeGenerator(7, 2, 20.0, 0.015),
        CompositeGenerator(8, 2, 20.0, 0.015),
    ]

    # 9 Transmission lines (RBTS 6-bus topology; L9 is the radial feeder 5-6)
    lines = [
        TransmissionLine(1, 1, 3, 0.18, 85.0, 0.0020),
        TransmissionLine(2, 2, 4, 0.60, 71.0, 0.0040),
        TransmissionLine(3, 1, 2, 0.48, 71.0, 0.0035),
        TransmissionLine(4, 3, 4, 0.12, 71.0, 0.0015),
        TransmissionLine(5, 3, 5, 0.12, 71.0, 0.0015),
        TransmissionLine(6, 1, 3, 0.18, 85.0, 0.0020),
        TransmissionLine(7, 2, 4, 0.60, 71.0, 0.0040),
        TransmissionLine(8, 4, 5, 0.12, 71.0, 0.0015),
        TransmissionLine(9, 5, 6, 0.12, 71.0, 0.0020),
    ]

    u_base = vcat([g.for_rate for g in gens], [l.for_rate for l in lines])
    return CompositeSystem(6, 1, 100.0, bus_load_peak, gens, lines, u_base)
end

"""
    sample_load_factor(rng, n)

Samples continuous stochastic load scaling factors L ~ N(0.90, 0.07^2)
truncated to [0.70, 1.08], representing annual demand variability around
90% of system peak load.
"""
function sample_load_factor(rng::AbstractRNG, n::Int)
    return clamp.(0.90 .+ 0.07 .* randn(rng, n), 0.70, 1.08)
end

# =============================================================================
# 2. EXACT HL2 DC-OPF MINIMUM LOAD-SHEDDING LP ORACLE (JuMP + HiGHS)
#    Reference: Billinton & Li (1994), Ch. 6, Eqs. (6.1)-(6.7)
# =============================================================================

"""
    solve_dc_opf_min_shed(sys, x_state, load_factor)

Solves the HL2 composite system minimum load-shedding DC-OPF linear program:
    min   sum_{b=1}^{N_b} r_b
    s.t.  sum_{g in G_b} p_g + r_b - sum_{l in out(b)} f_l + sum_{l in in(b)} f_l = L * D_b
          f_l = S_base * (1/x_l) * (theta_i - theta_j)   for available lines (x_l = 1)
          f_l = 0                                        for outaged lines   (x_l = 0)
          0 <= p_g <= x_g * Pmax_g,   0 <= r_b <= L * D_b,   |f_l| <= x_l * Fmax_l
          theta_slack = 0.

Returns Demand Not Supplied DNS(x, L) = sum_b r_b* >= 0 (MW).
"""
function solve_dc_opf_min_shed(
    sys::CompositeSystem,
    x_state::AbstractVector{<:Real},
    load_factor::Float64
)::Float64
    n_gen = length(sys.gens)
    n_line = length(sys.lines)
    n_bus = sys.n_bus
    d_bus = sys.bus_load_peak .* load_factor

    model = Model(HiGHS.Optimizer)
    set_silent(model)

    @variable(model, 0.0 <= p[g=1:n_gen] <= (x_state[g] > 0.5 ? sys.gens[g].pmax : 0.0))
    @variable(model, 0.0 <= r[b=1:n_bus] <= d_bus[b])
    @variable(model, f[l=1:n_line])
    @variable(model, -pi <= theta[b=1:n_bus] <= pi)

    # Reference angle at slack bus (Billinton & Li 1994, Sec. 6.2)
    fix(theta[sys.slack_bus], 0.0; force=true)

    # Thermal limits and DC power flow equations (only enforced for active lines)
    # Reference: Billinton & Li (1994), Eqs. (6.3)-(6.5); Wood et al. (2014), Ch. 6.
    for l in 1:n_line
        line = sys.lines[l]
        if x_state[n_gen + l] > 0.5
            set_lower_bound(f[l], -line.fmax)
            set_upper_bound(f[l], line.fmax)
            b_sus = sys.s_base / line.x_pu
            @constraint(model, f[l] == b_sus * (theta[line.from_bus] - theta[line.to_bus]))
        else
            fix(f[l], 0.0; force=true)
        end
    end

    # Nodal active power balance at every bus b = 1..N_b (Kirchhoff's Current Law)
    # Reference: Billinton & Li (1994), Eq. (6.2).
    for b in 1:n_bus
        gen_in = sum((p[g] for g in 1:n_gen if sys.gens[g].bus == b); init=0.0)
        flow_out = sum((f[l] for l in 1:n_line if sys.lines[l].from_bus == b); init=0.0)
        flow_in = sum((f[l] for l in 1:n_line if sys.lines[l].to_bus == b); init=0.0)
        @constraint(model, gen_in + r[b] - flow_out + flow_in == d_bus[b])
    end

    # Objective: minimize total system load curtailment DNS (MW)
    @objective(model, Min, sum(r[b] for b in 1:n_bus))
    optimize!(model)

    status = termination_status(model)
    if status != MOI.OPTIMAL
        error("DC-OPF LP failed to reach optimality: status = $status")
    end
    return max(0.0, objective_value(model))
end

# =============================================================================
# 3. PILLAR I: PURE-JULIA MULTI-TASK MLP SURROGATE & TWO-STAGE HYBRID SCREENING
#    Architecture: 19 -> 48 (ReLU) -> 24 (ReLU) -> {logit_fail, softplus_DNS}
#    Training: Outage-enriched multiparametric LP dataset + Adam optimizer
# =============================================================================

"""
    build_feature_matrix(sys, X_bin, L_vec)

Constructs the physics-informed feature matrix Z of size (19, N):
  - Rows 1..8:   binary generator availability x_g in {0, 1}
  - Rows 9..17:  binary line availability x_l in {0, 1}
  - Row 18:      continuous load scaling factor L
  - Row 19:      normalized system reserve margin (sum x_g Pmax_g - L*sum D_b) / 240
"""
function build_feature_matrix(
    sys::CompositeSystem,
    X_bin::Matrix{Float64},   # N x n_comp
    L_vec::Vector{Float64}    # length N
)::Matrix{Float64}
    n_samples = size(X_bin, 1)
    n_gen = length(sys.gens)
    pmax_vec = [g.pmax for g in sys.gens]
    total_peak = sum(sys.bus_load_peak)
    total_cap = sum(pmax_vec)

    avail_gen = X_bin[:, 1:n_gen] * pmax_vec
    margin = (avail_gen .- total_peak .* L_vec) ./ total_cap

    # Column-major (n_features x n_samples) for BLAS-3 GEMM efficiency in Julia
    F = zeros(Float64, size(X_bin, 2) + 2, n_samples)
    F[1:size(X_bin, 2), :] .= X_bin'
    F[size(X_bin, 2) + 1, :] .= L_vec
    F[size(X_bin, 2) + 2, :] .= margin
    return F
end

"""
    OPFSurrogateMLP

Two-head Multi-Layer Perceptron surrogate for multiparametric DC-OPF screening:
  - Classification head: p_hat(z) = sigmoid(W_cls * h2 + b_cls)  (failure prob)
  - Regression head:     DNS_hat(z) = 100 * softplus(W_reg * h2 + b_reg) (MW)

Weights initialized via He/Kaiming normal scaling (He et al., ICCV 2015).
"""
mutable struct OPFSurrogateMLP
    W1::Matrix{Float64}; b1::Vector{Float64}
    W2::Matrix{Float64}; b2::Vector{Float64}
    Wc::Matrix{Float64}; bc::Vector{Float64}
    Wr::Matrix{Float64}; br::Vector{Float64}
end

function init_mlp(rng::AbstractRNG, in_dim::Int=19, h1::Int=48, h2::Int=24)
    # He et al. (2015) normal initialization: Var(W) = 2 / fan_in for ReLU layers
    W1 = randn(rng, h1, in_dim) .* sqrt(2.0 / in_dim)
    b1 = zeros(Float64, h1)
    W2 = randn(rng, h2, h1) .* sqrt(2.0 / h1)
    b2 = zeros(Float64, h2)
    Wc = randn(rng, 1, h2) .* sqrt(1.0 / h2)
    bc = zeros(Float64, 1)
    Wr = randn(rng, 1, h2) .* sqrt(1.0 / h2)
    br = fill(-2.0, 1)  # initialize softplus near low positive MW
    return OPFSurrogateMLP(W1, b1, W2, b2, Wc, bc, Wr, br)
end

@inline sigmoid(x::Float64) = x >= 0.0 ? 1.0 / (1.0 + exp(-x)) : exp(x) / (1.0 + exp(x))
@inline softplus(x::Float64) = x > 20.0 ? x : log1p(exp(x))

"""
    forward_mlp(mlp, X)

Vectorized forward pass on feature matrix X (in_dim x B).
Returns (probs, dns_hat) each of length B.
"""
function forward_mlp(mlp::OPFSurrogateMLP, X::AbstractMatrix{Float64})
    Z1 = mlp.W1 * X .+ mlp.b1
    A1 = max.(Z1, 0.0)
    Z2 = mlp.W2 * A1 .+ mlp.b2
    A2 = max.(Z2, 0.0)
    logits = vec(mlp.Wc * A2 .+ mlp.bc)
    raw_reg = vec(mlp.Wr * A2 .+ mlp.br)
    probs = sigmoid.(logits)
    dns_hat = 100.0 .* softplus.(raw_reg)
    return probs, dns_hat
end

"""
    train_mlp!(mlp, X_tr, y_cls, y_dns; epochs=220, batch_size=256, lr=5e-3, wd=1e-5, rng)

Trains the multi-task OPF surrogate via analytical backpropagation and Adam
(Kingma & Ba, ICLR 2015, Algorithm 1):
  L = BCE(logit, y_cls) + 0.5 * mean(w_reg * (DNS_hat - y_dns)^2) / 400.0
where w_reg = 1.0 on load-shedding states and 0.15 on zero-shedding states.
"""
function train_mlp!(
    mlp::OPFSurrogateMLP,
    X_tr::Matrix{Float64},
    y_cls::Vector{Float64},
    y_dns::Vector{Float64};
    epochs::Int=220,
    batch_size::Int=256,
    lr::Float64=5e-3,
    wd::Float64=1e-5,
    rng::AbstractRNG=MersenneTwister(42)
)
    params = (mlp.W1, mlp.b1, mlp.W2, mlp.b2, mlp.Wc, mlp.bc, mlp.Wr, mlp.br)
    m_buf = map(zero, params)
    v_buf = map(zero, params)
    beta1, beta2, eps_adam = 0.9, 0.999, 1e-8
    n_samples = size(X_tr, 2)
    step = 0

    for epoch in 1:epochs
        perm = randperm(rng, n_samples)
        for s_idx in 1:batch_size:n_samples
            e_idx = min(s_idx + batch_size - 1, n_samples)
            idx = perm[s_idx:e_idx]
            B = length(idx)
            Xb = @view X_tr[:, idx]
            yc = @view y_cls[idx]
            yd = @view y_dns[idx]

            # Forward pass
            Z1 = mlp.W1 * Xb .+ mlp.b1
            A1 = max.(Z1, 0.0)
            Z2 = mlp.W2 * A1 .+ mlp.b2
            A2 = max.(Z2, 0.0)
            logits = vec(mlp.Wc * A2 .+ mlp.bc)
            raw_r = vec(mlp.Wr * A2 .+ mlp.br)
            probs = sigmoid.(logits)
            dns_hat = 100.0 .* softplus.(raw_r)

            # Analytical gradients of multi-task loss w.r.t. output pre-activations
            # d(BCE)/d(logit) = (p - y) / B
            dlogits = reshape((probs .- yc) ./ B, 1, B)

            # d(0.5 * mean(w_reg*(dns_hat - y_dns)^2)/400)/d(raw_r)
            # Note: d(softplus(z))/dz = sigmoid(z)
            w_reg = [yc[j] > 0.5 ? 1.0 : 0.15 for j in 1:B]
            ddns_hat = (0.5 / 400.0) .* (2.0 / B) .* w_reg .* (dns_hat .- yd)
            draw_r = reshape(ddns_hat .* (100.0 .* sigmoid.(raw_r)), 1, B)

            # Backpropagation through heads and shared trunk
            gWc = dlogits * A2' .+ wd .* mlp.Wc
            gbc = vec(sum(dlogits; dims=2))
            gWr = draw_r * A2' .+ wd .* mlp.Wr
            gbr = vec(sum(draw_r; dims=2))

            dA2 = mlp.Wc' * dlogits .+ mlp.Wr' * draw_r
            dZ2 = dA2 .* (Z2 .> 0.0)
            gW2 = dZ2 * A1' .+ wd .* mlp.W2
            gb2 = vec(sum(dZ2; dims=2))

            dA1 = mlp.W2' * dZ2
            dZ1 = dA1 .* (Z1 .> 0.0)
            gW1 = dZ1 * Xb' .+ wd .* mlp.W1
            gb1 = vec(sum(dZ1; dims=2))

            # Adam parameter update (Kingma & Ba 2015, Algorithm 1)
            step += 1
            grads = (gW1, gb1, gW2, gb2, gWc, gbc, gWr, gbr)
            bc1 = 1.0 - beta1^step
            bc2 = 1.0 - beta2^step
            for k in eachindex(params)
                m_buf[k] .= beta1 .* m_buf[k] .+ (1.0 - beta1) .* grads[k]
                v_buf[k] .= beta2 .* v_buf[k] .+ (1.0 - beta2) .* (grads[k] .^ 2)
                m_hat = m_buf[k] ./ bc1
                v_hat = v_buf[k] ./ bc2
                params[k] .-= lr .* m_hat ./ (sqrt.(v_hat) .+ eps_adam)
            end
        end
    end
    return mlp
end

"""
    generate_outage_enriched_training_set(sys, rng; n_per_tier=1000)

Generates an outage-enriched training dataset across 4 severity tiers
(1x, 4x, 8x, 14x base FOR, capped at 0.45) so the MLP observes a balanced
population of safe, boundary, and load-shedding states.
"""
function generate_outage_enriched_training_set(
    sys::CompositeSystem,
    rng::AbstractRNG;
    n_per_tier::Int=1000
)
    n_comp = length(sys.u_base)
    multipliers = [1.0, 4.0, 8.0, 14.0]
    n_total = n_per_tier * length(multipliers)
    X_tr = zeros(Float64, n_total, n_comp)
    L_tr = zeros(Float64, n_total)
    dns_tr = zeros(Float64, n_total)

    row = 1
    for mult in multipliers
        u_tier = min.(sys.u_base .* mult, 0.45)
        L_tier = sample_load_factor(rng, n_per_tier)
        for s in 1:n_per_tier
            x_s = Float64.(rand(rng, n_comp) .>= u_tier)
            X_tr[row, :] .= x_s
            L_tr[row] = L_tier[s]
            dns_tr[row] = solve_dc_opf_min_shed(sys, x_s, L_tier[s])
            row += 1
        end
    end
    return X_tr, L_tr, dns_tr
end

"""
    evaluate_hybrid_screening(probs, dns_pred, dns_exact, tau; mode=:safe_filter)

Evaluates Two-Stage Hybrid OPF State Screening on N test states:
  - `:safe_filter` (Mode A, recommended for exact unbiased EENS):
        p_hat < 0.5 - tau  => classify Safe (DNS = 0, skip LP)
        p_hat >= 0.5 - tau => invoke exact DC-OPF LP oracle
  - `:uncertainty_band` (Mode B, symmetric margin):
        |p_hat - 0.5| < tau => invoke exact DC-OPF LP oracle
        p_hat <= 0.5 - tau  => classify Safe (DNS = 0)
        p_hat >= 0.5 + tau  => use MLP regressor DNS_hat(x, L)
"""
function evaluate_hybrid_screening(
    probs::Vector{Float64},
    dns_pred::Vector{Float64},
    dns_exact::Vector{Float64},
    tau::Float64;
    mode::Symbol=:safe_filter
)
    n = length(probs)
    dns_hyb = zeros(Float64, n)
    fail_hyb = zeros(Float64, n)
    n_lp = 0
    fn_count = 0

    for i in 1:n
        call_lp = if mode == :safe_filter
            probs[i] >= (0.5 - tau)
        elseif mode == :uncertainty_band
            abs(probs[i] - 0.5) < tau
        else
            error("Unknown screening mode: $mode (use :safe_filter or :uncertainty_band)")
        end

        if call_lp
            n_lp += 1
            dns_hyb[i] = dns_exact[i]
            fail_hyb[i] = dns_exact[i] > 1e-4 ? 1.0 : 0.0
        else
            if probs[i] >= 0.5
                dns_hyb[i] = dns_pred[i]
                fail_hyb[i] = 1.0
            else
                dns_hyb[i] = 0.0
                fail_hyb[i] = 0.0
                if dns_exact[i] > 1e-4
                    fn_count += 1
                end
            end
        end
    end

    lolp_h = mean(fail_hyb)
    eens_h = mean(dns_hyb) * 8760.0
    return (lolp=lolp_h, eens=eens_h, n_lp=n_lp, fn=fn_count)
end

# =============================================================================
# 4. PILLAR II: CROSS-ENTROPY OPTIMAL IMPORTANCE SAMPLING (CE-IS)
#    References:
#      - Rubinstein & Kroese (2004), Algorithm 3.1 & Eq. (3.16)
#      - Gonzalez-Fernandez et al. (2013), IEEE TPWRS 28(2), Eqs. (10)-(15)
# =============================================================================

"""
    likelihood_ratio_bernoulli(x_state, u_base, u_tilde)

Computes the exact likelihood-ratio weight for independent Bernoulli outages:
    W(x; u, u_tilde) = prod_i (u_i / u_tilde_i)^(1 - x_i) * ((1 - u_i)/(1 - u_tilde_i))^(x_i)
Computed in log-space for numerical stability.
Reference: Billinton & Li (1994) Ch. 8; Gonzalez-Fernandez et al. (2013) Eq. (11).
"""
function likelihood_ratio_bernoulli(
    x_state::AbstractVector{Float64},
    u_base::Vector{Float64},
    u_tilde::Vector{Float64}
)::Float64
    log_w = 0.0
    @inbounds for i in eachindex(u_base)
        if x_state[i] < 0.5
            log_w += log(u_base[i] / u_tilde[i])
        else
            log_w += log((1.0 - u_base[i]) / (1.0 - u_tilde[i]))
        end
    end
    return exp(log_w)
end

"""
    run_cross_entropy_is(sys, rng; n_pre=1000, n_iter=4, n_main=10000, alpha=0.70)

Two-phase Cross-Entropy Importance Sampling for HL2 composite adequacy:
  Phase 1 (CE Pre-Simulation): Iteratively updates tilted outage probabilities
      u_tilde_i^(k+1) = [sum_s I(H(x^s) > 0) W(x^s) (1 - x_i^s)] / [sum_s I(H(x^s) > 0) W(x^s)]
      with target event threshold strictly clamped at gamma* = 1e-4 MW
      (Rubinstein & Kroese 2004, Algorithm 3.1) to prevent weight degeneracy
      across multimodal failure regions (generation deficit vs. radial line L9).
  Phase 2 (Main Unbiased Estimation): Draws N_main samples from q*(x) and
      evaluates unbiased LOLP, EENS, and CoV trajectories via W(x).
"""
function run_cross_entropy_is(
    sys::CompositeSystem,
    rng::AbstractRNG;
    n_pre::Int=1000,
    n_iter::Int=4,
    n_main::Int=10000,
    alpha::Float64=0.70
)
    n_comp = length(sys.u_base)
    # Initial mild tilting (4x base FOR, capped at 0.25) to observe elite failures immediately
    u_curr = min.(sys.u_base .* 4.0, 0.25)

    println("\n--- Pillar II: Cross-Entropy Pre-Simulation (KL Minimization) ---")
    for k in 1:n_iter
        L_k = sample_load_factor(rng, n_pre)
        num = zeros(Float64, n_comp)
        denom = 0.0
        n_fail = 0
        lolp_sum = 0.0

        for s in 1:n_pre
            x_s = Float64.(rand(rng, n_comp) .>= u_curr)
            dns_s = solve_dc_opf_min_shed(sys, x_s, L_k[s])
            w_s = likelihood_ratio_bernoulli(x_s, sys.u_base, u_curr)
            if dns_s > 1e-4
                n_fail += 1
                lolp_sum += w_s
                denom += w_s
                num .+= w_s .* (1.0 .- x_s)
            end
        end

        if denom > 0.0
            # Analytical CE update (Rubinstein & Kroese 2004, Eq. 3.16)
            u_hat = clamp.(num ./ denom, sys.u_base, 0.45)
            u_curr .= alpha .* u_hat .+ (1.0 - alpha) .* u_curr
        end

        @printf("  CE Iter %d: fail_rate_q = %.3f, LOLP_est = %.5f, u_G1 = %.3f, u_L9 = %.3f\n",
                k, n_fail / n_pre, lolp_sum / n_pre, u_curr[1], u_curr[length(sys.gens) + 9])
    end

    u_opt = copy(u_curr)

    # Phase 2: Main CE-IS Simulation
    L_main = sample_load_factor(rng, n_main)
    y_lolp = zeros(Float64, n_main)
    y_eens = zeros(Float64, n_main)
    fail_count_q = 0

    for s in 1:n_main
        x_s = Float64.(rand(rng, n_comp) .>= u_opt)
        dns_s = solve_dc_opf_min_shed(sys, x_s, L_main[s])
        w_s = likelihood_ratio_bernoulli(x_s, sys.u_base, u_opt)
        if dns_s > 1e-4
            fail_count_q += 1
            y_lolp[s] = w_s
            y_eens[s] = dns_s * 8760.0 * w_s
        end
    end

    return (u_opt=u_opt, y_lolp=y_lolp, y_eens=y_eens, fail_rate_q=fail_count_q / n_main)
end

"""
    compute_cov_trajectory(y, checkpoints)

Computes running mean and Coefficient of Variation beta(N) = s_N / (mu_N * sqrt(N))
(Billinton & Li 1994, Eq. 2.27) at specified sample checkpoints.
"""
function compute_cov_trajectory(y::Vector{Float64}, checkpoints::Vector{Int})
    means = Float64[]
    covs = Float64[]
    for n in checkpoints
        if n <= length(y)
            sub = @view y[1:n]
            m = mean(sub)
            c = m > 0.0 ? std(sub; corrected=true) / (m * sqrt(n)) : NaN
            push!(means, m)
            push!(covs, c)
        end
    end
    return means, covs
end

# =============================================================================
# 5. MAIN BENCHMARK DRIVER (PILLARS I & II END-TO-END)
# =============================================================================

function run_hl2_ml_benchmark(; n_ref::Int=20000, n_train_tier::Int=1000, n_is::Int=5000)
    println("="^74)
    println("HL2 Composite Adequacy: OPF Surrogate Screening & Cross-Entropy IS")
    println("Test System: 6-Bus, 8-Generator (240 MW), 9-Line RBTS-Inspired Network")
    println("="^74)

    sys = build_rbts_6bus_system()
    rng = MersenneTwister(2026)
    n_comp = length(sys.u_base)

    # --- Baseline: Exact DC-OPF Standard MCS ---
    println("\n[1/3] Running Exact DC-OPF Standard MCS (N = $n_ref)...")
    X_ref = Float64.(rand(rng, n_ref, n_comp) .>= sys.u_base')
    L_ref = sample_load_factor(rng, n_ref)
    dns_ref = Vector{Float64}(undef, n_ref)
    t0 = time()
    for s in 1:n_ref
        dns_ref[s] = solve_dc_opf_min_shed(sys, @view(X_ref[s, :]), L_ref[s])
    end
    t_exact = time() - t0
    fail_ref = Float64.(dns_ref .> 1e-4)

    lolp_ref = mean(fail_ref)
    lolp_cov = std(fail_ref; corrected=true) / (lolp_ref * sqrt(n_ref))
    eens_ref = mean(dns_ref) * 8760.0
    eens_cov = std(dns_ref .* 8760.0; corrected=true) / (eens_ref * sqrt(n_ref))

    @printf("  Exact MCS: LOLP = %.5f (CoV = %.4f), EENS = %.2f MWh/yr (CoV = %.4f), Time = %.2f s\n",
            lolp_ref, lolp_cov, eens_ref, eens_cov, t_exact)

    # --- Pillar I: MLP Surrogate + Two-Stage Hybrid Screening ---
    println("\n[2/3] Training MLP Surrogate on Outage-Enriched Dataset ($(4 * n_train_tier) LPs)...")
    X_tr, L_tr, dns_tr = generate_outage_enriched_training_set(sys, rng; n_per_tier=n_train_tier)
    F_tr = build_feature_matrix(sys, X_tr, L_tr)
    y_cls_tr = Float64.(dns_tr .> 1e-4)

    mlp = init_mlp(rng, size(F_tr, 1), 48, 24)
    train_mlp!(mlp, F_tr, y_cls_tr, dns_tr; epochs=220, batch_size=256, lr=5e-3, rng=rng)

    F_ref = build_feature_matrix(sys, X_ref, L_ref)
    probs_ref, dns_pred_ref = forward_mlp(mlp, F_ref)

    println("\n  Two-Stage Hybrid Screening Results (Mode A: Safe-Filter p_hat >= 0.5 - tau -> Exact LP):")
    println("  tau     | Test LPs (% of N)  | LOLP     (Rel Err) | EENS MWh/yr (Rel Err) | FN")
    println("  " * "-"^74)
    taus = [0.0, 0.15, 0.30, 0.40, 0.45, 0.48]
    lp_pcts = Float64[]
    lolp_errs = Float64[]
    for tau in taus
        res = evaluate_hybrid_screening(probs_ref, dns_pred_ref, dns_ref, tau; mode=:safe_filter)
        pct = 100.0 * res.n_lp / n_ref
        l_err = 100.0 * (res.lolp - lolp_ref) / lolp_ref
        e_err = 100.0 * (res.eens - eens_ref) / eens_ref
        push!(lp_pcts, pct)
        push!(lolp_errs, abs(l_err))
        @printf("  %.3f   | %6d (%5.2f%%)    | %.5f (%+6.2f%%) | %8.2f    (%+6.2f%%) | %2d\n",
                tau, res.n_lp, pct, res.lolp, l_err, res.eens, e_err, res.fn)
    end

    # --- Pillar II: Cross-Entropy Importance Sampling ---
    println("\n[3/3] Running Cross-Entropy Optimal Importance Sampling (N_is = $n_is)...")
    rng_ce = MersenneTwister(202602)
    ce = run_cross_entropy_is(sys, rng_ce; n_pre=1000, n_iter=4, n_main=n_is, alpha=0.70)

    lolp_is = mean(ce.y_lolp)
    lolp_is_cov = std(ce.y_lolp; corrected=true) / (lolp_is * sqrt(n_is))
    eens_is = mean(ce.y_eens)
    eens_is_cov = std(ce.y_eens; corrected=true) / (eens_is * sqrt(n_is))
    vrf_lolp = var(fail_ref; corrected=true) / var(ce.y_lolp; corrected=true)
    vrf_eens = var(dns_ref .* 8760.0; corrected=true) / var(ce.y_eens; corrected=true)

    @printf("\n  CE-IS Result: LOLP = %.5f (CoV = %.4f, VRF = %.1fx)\n", lolp_is, lolp_is_cov, vrf_lolp)
    @printf("                EENS = %.2f MWh/yr (CoV = %.4f, VRF = %.1fx)\n", eens_is, eens_is_cov, vrf_eens)
    @printf("                Failure fraction under q* = %.1f%% (vs %.2f%% under p)\n",
            100.0 * ce.fail_rate_q, 100.0 * lolp_ref)

    # --- Diagnostic Plots ---
    chk_mc = filter(x -> x <= n_ref, [200, 500, 1000, 2000, 3000, 5000, 10000, 20000])
    chk_is = filter(x -> x <= n_is, [200, 500, 1000, 2000, 3000, 5000])
    _, cov_mc = compute_cov_trajectory(fail_ref, chk_mc)
    _, cov_is = compute_cov_trajectory(ce.y_lolp, chk_is)

    p1 = plot(chk_mc, cov_mc; label="Standard MCS", lw=2.5, marker=:circle,
              xscale=:log10, yscale=:log10,
              xlabel="Samples N (log scale)", ylabel="LOLP CoV (log scale)",
              title="Pillar II: Standard MCS vs. Cross-Entropy IS")
    plot!(p1, chk_is, cov_is; label="Cross-Entropy IS", lw=2.5, marker=:diamond)
    hline!(p1, [0.05]; label="Target CoV = 0.05", linestyle=:dash, color=:red, lw=1.5)

    p2 = plot(taus, lp_pcts; label="Online LP Calls (%)", lw=2.5, marker=:square,
              xlabel="Uncertainty Margin tau", ylabel="Online DC-OPF LP Calls (%)",
              title="Pillar I: Hybrid Screening Efficiency")

    p_all = plot(p1, p2; layout=(1, 2), size=(1000, 420))
    savefig(p_all, "hl2_surrogate_and_ce_is.png")
    println("\nSaved diagnostic figure: hl2_surrogate_and_ce_is.png")
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_hl2_ml_benchmark()
end
