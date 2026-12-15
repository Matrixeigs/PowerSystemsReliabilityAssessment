#=
================================================================================
Two-Stage Hurricane-Aware Robust Unit Commitment via Column-and-Constraint
Generation (C&CG) & Intra-Day Reliability Assessment Commitment (RAC)
================================================================================
Course:   Electric Power System Reliability Assessment (XJTU Graduate Course)
Chapter:  Resilience Management of Spot Markets Under Extreme Weather Events
Language: Julia 1.9+ / 1.10+ (JuMP, HiGHS, Plots, LinearAlgebra, Printf, Statistics)

Theoretical Basis & Citations:
  [1] B. Zeng and L. Zhao, "Solving two-stage robust optimization problems using
      a column-and-constraint generation method," Operations Research Letters,
      vol. 41, no. 5, pp. 457-461, 2013. (Algorithm 1 & Proposition 1)
  [2] T. Zhao, H. Zhang, X. Liu, S. Yao, and P. Wang, "Resilient Unit Commitment
      for Day-ahead Market Considering Probabilistic Impacts of Hurricanes,"
      arXiv:1911.07599, 2019. (Dynamic uncertainty set U(Pi, K_t), eqs. (1)-(24))
  [3] H. Zhang, L. Cheng, S. Yao, T. Zhao, and P. Wang, "Spatial-temporal
      Reliability and Damage Assessment of Transmission Networks under Hurricanes,"
      IEEE Trans. Smart Grid, 2019. (Fragility & Sequential MCS RAC)
  [4] P. Van Hentenryck and C. Coffrin, "Transmission system repair and
      restoration," Mathematical Programming, vol. 151, pp. 347-373, 2015.
  [5] M. Abramowitz and I. A. Stegun, Handbook of Mathematical Functions,
      Dover, 1964, eq. (7.1.26) (rational erf approximation, |err| < 1.5e-7).

Benchmarks Included:
  1. Deterministic Day-Ahead Unit Commitment (Det UC)
  2. Static N-1 Robust Unit Commitment (K = 1)
  3. Hurricane-Aware Two-Stage RUC over U(Pi, K_t) for Pi in {0.35, 0.20, 0.10}
  4. Static N-3 Robust Unit Commitment (K = 3, unfiltered)
  5. Out-of-sample Intra-Day RAC via 1,000-scenario Sequential Monte Carlo
  6. Explicit islanding check verifying over-generation curtailment (GC > 0)
================================================================================
=#

using JuMP
using HiGHS
using Plots
using LinearAlgebra
using Printf
using Statistics
using Random

# ------------------------------------------------------------------------------
# 1. Data Structures & Physics-Informed Hurricane Fragility Model
# ------------------------------------------------------------------------------

struct GeneratorData
    name::String
    bus::Int
    Pmin::Float64     # Minimum stable generation (MW)
    Pmax::Float64     # Maximum capacity (MW)
    C_nl::Float64     # No-load commitment cost ($/h)
    C_su::Float64     # Start-up cost ($)
    C_sd::Float64     # Shut-down cost ($)
    c_var::Float64    # Marginal energy cost ($/MWh)
    c_rup::Float64    # Upward spinning reserve cost ($/MW-h)
    c_rdn::Float64    # Downward spinning reserve cost ($/MW-h)
    R_res::Float64    # Max spinning reserve capability (MW)
    RU::Float64       # Ramp-up limit (MW/h)
    RD::Float64       # Ramp-down limit (MW/h)
    UT::Int           # Minimum up time (h)
    DT::Int           # Minimum down time (h)
    u0::Int           # Initial commitment status at t = 0
    p0::Float64       # Initial dispatch at t = 0 (MW)
end

struct LineData
    name::String
    fr::Int           # Sending bus (1-indexed)
    to::Int           # Receiving bus (1-indexed)
    B::Float64        # Susceptance * S_base (MW/rad)
    Fmax::Float64     # Thermal flow limit (MW)
    zone::String      # Geographic exposure zone
end

struct RUCSystem
    T::Int
    n_bus::Int
    n_gen::Int
    n_line::Int
    gens::Vector{GeneratorData}
    lines::Vector{LineData}
    D::Matrix{Float64}           # Nodal load D[b, t] (MW)
    pi_prob::Matrix{Float64}     # Hurricane line failure prob pi[l, t]
    wind_speed::Matrix{Float64}  # Local wind speed v[l, t] (m/s)
    C_LS::Float64                # Value of Lost Load VoLL ($/MWh)
    C_GC::Float64                # Over-generation curtailment penalty ($/MWh)
    c_adj_up::Float64            # Real-time upward re-dispatch cost ($/MWh)
    c_adj_dn::Float64            # Real-time downward re-dispatch cost ($/MWh)
end

"""
    approx_erf(x::Float64) -> Float64

Rational approximation to the Gauss error function erf(x).
Reference: Abramowitz & Stegun (1964), eq. (7.1.26); max error < 1.5e-7.
"""
function approx_erf(x::Float64)::Float64
    s = x < 0.0 ? -1.0 : 1.0
    ax = abs(x)
    t = 1.0 / (1.0 + 0.3275911 * ax)
    poly = (((((1.061405429 * t - 1.453152027) * t) + 1.421413741) * t - 0.284496736) * t + 0.254829592) * t
    return s * (1.0 - poly * exp(-ax * ax))
end

"""
    build_ruc_system() -> RUCSystem

Construct the 6-bus, 8-line, 4-generator, T = 12 h hurricane-corridor benchmark.
West hub (Buses 1-2) houses cheap baseload units (G1, G2); East coastal load
centers (Buses 3, 5, 6) are connected via hurricane-exposed corridor lines (L3-L8)
and supported by local peaking units (G3 @ Bus 3, G4 @ Bus 5).
"""
function build_ruc_system()::RUCSystem
    T = 12
    n_bus = 6

    gens = [
        GeneratorData("G1", 1, 45.0, 150.0, 320.0, 900.0, 200.0, 22.0, 4.0, 2.0, 45.0, 60.0, 60.0, 3, 2, 1, 90.0),
        GeneratorData("G2", 2, 30.0, 110.0, 240.0, 650.0, 150.0, 29.0, 5.0, 2.5, 45.0, 55.0, 55.0, 2, 2, 1, 60.0),
        GeneratorData("G3", 3, 18.0,  85.0, 180.0, 420.0, 100.0, 44.0, 6.0, 3.0, 50.0, 65.0, 65.0, 2, 1, 0,  0.0),
        GeneratorData("G4", 5, 15.0,  80.0, 160.0, 380.0,  90.0, 52.0, 6.5, 3.5, 50.0, 65.0, 65.0, 1, 1, 0,  0.0),
    ]

    lines = [
        LineData("L1 (1-2)", 1, 2, 1000.0, 120.0, "west"),
        LineData("L2 (1-4)", 1, 4,  800.0, 110.0, "inland"),
        LineData("L3 (1-3)", 1, 3,  750.0,  95.0, "corridor"),
        LineData("L4 (2-4)", 2, 4,  850.0, 100.0, "corridor"),
        LineData("L5 (2-5)", 2, 5,  700.0,  95.0, "coastal"),
        LineData("L6 (4-5)", 4, 5,  900.0,  90.0, "coastal"),
        LineData("L7 (3-6)", 3, 6,  800.0,  75.0, "east"),
        LineData("L8 (5-6)", 5, 6,  850.0,  80.0, "coastal"),
    ]

    base_scale = [0.74, 0.78, 0.84, 0.90, 0.96, 1.00, 1.02, 1.00, 0.95, 0.88, 0.82, 0.76]
    bus_peak   = [25.0, 20.0, 62.0, 35.0, 72.0, 46.0] # System peak = 260 MW
    D = bus_peak * transpose(base_scale)

    # Spatial coordinates of line midpoints (km) and hurricane track (Holland-like wind profile)
    # Reference: Zhang et al. (2019), IEEE TSG, Section II-A & II-B (wind field + lognormal fragility)
    line_coords = [
        15.0  60.0;  # L1 (west)
        35.0  50.0;  # L2 (inland)
        50.0  75.0;  # L3 (north corridor)
        55.0  45.0;  # L4 (central corridor)
        75.0  30.0;  # L5 (south-east coastal)
        80.0  40.0;  # L6 (coastal hub)
        88.0  70.0;  # L7 (north-east coastal)
        95.0  45.0;  # L8 (far coastal)
    ]
    eye_x = collect(range(135.0, 45.0, length = T))
    eye_y = collect(range( 10.0, 95.0, length = T))
    v_max = [32.0, 36.0, 42.0, 48.0, 54.0, 58.0, 56.0, 50.0, 44.0, 38.0, 33.0, 29.0]
    R_mw  = 28.0  # Radius of maximum wind (km)

    n_line = length(lines)
    pi_prob    = zeros(Float64, n_line, T)
    wind_speed = zeros(Float64, n_line, T)

    for l in 1:n_line, t in 1:T
        r = hypot(line_coords[l, 1] - eye_x[t], line_coords[l, 2] - eye_y[t])
        v = if r < 1e-6
            0.0
        elseif r <= R_mw
            v_max[t] * (r / R_mw)
        else
            v_max[t] * (R_mw / r)^0.65
        end
        wind_speed[l, t] = v
        # Lognormal tower/line fragility mapping wind speed -> failure probability
        # Reference: Zhang et al. (2019), eq. (4); median design capacity 46 m/s, sigma = 0.22
        z = (log(max(v, 1.0)) - log(46.0)) / 0.22
        p_raw = 0.5 * (1.0 + approx_erf(z / sqrt(2.0)))
        pi_prob[l, t] = clamp(p_raw, 0.001, 0.95)
    end

    # Recourse penalties ($/MWh): VoLL = $1000/MWh, VoGC = $500/MWh
    return RUCSystem(T, n_bus, length(gens), n_line, gens, lines, D, pi_prob, wind_speed,
                     1000.0, 500.0, 5.0, 2.0)
end

# ------------------------------------------------------------------------------
# 2. Exact Primal Recourse LP Q(x, I)
# ------------------------------------------------------------------------------

"""
    solve_primal_recourse(sys, p0, rup, rdn, I_mat) -> (obj, LS, GC)

Solve the second-stage DC-OPF recourse LP Q(x, I) for fixed day-ahead schedule
(p0, rup, rdn) and binary line-availability matrix I_mat[l, t] in {0, 1}.
Includes both load shedding (LS >= 0) and over-generation curtailment (GC >= 0)
to guarantee relatively complete recourse under arbitrary islanding contingencies.
Reference: Zhao et al. (2019), Section III-B, eqs. (12)-(18).
"""
function solve_primal_recourse(sys::RUCSystem, p0::Matrix{Float64},
                               rup::Matrix{Float64}, rdn::Matrix{Float64},
                               I_mat::Matrix{Int})
    T, B, G, L = sys.T, sys.n_bus, sys.n_gen, sys.n_line
    model = Model(HiGHS.Optimizer)
    set_silent(model)

    @variable(model, 0.0 <= dp_up[g in 1:G, t in 1:T] <= max(0.0, rup[g, t]))
    @variable(model, 0.0 <= dp_dn[g in 1:G, t in 1:T] <= max(0.0, rdn[g, t]))
    @variable(model, 0.0 <= LS[b in 1:B, t in 1:T] <= sys.D[b, t])
    @variable(model, GC[b in 1:B, t in 1:T] >= 0.0)
    @variable(model, f[l in 1:L, t in 1:T])
    @variable(model, theta[b in 1:B, t in 1:T])

    # Line thermal limits & outage decoupling (f = 0 when I_mat[l,t] == 0)
    for l in 1:L, t in 1:T
        if I_mat[l, t] == 1
            set_lower_bound(f[l, t], -sys.lines[l].Fmax)
            set_upper_bound(f[l, t],  sys.lines[l].Fmax)
            @constraint(model, f[l, t] == sys.lines[l].B * (theta[sys.lines[l].fr, t] - theta[sys.lines[l].to, t]))
        else
            fix(f[l, t], 0.0; force = true)
        end
    end

    # Nodal active power balance (KCL)
    for b in 1:B, t in 1:T
        gen_base = sum(p0[g, t] for g in 1:G if sys.gens[g].bus == b; init = 0.0)
        @constraint(model,
            sum(dp_up[g, t] - dp_dn[g, t] for g in 1:G if sys.gens[g].bus == b; init = 0.0)
            - sum(f[l, t] for l in 1:L if sys.lines[l].fr == b; init = 0.0)
            + sum(f[l, t] for l in 1:L if sys.lines[l].to == b; init = 0.0)
            + LS[b, t] - GC[b, t] == sys.D[b, t] - gen_base
        )
    end

    @objective(model, Min,
        sum(sys.c_adj_up * dp_up[g, t] + sys.c_adj_dn * dp_dn[g, t] for g in 1:G, t in 1:T)
        + sum(sys.C_LS * LS[b, t] + sys.C_GC * GC[b, t] for b in 1:B, t in 1:T)
    )

    optimize!(model)
    status = termination_status(model)
    status == OPTIMAL || error("Primal recourse LP failed with status: $status")

    return objective_value(model), value.(LS), value.(GC)
end

# ------------------------------------------------------------------------------
# 3. Dualized Recourse Subproblem MILP (Strong LP Duality + Big-M Linearization)
# ------------------------------------------------------------------------------

"""
    solve_dual_subproblem(sys, p0, rup, rdn; mode, Pi, K_vec) -> (obj, I_star)

Solve the inner worst-case recourse problem:
    max_{I in U} min_{y in Y(x, I)} d^T y
reformulated as a single-level MILP via Strong LP Duality and exact Big-M
decoupling of the line-flow dual constraints (eliminating all bilinear terms
from the dual objective).

Uncertainty Set U(Pi, K_t) [Zhao et al. 2019, eqs. (5)-(9); Van Hentenryck & Coffrin 2015]:
  - Monotone failure (no intra-storm repair, kappa = 0):
        I[l, 1] = 1 - chi[l, 1],   I[l, t] - I[l, t-1] = -chi[l, t]
  - Chance-threshold hurricane filtering (mode == :hurricane):
        Prob(chi[l, t] >= 1) >= Pi  <=>  chi[l, t] * (pi[l, t] - Pi) >= 0
  - Spatial-temporal N - K_t outage cardinality budget:
        sum_{l in E} I[l, t] >= |E| - K_t
"""
function solve_dual_subproblem(sys::RUCSystem, p0::Matrix{Float64},
                               rup::Matrix{Float64}, rdn::Matrix{Float64};
                               mode::Symbol = :hurricane,
                               Pi::Float64 = 0.20,
                               K_vec::Vector{Int} = fill(3, sys.T))
    T, B, G, L = sys.T, sys.n_bus, sys.n_gen, sys.n_line
    model = Model(HiGHS.Optimizer)
    set_silent(model)
    set_optimizer_attribute(model, "mip_rel_gap", 1e-6)
    set_optimizer_attribute(model, "mip_abs_gap", 1e-5)

    # Big-M dual bounds calibrated to 6 * VoLL (prevents artificial dual truncation
    # under DC-OPF Braess/PTDF LMP amplification while keeping LP relaxation tight)
    M_phi = 6.0 * sys.C_LS
    M_psi = 6.0 * sys.C_LS

    # Dual variables of primal recourse LP Q(x, I)
    @variable(model, -sys.C_GC <= lam[b in 1:B, t in 1:T] <= M_phi)
    @variable(model, 0.0 <= mu_up[g in 1:G, t in 1:T] <= M_phi)
    @variable(model, 0.0 <= mu_dn[g in 1:G, t in 1:T] <= M_phi)
    @variable(model, 0.0 <= eta_ls[b in 1:B, t in 1:T] <= M_phi)
    @variable(model, 0.0 <= phi_up[l in 1:L, t in 1:T] <= M_phi)
    @variable(model, 0.0 <= phi_dn[l in 1:L, t in 1:T] <= M_phi)
    @variable(model, -M_psi <= psi[l in 1:L, t in 1:T] <= M_psi)

    # Binary line availability I[l,t] and failure transition chi[l,t]
    @variable(model, I_bin[l in 1:L, t in 1:T], Bin)
    @variable(model, chi[l in 1:L, t in 1:T], Bin)

    # Chance-threshold filtering: chi[l,t] * (pi[l,t] - Pi) >= 0 [Zhao et al. 2019, eq. (8)]
    if mode == :hurricane
        for l in 1:L, t in 1:T
            if sys.pi_prob[l, t] < Pi
                fix(chi[l, t], 0; force = true)
            end
        end
    end

    # Dual feasibility for dp_up, dp_dn, LS (GC dual -lam <= C_GC enforced via lower bound on lam)
    for g in 1:G, t in 1:T
        b = sys.gens[g].bus
        @constraint(model,  lam[b, t] - mu_up[g, t] <= sys.c_adj_up)
        @constraint(model, -lam[b, t] - mu_dn[g, t] <= sys.c_adj_dn)
    end
    for b in 1:B, t in 1:T
        @constraint(model, lam[b, t] - eta_ls[b, t] <= sys.C_LS)
    end

    # Dual feasibility for free bus phase angles theta[b,t]
    for b in 1:B, t in 1:T
        @constraint(model,
            sum(sys.lines[l].B * psi[l, t] for l in 1:L if sys.lines[l].fr == b; init = 0.0)
            - sum(sys.lines[l].B * psi[l, t] for l in 1:L if sys.lines[l].to == b; init = 0.0) == 0.0
        )
    end

    # Exact Big-M decoupling for line flow dual & phase-angle dual [Zeng & Zhao 2013]
    # When I_bin[l,t] == 0: psi = 0 and flow dual equality relaxes, so maximizer sets phi = 0.
    # When I_bin[l,t] == 1: flow dual equality holds strictly and -Fmax*(phi_up + phi_dn) is exact.
    for l in 1:L, t in 1:T
        fr, to = sys.lines[l].fr, sys.lines[l].to
        @constraint(model,  psi[l, t] <= M_psi * I_bin[l, t])
        @constraint(model, -psi[l, t] <= M_psi * I_bin[l, t])
        @constraint(model, -lam[fr, t] + lam[to, t] - phi_up[l, t] + phi_dn[l, t] - psi[l, t] <=  M_phi * (1 - I_bin[l, t]))
        @constraint(model, -lam[fr, t] + lam[to, t] - phi_up[l, t] + phi_dn[l, t] - psi[l, t] >= -M_phi * (1 - I_bin[l, t]))
    end

    # Uncertainty set U(Pi, K_t) dynamic transitions [Zhao et al. 2019, eqs. (6)-(9)]
    for l in 1:L
        @constraint(model, I_bin[l, 1] == 1 - chi[l, 1])
        for t in 2:T
            @constraint(model, I_bin[l, t] - I_bin[l, t - 1] == -chi[l, t])
        end
    end
    for t in 1:T
        @constraint(model, sum(I_bin[l, t] for l in 1:L) >= L - K_vec[t])
    end

    # Linearized dual objective (exact, zero bilinear terms)
    @objective(model, Max,
        sum(lam[b, t] * (sys.D[b, t] - sum(p0[g, t] for g in 1:G if sys.gens[g].bus == b; init = 0.0))
            - eta_ls[b, t] * sys.D[b, t] for b in 1:B, t in 1:T)
        - sum(mu_up[g, t] * max(0.0, rup[g, t]) + mu_dn[g, t] * max(0.0, rdn[g, t]) for g in 1:G, t in 1:T)
        - sum(sys.lines[l].Fmax * (phi_up[l, t] + phi_dn[l, t]) for l in 1:L, t in 1:T)
    )

    optimize!(model)
    status = termination_status(model)
    status == OPTIMAL || error("Dual subproblem MILP failed with status: $status")

    I_star = round.(Int, value.(I_bin))
    return objective_value(model), I_star
end

# ------------------------------------------------------------------------------
# 4. C&CG Master Unit Commitment MILP
# ------------------------------------------------------------------------------

"""
    solve_master_uc(sys, scenarios_I) -> NamedTuple

Solve the C&CG Master MILP with first-stage UC variables x = (u, v, w, p0, rup, rdn)
and primal recourse cuts y^k in Y(x, I^k) for all identified worst-case scenarios k.
When scenarios_I is empty, reduces to Deterministic Day-Ahead UC.
Reference: Zeng & Zhao (2013), eqs. (8)-(10); Zhao et al. (2019), Section III-A.
"""
function solve_master_uc(sys::RUCSystem, scenarios_I::Vector{Matrix{Int}})
    T, B, G, L = sys.T, sys.n_bus, sys.n_gen, sys.n_line
    K = length(scenarios_I)

    model = Model(HiGHS.Optimizer)
    set_silent(model)
    set_optimizer_attribute(model, "mip_rel_gap", 1e-6)
    set_optimizer_attribute(model, "mip_abs_gap", 1e-5)

    # First-stage commitment, base dispatch, and spinning reserve variables
    @variable(model, u[g in 1:G, t in 1:T], Bin)
    @variable(model, v[g in 1:G, t in 1:T], Bin)
    @variable(model, w[g in 1:G, t in 1:T], Bin)
    @variable(model, 0.0 <= p0[g in 1:G, t in 1:T] <= sys.gens[g].Pmax)
    @variable(model, 0.0 <= rup[g in 1:G, t in 1:T] <= sys.gens[g].R_res)
    @variable(model, 0.0 <= rdn[g in 1:G, t in 1:T] <= sys.gens[g].R_res)
    @variable(model, -sys.lines[l].Fmax <= f0[l in 1:L, t in 1:T] <= sys.lines[l].Fmax)
    @variable(model, th0[b in 1:B, t in 1:T])
    @variable(model, eta_wc >= 0.0)

    if K == 0
        fix(eta_wc, 0.0; force = true)
    end
    for t in 1:T
        fix(th0[1, t], 0.0; force = true) # Reference bus angle
    end

    # Generator logic, min up/down time, reserve headroom, and ramp limits
    for g in 1:G
        gd = sys.gens[g]
        SU_r = max(gd.Pmin, gd.RU)
        SD_r = max(gd.Pmin, gd.RD)
        for t in 1:T
            if t == 1
                @constraint(model, v[g, t] - w[g, t] == u[g, t] - gd.u0)
                @constraint(model, p0[g, t] - gd.p0 <= gd.RU * gd.u0 + SU_r * v[g, t])
                @constraint(model, gd.p0 - p0[g, t] <= gd.RD + SD_r * w[g, t])
            else
                @constraint(model, v[g, t] - w[g, t] == u[g, t] - u[g, t - 1])
                @constraint(model, p0[g, t] - p0[g, t - 1] <= gd.RU + SU_r * v[g, t])
                @constraint(model, p0[g, t - 1] - p0[g, t] <= gd.RD + SD_r * w[g, t])
            end
            @constraint(model, sum(v[g, tau] for tau in max(1, t - gd.UT + 1):t) <= u[g, t])
            @constraint(model, sum(w[g, tau] for tau in max(1, t - gd.DT + 1):t) <= 1 - u[g, t])
            @constraint(model, p0[g, t] + rup[g, t] <= gd.Pmax * u[g, t])
            @constraint(model, p0[g, t] - rdn[g, t] >= gd.Pmin * u[g, t])
            @constraint(model, rup[g, t] <= gd.R_res * u[g, t])
            @constraint(model, rdn[g, t] <= gd.R_res * u[g, t])
        end
    end

    # Base-case intact grid DC-OPF & minimal 5% operating reserve requirement
    for b in 1:B, t in 1:T
        @constraint(model,
            sum(p0[g, t] for g in 1:G if sys.gens[g].bus == b; init = 0.0)
            - sum(f0[l, t] for l in 1:L if sys.lines[l].fr == b; init = 0.0)
            + sum(f0[l, t] for l in 1:L if sys.lines[l].to == b; init = 0.0) == sys.D[b, t]
        )
    end
    for l in 1:L, t in 1:T
        @constraint(model, f0[l, t] == sys.lines[l].B * (th0[sys.lines[l].fr, t] - th0[sys.lines[l].to, t]))
    end
    for t in 1:T
        @constraint(model, sum(rup[g, t] for g in 1:G) >= 0.05 * sum(sys.D[:, t]))
    end

    # C&CG Primal Columns & Optimality Cuts for each critical scenario k = 1..K
    if K > 0
        @variable(model, dp_up[k in 1:K, g in 1:G, t in 1:T] >= 0.0)
        @variable(model, dp_dn[k in 1:K, g in 1:G, t in 1:T] >= 0.0)
        @variable(model, 0.0 <= LS[k in 1:K, b in 1:B, t in 1:T] <= sys.D[b, t])
        @variable(model, GC[k in 1:K, b in 1:B, t in 1:T] >= 0.0)
        @variable(model, fk[k in 1:K, l in 1:L, t in 1:T])
        @variable(model, thk[k in 1:K, b in 1:B, t in 1:T])

        for k in 1:K
            I_k = scenarios_I[k]
            # Epigraph optimality cut [Zeng & Zhao 2013, eq. (9)]
            @constraint(model, eta_wc >=
                sum(sys.c_adj_up * dp_up[k, g, t] + sys.c_adj_dn * dp_dn[k, g, t] for g in 1:G, t in 1:T)
                + sum(sys.C_LS * LS[k, b, t] + sys.C_GC * GC[k, b, t] for b in 1:B, t in 1:T)
            )
            for g in 1:G, t in 1:T
                @constraint(model, dp_up[k, g, t] <= rup[g, t])
                @constraint(model, dp_dn[k, g, t] <= rdn[g, t])
            end
            for l in 1:L, t in 1:T
                if I_k[l, t] == 1
                    set_lower_bound(fk[k, l, t], -sys.lines[l].Fmax)
                    set_upper_bound(fk[k, l, t],  sys.lines[l].Fmax)
                    @constraint(model, fk[k, l, t] == sys.lines[l].B * (thk[k, sys.lines[l].fr, t] - thk[k, sys.lines[l].to, t]))
                else
                    fix(fk[k, l, t], 0.0; force = true)
                end
            end
            for b in 1:B, t in 1:T
                @constraint(model,
                    sum(p0[g, t] + dp_up[k, g, t] - dp_dn[k, g, t] for g in 1:G if sys.gens[g].bus == b; init = 0.0)
                    - sum(fk[k, l, t] for l in 1:L if sys.lines[l].fr == b; init = 0.0)
                    + sum(fk[k, l, t] for l in 1:L if sys.lines[l].to == b; init = 0.0)
                    + LS[k, b, t] - GC[k, b, t] == sys.D[b, t]
                )
            end
        end
    end

    # First-stage commitment + base dispatch + reserve procurement cost
    first_stage_expr = sum(
        sys.gens[g].C_nl * u[g, t] + sys.gens[g].C_su * v[g, t] + sys.gens[g].C_sd * w[g, t]
        + sys.gens[g].c_var * p0[g, t] + sys.gens[g].c_rup * rup[g, t] + sys.gens[g].c_rdn * rdn[g, t]
        for g in 1:G, t in 1:T
    )
    @objective(model, Min, first_stage_expr + eta_wc)

    optimize!(model)
    status = termination_status(model)
    status == OPTIMAL || error("Master UC MILP failed with status: $status")

    eta_val = value(eta_wc)
    obj_val = objective_value(model)
    return (
        obj    = obj_val,
        f_x    = obj_val - eta_val,
        eta_wc = eta_val,
        u      = round.(Int, value.(u)),
        p0     = value.(p0),
        rup    = value.(rup),
        rdn    = value.(rdn),
    )
end

# ------------------------------------------------------------------------------
# 5. Column-and-Constraint Generation (C&CG) Main Loop
# ------------------------------------------------------------------------------

"""
    run_ccg(sys; mode, Pi, K_vec, tol, max_iter)

Execute C&CG algorithm [Zeng & Zhao 2013, Algorithm 1] until relative optimality
gap (UB - LB) / max(1, |UB|) <= tol. Verifies strong LP duality at every iteration
against the primal recourse LP (tolerance 1e-4).
"""
function run_ccg(sys::RUCSystem; mode::Symbol = :hurricane, Pi::Float64 = 0.20,
                 K_vec::Vector{Int} = fill(3, sys.T), tol::Float64 = 1e-4, max_iter::Int = 15)
    scenarios = Matrix{Int}[]
    LB = -Inf
    UB =  Inf
    best_sol = nothing
    history = NamedTuple[]

    for it in 1:max_iter
        mp = solve_master_uc(sys, scenarios)
        LB = mp.obj

        sub_obj, I_star = solve_dual_subproblem(sys, mp.p0, mp.rup, mp.rdn;
                                                mode = mode, Pi = Pi, K_vec = K_vec)

        # Mandatory strong-duality cross-check against Primal Recourse LP
        primal_obj, LS_wc, GC_wc = solve_primal_recourse(sys, mp.p0, mp.rup, mp.rdn, I_star)
        duality_err = abs(sub_obj - primal_obj)
        duality_err < 1e-4 || error("Strong duality violation at iter $it: dual=$sub_obj, primal=$primal_obj")

        cand_ub = mp.f_x + sub_obj
        if cand_ub < UB
            UB = cand_ub
            best_sol = (mp = mp, wc_I = I_star, wc_Q = sub_obj,
                        wc_LS = sum(LS_wc), wc_GC = sum(GC_wc))
        end

        rel_gap = (UB - LB) / max(1.0, abs(UB))
        failed = [split(sys.lines[l].name)[1] for l in 1:sys.n_line if any(I_star[l, :] .== 0)]
        push!(history, (
            iter = it, f_x = mp.f_x, LB = LB, UB = UB, Q_wc = sub_obj,
            gap_pct = 100.0 * rel_gap, duality_err = duality_err,
            LS_wc = sum(LS_wc), GC_wc = sum(GC_wc), failed = failed
        ))

        if rel_gap <= tol
            break
        end
        push!(scenarios, I_star)
    end

    best_sol !== nothing || error("C&CG terminated without a feasible incumbent.")
    return (sol = best_sol, LB = LB, UB = UB, history = history)
end

# ------------------------------------------------------------------------------
# 6. Intra-Day Reliability Assessment Commitment (RAC) via Sequential MCS
# ------------------------------------------------------------------------------

"""
    evaluate_rac_mcs(sys, mp; n_sim, seed) -> NamedTuple

Evaluate a fixed day-ahead commitment schedule mp = (p0, rup, rdn) across n_sim
chronological hurricane outage realizations via Sequential Monte Carlo Simulation.
Computes EENS (MWh), LOLP, CVaR_95(LS), expected curtailment E[GC], and TCOST ($).
Reference: Zhang et al. (2019), IEEE TSG, Section IV (RAC flowchart).
"""
function evaluate_rac_mcs(sys::RUCSystem, mp; n_sim::Int = 1000, seed::Int = 42)
    rng = MersenneTwister(seed)
    L, T = sys.n_line, sys.T
    p_cond = min.(0.35, 0.28 .* sys.pi_prob)

    eens_vec = zeros(Float64, n_sim)
    gc_vec   = zeros(Float64, n_sim)
    rec_vec  = zeros(Float64, n_sim)
    cache    = Dict{Vector{Int}, Tuple{Float64, Float64, Float64}}()

    for s in 1:n_sim
        I_mat = ones(Int, L, T)
        for l in 1:L
            alive = 1
            for t in 1:T
                if alive == 1 && rand(rng) < p_cond[l, t]
                    alive = 0
                end
                I_mat[l, t] = alive
            end
        end
        key = vec(I_mat)
        if !haskey(cache, key)
            q_obj, LS, GC = solve_primal_recourse(sys, mp.p0, mp.rup, mp.rdn, I_mat)
            cache[key] = (q_obj, sum(LS), sum(GC))
        end
        q_obj, ls_sum, gc_sum = cache[key]
        rec_vec[s]  = q_obj
        eens_vec[s] = ls_sum
        gc_vec[s]   = gc_sum
    end

    sorted_ls = sort(eens_vec)
    tail_idx  = max(1, floor(Int, 0.95 * n_sim) + 1)
    return (
        f_x      = mp.f_x,
        exp_rec  = mean(rec_vec),
        tcost    = mp.f_x + mean(rec_vec),
        eens     = mean(eens_vec),
        eens_se  = std(eens_vec) / sqrt(n_sim),
        lolp     = mean(eens_vec .> 1e-4),
        egc      = mean(gc_vec),
        cvar95   = mean(sorted_ls[tail_idx:end]),
        n_unique = length(cache)
    )
end

# ------------------------------------------------------------------------------
# 7. Main Execution, Comparative Benchmarks & Visualization
# ------------------------------------------------------------------------------

function main()
    println("="^84)
    println("TWO-STAGE HURRICANE-AWARE ROBUST UNIT COMMITMENT (C&CG) & RAC BENCHMARK")
    println("="^84)

    sys = build_ruc_system()
    K_t = [0, 0, 0, 1, 2, 2, 3, 3, 3, 3, 3, 3] # Dynamic hurricane-track outage budget

    # 1. Deterministic UC
    det_mp  = solve_master_uc(sys, Matrix{Int}[])
    det_rac = evaluate_rac_mcs(sys, det_mp; n_sim = 1000, seed = 42)

    # 2. Static N-1 RUC
    n1_ccg  = run_ccg(sys; mode = :static_nk, K_vec = fill(1, sys.T))
    n1_rac  = evaluate_rac_mcs(sys, n1_ccg.sol.mp; n_sim = 1000, seed = 42)

    # 3. Hurricane-Aware RUC U(Pi, K_t)
    hurr_35 = run_ccg(sys; mode = :hurricane, Pi = 0.35, K_vec = K_t)
    rac_35  = evaluate_rac_mcs(sys, hurr_35.sol.mp; n_sim = 1000, seed = 42)

    hurr_20 = run_ccg(sys; mode = :hurricane, Pi = 0.20, K_vec = K_t)
    rac_20  = evaluate_rac_mcs(sys, hurr_20.sol.mp; n_sim = 1000, seed = 42)

    hurr_10 = run_ccg(sys; mode = :hurricane, Pi = 0.10, K_vec = K_t)
    rac_10  = evaluate_rac_mcs(sys, hurr_10.sol.mp; n_sim = 1000, seed = 42)

    # 4. Static N-3 RUC (unfiltered)
    nk_ccg  = run_ccg(sys; mode = :static_nk, K_vec = fill(3, sys.T))
    nk_rac  = evaluate_rac_mcs(sys, nk_ccg.sol.mp; n_sim = 1000, seed = 42)

    println("\n--- C&CG Iteration Convergence: Hurricane-Aware RUC (Pi = 0.20, max K_t = 3) ---")
    @printf("%-4s | %10s | %10s | %11s | %7s | %9s | %s\n",
            "Iter", "DA Cost($)", "LB ($)", "UB ($)", "Gap(%)", "DualErr", "Worst-Case Outages")
    println("-"^84)
    for h in hurr_20.history
        @printf("%4d | %10.2f | %10.2f | %11.2f | %6.2f%% | %9.2e | %s\n",
                h.iter, h.f_x, h.LB, h.UB, h.gap_pct, h.duality_err, join(h.failed, ", "))
    end

    models = [
        ("Deterministic UC",        det_mp,         det_rac, 1),
        ("Static N-1 RUC",          n1_ccg.sol.mp,  n1_rac,  length(n1_ccg.history)),
        ("Hurricane RUC (Pi=0.35)", hurr_35.sol.mp, rac_35,  length(hurr_35.history)),
        ("Hurricane RUC (Pi=0.20)", hurr_20.sol.mp, rac_20,  length(hurr_20.history)),
        ("Hurricane RUC (Pi=0.10)", hurr_10.sol.mp, rac_10,  length(hurr_10.history)),
        ("Static N-3 RUC",          nk_ccg.sol.mp,  nk_rac,  length(nk_ccg.history)),
    ]

    println("\n--- Out-of-Sample Intra-Day RAC Summary (1,000 Sequential MCS Scenarios) ---")
    @printf("%-24s | %4s | %9s | %10s | %9s | %6s | %7s\n",
            "Model", "Iter", "DA ($)", "TCOST ($)", "EENS(MWh)", "LOLP", "CVaR95")
    println("-"^84)
    for (name, _, rac, nit) in models
        @printf("%-24s | %4d | %9.1f | %10.1f | %9.2f | %5.1f%% | %7.2f\n",
                name, nit, rac.f_x, rac.tcost, rac.eens, 100.0 * rac.lolp, rac.cvar95)
    end

    # Explicit islanding check verifying over-generation curtailment (GC > 0)
    I_island = ones(Int, sys.n_line, sys.T)
    I_island[1:3, 6:8] .= 0 # Isolate Bus 1 (G1 Pmin = 45 MW > Bus 1 load ~25 MW)
    q_isl, ls_isl, gc_isl = solve_primal_recourse(sys, det_mp.p0, det_mp.rup, det_mp.rdn, I_island)
    @printf("\nIslanding Check (Bus 1 isolated t=6..8): Q = \$%.1f, LS = %.2f MWh, GC = %.2f MWh\n",
            q_isl, sum(ls_isl), sum(gc_isl))

    # Generate diagnostic plots (C&CG Convergence + DA Cost vs EENS Trade-Off)
    iters = [h.iter for h in hurr_20.history]
    p1 = plot(iters, [h.LB / 1e3 for h in hurr_20.history],
              marker = :circle, lw = 2.2, label = "Lower Bound (Master)",
              xlabel = "C&CG Iteration", ylabel = "Objective (k\$)",
              title = "C&CG Convergence (Pi = 0.20, K_t <= 3)", legend = :topright)
    plot!(p1, iters, [h.UB / 1e3 for h in hurr_20.history],
          marker = :square, lw = 2.2, ls = :dash, label = "Upper Bound (Master + Subproblem)")

    da_costs = [m[3].f_x / 1e3 for m in models]
    eens_vals = [m[3].eens for m in models]
    p2 = scatter(da_costs, eens_vals, markersize = 7, legend = false,
                 xlabel = "Day-Ahead Commitment Cost (k\$)",
                 ylabel = "Out-of-Sample EENS (MWh)",
                 title = "Resilience vs. Economics Trade-Off (RAC MCS)")
    for (i, m) in enumerate(models)
        annotate!(p2, da_costs[i], eens_vals[i] + 12.0, text(m[1], 7))
    end

    fig = plot(p1, p2, layout = (1, 2), size = (1100, 440))
    savefig(fig, "ruc_ccg_benchmark.png")
    println("\nSaved benchmark figure to ruc_ccg_benchmark.png")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
