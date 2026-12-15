# =============================================================================
# Reliability Assessment for Distribution Systems Using Linear Programming
# Non-Simulation-Based Approach (Path-Flow LP + Analytical FMEA Cross-Check)
# =============================================================================
#
# Primary Reference:
#   G. Muñoz-Delgado, J. Contreras, and J. M. Arroyo,
#   "Reliability Assessment for Distribution Optimization Models:
#    A Non-Simulation-Based Linear Programming Approach,"
#   IEEE Transactions on Smart Grid, vol. 9, no. 4, pp. 3048-3059, Jul. 2018.
#
# Supporting References:
#   - R. Billinton and R. N. Allan, "Reliability Evaluation of Power Systems,"
#     2nd ed., Plenum Press, 1996, Chapter 7 (Analytical FMEA for radial feeders).
#   - A. J. Hoffman and J. B. Kruskal, "Integral Boundary Points of Convex
#     Polyhedra," in Linear Inequalities and Related Systems, 1956 (TU theorem).
#   - IEEE Std 1366-2012, "IEEE Guide for Electric Power Distribution
#     Reliability Indices" (SAIFI, SAIDI, CAIDI, ASAI definitions).
#
# Theoretical Guarantees:
#   1. The directed node-arc incidence matrix A = [C_ft', -C_ft', -C_g] is
#      Totally Unimodular (TU): every column has at most two nonzeros (+1, -1),
#      so solving the continuous LP (0 <= x <= 1) yields exact binary paths
#      P in {0,1}^{nd x nl} without integer variables.
#   2. Every branch k in a radial spanning forest (nl + ng = nb) has a unique
#      downstream (child) bus v_k identified by the LP flow direction. Branch k
#      belongs to feeder f iff P_all[v_k, e_f] = 1, giving exact feeder totals
#      N_f^T = sum_{k in E_f} lambda_k and D_f^T = sum_{k in E_f} lambda_k * tau_SW_k
#      with zero branch double-counting and exact bus-to-demand index mapping.
#   3. Built-in analytical FMEA verifier confirms max |LP - FMEA| < 1e-12 on
#      both the 6-bus 2-feeder benchmark and the IEEE 33-bus test system.
# =============================================================================

using JuMP
using HiGHS
using SparseArrays
using Printf
using LinearAlgebra
using Plots
using Statistics

# =============================================================================
# DATA STRUCTURES & COLUMN CONSTANTS
# =============================================================================

"""
    DistributionSystem

Data structure for a radial distribution system network.

Fields:
- `name`: Human-readable benchmark name
- `bus`: Bus data matrix `[BUS_I, NC, PD, BUS_E]`
  (`NC` = customer count, `PD` = peak active load in kW)
- `branch`: Branch data matrix `[F_BUS, T_BUS, LENGTH, TAU_RP, TAU_SW, F_BUS_E, T_BUS_E]`
  (`LENGTH` in km, `TAU_RP` repair time in hr, `TAU_SW` switching time in hr)
- `gen`: Substation/source data matrix `[GEN_BUS, GEN_BUS_E]`
- `lambda`: Failure rate per unit line length (failures/year/km)
"""
struct DistributionSystem
    name::String
    bus::Matrix{Float64}
    branch::Matrix{Float64}
    gen::Matrix{Float64}
    lambda::Float64
end

"""
    ReliabilityIndices

Complete nodal and system-level HL3 distribution reliability metrics
(IEEE Std 1366-2012; Muñoz-Delgado, Contreras & Arroyo, IEEE TSG 2018).
"""
struct ReliabilityIndices
    load_buses::Vector{Int}          # External bus numbers of load buses
    load_internal::Vector{Int}       # Internal bus indices of load buses
    feeder_of_load::Vector{Int}      # Serving feeder index (1..nf) per load bus
    Ns_RP::Vector{Float64}           # Type I repair-and-switching frequency (int/yr)
    Ds_RP::Vector{Float64}           # Type I repair-and-switching duration (hr/yr)
    Ns_SW::Vector{Float64}           # Type II switching-only frequency (int/yr)
    Ds_SW::Vector{Float64}           # Type II switching-only duration (hr/yr)
    CIFs::Vector{Float64}            # Nodal Customer Interruption Frequency (int/yr)
    CIDs::Vector{Float64}            # Nodal Customer Interruption Duration (hr/yr)
    SAIFI_contrib::Vector{Float64}   # Customer-weighted SAIFI contribution per bus
    SAIDI_contrib::Vector{Float64}   # Customer-weighted SAIDI contribution per bus
    ASAI_nodal::Vector{Float64}      # Nodal availability 1 - CIDs / 8760
    SAIFI::Float64                   # System SAIFI (int/cust/yr)
    SAIDI::Float64                   # System SAIDI (hr/cust/yr)
    CAIDI::Float64                   # System CAIDI = SAIDI / SAIFI (hr/int)
    ASAI::Float64                    # System ASAI = 1 - SAIDI / 8760
    EENS::Float64                    # Expected Energy Not Supplied (MWh/yr)
    load_factor::Float64             # Mean annual load factor from 3-block curve
    P_all::Matrix{Float64}           # Full non-substation path matrix (nb x nl)
    P_load::Matrix{Float64}          # Load-bus path matrix (nd x nl)
    F_feeder::Matrix{Float64}        # Branch-to-feeder membership matrix (nf x nl)
    child_bus::Vector{Int}           # Downstream (child) internal bus per branch
    max_integrality_err::Float64     # Max |x* - round(x*)| verifying TU integrality
end

# Bus column indices
const BUS_I = 1
const NC = 2
const PD = 3
const BUS_E = 4

# Branch column indices
const F_BUS = 1
const T_BUS = 2
const LENGTH = 3
const TAU_RP = 4
const TAU_SW = 5
const F_BUS_E = 6
const T_BUS_E = 7

# Generator/substation column indices
const GEN_BUS = 1
const GEN_BUS_E = 2

# =============================================================================
# TEST CASE DATA
# =============================================================================

"""
    create_test_case_2feeder_6bus()

Create the 6-bus, 2-feeder radial distribution benchmark used for hand
verification of Type I (repair-and-switching) and Type II (switching-only)
interruptions across multiple independent feeders.
- Substation: Bus 1
- Feeder 1: (1-2, 1.0 km), (2-3, 1.5 km), lateral (2-4, 1.0 km); total 3.5 km
- Feeder 2: (1-5, 1.0 km), (5-6, 2.0 km); total 3.0 km
- Failure rate: lambda_0 = 0.2 failures/yr/km, tau_RP = 3.0 h, tau_SW = 1.0 h.
"""
function create_test_case_2feeder_6bus()
    bus = Float64[
        1    0.0    0.0   1;
        2  100.0  100.0   2;
        3  150.0  150.0   3;
        4   50.0   50.0   4;
        5  100.0  100.0   5;
        6  100.0  100.0   6
    ]

    branch = Float64[
        1  2  1.0  3.0  1.0  1  2;
        2  3  1.5  3.0  1.0  2  3;
        2  4  1.0  3.0  1.0  2  4;
        1  5  1.0  3.0  1.0  1  5;
        5  6  2.0  3.0  1.0  5  6
    ]

    gen = Float64[
        1  1
    ]

    lambda = 0.2
    return DistributionSystem("6-Bus 2-Feeder Benchmark", bus, branch, gen, lambda)
end

"""
    create_test_case_33()

Create the IEEE 33-bus radial distribution test system (Baran & Wu topology;
33 buses, 32 branches, 18.0 km total length, 3,715 customers, 3,745 kW peak load).
"""
function create_test_case_33()
    # Bus data: [BUS_I, NC (customers), PD (kW), BUS_E]
    bus = Float64[
        1   0     0      1;
        2   100   100    2;
        3   90    90     3;
        4   120   120    4;
        5   60    60     5;
        6   60    60     6;
        7   200   200    7;
        8   200   200    8;
        9   60    60     9;
        10  60    60     10;
        11  45    45     11;
        12  60    60     12;
        13  60    60     13;
        14  120   120    14;
        15  60    60     15;
        16  60    60     16;
        17  60    90     17;
        18  90    90     18;
        19  90    90     19;
        20  90    90     20;
        21  90    90     21;
        22  90    90     22;
        23  90    90     23;
        24  420   420    24;
        25  420   420    25;
        26  60    60     26;
        27  60    60     27;
        28  60    120    28;
        29  120   200    29;
        30  200   150    30;
        31  150   210    31;
        32  210   60     32;
        33  60    60     33
    ]

    # Branch data: [F_BUS, T_BUS, LENGTH(km), TAU_RP(hrs), TAU_SW(hrs), F_BUS_E, T_BUS_E]
    branch = Float64[
        1   2   0.5   3.0   1.0   1   2;
        2   3   0.5   3.0   1.0   2   3;
        3   4   0.5   3.0   1.0   3   4;
        4   5   0.5   3.0   1.0   4   5;
        5   6   0.5   3.0   1.0   5   6;
        6   7   0.5   3.0   1.0   6   7;
        7   8   1.0   3.0   1.0   7   8;
        8   9   0.5   3.0   1.0   8   9;
        9   10  0.5   3.0   1.0   9   10;
        10  11  0.5   3.0   1.0   10  11;
        11  12  0.5   3.0   1.0   11  12;
        12  13  0.5   3.0   1.0   12  13;
        13  14  1.0   3.0   1.0   13  14;
        14  15  0.5   3.0   1.0   14  15;
        15  16  0.5   3.0   1.0   15  16;
        16  17  0.5   3.0   1.0   16  17;
        17  18  0.5   3.0   1.0   17  18;
        2   19  0.5   3.0   1.0   2   19;
        19  20  0.5   3.0   1.0   19  20;
        20  21  0.5   3.0   1.0   20  21;
        21  22  0.5   3.0   1.0   21  22;
        3   23  0.5   3.0   1.0   3   23;
        23  24  0.5   3.0   1.0   23  24;
        24  25  0.5   3.0   1.0   24  25;
        6   26  0.5   3.0   1.0   6   26;
        26  27  0.5   3.0   1.0   26  27;
        27  28  1.0   3.0   1.0   27  28;
        28  29  0.5   3.0   1.0   28  29;
        29  30  0.5   3.0   1.0   29  30;
        30  31  0.5   3.0   1.0   30  31;
        31  32  0.5   3.0   1.0   31  32;
        32  33  1.0   3.0   1.0   32  33
    ]

    gen = Float64[
        1  1
    ]

    lambda = 0.2
    return DistributionSystem("IEEE 33-Bus Radial System", bus, branch, gen, lambda)
end

# =============================================================================
# MAIN LP RELIABILITY ASSESSMENT FUNCTION
# =============================================================================

"""
    reliability_assessment_linear_programming(mpc::DistributionSystem; verbose::Bool=true)

Perform non-simulation-based HL3 distribution reliability assessment via
Totally Unimodular (TU) network-flow Linear Programming.

Mathematical Formulation:
- Path identification LP (Muñoz-Delgado, Contreras & Arroyo, IEEE TSG 2018, Sec. II):
    min  sum_k (f_{ij,k} + f_{ji,k})
    s.t. [C_ft', -C_ft', -C_g] * x = -e_s,   0 <= x <= 1
  Because A = [C_ft', -C_ft', -C_g] is Totally Unimodular (Hoffman & Kruskal, 1956),
  every optimal basic feasible solution is binary x* in {0,1}^{2*nl + ng}.
- Branch-to-feeder membership F[f, k] = P_all[v_k, e_f] maps each branch k via its
  unique downstream bus v_k to its serving feeder f with zero double-counting.
- Type I (repair-and-switching) and Type II (switching-only) indices follow
  Muñoz-Delgado et al. (2018) and IEEE Std 1366-2012.
"""
function reliability_assessment_linear_programming(
    mpc::DistributionSystem;
    verbose::Bool = true
)
    if verbose
        println("\n" * "="^74)
        println("LP DISTRIBUTION RELIABILITY ASSESSMENT: $(mpc.name)")
        println("="^74)
    end

    time_start = time()

    bus = copy(mpc.bus)
    branch = copy(mpc.branch)
    gen = copy(mpc.gen)
    lambda = mpc.lambda

    # Problem dimensions
    nb = size(bus, 1)
    nl = size(branch, 1)
    ng = size(gen, 1)

    # Radial spanning-forest condition: |E| + |N_S| = |N|
    # (Muñoz-Delgado et al., IEEE TSG 2018, Sec. II-A)
    if nl + ng != nb
        error("Radiality check failed: expected nl + ng == nb, got $nl + $ng != $nb.")
    end

    # External-to-internal bus mapping
    i2e = Int.(bus[:, BUS_I])
    e2i = Dict{Int, Int}(ext => idx for (idx, ext) in enumerate(i2e))

    bus[:, BUS_I] = collect(1.0:nb)
    branch[:, F_BUS] = [Float64(e2i[Int(b)]) for b in branch[:, F_BUS_E]]
    branch[:, T_BUS] = [Float64(e2i[Int(b)]) for b in branch[:, T_BUS_E]]
    gen[:, GEN_BUS] = [Float64(e2i[Int(b)]) for b in gen[:, GEN_BUS_E]]

    gen_bus = Int.(gen[:, GEN_BUS])
    gen_set = Set(gen_bus)

    # Identify load buses and explicit internal-bus -> demand-row lookup table
    # (prevents bus-index vs demand-index misalignment when substation buses have PD == 0)
    load_bus = findall(bus[:, PD] .> 0.0)
    nd = length(load_bus)
    bus_to_demand = Dict{Int, Int}(b => d for (d, b) in enumerate(load_bus))
    non_sub_buses = [b for b in 1:nb if !(b in gen_set)]

    # Detect feeder-head branches incident to substations (each has a feeder-head CB)
    index_ss = Int[]
    index_child = Int[]
    for g in 1:ng
        idx_f = findall(Int.(branch[:, F_BUS]) .== gen_bus[g])
        idx_t = findall(Int.(branch[:, T_BUS]) .== gen_bus[g])
        append!(index_ss, idx_f)
        append!(index_child, Int.(branch[idx_f, T_BUS]))
        append!(index_ss, idx_t)
        append!(index_child, Int.(branch[idx_t, F_BUS]))
    end
    nf = length(index_ss)

    if verbose
        @printf("System size: %d buses, %d branches, %d substation(s), %d feeder(s), %d load buses\n",
                nb, nl, ng, nf, nd)
    end

    # Construct substation incidence matrix C_g (nb x ng)
    Cg = sparse(gen_bus, 1:ng, ones(ng), nb, ng)

    # Oriented branch-to-bus incidence matrix C_ft (nl x nb): +1 at from-bus, -1 at to-bus
    f_bus = Int.(branch[:, F_BUS])
    t_bus = Int.(branch[:, T_BUS])
    Cft = sparse(vcat(1:nl, 1:nl), vcat(f_bus, t_bus), vcat(ones(nl), -ones(nl)), nl, nb)

    # Branch reliability parameters: lambda_k = ell_k * lambda_0
    lambda_ij = branch[:, LENGTH] .* lambda
    tau_RP_ij = branch[:, TAU_RP]
    tau_SW_ij = branch[:, TAU_SW]

    # Decision vector layout: x = [f_ij (1..nl); f_ji (nl+1..2*nl); p_g (2*nl+1..2*nl+ng)]
    FIJ = 0
    FJI = nl
    FG = 2 * nl
    nx = 2 * nl + ng

    # Totally Unimodular constraint matrix A = [C_ft', -C_ft', -C_g]
    # (Hoffman & Kruskal, 1956; Muñoz-Delgado et al., IEEE TSG 2018, Sec. II-B)
    Aeq_span = spzeros(nb, nx)
    Aeq_span[:, FIJ+1:FJI] = Cft'
    Aeq_span[:, FJI+1:FG] = -Cft'
    Aeq_span[:, FG+1:nx] = -Cg

    # Objective minimizes total fictitious branch flow; substation injection has zero cost
    cobj = ones(nx)
    cobj[FG+1:nx] .= 0.0

    # Solve continuous TU LP for every non-substation bus to obtain exact binary paths
    # Solving for all non-substation buses ensures zero-load transfer buses are handled cleanly
    P_all = zeros(nb, nl)
    flow_dir = zeros(nl)  # +1 if oriented f_bus -> t_bus, -1 if t_bus -> f_bus
    max_integrality_err = 0.0

    for b in non_sub_buses
        model = Model(HiGHS.Optimizer)
        set_silent(model)

        @variable(model, 0.0 <= x[1:nx] <= 1.0)
        @objective(model, Min, dot(cobj, x))

        # Flow conservation: (outflow - inflow) - supply = -e_b
        beq = zeros(nb)
        beq[b] = -1.0
        @constraint(model, Aeq_span * x .== beq)

        optimize!(model)

        if termination_status(model) != MOI.OPTIMAL
            error("Path LP failed for bus $(i2e[b]) with status $(termination_status(model)).")
        end

        x_sol = value.(x)
        max_integrality_err = max(max_integrality_err, maximum(abs.(x_sol .- round.(x_sol))))

        f_fwd = x_sol[FIJ+1:FJI]
        f_rev = x_sol[FJI+1:FG]
        P_all[b, :] = f_fwd .+ f_rev

        for k in 1:nl
            if f_fwd[k] > 0.5
                flow_dir[k] = 1.0
            elseif f_rev[k] > 0.5
                flow_dir[k] = -1.0
            end
        end
    end

    # Unique downstream (child) internal bus v_k for each branch k
    child_bus = zeros(Int, nl)
    for k in 1:nl
        if flow_dir[k] > 0.0
            child_bus[k] = t_bus[k]
        elseif flow_dir[k] < 0.0
            child_bus[k] = f_bus[k]
        else
            error("Branch $k was not traversed by any supply path; network may not be connected.")
        end
    end

    # Load-bus path matrix P (nd x nl)
    P_load = P_all[load_bus, :]

    # -------------------------------------------------------------------------
    # Exact Branch-to-Feeder Membership Matrix F (nf x nl)
    # Branch k belongs to feeder f iff its downstream bus v_k is served through
    # feeder-head branch e_f: F[f, k] = P_all[v_k, e_f] in {0, 1}.
    # This eliminates both bus-vs-demand indexing bugs and branch double-counting.
    # -------------------------------------------------------------------------
    F_feeder = zeros(nf, nl)
    for f in 1:nf
        e_f = index_ss[f]
        if haskey(bus_to_demand, index_child[f])
            d_child = bus_to_demand[index_child[f]]
            if P_load[d_child, e_f] < 0.5
                error("Feeder-head consistency check failed for feeder $f.")
            end
        end
        for k in 1:nl
            F_feeder[f, k] = P_all[child_bus[k], e_f]
        end
    end

    # Each branch in a radial forest must belong to exactly one feeder
    if maximum(abs.(vec(sum(F_feeder, dims=1)) .- 1.0)) > 1e-9
        error("Branch-to-feeder partition check failed: network is not a valid radial forest.")
    end

    # -------------------------------------------------------------------------
    # Type I Interruptions: Repair-and-Switching (upstream faults on path_s)
    # Muñoz-Delgado et al. (IEEE TSG 2018), Section II-C
    # -------------------------------------------------------------------------
    Ns_RP = P_load * lambda_ij
    Ds_RP = P_load * (lambda_ij .* tau_RP_ij)

    # -------------------------------------------------------------------------
    # Feeder Total Fault Rates & Switching-Weighted Durations
    # N_f^T = sum_{k in E_f} lambda_k,  D_f^T = sum_{k in E_f} lambda_k * tau_SW_k
    # -------------------------------------------------------------------------
    Nf_T = F_feeder * lambda_ij
    Df_T = F_feeder * (lambda_ij .* tau_SW_ij)

    # -------------------------------------------------------------------------
    # Type II Interruptions: Upstream CB Trip & Sectionalizing Switching-Only
    # D_s^WW = P_{s:} * (lambda .* tau_SW) subtracts upstream path switching terms
    # -------------------------------------------------------------------------
    Ds_WW = P_load * (lambda_ij .* tau_SW_ij)
    Ns_SW = zeros(nd)
    Ds_SW = zeros(nd)
    feeder_of_load = zeros(Int, nd)

    for d in 1:nd
        f_matches = findall(P_load[d, index_ss] .> 0.5)
        if length(f_matches) != 1
            error("Load bus $(i2e[load_bus[d]]) matched $(length(f_matches)) feeders (expected 1).")
        end
        f_idx = f_matches[1]
        feeder_of_load[d] = f_idx
        Ns_SW[d] = Nf_T[f_idx] - Ns_RP[d]
        Ds_SW[d] = Df_T[f_idx] - Ds_WW[d]
    end

    # Total nodal Customer Interruption Frequency (CIF) and Duration (CID)
    CIFs = Ns_RP .+ Ns_SW
    CIDs = Ds_RP .+ Ds_SW

    # System-level reliability indices (IEEE Std 1366-2012, Sec. 3)
    consumer = bus[load_bus, NC]
    total_consumers = sum(consumer)
    SAIFI_contrib = (consumer .* CIFs) ./ total_consumers
    SAIDI_contrib = (consumer .* CIDs) ./ total_consumers
    SAIFI_sys = sum(SAIFI_contrib)
    SAIDI_sys = sum(SAIDI_contrib)
    CAIDI_sys = SAIDI_sys / SAIFI_sys

    # Exact ASAI: 1 - SAIDI_sys / 8760 (NOT mean(1 - SAIDI_contrib / 8760)!)
    ASAI_nodal = 1.0 .- CIDs ./ 8760.0
    ASAI_sys = 1.0 - SAIDI_sys / 8760.0

    # Expected Energy Not Supplied (EENS) with 3-block piecewise-constant load curve
    # (Billinton & Allan, 1996; Muñoz-Delgado et al., 2018)
    mu_b = [0.70, 0.83, 1.00]          # Load factors (p.u.)
    Delta_b = [2000.0, 5760.0, 1000.0] # Block durations summing to 8760 hr/yr
    load_factor = dot(mu_b, Delta_b) / 8760.0
    EENS = sum(CIDs .* bus[load_bus, PD]) * load_factor / 1000.0  # MWh/year

    computation_time = time() - time_start

    if verbose
        println("\n" * "-"^74)
        @printf("Max TU integrality error: %.3e\n", max_integrality_err)
        @printf("System SAIFI: %.4f interruptions/customer/year\n", SAIFI_sys)
        @printf("System SAIDI: %.4f hours/customer/year\n", SAIDI_sys)
        @printf("System CAIDI: %.4f hours/interruption\n", CAIDI_sys)
        @printf("System ASAI:  %.6f\n", ASAI_sys)
        @printf("System EENS:  %.4f MWh/year  (mean load factor = %.6f)\n", EENS, load_factor)
        @printf("Computation time: %.4f seconds\n", computation_time)
        println("-"^74)
    end

    indices = ReliabilityIndices(
        i2e[load_bus],
        load_bus,
        feeder_of_load,
        Ns_RP, Ds_RP, Ns_SW, Ds_SW,
        CIFs, CIDs,
        SAIFI_contrib, SAIDI_contrib, ASAI_nodal,
        SAIFI_sys, SAIDI_sys, CAIDI_sys, ASAI_sys, EENS, load_factor,
        P_all, P_load, F_feeder, child_bus, max_integrality_err
    )

    return indices, computation_time
end

# =============================================================================
# INDEPENDENT ANALYTICAL FMEA CROSS-CHECK (BILLINTON & ALLAN, 1996, CH. 7)
# =============================================================================

"""
    analytical_fmea_crosscheck(mpc::DistributionSystem; z_switches=nothing)

Independent graph-traversal analytical Failure Modes and Effects Analysis (FMEA)
for a radial distribution system with sectionalizing switch vector `z_switches`
(`z_k = 1` if a sectionalizing switch is installed at the upstream end of branch `k`,
default `ones(nl)` for full switching).

Used to verify exact numerical equivalence (`< 1e-12`) against both the LP
reliability model and the switch-placement MILP.
"""
function analytical_fmea_crosscheck(
    mpc::DistributionSystem;
    z_switches::Union{Nothing, AbstractVector{<:Real}} = nothing
)
    bus = mpc.bus
    branch = mpc.branch
    gen = mpc.gen
    lambda = mpc.lambda

    nb = size(bus, 1)
    nl = size(branch, 1)
    z = isnothing(z_switches) ? ones(nl) : Float64.(z_switches)

    i2e = Int.(bus[:, BUS_I])
    e2i = Dict{Int, Int}(ext => idx for (idx, ext) in enumerate(i2e))
    gen_set = Set(e2i[Int(b)] for b in gen[:, GEN_BUS_E])
    load_bus = findall(bus[:, PD] .> 0.0)
    nd = length(load_bus)

    # Undirected adjacency list for BFS tree traversal from substation(s)
    adj = [Tuple{Int, Int}[] for _ in 1:nb]
    for k in 1:nl
        u = e2i[Int(branch[k, F_BUS_E])]
        v = e2i[Int(branch[k, T_BUS_E])]
        push!(adj[u], (v, k))
        push!(adj[v], (u, k))
    end

    parent_node = zeros(Int, nb)
    parent_edge = zeros(Int, nb)
    feeder_of_node = zeros(Int, nb)
    queue = Int[]
    f_id = 0

    for g in sort(collect(gen_set))
        for (nbr, k) in adj[g]
            f_id += 1
            parent_node[nbr] = g
            parent_edge[nbr] = k
            feeder_of_node[nbr] = f_id
            push!(queue, nbr)
        end
    end

    head = 1
    while head <= length(queue)
        u = queue[head]
        head += 1
        for (v, k) in adj[u]
            if (v in gen_set) || v == parent_node[u]
                continue
            end
            parent_node[v] = u
            parent_edge[v] = k
            feeder_of_node[v] = feeder_of_node[u]
            push!(queue, v)
        end
    end

    # Helper: edge set along path from substation to node
    function path_edges(node::Int)
        edges = Set{Int}()
        cur = node
        while !(cur in gen_set)
            push!(edges, parent_edge[cur])
            cur = parent_node[cur]
        end
        return edges
    end

    child_of_edge = zeros(Int, nl)
    for v in 1:nb
        if !(v in gen_set)
            child_of_edge[parent_edge[v]] = v
        end
    end

    lam_ij = branch[:, LENGTH] .* lambda
    tau_rp = branch[:, TAU_RP]
    tau_sw = branch[:, TAU_SW]

    CIF = zeros(nd)
    CID = zeros(nd)

    # FMEA contingency enumeration over all N-1 single-branch faults k = 1..nl
    # (Billinton & Allan, 1996, Sec. 7.2-7.4)
    for (d, s) in enumerate(load_bus)
        p_s = path_edges(s)
        f_s = feeder_of_node[s]
        for k in 1:nl
            v_k = child_of_edge[k]
            if feeder_of_node[v_k] != f_s
                continue  # Fault on independent feeder: unaffected
            end
            CIF[d] += lam_ij[k]
            if k in p_s
                # Upstream fault on supply path: full repair duration tau_RP
                CID[d] += lam_ij[k] * tau_rp[k]
            else
                # Downstream or lateral fault: isolable iff any switch lies on Q(s,k) = P(v_k) \ P(s)
                q_sk = setdiff(path_edges(v_k), p_s)
                isolated = any(z[m] > 0.5 for m in q_sk)
                CID[d] += lam_ij[k] * (isolated ? tau_sw[k] : tau_rp[k])
            end
        end
    end

    nc = bus[load_bus, NC]
    pd = bus[load_bus, PD]
    SAIFI = dot(nc, CIF) / sum(nc)
    SAIDI = dot(nc, CID) / sum(nc)
    CAIDI = SAIDI / SAIFI
    ASAI = 1.0 - SAIDI / 8760.0
    load_factor = dot([0.70, 0.83, 1.00], [2000.0, 5760.0, 1000.0]) / 8760.0
    EENS = dot(pd, CID) * load_factor / 1000.0

    return (CIF=CIF, CID=CID, SAIFI=SAIFI, SAIDI=SAIDI, CAIDI=CAIDI, ASAI=ASAI, EENS=EENS)
end

"""
    verify_lp_against_fmea(mpc::DistributionSystem, indices::ReliabilityIndices; tol=1e-12)

Assert exact numerical equivalence between LP reliability indices and analytical FMEA.
Throws an error if any discrepancy exceeds `tol`.
"""
function verify_lp_against_fmea(
    mpc::DistributionSystem,
    indices::ReliabilityIndices;
    tol::Float64 = 1e-12
)
    fmea = analytical_fmea_crosscheck(mpc)
    err_cif = maximum(abs.(indices.CIFs .- fmea.CIF))
    err_cid = maximum(abs.(indices.CIDs .- fmea.CID))
    err_saifi = abs(indices.SAIFI - fmea.SAIFI)
    err_saidi = abs(indices.SAIDI - fmea.SAIDI)
    err_asai = abs(indices.ASAI - fmea.ASAI)
    err_eens = abs(indices.EENS - fmea.EENS)

    @printf("FMEA Cross-Check [%s]:\n", mpc.name)
    @printf("  max |CIF_LP - CIF_FMEA| = %.3e\n", err_cif)
    @printf("  max |CID_LP - CID_FMEA| = %.3e\n", err_cid)
    @printf("  |SAIFI diff| = %.3e, |SAIDI diff| = %.3e, |ASAI diff| = %.3e, |EENS diff| = %.3e\n",
            err_saifi, err_saidi, err_asai, err_eens)

    max_err = max(err_cif, err_cid, err_saifi, err_saidi, err_asai, err_eens)
    if max_err > tol
        error("LP vs FMEA verification FAILED on $(mpc.name): max_err = $max_err > $tol")
    end
    println("  STATUS: PASSED (exact equivalence within tol = $tol)")
    return max_err
end

# =============================================================================
# VISUALIZATION FUNCTIONS
# =============================================================================

"""
    plot_reliability_indices(indices::ReliabilityIndices, output_dir::String="figures")

Generate publication-quality stacked Type I / Type II reliability plots.
"""
function plot_reliability_indices(indices::ReliabilityIndices, output_dir::String="figures")
    mkpath(output_dir)
    buses = indices.load_buses

    # Plot 1: Stacked Nodal CIF (Type I Repair vs Type II Switching)
    p1 = bar(buses, indices.CIFs, label="Type II (Switching-Only)",
             xlabel="Load Bus", ylabel="CIF (interruptions/year)",
             title="Nodal Customer Interruption Frequency (Type I + Type II)",
             color=:steelblue, linecolor=:white, legend=:bottomright)
    bar!(p1, buses, indices.Ns_RP, label="Type I (Repair-and-Switching)",
         color=:crimson, linecolor=:white)
    savefig(p1, joinpath(output_dir, "fig_lp_cif.png"))

    # Plot 2: Stacked Nodal CID (Type I Repair vs Type II Switching)
    p2 = bar(buses, indices.CIDs, label="Type II Duration (D_SW)",
             xlabel="Load Bus", ylabel="CID (hours/year)",
             title="Nodal Customer Interruption Duration (D_RP + D_SW)",
             color=:cornflowerblue, linecolor=:white, legend=:topleft)
    bar!(p2, buses, indices.Ds_RP, label="Type I Duration (D_RP)",
         color=:coral, linecolor=:white)
    savefig(p2, joinpath(output_dir, "fig_lp_cid.png"))

    # Plot 3: Customer-weighted SAIFI contributions
    p3 = bar(buses, indices.SAIFI_contrib, xlabel="Load Bus",
             ylabel="SAIFI Contribution (int/cust/yr)",
             title=@sprintf("Nodal SAIFI Contributions (System SAIFI = %.4f)", indices.SAIFI),
             color=:mediumseagreen, legend=false)
    savefig(p3, joinpath(output_dir, "fig_lp_saifi.png"))

    # Plot 4: Customer-weighted SAIDI contributions
    p4 = bar(buses, indices.SAIDI_contrib, xlabel="Load Bus",
             ylabel="SAIDI Contribution (hr/cust/yr)",
             title=@sprintf("Nodal SAIDI Contributions (System SAIDI = %.4f)", indices.SAIDI),
             color=:orchid, legend=false)
    savefig(p4, joinpath(output_dir, "fig_lp_saidi.png"))

    println("Generated 4 reliability index plots in $output_dir/")
end

# =============================================================================
# MAIN EXECUTION
# =============================================================================

function run_lp_assessment()
    println("\n" * "="^80)
    println(" LINEAR PROGRAMMING APPROACH FOR DISTRIBUTION RELIABILITY ASSESSMENT")
    println("="^80)

    # Benchmark 1: 6-Bus, 2-Feeder Hand-Calculation Verification Network
    mpc6 = create_test_case_2feeder_6bus()
    idx6, _ = reliability_assessment_linear_programming(mpc6)
    println("\n6-Bus 2-Feeder Nodal Breakdown:")
    println("Bus | Feeder | N_RP  | N_SW  | CIF   | D_RP  | D_SW  | CID")
    for d in eachindex(idx6.load_buses)
        @printf(" %2d |   F%d   | %5.2f | %5.2f | %5.2f | %5.2f | %5.2f | %5.2f\n",
                idx6.load_buses[d], idx6.feeder_of_load[d],
                idx6.Ns_RP[d], idx6.Ns_SW[d], idx6.CIFs[d],
                idx6.Ds_RP[d], idx6.Ds_SW[d], idx6.CIDs[d])
    end
    verify_lp_against_fmea(mpc6, idx6)

    # Benchmark 2: IEEE 33-Bus Radial Distribution System
    mpc33 = create_test_case_33()
    idx33, _ = reliability_assessment_linear_programming(mpc33)
    verify_lp_against_fmea(mpc33, idx33)

    # Generate plots for IEEE 33-bus system
    plot_reliability_indices(idx33, "figures")

    println("\n" * "="^80)
    println(" ALL BENCHMARKS AND ANALYTICAL FMEA CROSS-CHECKS PASSED")
    println("="^80)

    return idx6, idx33
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_lp_assessment()
end
