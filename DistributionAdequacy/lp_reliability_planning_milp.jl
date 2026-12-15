# =============================================================================
# Endogenous Reliability-Constrained Distribution Planning MILP:
# Optimal Sectionalizing Switch Placement on the IEEE 33-Bus Radial Network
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
#     2nd ed., Plenum Press, 1996, Chapter 7 (FMEA & sectionalizing isolation).
#   - H. P. Williams, "Model Building in Mathematical Programming," 5th ed.,
#     Wiley, 2013, Chapter 9 (Exact logical-OR linearization without Big-M).
#   - IEEE Std 1366-2012 (SAIFI, SAIDI, CAIDI, ASAI definitions).
#
# Mathematical Formulation (Big-M-Free Exact Switch-Placement MILP):
#   Decision variables:
#     z[k] in {0, 1}      : 1 iff a sectionalizing switch is placed at the
#                           upstream end of branch k (k = 1..nl)
#     w[s, k] in [0, 1]   : 1 iff a fault on non-upstream branch k can be
#                           isolated from load bus s via at least one switch
#                           along the cut-path Q(s, k) = P(v_k) \ P(s)
#   Exact logical-OR linearization (Williams, 2013, Ch. 9):
#     w[s, k] <= sum_{m in Q(s, k)} z[m]
#     w[s, k] >= z[m]   for all m in Q(s, k)
#   Exact linear nodal duration:
#     CID_s(z) = sum_{k in E_{f(s)}} lambda_k * tau_RP_k
#                - sum_{k in E_{f(s)} \ P(s)} lambda_k * (tau_RP_k - tau_SW_k) * w[s, k]
#   System indices:
#     SAIDI(z) = sum_s n_s * CID_s(z) / sum_s n_s
#     EENS(z)  = (load_factor / 1000) * sum_s P_s * CID_s(z)
#
# Planning Modes Implemented:
#   - Mode A (:SAIDI or :EENS): minimize SAIDI(z) or EENS(z) s.t. sum(z) <= K_max
#     (traces the exact Pareto frontier over K = 0, 1, ..., 6 and K = 32)
#   - Mode B (:MIN_SWITCHES): minimize sum(z) s.t. SAIDI(z) <= saidi_limit
#     (regulatory compliance minimum-investment plan)
#   - Mode C (:ECONOMIC): minimize c_sw * sum(z) + VoLL * EENS(z)
#     (economic co-optimization of switch CAPEX and Value of Lost Load)
# =============================================================================

using JuMP
using HiGHS
using SparseArrays
using LinearAlgebra
using Printf
using Plots
using Statistics

include(joinpath(@__DIR__, "reliability_assessment_linear_programming.jl"))

# =============================================================================
# RESULT STRUCTURE
# =============================================================================

"""
    SwitchPlacementResult

Container for a globally optimal sectionalizing switch placement solution
verified against independent analytical FMEA.
"""
struct SwitchPlacementResult
    K::Int
    z_opt::Vector{Int}
    placed_branches::Vector{Tuple{Int, Int, Int}}  # (branch_idx, from_bus, to_bus)
    CIDs::Vector{Float64}
    SAIFI::Float64
    SAIDI::Float64
    CAIDI::Float64
    ASAI::Float64
    EENS::Float64
    fmea_max_cid_err::Float64
    solve_time::Float64
end

# =============================================================================
# OPTIMAL SECTIONALIZING SWITCH PLACEMENT MILP
# =============================================================================

"""
    solve_switch_placement_milp(
        mpc::DistributionSystem;
        K_max::Union{Nothing, Int} = nothing,
        objective::Symbol = :SAIDI,
        saidi_limit::Union{Nothing, Float64} = nothing,
        c_sw::Float64 = 1500.0,
        voll::Float64 = 5000.0,
        fmea_tol::Float64 = 1e-12
    )

Formulate and solve the exact Big-M-free Optimal Sectionalizing Switch Placement
MILP on radial distribution system `mpc` using HiGHS (0.0% MIP optimality gap),
and cross-check every solution against `analytical_fmea_crosscheck`.
"""
function solve_switch_placement_milp(
    mpc::DistributionSystem;
    K_max::Union{Nothing, Int} = nothing,
    objective::Symbol = :SAIDI,
    saidi_limit::Union{Nothing, Float64} = nothing,
    c_sw::Float64 = 1500.0,
    voll::Float64 = 5000.0,
    fmea_tol::Float64 = 1e-12
)
    t_start = time()

    # Step 1: Extract exact binary supply paths P_all, P_load, feeder matrix F,
    # and downstream child buses v_k via the TU network-flow LP
    base, _ = reliability_assessment_linear_programming(mpc; verbose=false)

    bus = mpc.bus
    branch = mpc.branch
    nl = size(branch, 1)
    load_internal = base.load_internal
    nd = length(load_internal)

    lam_ij = branch[:, LENGTH] .* mpc.lambda
    tau_rp = branch[:, TAU_RP]
    tau_sw = branch[:, TAU_SW]
    nc = bus[load_internal, NC]
    pd = bus[load_internal, PD]
    total_nc = sum(nc)
    lf = base.load_factor

    # Step 2: Enumerate all isolable (load d, non-upstream branch k) pairs on the same feeder
    # Cut-path Q(d, k) = P(v_k) \ P(d) = {m : P_all[v_k, m] == 1 and P_load[d, m] == 0}
    pairs = Tuple{Int, Int}[]
    q_sets = Vector{Int}[]
    for d in 1:nd
        f_d = base.feeder_of_load[d]
        for k in 1:nl
            if base.F_feeder[f_d, k] > 0.5 && base.P_load[d, k] < 0.5
                v_k = base.child_bus[k]
                q_dk = [m for m in 1:nl if base.P_all[v_k, m] > 0.5 && base.P_load[d, m] < 0.5]
                push!(pairs, (d, k))
                push!(q_sets, q_dk)
            end
        end
    end
    n_pairs = length(pairs)

    # Step 3: No-switch baseline (K = 0: every fault on feeder f causes repair duration tau_RP)
    cid0 = zeros(nd)
    for d in 1:nd
        f_d = base.feeder_of_load[d]
        cid0[d] = dot(base.F_feeder[f_d, :], lam_ij .* tau_rp)
    end
    saidi0 = dot(nc, cid0) / total_nc
    eens0 = dot(pd, cid0) * lf / 1000.0

    # Linear reliability savings coefficients per isolable pair (d, k)
    saidi_saving = zeros(n_pairs)
    eens_saving = zeros(n_pairs)
    for (idx, (d, k)) in enumerate(pairs)
        delta_cid = lam_ij[k] * (tau_rp[k] - tau_sw[k])
        saidi_saving[idx] = (nc[d] / total_nc) * delta_cid
        eens_saving[idx] = (pd[d] * lf / 1000.0) * delta_cid
    end

    # Step 4: Build JuMP MILP with HiGHS (exact 0% relative optimality gap)
    model = Model(HiGHS.Optimizer)
    set_silent(model)
    set_optimizer_attribute(model, "mip_rel_gap", 0.0)

    # Binary switch installation decisions z[k] and continuous auto-binary w[idx]
    @variable(model, z[1:nl], Bin)
    @variable(model, 0.0 <= w[1:n_pairs] <= 1.0)

    # Exact logical-OR linearization: w_{d,k} = OR_{m in Q(d,k)} z_m
    # (Williams, 2013, Ch. 9; guarantees physical exactness for any objective!)
    for idx in 1:n_pairs
        q_dk = q_sets[idx]
        @constraint(model, w[idx] <= sum(z[m] for m in q_dk))
        for m in q_dk
            @constraint(model, w[idx] >= z[m])
        end
    end

    # Optional switch budget constraint (Mode A)
    if !isnothing(K_max)
        @constraint(model, sum(z) <= K_max)
    end

    # Optional regulatory SAIDI cap (Mode B: Muñoz-Delgado et al., IEEE TSG 2018)
    @expression(model, saidi_expr, saidi0 - dot(saidi_saving, w))
    @expression(model, eens_expr, eens0 - dot(eens_saving, w))

    if !isnothing(saidi_limit)
        @constraint(model, saidi_expr <= saidi_limit)
    end

    # Objective selection
    if objective == :SAIDI
        @objective(model, Min, saidi_expr)
    elseif objective == :EENS
        @objective(model, Min, eens_expr)
    elseif objective == :MIN_SWITCHES
        @objective(model, Min, sum(z))
    elseif objective == :ECONOMIC
        @objective(model, Min, c_sw * sum(z) + voll * eens_expr)
    else
        error("Unsupported objective :$objective. Expected :SAIDI, :EENS, :MIN_SWITCHES, or :ECONOMIC.")
    end

    optimize!(model)

    status = termination_status(model)
    if status != MOI.OPTIMAL
        error("Switch-placement MILP did not reach optimality: status = $status.")
    end

    z_opt = round.(Int, value.(z))
    w_opt = value.(w)

    # Reconstruct nodal CID from MILP solution
    cid_milp = copy(cid0)
    for (idx, (d, k)) in enumerate(pairs)
        cid_milp[d] -= lam_ij[k] * (tau_rp[k] - tau_sw[k]) * w_opt[idx]
    end

    saidi_milp = dot(nc, cid_milp) / total_nc
    eens_milp = dot(pd, cid_milp) * lf / 1000.0
    asai_milp = 1.0 - saidi_milp / 8760.0

    # Step 5: Independent analytical FMEA verification (mandatory < 1e-12 check)
    fmea = analytical_fmea_crosscheck(mpc; z_switches=z_opt)
    err_cid = maximum(abs.(cid_milp .- fmea.CID))
    err_saidi = abs(saidi_milp - fmea.SAIDI)
    err_eens = abs(eens_milp - fmea.EENS)

    if max(err_cid, err_saidi, err_eens) > fmea_tol
        error("MILP vs FMEA verification FAILED: err_cid=$err_cid, err_saidi=$err_saidi, err_eens=$err_eens")
    end

    placed = [(k, Int(branch[k, F_BUS_E]), Int(branch[k, T_BUS_E])) for k in 1:nl if z_opt[k] == 1]
    solve_time = time() - t_start

    return SwitchPlacementResult(
        sum(z_opt),
        z_opt,
        placed,
        cid_milp,
        fmea.SAIFI,
        saidi_milp,
        saidi_milp / fmea.SAIFI,
        asai_milp,
        eens_milp,
        err_cid,
        solve_time
    )
end

# =============================================================================
# PARETO FRONTIER & PLOTTING
# =============================================================================

"""
    compute_switch_pareto_frontier(mpc::DistributionSystem; K_values=[0,1,2,3,4,5,6,32])

Solve Mode A across a sweep of switch budgets `K_values` and print a verified
Pareto frontier table matching the course lecture slides.
"""
function compute_switch_pareto_frontier(
    mpc::DistributionSystem;
    K_values::Vector{Int} = [0, 1, 2, 3, 4, 5, 6, 32]
)
    println("\n" * "="^88)
    println("OPTIMAL SECTIONALIZING SWITCH PLACEMENT MILP — PARETO FRONTIER ($(mpc.name))")
    println("="^88)

    results = SwitchPlacementResult[]
    for K in K_values
        push!(results, solve_switch_placement_milp(mpc; K_max=K, objective=:SAIDI))
    end

    r0 = results[1]
    r_full = results[end]
    max_red_saidi = r0.SAIDI - r_full.SAIDI
    max_red_eens = r0.EENS - r_full.EENS

    @printf("Baseline (K=0):  SAIDI = %.4f hr/yr, EENS = %.4f MWh/yr\n", r0.SAIDI, r0.EENS)
    @printf("Full (K=%d):     SAIDI = %.4f hr/yr, EENS = %.4f MWh/yr\n", r_full.K, r_full.SAIDI, r_full.EENS)
    @printf("Max reduction:   dSAIDI = %.4f hr/yr, dEENS = %.4f MWh/yr\n\n", max_red_saidi, max_red_eens)

    println(" K |  SAIDI  | %MaxRed |   EENS  | %EENSRed |   ASAI   | FMEA Err | Optimal Switches (u->v)")
    println("-"^88)
    for r in results
        pct_s = max_red_saidi > 0 ? 100.0 * (r0.SAIDI - r.SAIDI) / max_red_saidi : 0.0
        pct_e = max_red_eens > 0 ? 100.0 * (r0.EENS - r.EENS) / max_red_eens : 0.0
        sw_str = r.K <= 8 ? join(["($u->$v)" for (_, u, v) in r.placed_branches], ", ") : "All $(r.K) branches"
        @printf("%2d | %7.4f | %6.2f%% | %7.4f |  %6.2f%% | %.6f | %8.1e | %s\n",
                r.K, r.SAIDI, pct_s, r.EENS, pct_e, r.ASAI, r.fmea_max_cid_err, sw_str)
    end
    println("="^88)
    return results
end

"""
    plot_pareto_frontier(mpc, results, output_dir="figures")

Save publication-quality Pareto frontier (SAIDI & EENS vs K) and nodal CID
comparison (K=0 vs K=6 vs K=32) plots.
"""
function plot_pareto_frontier(
    mpc::DistributionSystem,
    results::Vector{SwitchPlacementResult},
    output_dir::String = "figures"
)
    mkpath(output_dir)

    pareto_pts = [r for r in results if r.K <= 6]
    r_full = results[end]
    Ks = [r.K for r in pareto_pts]
    saidis = [r.SAIDI for r in pareto_pts]
    eenss = [r.EENS for r in pareto_pts]

    p_saidi = plot(Ks, saidis, marker=:circle, linewidth=2.5, color=:navy,
                   label="Optimal MILP (K switches)",
                   xlabel="Number of Sectionalizing Switches K",
                   ylabel="SAIDI (hr/cust/yr)",
                   title="SAIDI Pareto Frontier (IEEE 33-Bus)",
                   xticks=Ks, ylims=(4.5, 11.4))
    hline!(p_saidi, [r_full.SAIDI], linestyle=:dash, linewidth=2, color=:crimson,
           label=@sprintf("Full Automation (K=%d: %.2f)", r_full.K, r_full.SAIDI))

    p_eens = plot(Ks, eenss, marker=:square, linewidth=2.5, color=:forestgreen,
                  label="Optimal MILP (K switches)",
                  xlabel="Number of Sectionalizing Switches K",
                  ylabel="EENS (MWh/yr)",
                  title="EENS Pareto Frontier (IEEE 33-Bus)",
                  xticks=Ks, ylims=(14.0, 35.0))
    hline!(p_eens, [r_full.EENS], linestyle=:dash, linewidth=2, color=:crimson,
           label=@sprintf("Full Automation (K=%d: %.2f)", r_full.K, r_full.EENS))

    p_combo = plot(p_saidi, p_eens, layout=(1, 2), size=(1000, 420))
    savefig(p_combo, joinpath(output_dir, "fig_milp_pareto_saidi_eens.png"))

    # Nodal CID comparison: K=0 vs K=6 vs K=32
    load_buses = Int.(mpc.bus[findall(mpc.bus[:, PD] .> 0.0), BUS_I])
    r0 = results[1]
    r6 = first(r for r in results if r.K == 6)
    p_cid = plot(load_buses, r0.CIDs, marker=:circle, linewidth=2, color=:gray,
                 label="No Switches (K=0, SAIDI=10.80)",
                 xlabel="Load Bus", ylabel="Nodal CID (hr/yr)",
                 title="Nodal CID Reduction via Optimal Switch Placement (IEEE 33-Bus)")
    plot!(p_cid, load_buses, r6.CIDs, marker=:diamond, linewidth=2.2, color=:navy,
          label=@sprintf("Optimal K=6 (SAIDI=%.2f)", r6.SAIDI))
    plot!(p_cid, load_buses, r_full.CIDs, linestyle=:dash, linewidth=2, color=:crimson,
          label=@sprintf("Full K=%d (SAIDI=%.2f)", r_full.K, r_full.SAIDI))
    savefig(p_cid, joinpath(output_dir, "fig_milp_nodal_cid_comparison.png"))

    println("Generated MILP Pareto & nodal CID plots in $output_dir/")
end

# =============================================================================
# MAIN EXECUTION
# =============================================================================

function run_switch_planning_milp()
    mpc33 = create_test_case_33()

    # Mode A: Budget-Constrained Pareto Frontier (K = 0..6 and K = 32)
    results = compute_switch_pareto_frontier(mpc33; K_values=[0, 1, 2, 3, 4, 5, 6, 32])

    # Mode B: Regulatory Compliance Minimum-Switch Planning (SAIDI <= SAIDI_max)
    println("\nMODE B: RELIABILITY-CONSTRAINED MINIMUM-SWITCH COMPLIANCE PLANS")
    println("-"^88)
    for target in [8.0, 7.0, 6.5, 6.0, 5.5]
        r = solve_switch_placement_milp(mpc33; objective=:MIN_SWITCHES, saidi_limit=target)
        sw_str = join(["($u->$v)" for (_, u, v) in r.placed_branches], ", ")
        @printf("Target SAIDI <= %.1f hr/yr => Min K* = %2d | Achieved = %.4f hr/yr | FMEA Err = %.1e | %s\n",
                target, r.K, r.SAIDI, r.fmea_max_cid_err, sw_str)
    end
    println("-"^88)

    # Save publication plots
    plot_pareto_frontier(mpc33, results, "figures")
    return results
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_switch_planning_milp()
end
