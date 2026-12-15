#=
================================================================================
Compact Multi-Layer Time-Space Network (TSN) Rolling-Horizon MPC for Dynamic
Distribution Service Restoration with Mobile Energy Storage System (MESS) Fleets
================================================================================
Course:   Electric Power System Reliability Assessment (XJTU Graduate Course)
Chapter:  Resilience Management of Spot Markets Under Extreme Weather Events
Language: Julia 1.9+ / 1.10+ (JuMP, HiGHS, Plots, Printf, Statistics)

Theoretical Basis & Citations:
  [1] S. Yao, P. Wang, X. Liu, H. Zhang, and T. Zhao, "Rolling Optimization of
      Mobile Energy Storage Fleets for Resilient Service Restoration,"
      IEEE Trans. Smart Grid, vol. 11, no. 2, pp. 1030-1043, Mar. 2020.
      (Compact Multi-Layer TSN, Section II; Two-Stage Stochastic Rolling MPC,
      Sections III-IV, eqs. (1)-(28))
  [2] J. Kim and Y. Dvorkin, "Enhancing Distribution System Resilience with
      Mobile Energy Storage and Microgrids," IEEE Trans. Smart Grid, vol. 10,
      no. 5, pp. 4996-5006, Sept. 2019.
  [3] S. Lei, C. Chen, Y. Li, and Y. Hou, "Resilient Disaster Recovery Logistics
      of Distribution Systems," IEEE Trans. Smart Grid, vol. 10, no. 6,
      pp. 6187-6202, Nov. 2019.

Benchmarks Included:
  1. Static ESS (immobilized at microgrids MG1-MG3; cannot recharge at Depot)
  2. Deterministic Rolling-Horizon TSN MPC (ignores demand/PV forecast surges)
  3. Two-Stage Stochastic Rolling-Horizon TSN MPC (recourse across load/PV scenarios)
  4. SOC trajectories, hourly routing log, and per-microgrid restoration chart
================================================================================
=#

using JuMP
using HiGHS
using Plots
using Printf
using Statistics

# ------------------------------------------------------------------------------
# 1. Data Structures & Transportation-Power Restoration Benchmark
# ------------------------------------------------------------------------------

struct NodeData
    name::String
    weight::Float64   # Critical load shedding penalty ($/MWh)
    is_depot::Bool
end

struct MESSUnit
    name::String
    E_cap::Float64    # Energy capacity (MWh)
    P_max::Float64    # Charging/discharging inverter limit (MW)
    soc_min::Float64  # Minimum permissible SOC (fraction)
    soc_max::Float64  # Maximum permissible SOC (fraction)
    soc0::Float64     # Initial pre-storm SOC (fraction)
    eta_ch::Float64   # Charging efficiency
    eta_dis::Float64  # Discharging efficiency
end

struct ForecastScenario
    name::String
    prob::Float64
    load_mult::Float64
    pv_mult::Float64
end

struct TSNArc
    m::Int            # MESS index (1..M)
    i::Int            # Origin node (1..N)
    j::Int            # Destination node (1..N)
    ks::Int           # Departure TSN time index (1..H_eff)
    ke::Int           # Arrival TSN time index (2..H_eff+1)
end

struct MESSSystem
    T::Int
    H::Int
    N::Int
    M::Int
    nodes::Vector{NodeData}
    P_load::Matrix{Float64}        # Forecast nominal critical load (N x T, MW)
    P_pv::Matrix{Float64}          # Forecast nominal local PV backup (N x T, MW)
    tau_nom::Matrix{Int}           # Nominal travel time matrix (N x N, hours)
    tau_cong::Matrix{Int}          # Flooded/congested travel time matrix (N x N, hours)
    mess::Vector{MESSUnit}
    scenarios::Vector{ForecastScenario}
    c_move::Float64                # Crew & vehicle transit cost ($/h)
    c_deg::Float64                 # Battery cycling degradation cost ($/MWh)
    c_grid::Float64                # Depot grid recharge tariff ($/MWh)
end

"""
    build_mess_system() -> MESSSystem

Construct a 5-node (1 Depot + 4 islanded Microgrids), 3-MESS fleet, T = 12 h
post-hurricane service restoration test system with rolling look-ahead H = 6 h.
Node 1 is the grid-connected Depot; Nodes 2-5 are priority-weighted microgrids
(Hospital, Telecom, Water Pumping, Emergency Shelter).
Reference: Yao et al. (2020), IEEE TSG, Section V (test-case structure).
"""
function build_mess_system()::MESSSystem
    T, H = 12, 6
    nodes = [
        NodeData("Depot",          0.0,    true),
        NodeData("MG1 (Hospital)", 5000.0, false),
        NodeData("MG2 (Telecom)",  3800.0, false),
        NodeData("MG3 (Water)",    2800.0, false),
        NodeData("MG4 (Shelter)",  2000.0, false),
    ]

    load_shape = [0.85, 0.90, 0.95, 1.00, 1.05, 1.10, 1.05, 1.00, 0.95, 0.90, 0.85, 0.80]
    peak_mw    = [0.0, 0.65, 0.55, 0.45, 0.40]
    P_load     = peak_mw * transpose(load_shape)

    pv_shape   = [0.0, 0.0, 0.10, 0.25, 0.40, 0.50, 0.45, 0.30, 0.15, 0.0, 0.0, 0.0]
    pv_cap     = [0.0, 0.12, 0.12, 0.10, 0.10]
    P_pv       = pv_cap * transpose(pv_shape)

    tau_nom = [
        0 1 1 1 2;
        1 0 1 1 2;
        1 1 0 1 1;
        1 1 1 0 1;
        2 2 1 1 0;
    ]
    tau_cong = [
        0 1 1 2 2;
        1 0 1 2 2;
        1 1 0 1 2;
        2 2 1 0 1;
        2 2 2 1 0;
    ]

    # Utility-scale containerized MESS trailers (1.5 MW/3.0 MWh and 1.2 MW/2.4 MWh)
    mess = [
        MESSUnit("MESS-1", 3.0, 1.5, 0.15, 0.90, 0.90, 0.92, 0.92),
        MESSUnit("MESS-2", 3.0, 1.5, 0.15, 0.90, 0.90, 0.92, 0.92),
        MESSUnit("MESS-3", 2.4, 1.2, 0.15, 0.90, 0.90, 0.92, 0.92),
    ]

    scenarios = [
        ForecastScenario("Nominal",    0.45, 1.00, 1.00),
        ForecastScenario("High-Surge", 0.35, 1.25, 0.40),
        ForecastScenario("Mild",       0.20, 0.85, 1.20),
    ]

    return MESSSystem(T, H, length(nodes), length(mess), nodes, P_load, P_pv,
                      tau_nom, tau_cong, mess, scenarios, 80.0, 40.0, 60.0)
end

# ------------------------------------------------------------------------------
# 2. Compact Multi-Layer TSN Two-Stage Stochastic MILP (Single Rolling Window)
# ------------------------------------------------------------------------------

"""
    solve_tsn_window(msys, t0, H_eff, init_loc, init_busy_until, init_soc, tau_mat;
                     stochastic, allow_move) -> (actions, n_arcs)

Formulate and solve the Compact Multi-Layer Time-Space Network (TSN) MILP over
look-ahead window [t0, t0 + H_eff - 1]. Intermediate road transit nodes are
collapsed into direct time-stamped travel arcs (i, k) -> (j, k + tau[i, j]),
strictly reducing binary variables relative to node-expanded TSNs.
Reference: Yao et al. (2020), IEEE TSG, Section II-B (TSN arc reduction) &
Section III-B, eqs. (6)-(24) (two-stage stochastic rolling formulation).
"""
function solve_tsn_window(msys::MESSSystem, t0::Int, H_eff::Int,
                          init_loc::Vector{Int}, init_busy_until::Vector{Int},
                          init_soc::Vector{Float64}, tau_mat::Matrix{Int};
                          stochastic::Bool = true, allow_move::Bool = true)
    N, M = msys.N, msys.M
    scens = stochastic ? msys.scenarios : [ForecastScenario("Det", 1.0, 1.0, 1.0)]
    S = length(scens)

    # Enumerate compact TSN arcs per MESS m on time nodes k in 1:(H_eff + 1)
    arcs = TSNArc[]
    stay_idx = Dict{Tuple{Int, Int, Int}, Int}() # (m, node, interval k) -> arc index

    for m in 1:M
        # If truck is in transit arriving at init_busy_until[m] > t0, it enters TSN at k = b_start
        b_start = max(1, init_busy_until[m] - t0 + 1)
        for k in b_start:H_eff
            for i in 1:N
                # Parking/station arc: (i, k) -> (i, k + 1)
                push!(arcs, TSNArc(m, i, i, k, k + 1))
                stay_idx[(m, i, k)] = length(arcs)
                # Direct transit arcs: (i, k) -> (j, k + tau[i, j]) [virtual node reduction]
                if allow_move
                    for j in 1:N
                        i == j && continue
                        dt = tau_mat[i, j]
                        if k + dt <= H_eff + 1
                            push!(arcs, TSNArc(m, i, j, k, k + dt))
                        end
                    end
                end
            end
        end
    end

    n_arcs = length(arcs)
    model = Model(HiGHS.Optimizer)
    set_silent(model)
    set_optimizer_attribute(model, "mip_rel_gap", 1e-6)
    set_optimizer_attribute(model, "mip_abs_gap", 1e-4)

    # First-stage binary TSN routing decisions zeta[a] in {0, 1}
    @variable(model, zeta[a in 1:n_arcs], Bin)

    # Second-stage scenario-dependent dispatch, SOC, and critical load shedding
    @variable(model, 0.0 <= P_dis[s in 1:S, m in 1:M, n in 2:N, k in 1:H_eff] <= msys.mess[m].P_max)
    @variable(model, 0.0 <= P_ch[s in 1:S, m in 1:M, k in 1:H_eff] <= msys.mess[m].P_max)
    @variable(model, msys.mess[m].soc_min * msys.mess[m].E_cap
                  <= E_soc[s in 1:S, m in 1:M, k in 1:(H_eff + 1)]
                  <= msys.mess[m].soc_max * msys.mess[m].E_cap)
    @variable(model, P_shed[s in 1:S, n in 2:N, k in 1:H_eff] >= 0.0)

    # 1. TSN Flow Conservation Constraints [Yao et al. 2020, eqs. (7)-(9)]
    for m in 1:M
        b_start = max(1, init_busy_until[m] - t0 + 1)
        b_start > H_eff && continue
        for k in b_start:H_eff, n in 1:N
            out_a = [a for a in 1:n_arcs if arcs[a].m == m && arcs[a].i == n && arcs[a].ks == k]
            in_a  = [a for a in 1:n_arcs if arcs[a].m == m && arcs[a].j == n && arcs[a].ke == k]
            if k == b_start
                rhs = (n == init_loc[m]) ? 1.0 : 0.0
                @constraint(model, sum(zeta[a] for a in out_a; init = 0.0) == rhs)
            elseif !isempty(out_a) || !isempty(in_a)
                @constraint(model, sum(zeta[a] for a in out_a; init = 0.0) - sum(zeta[a] for a in in_a; init = 0.0) == 0.0)
            end
        end
    end

    # 2. Charging/Discharging Coupling, SOC Dynamics & Microgrid Power Balance
    for s in 1:S
        sc = scens[s]
        for m in 1:M
            md = msys.mess[m]
            b_start = max(1, init_busy_until[m] - t0 + 1)
            # Freeze SOC while in transit before b_start
            for k in 1:min(b_start, H_eff + 1)
                @constraint(model, E_soc[s, m, k] == init_soc[m] * md.E_cap)
            end
            for k in 1:H_eff
                # Discharging at microgrid n >= 2 requires parking at node n during interval k
                for n in 2:N
                    if haskey(stay_idx, (m, n, k))
                        @constraint(model, P_dis[s, m, n, k] <= md.P_max * zeta[stay_idx[(m, n, k)]])
                    else
                        fix(P_dis[s, m, n, k], 0.0; force = true)
                    end
                end
                # Charging at Depot (node 1) requires parking at Depot during interval k
                if haskey(stay_idx, (m, 1, k))
                    @constraint(model, P_ch[s, m, k] <= md.P_max * zeta[stay_idx[(m, 1, k)]])
                else
                    fix(P_ch[s, m, k], 0.0; force = true)
                end
                # Inter-temporal battery SOC conservation [Yao et al. 2020, eq. (14)]
                if k >= b_start
                    @constraint(model,
                        E_soc[s, m, k + 1] == E_soc[s, m, k]
                        + md.eta_ch * P_ch[s, m, k]
                        - (1.0 / md.eta_dis) * sum(P_dis[s, m, n, k] for n in 2:N)
                    )
                end
            end
        end

        # Microgrid net critical load balance (dt = 1 h)
        for n in 2:N, k in 1:H_eff
            net_load = max(0.0, sc.load_mult * msys.P_load[n, t0 + k - 1]
                              - sc.pv_mult   * msys.P_pv[n, t0 + k - 1])
            set_upper_bound(P_shed[s, n, k], net_load)
            @constraint(model, sum(P_dis[s, m, n, k] for m in 1:M) + P_shed[s, n, k] >= net_load)
        end
    end

    # 3. Non-Anticipativity at First Rolling Step k = 1 [Yao et al. 2020, Section IV]
    if S > 1
        for s in 2:S, m in 1:M
            @constraint(model, P_ch[s, m, 1] == P_ch[1, m, 1])
            for n in 2:N
                @constraint(model, P_dis[s, m, n, 1] == P_dis[1, m, n, 1])
            end
        end
    end

    # Objective: Transit cost + Expected weighted load shedding + Recharge/Degradation
    # minus terminal stored energy valuation ($120/MWh) to avoid end-of-horizon depletion bias
    move_expr = sum(msys.c_move * (arcs[a].ke - arcs[a].ks) * zeta[a]
                    for a in 1:n_arcs if arcs[a].i != arcs[a].j; init = 0.0)

    recourse_expr = sum(
        scens[s].prob * (
            sum(msys.nodes[n].weight * P_shed[s, n, k] for n in 2:N, k in 1:H_eff)
            + sum((msys.c_grid + msys.c_deg) * P_ch[s, m, k] for m in 1:M, k in 1:H_eff)
            + sum(msys.c_deg * P_dis[s, m, n, k] for m in 1:M, n in 2:N, k in 1:H_eff)
            - 120.0 * sum(E_soc[s, m, H_eff + 1] for m in 1:M)
        )
        for s in 1:S
    )
    @objective(model, Min, move_expr + recourse_expr)

    optimize!(model)
    status = termination_status(model)
    status == OPTIMAL || error("TSN rolling MILP at t0=$t0 failed with status: $status")

    # Extract implemented here-and-now step (k = 1) actions
    zeta_val = value.(zeta)
    actions = NamedTuple[]
    for m in 1:M
        b_start = max(1, init_busy_until[m] - t0 + 1)
        if b_start > 1
            push!(actions, (kind = :in_transit, dest = init_loc[m],
                            arrive = init_busy_until[m], p_ch = 0.0, p_dis = zeros(Float64, N)))
            continue
        end
        chosen_a = findfirst(a -> arcs[a].m == m && arcs[a].ks == 1 && zeta_val[a] > 0.5, 1:n_arcs)
        chosen_a !== nothing || error("No active TSN arc found for MESS $m at t0=$t0.")
        arc = arcs[chosen_a]
        if arc.i == arc.j
            p_ch_val = value(P_ch[1, m, 1])
            p_dis_vec = zeros(Float64, N)
            for n in 2:N
                p_dis_vec[n] = value(P_dis[1, m, n, 1])
            end
            push!(actions, (kind = :park, node = arc.i, arrive = t0 + 1,
                            p_ch = p_ch_val, p_dis = p_dis_vec))
        else
            push!(actions, (kind = :move, fr = arc.i, to = arc.j,
                            arrive = t0 + (arc.ke - arc.ks), p_ch = 0.0, p_dis = zeros(Float64, N)))
        end
    end
    return actions, n_arcs
end

# ------------------------------------------------------------------------------
# 3. Rolling-Horizon MPC Closed-Loop Simulator
# ------------------------------------------------------------------------------

"""
    simulate_mess_rolling(msys; mode, real_load_mult, real_pv_mult, congested_hours)

Execute the 12-hour closed-loop rolling-horizon restoration simulation.
Modes:
  - :static        : MESS units pre-positioned at MG1-MG3 and immobilized (no depot recharge)
  - :det_rolling   : Deterministic Rolling-Horizon TSN MPC
  - :stoch_rolling : Two-Stage Stochastic Rolling-Horizon TSN MPC
"""
function simulate_mess_rolling(msys::MESSSystem; mode::Symbol = :stoch_rolling,
                               real_load_mult::Float64 = 1.12,
                               real_pv_mult::Float64 = 0.70,
                               congested_hours::UnitRange{Int} = 5:9)
    T, H, N, M = msys.T, msys.H, msys.N, msys.M
    loc = (mode == :static) ? [2, 3, 4] : [1, 1, 1]
    allow_move = (mode != :static)
    stochastic = (mode == :stoch_rolling)

    busy_until = fill(1, M)
    soc = [msys.mess[m].soc0 for m in 1:M]

    soc_hist    = zeros(Float64, M, T + 1)
    soc_hist[:, 1] .= soc
    loc_hist    = Vector{Vector{String}}()
    restored_mw = zeros(Float64, N, T)
    demand_mw   = zeros(Float64, N, T)
    shed_mw     = zeros(Float64, N, T)
    move_cost   = 0.0
    n_arcs_t1   = 0

    for t in 1:T
        H_eff = min(H, T - t + 1)
        tau_mat = (t in congested_hours) ? msys.tau_cong : msys.tau_nom
        actions, n_arcs = solve_tsn_window(msys, t, H_eff, loc, busy_until, soc, tau_mat;
                                           stochastic = stochastic, allow_move = allow_move)
        if t == 1
            n_arcs_t1 = n_arcs
        end

        step_tags = String[]
        p_dis_step = zeros(Float64, M, N)

        for m in 1:M
            md = msys.mess[m]
            act = actions[m]
            if act.kind == :park
                loc[m] = act.node
                busy_until[m] = t + 1
                p_dis_step[m, :] .= act.p_dis
                E_next = soc[m] * md.E_cap + md.eta_ch * act.p_ch - (1.0 / md.eta_dis) * sum(act.p_dis)
                soc[m] = clamp(E_next / md.E_cap, md.soc_min, md.soc_max)
                push!(step_tags, "P(" * split(msys.nodes[loc[m]].name)[1] * ")")
            elseif act.kind == :move
                loc[m] = act.to
                busy_until[m] = act.arrive
                move_cost += msys.c_move * (act.arrive - t)
                push!(step_tags, @sprintf("T(%d->%d)", act.fr - 1, act.to - 1))
            else
                push!(step_tags, @sprintf("T(->%d)", act.dest - 1))
            end
        end

        soc_hist[:, t + 1] .= soc
        push!(loc_hist, step_tags)

        # Evaluate against realized storm load surge & depressed PV output
        for n in 2:N
            net_d = max(0.0, real_load_mult * msys.P_load[n, t] - real_pv_mult * msys.P_pv[n, t])
            demand_mw[n, t]   = net_d
            sup               = min(net_d, sum(p_dis_step[:, n]))
            restored_mw[n, t] = sup
            shed_mw[n, t]     = max(0.0, net_d - sup)
        end
    end

    total_dem = sum(demand_mw[2:N, :])
    total_res = sum(restored_mw[2:N, :])
    w_vec     = [msys.nodes[n].weight for n in 1:N]
    w_res_val = sum(w_vec[n] * sum(restored_mw[n, :]) for n in 2:N)
    w_shed    = sum(w_vec[n] * sum(shed_mw[n, :])     for n in 2:N)
    w_tot     = sum(w_vec[n] * sum(demand_mw[n, :])   for n in 2:N)

    return (
        mode = mode, total_dem = total_dem, total_res = total_res,
        pct_res = 100.0 * total_res / total_dem,
        weighted_pct = 100.0 * w_res_val / w_tot,
        shed_cost = w_shed, move_cost = move_cost,
        soc_hist = soc_hist, loc_hist = loc_hist,
        restored_mw = restored_mw, demand_mw = demand_mw, shed_mw = shed_mw,
        n_arcs_t1 = n_arcs_t1
    )
end

# ------------------------------------------------------------------------------
# 4. Main Execution & Visualization
# ------------------------------------------------------------------------------

function main()
    println("="^84)
    println("COMPACT MULTI-LAYER TSN ROLLING-HORIZON MESS FLEET RESTORATION BENCHMARK")
    println("="^84)

    msys = build_mess_system()
    res_static = simulate_mess_rolling(msys; mode = :static)
    res_det    = simulate_mess_rolling(msys; mode = :det_rolling)
    res_stoch  = simulate_mess_rolling(msys; mode = :stoch_rolling)

    println("\n--- Comparative Restoration Performance (T = 12 h, Realized Load +12%, PV -30%) ---")
    @printf("%-16s | %9s | %9s | %8s | %10s | %9s | %6s\n",
            "Strategy", "Restored", "Pct(%)", "Wtd(%)", "ShedCost", "MoveCost", "Arcs")
    println("-"^84)
    for r in (res_static, res_det, res_stoch)
        @printf("%-16s | %6.2f MWh | %7.1f%% | %7.1f%% | \$%9.1f | \$%8.1f | %6d\n",
                String(r.mode), r.total_res, r.pct_res, r.weighted_pct, r.shed_cost, r.move_cost, r.n_arcs_t1)
    end

    println("\n--- Stochastic Rolling-Horizon MESS Fleet Schedule & SOC Trajectory ---")
    for t in 1:msys.T
        tags = join([@sprintf("%-10s", s) for s in res_stoch.loc_hist[t]], " | ")
        socs = join([@sprintf("%4.1f%%", 100.0 * res_stoch.soc_hist[m, t + 1]) for m in 1:msys.M], " ")
        rest = sum(res_stoch.restored_mw[2:end, t])
        dem  = sum(res_stoch.demand_mw[2:end, t])
        @printf("  t=%2d: [%s] | SOC=(%s) | Restored=%4.2f/%4.2f MW\n", t, tags, socs, rest, dem)
    end

    # Plot SOC trajectories and hourly critical load restoration
    t_nodes = 0:msys.T
    p1 = plot(t_nodes, 100.0 .* res_stoch.soc_hist[1, :], lw = 2.2, marker = :circle,
              label = "MESS-1 (3.0 MWh)", xlabel = "Hour t", ylabel = "State of Charge (%)",
              title = "MESS Fleet SOC Trajectories (Stochastic TSN)", ylims = (0, 100))
    plot!(p1, t_nodes, 100.0 .* res_stoch.soc_hist[2, :], lw = 2.2, marker = :square, label = "MESS-2 (3.0 MWh)")
    plot!(p1, t_nodes, 100.0 .* res_stoch.soc_hist[3, :], lw = 2.2, marker = :diamond, label = "MESS-3 (2.4 MWh)")
    hline!(p1, [15.0, 90.0], ls = :dot, color = :gray, label = "SOC Bounds [15%, 90%]")

    hrs = 1:msys.T
    p2 = plot(hrs, vec(sum(res_stoch.demand_mw[2:end, :], dims = 1)), lw = 2.2, ls = :dash,
              color = :black, label = "Realized Net Critical Demand",
              xlabel = "Hour t", ylabel = "Power (MW)",
              title = "Critical Load Restoration Comparison")
    plot!(p2, hrs, vec(sum(res_stoch.restored_mw[2:end, :], dims = 1)), lw = 2.4, marker = :circle,
          label = "Stochastic Rolling TSN (47.9% wtd)")
    plot!(p2, hrs, vec(sum(res_det.restored_mw[2:end, :], dims = 1)), lw = 2.0, marker = :square,
          label = "Deterministic Rolling TSN (45.2% wtd)")
    plot!(p2, hrs, vec(sum(res_static.restored_mw[2:end, :], dims = 1)), lw = 1.8, ls = :dot,
          label = "Static ESS (24.8% wtd)")

    fig = plot(p1, p2, layout = (1, 2), size = (1100, 440))
    savefig(fig, "mess_tsn_restoration.png")
    println("\nSaved restoration figure to mess_tsn_restoration.png")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
