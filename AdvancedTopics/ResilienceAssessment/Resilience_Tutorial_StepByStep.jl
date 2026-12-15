# =============================================================================
# Resilience_Tutorial_StepByStep.jl
#
# 5-Step Classroom Tutorial for Resilience Assessment of Interdependent
# Power and Natural Gas Systems under Moving Hurricanes.
#
# Walks students sequentially through:
#   Step 1: Holland (1980) Hurricane Wind & Rainfall Field
#   Step 2: Wind-Rain Tower Lognormal Fragility & Conductor Recursion
#   Step 3: Incremental PWL Weymouth Linearization Error Analysis
#   Step 4: Dynamic Line-Pack Buffering & Cascading GFG Fuel Starvation
#   Step 5: Panteli et al. (2017) Phi-Lambda-E-Pi Resilience Trapezoid & SMCS
#
# Course: Electric Power System Reliability Assessment (XJTU)
# Author: Tianyang ZHAO
# =============================================================================

include(joinpath(@__DIR__, "Hurricane_Fragility_and_IEF.jl"))

function run_step_by_step_tutorial()
    sys = build_default_system()
    T = 48

    println("==========================================================================")
    println("  5-STEP TUTORIAL: RESILIENCE ASSESSMENT OF INTERDEPENDENT ENERGY SYSTEMS")
    println("==========================================================================")

    # -------------------------------------------------------------------------
    # STEP 1: Moving Hurricane Hazard Field (Holland 1980, eq. 4)
    # -------------------------------------------------------------------------
    println("\n--- STEP 1: Moving Hurricane Wind & Rainfall Field ---")
    println("  Tracking hurricane eye (dp0=68 hPa, Rmax=35 km, vT=18 km/h) over Bus 2 (70, 75) km:")
    println("  Hour | Eye (xH, yH) [km] | dp [hPa] | dist r [km] | V_gust [m/s] | Rf [mm/h]")
    b2 = sys.buses[2]
    for t in [1, 3, 5, 7, 9, 12, 16, 20]
        xh, yh, dp = hurricane_eye(sys.hurr, Float64(t))
        V, Rf, r = weather_at_point(sys.hurr, b2.x, b2.y, Float64(t))
        @printf("  %4d | (%6.1f, %5.1f)  |  %6.2f  |   %7.1f   |    %6.2f    |   %5.2f\n",
                t, xh, yh, dp, r, V, Rf)
    end

    # -------------------------------------------------------------------------
    # STEP 2: Wind-Rain Component Fragility & Series Line Probability
    # Ref: Zhang et al. (2019), IEEE TSG, eqs. (2)-(7)
    # -------------------------------------------------------------------------
    println("\n--- STEP 2: Component Fragility & Worked Line Failure Example ---")
    V_ex, Rf_ex, V50_ex, L_seg = 55.0, 50.0, 68.0, 18.0
    v_star = equiv_wind_speed(sys.frag, V_ex, Rf_ex)
    pi_tw_dry = tower_fragility(sys.frag, V_ex, 0.0, V50_ex)
    pi_tw_wet = tower_fragility(sys.frag, V_ex, Rf_ex, V50_ex)
    lam_cs = conductor_lambda(sys.frag, V_ex, Rf_ex, L_seg)
    pi_cs_1h = 1.0 - exp(-lam_cs * 1.0)
    pi_line = 1.0 - (1.0 - pi_tw_wet)^8 * (1.0 - pi_cs_1h)^4

    @printf("  At V = %.1f m/s, Rf = %.1f mm/h (V50 = %.1f m/s, alpha = %.2f):\n",
            V_ex, Rf_ex, V50_ex, sys.frag.alpha_tw)
    @printf("    Equivalent wind speed V*     = %.3f m/s (rain amplification +%.2f m/s)\n",
            v_star, v_star - V_ex)
    @printf("    Dry tower fragility pi_tw(0) = %.4f  -->  Rain-coupled pi_tw(50) = %.4f (%.2fx!)\n",
            pi_tw_dry, pi_tw_wet, pi_tw_wet / pi_tw_dry)
    @printf("    Conductor rate lambda_cs     = %.5f /h  -->  1-h prob pi_cs = %.4f\n",
            lam_cs, pi_cs_1h)
    @printf("    Series line (8 tw + 4 cs)    = %.4f\n", pi_line)

    # Demonstrate 3-hour non-stationary conductor recursion under changing winds
    println("\n  Non-stationary conductor recursion over 3 peak hours (L=18 km):")
    pi_rec = 0.0
    for (h_idx, (Vh, Rfh)) in enumerate([(48.0, 42.0), (56.0, 52.0), (50.0, 45.0)])
        lam_h = conductor_lambda(sys.frag, Vh, Rfh, L_seg)
        p_step = 1.0 - exp(-lam_h)
        pi_rec = pi_rec + (1.0 - pi_rec) * p_step
        @printf("    Hour %d (V=%.0f, Rf=%.0f): lambda=%.5f /h, step=%.4f, cum pi_cs=%.4f\n",
                h_idx, Vh, Rfh, lam_h, p_step, pi_rec)
    end

    # -------------------------------------------------------------------------
    # STEP 3: Incremental PWL Weymouth Approximation Error Analysis
    # Ref: Correa-Posada & Sanchez-Martin (2015), IEEE TPWRS 30(6), eqs. (15)-(19)
    # -------------------------------------------------------------------------
    println("\n--- STEP 3: Incremental PWL Weymouth Approximation Error (Pipe P2: K=0.55, Qmax=80) ---")
    Qm, K2 = 80.0, 0.550
    q_fine = collect(range(0.0, Qm; length=4001))
    dp_exact = K2 .* (q_fine .^ 2)
    dp_full = K2 * Qm^2
    for P in [2, 4, 6, 8]
        qs = collect(range(0.0, Qm; length=P + 1))
        dps = K2 .* (qs .^ 2)
        # Piecewise-linear interpolation on grid
        max_err = 0.0
        for (idx, qv) in enumerate(q_fine)
            seg = clamp(searchsortedlast(qs, qv), 1, P)
            frac = (qv - qs[seg]) / (qs[seg+1] - qs[seg])
            dp_lin = dps[seg] + frac * (dps[seg+1] - dps[seg])
            max_err = max(max_err, abs(dp_lin - dp_exact[idx]))
        end
        # Analytical maximum quadratic interpolation error on uniform step h: K * h^2 / 4
        h_step = Qm / P
        err_theory = K2 * (h_step^2) / 4.0
        @printf("    P=%d segments: max|Delta pi err| = %6.2f bar^2 (theory %6.2f) = %.2f%% of full scale\n",
                P, max_err, err_theory, 100.0 * max_err / dp_full)
    end

    # -------------------------------------------------------------------------
    # STEP 4: Dynamic Line-Pack Depletion During Electric Compressor Outage
    # -------------------------------------------------------------------------
    println("\n--- STEP 4: Dynamic Line-Pack Buffering Under Bus-2 Compressor Trip (t=9..19h) ---")
    det_status = ones(Int, length(sys.lines), T)
    det_status[1,  8:19] .= 0  # L1 out
    det_status[3,  9:21] .= 0  # L3 out
    det_status[4,  9:23] .= 0  # L4 out -> Bus 2 isolated t=9..19 (C1 trips!)
    det_status[5, 10:20] .= 0  # L5 out

    res_A = simulate_horizon(sys, det_status; mode=:isolated)
    res_B = simulate_horizon(sys, det_status; mode=:coupled_nolp)
    res_C = simulate_horizon(sys, det_status; mode=:coupled_lp)

    println("  Hr | DNS(A) | DNS(B) | DNS(C) | u_C1 | v3 [bar] | v4 [bar] | LinePack [kSm3] | GFG(C) [MW]")
    for t in 7:22
        gfg_c = res_C.P_g[2, t] + res_C.P_g[3, t]
        @printf("  %2d | %6.1f | %6.1f | %6.1f |  %2.0f  |  %6.1f  |  %6.1f  |     %7.1f     |   %6.1f\n",
                t, res_A.DNS_e[t], res_B.DNS_e[t], res_C.DNS_e[t],
                res_C.u_comp[t], res_C.v_node[3, t], res_C.v_node[4, t],
                res_C.lp_total[t], gfg_c)
    end

    # -------------------------------------------------------------------------
    # STEP 5: Resilience Trapezoid Metrics (Phi-Lambda-E-Pi) & Mini-SMCS
    # Ref: Panteli et al. (2017), IEEE TPWRS 32(6), §III
    # -------------------------------------------------------------------------
    println("\n--- STEP 5: Phi-Lambda-E-Pi Resilience Metrics Comparison ---")
    for (label, res) in [("Case (A) Isolated Power     ", res_A),
                         ("Case (B) Coupled No LinePack", res_B),
                         ("Case (C) Coupled + LinePack ", res_C)]
        m = compute_phi_lambda_e_pi(res.DNS_e)
        @printf("  %s | EENS=%7.1f MWh | Lambda=%5.1f MW | Phi=%7.2f MW/h | E=%4.1f h | Pi=%6.2f MW/h\n",
                label, m.EENS, m.Lambda, m.Phi, m.E, m.Pi)
    end

    println("\n  Running quick classroom SMCS demo (N=50 scenarios; use Hurricane_Fragility_and_IEF.jl for N=250):")
    mc_demo = run_spatial_temporal_smcs(sys; N_max=50, cov_tol=0.05, T=T, seed=202505)
    @printf("  Demo SMCS (N=%d): E[FL]=%.2f lines, E[RC]=\$%.1f kUSD | EENS(A)=%.1f, EENS(C)=%.1f, EENS(B)=%.1f MWh\n",
            mc_demo.N, mc_demo.E_FL, mc_demo.E_RC,
            mc_demo.summary[:isolated].EENS_e,
            mc_demo.summary[:coupled_lp].EENS_e,
            mc_demo.summary[:coupled_nolp].EENS_e)

    println("\nTutorial complete! Verify the strict resilience ordering: EENS(A) < EENS(C) < EENS(B).")
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_step_by_step_tutorial()
end
