# =============================================================================
# Hurricane_Fragility_and_IEF.jl
#
# Resilience Assessment of Interdependent Power and Natural Gas Systems
# under Moving Hurricanes: Spatial-Temporal Fragility, Dynamic Line-Pack
# Integrated Energy Flow (IEF) MILP, and Sequential Monte Carlo Simulation.
#
# Course: Electric Power System Reliability Assessment (XJTU)
# Author: Tianyang ZHAO
# Julia:  1.9+ / 1.10 (JuMP 1.x, HiGHS, Distributions, Plots)
#
# Key Literature References:
#   [1] Holland, G. J. (1980). "An Analytic Model of the Wind and Pressure
#       Profiles in Hurricanes." Monthly Weather Review, 108(8), 1212-1218.
#   [2] Panteli, M., Mancarella, P., Trakas, D. N., Kyriakides, E., &
#       Hatziargyriou, N. D. (2017). "Metrics and Quantification of Operational
#       and Infrastructure Resilience in Power Systems." IEEE Trans. Power
#       Syst., 32(6), 4732-4742.
#   [3] Zhang, H., Cheng, L., Yao, S., Zhao, T., & Wang, P. (2019).
#       "Spatial-Temporal Reliability and Damage Assessment of Transmission
#       Networks Under Hurricanes." IEEE Trans. Smart Grid, 11(2), 1044-1054.
#   [4] Correa-Posada, C. M., & Sanchez-Martin, P. (2015). "Integrated Power
#       and Natural Gas Model for Energy Adequacy in Short-Term Operation."
#       IEEE Trans. Power Syst., 30(6), 3347-3355.
#   [5] Billinton, R., & Li, W. (1994). Reliability Assessment of Electric
#       Power Systems Using Monte Carlo Methods. Plenum Press, Ch. 5-7.
# =============================================================================

using JuMP
using HiGHS
using Distributions
using LinearAlgebra
using Random
using Statistics
using Printf
using Plots

# =============================================================================
# SECTION 1: DATA STRUCTURES & SYSTEM PARAMETERS (6-Bus Power + 6-Node Gas)
# =============================================================================

struct HurricaneParams
    x0::Float64            # Initial eye x-coordinate [km]
    y0::Float64            # Initial eye y-coordinate [km]
    v_T::Float64           # Translation speed [km/h]
    theta_deg::Float64     # Heading angle [deg]
    dp0_hPa::Float64       # Central pressure deficit at/before landfall [hPa]
    t_lf::Float64          # Landfall time [h]
    gamma_decay::Float64   # Post-landfall filling rate [1/h] (Vickery 2005)
    R_max::Float64         # Radius to maximum winds [km]
    B::Float64             # Holland shape parameter [-] (Holland 1980, eq. 4)
    rho_a::Float64         # Air density [kg/m^3]
    f_c::Float64           # Coriolis parameter at ~30 deg N [1/s]
    K_gust::Float64        # Boundary-layer reduction * 3-s gust factor [-] (WMO 2010)
    Rf_max::Float64        # Peak eyewall rainfall rate at landfall [mm/h]
    R_rain::Float64        # Radial rainband decay scale [km]
    V_safe_repair::Float64 # Max wind speed allowing repair crew dispatch [m/s]
end

struct FragilityParams
    a_tw::Float64          # Tower wind-rain coupling coefficient (Zhang et al. 2019)
    b_tw::Float64          # Tower rainfall exponent [-]
    c_tw::Float64          # Tower wind-speed exponent [s/m]
    alpha_tw::Float64      # Lognormal tower fragility dispersion [-]
    a_cs::Float64          # Conductor wind regression coefficient [-]
    b_cs::Float64          # Conductor rainfall regression coefficient [-]
    c_cs::Float64          # Conductor baseline regression intercept [-]
    V_dcs::Float64         # Conductor design wind speed [m/s]
    Rf_dcs::Float64        # Conductor design rainfall rate [mm/h]
end

struct PowerBus
    id::Int
    x::Float64             # Coordinate x [km]
    y::Float64             # Coordinate y [km]
    Pd::Float64            # Electric active load [MW]
    name::String
end

struct Generator
    id::Int
    bus::Int
    Pmax::Float64          # Maximum active output [MW]
    Pmin::Float64          # Minimum active output [MW]
    is_gfg::Bool           # True if Gas-Fired Generator (GFG)
    gas_node::Int          # Coupled gas node (0 if non-gas unit)
    phi::Float64           # Gas-to-power heat rate C * eta_g2e [kSm^3 / MWh]
    name::String
end

struct TransmissionLine
    id::Int
    u::Int                 # From bus
    v::Int                 # To bus
    x_pu::Float64          # Series reactance [p.u. on S_base = 100 MVA]
    Fmax::Float64          # Thermal transfer limit [MW]
    n_tw::Int              # Number of transmission towers in series
    n_cs::Int              # Number of conductor segments in series
    V50::Float64           # Tower median failure wind speed [m/s]
    rc_kUSD::Float64       # Direct physical repair cost [kUSD]
    mttr::Float64          # Mean time to repair once wind < V_safe_repair [h]
end

struct GasNode
    id::Int
    vmin::Float64          # Minimum nodal pressure [bar]
    vmax::Float64          # Maximum nodal pressure [bar]
    Dg::Float64            # Firm non-power gas demand [kSm^3/h]
    Qs_max::Float64        # Gas well / LNG terminal supply capacity [kSm^3/h]
    name::String
end

struct GasPipeline
    id::Int
    u::Int                 # From gas node
    v::Int                 # To gas node
    L_km::Float64          # Pipeline length [km]
    D_m::Float64           # Internal pipe diameter [m]
    K::Float64             # Weymouth resistance constant [bar^2 / (kSm^3/h)^2]
    Qmax::Float64          # Maximum pipeline flow [kSm^3/h]
    bidir::Bool            # Allow bidirectional gas flow
    C1::Float64            # Real-gas line-pack coefficient [kSm^3 / bar]
end

struct ElectricCompressor
    id::Int
    gas_u::Int             # Suction gas node
    gas_v::Int             # Discharge gas node
    power_bus::Int         # Coupled electric supply bus
    gamma_max::Float64     # Max compression ratio v_out / v_in [-]
    Qmax::Float64          # Max compressor flow [kSm^3/h]
    P_aux_MW::Float64      # Auxiliary electric power when ON [MW]
    kappa::Float64         # Marginal electric power [MW / (kSm^3/h)]
end

# Real-gas line-pack coefficient from equation of state p*V = Z*n*R*T:
# C_{1,k} = (pi * D_k^2 * L_k) / (4 * Z * p_std) / 1000 [kSm^3 / bar]
# Ref: Correa-Posada & Sanchez-Martin (2015), IEEE TPWRS 30(6), eq. (5).
function compute_linepack_C1(L_km::Float64, D_m::Float64; Z::Float64=0.90, p_std::Float64=1.01325)
    V_m3 = 0.25 * pi * D_m^2 * (L_km * 1000.0)
    return (V_m3 / (Z * p_std)) / 1000.0
end

# Minimax (Chebyshev) linear approximation v(pi) = a_v * pi + b_v on v in [v_lo, v_hi] bar
# Exact analytical minimax error: max |sqrt(pi) - (a_v*pi + b_v)| = 0.5*(v_mid - (v_lo + a_v*(v_mid^2 - v_lo^2)))
function chebyshev_sqrt_fit(v_lo::Float64, v_hi::Float64)
    a_v = 1.0 / (v_hi + v_lo)
    v_mid = 0.5 * (v_lo + v_hi)
    sec_mid = v_lo + a_v * (v_mid^2 - v_lo^2)
    max_err = 0.5 * (v_mid - sec_mid)
    b_v = v_lo - a_v * v_lo^2 + max_err
    return a_v, b_v, max_err
end

function build_default_system()
    hurr = HurricaneParams(
        -60.0, 55.0, 18.0, -8.0, 68.0, 6.0, 0.045,
        35.0, 1.45, 1.15, 7.29e-5, 1.05, 60.0, 75.0, 20.0
    )
    frag = FragilityParams(0.045, 0.75, 0.032, 0.14, 3.2, 1.4, -12.2, 35.0, 50.0)

    buses = [
        PowerBus(1,   0.0, 50.0,  60.0, "Inland West (G1 Coal/Hydro)"),
        PowerBus(2,  70.0, 75.0,  50.0, "Coastal North (Compressor C1)"),
        PowerBus(3,  75.0, 20.0,  90.0, "Coastal Central (GFG-1)"),
        PowerBus(4, 135.0, 50.0, 110.0, "Mid-Corridor (GFG-2)"),
        PowerBus(5, 195.0, 75.0,  80.0, "Coastal East (G4 Thermal)"),
        PowerBus(6, 200.0, 15.0, 130.0, "SE Urban Load Center"),
    ]

    # GFG heat rates: LHV_gas = 10.556 MWh/kSm^3; CCGT eta=50% => phi=0.19 kSm^3/MWh
    gens = [
        Generator(1, 1, 180.0, 0.0, false, 0, 0.00, "G1 (Coal/Hydro)"),
        Generator(2, 3, 160.0, 0.0, true,  4, 0.19, "G2 (GFG-1)"),
        Generator(3, 4, 140.0, 0.0, true,  5, 0.21, "G3 (GFG-2)"),
        Generator(4, 5, 100.0, 0.0, false, 0, 0.00, "G4 (Thermal)"),
    ]

    # ASCE-74 / NESC Grade B coastal-to-inland tower capacities V50 = 68-74 m/s
    lines = [
        TransmissionLine(1, 1, 2, 0.10, 160.0,  8, 4, 68.0, 420.0,  9.0),
        TransmissionLine(2, 1, 3, 0.12, 140.0,  8, 4, 72.0, 400.0,  8.0),
        TransmissionLine(3, 2, 4, 0.10, 120.0,  7, 4, 68.0, 380.0,  9.0),
        TransmissionLine(4, 2, 5, 0.14, 110.0, 10, 5, 69.0, 510.0, 10.0),
        TransmissionLine(5, 3, 4, 0.09, 150.0,  7, 3, 71.0, 360.0,  8.0),
        TransmissionLine(6, 3, 6, 0.15, 130.0, 10, 5, 73.0, 490.0,  9.0),
        TransmissionLine(7, 4, 5, 0.10, 130.0,  7, 3, 72.0, 370.0,  8.0),
        TransmissionLine(8, 4, 6, 0.10, 160.0,  8, 4, 74.0, 430.0,  8.0),
    ]

    gas_nodes = [
        GasNode(1, 34.0, 38.0,  0.0, 140.0, "N1 (LNG Receiving Well W1)"),
        GasNode(2, 34.0, 38.0,  0.0,   0.0, "N2 (Compressor C1 Suction)"),
        GasNode(3, 35.0, 59.0,  0.0,   0.0, "N3 (Compressor C1 Discharge)"),
        GasNode(4, 35.0, 56.0, 15.0,   0.0, "N4 (GFG-1 + City Gas)"),
        GasNode(5, 35.0, 56.0, 15.0,   0.0, "N5 (GFG-2 + City Gas)"),
        GasNode(6, 32.0, 46.0, 20.0,  18.0, "N6 (Industrial + Backup W2)"),
    ]

    raw_pipes = [
        (1, 1, 2, 25.0, 0.45, 0.008, 140.0, false),
        (2, 3, 4, 75.0, 0.32, 0.550,  80.0, true),
        (3, 3, 5, 85.0, 0.32, 0.600,  80.0, true),
        (4, 4, 5, 55.0, 0.28, 0.500,  40.0, true),
        (5, 5, 6, 50.0, 0.28, 0.450,  40.0, true),
    ]
    pipelines = [
        GasPipeline(id, u, v, L, D, K, Qm, bd, compute_linepack_C1(L, D))
        for (id, u, v, L, D, K, Qm, bd) in raw_pipes
    ]

    comp = ElectricCompressor(1, 2, 3, 2, 1.56, 140.0, 4.0, 0.04)

    # Pre-hurricane steady-state nodal pressures [bar] with C1 energized
    v_init = [38.0, 37.2, 58.0, 50.5, 49.0, 44.0]
    M_init = [p.C1 * 0.5 * (v_init[p.u] + v_init[p.v]) for p in pipelines]

    return (hurr=hurr, frag=frag, buses=buses, gens=gens, lines=lines,
            gas_nodes=gas_nodes, pipelines=pipelines, comp=comp,
            v_init=v_init, M_init=M_init)
end

# =============================================================================
# SECTION 2: SPATIAL-TEMPORAL HURRICANE FIELD & COMPONENT FRAGILITY
# =============================================================================

"""
    hurricane_eye(hurr, t_hr) -> (x_H, y_H, dp_hPa)

Parametric moving hurricane track and post-landfall exponential filling-rate
pressure decay (Vickery 2005; Zhang et al. 2019, §II-A).
"""
function hurricane_eye(hurr::HurricaneParams, t_hr::Float64)
    th = deg2rad(hurr.theta_deg)
    x_H = hurr.x0 + hurr.v_T * t_hr * cos(th)
    y_H = hurr.y0 + hurr.v_T * t_hr * sin(th)
    dp = hurr.dp0_hPa * exp(-hurr.gamma_decay * max(0.0, t_hr - hurr.t_lf))
    return x_H, y_H, dp
end

"""
    weather_at_point(hurr, x_km, y_km, t_hr) -> (V_gust, Rf, r_km)

Holland (1980) eq. (4) gradient wind profile converted to 3-s gust at 10 m height
via WMO (2010) gust factor K_gust, coupled with radial eyewall rainfall field.
"""
function weather_at_point(hurr::HurricaneParams, x_km::Float64, y_km::Float64, t_hr::Float64)
    x_H, y_H, dp_hPa = hurricane_eye(hurr, t_hr)
    r_km = hypot(x_km - x_H, y_km - y_H)
    r_eff = max(r_km, 1.0)
    r_m = r_eff * 1000.0
    dp_Pa = dp_hPa * 100.0
    ratio_B = (hurr.R_max / r_eff)^hurr.B
    coriolis_half = 0.5 * r_m * hurr.f_c
    # Holland (1980), Mon. Wea. Rev. 108(8), eq. (4)
    inside = (hurr.B * dp_Pa / hurr.rho_a) * ratio_B * exp(-ratio_B) + coriolis_half^2
    V_grad = max(0.0, sqrt(inside) - coriolis_half)
    V_gust = hurr.K_gust * V_grad
    Rf = hurr.Rf_max * (dp_hPa / hurr.dp0_hPa) * exp(-abs(r_km - hurr.R_max) / hurr.R_rain)
    return V_gust, Rf, r_km
end

"""
    equiv_wind_speed(frag, V, Rf) -> V_star

Wind-rain coupled equivalent wind speed for transmission towers:
    V*_tw = V_tw + a_tw * (Rf_tw ^ b_tw) * exp(c_tw * V_tw)
Ref: Zhang et al. (2019), IEEE TSG, eq. (2).
"""
function equiv_wind_speed(frag::FragilityParams, V::Float64, Rf::Float64)
    Rf <= 0.0 && return V
    return V + frag.a_tw * (Rf^frag.b_tw) * exp(frag.c_tw * V)
end

"""
    tower_fragility(frag, V, Rf, V50) -> pi_tw

Lognormal fragility CDF for a transmission tower:
    pi_tw = Phi((ln(V*_tw) - ln(V50)) / alpha_tw)
Ref: Zhang et al. (2019), IEEE TSG, eq. (3); Panteli et al. (2017), §II-B.
"""
function tower_fragility(frag::FragilityParams, V::Float64, Rf::Float64, V50::Float64)
    v_star = equiv_wind_speed(frag, V, Rf)
    v_star <= 1e-6 && return 0.0
    return cdf(Normal(0.0, 1.0), (log(v_star) - log(V50)) / frag.alpha_tw)
end

"""
    conductor_lambda(frag, V, Rf, L_km) -> lambda_cs

Rainfall-coupled exponential regression Poisson failure rate [1/h]:
    lambda_cs = L_cs * exp(a_cs * V/V_dcs + b_cs * Rf/Rf_dcs + c_cs)
Ref: Zhang et al. (2019), IEEE TSG, eq. (5).
"""
function conductor_lambda(frag::FragilityParams, V::Float64, Rf::Float64, L_km::Float64)
    expo = frag.a_cs * V / frag.V_dcs + frag.b_cs * Rf / frag.Rf_dcs + frag.c_cs
    return L_km * exp(expo)
end

"""
    compute_hourly_line_hazard(sys; T=48) -> (pi_step, pi_cum, max_wind, mean_rain)

Evaluates spatial-temporal tower & conductor fragility across all transmission lines:
  - Conductor non-stationary recursion (Zhang et al. 2019, eq. 6):
        pi_cs^t = pi_cs^{t-1} + (1 - pi_cs^{t-1}) * (1 - exp(-lambda_cs^t * dt))
  - Series line failure probability (Zhang et al. 2019, eq. 7):
        pi_ij^t = 1 - prod_k (1 - pi_tw,k^t) * prod_l (1 - pi_cs,l^t)
  - Returns both conditional hourly step failure probability `pi_step` (for exact
    survival sampling in Sequential MCS) and cumulative failure probability `pi_cum`.
"""
function compute_hourly_line_hazard(sys; T::Int=48)
    nL = length(sys.lines)
    pi_step = zeros(nL, T)
    pi_cum = zeros(nL, T)
    max_wind = zeros(nL, T)
    mean_rain = zeros(nL, T)

    for (i, ln) in enumerate(sys.lines)
        b1, b2 = sys.buses[ln.u], sys.buses[ln.v]
        len_km = hypot(b2.x - b1.x, b2.y - b1.y)
        cs_len = len_km / ln.n_cs

        tw_pts = [(b1.x + (k / (ln.n_tw + 1)) * (b2.x - b1.x),
                   b1.y + (k / (ln.n_tw + 1)) * (b2.y - b1.y)) for k in 1:ln.n_tw]
        cs_pts = [(b1.x + ((l - 0.5) / ln.n_cs) * (b2.x - b1.x),
                   b1.y + ((l - 0.5) / ln.n_cs) * (b2.y - b1.y)) for l in 1:ln.n_cs]

        tw_cum_prev = zeros(ln.n_tw)
        cs_cum_prev = zeros(ln.n_cs)

        for t in 1:T
            t_hr = Float64(t)
            w_max = 0.0
            r_sum = 0.0
            surv_step_tw = 1.0
            surv_cum_tw = 1.0

            for (k, (xk, yk)) in enumerate(tw_pts)
                V, Rf, _ = weather_at_point(sys.hurr, xk, yk, t_hr)
                w_max = max(w_max, V)
                r_sum += Rf
                p_inst = tower_fragility(sys.frag, V, Rf, ln.V50)
                if p_inst > tw_cum_prev[k]
                    p_cond = (p_inst - tw_cum_prev[k]) / max(1e-12, 1.0 - tw_cum_prev[k])
                    tw_cum_prev[k] = p_inst
                else
                    p_cond = 0.0
                end
                surv_step_tw *= (1.0 - p_cond)
                surv_cum_tw *= (1.0 - tw_cum_prev[k])
            end

            surv_step_cs = 1.0
            surv_cum_cs = 1.0
            for (l, (xl, yl)) in enumerate(cs_pts)
                V, Rf, _ = weather_at_point(sys.hurr, xl, yl, t_hr)
                w_max = max(w_max, V)
                lam = conductor_lambda(sys.frag, V, Rf, cs_len)
                p_cs_step = 1.0 - exp(-lam * 1.0)
                # Non-stationary recursion (Zhang et al. 2019, eq. 6)
                cs_cum_now = cs_cum_prev[l] + (1.0 - cs_cum_prev[l]) * p_cs_step
                cs_cum_prev[l] = cs_cum_now
                surv_step_cs *= (1.0 - p_cs_step)
                surv_cum_cs *= (1.0 - cs_cum_now)
            end

            # Series line failure probability (Zhang et al. 2019, eq. 7)
            pi_step[i, t] = 1.0 - surv_step_tw * surv_step_cs
            pi_cum[i, t] = 1.0 - surv_cum_tw * surv_cum_cs
            max_wind[i, t] = w_max
            mean_rain[i, t] = r_sum / ln.n_tw
        end
    end

    return pi_step, pi_cum, max_wind, mean_rain
end

# =============================================================================
# SECTION 3: INTEGRATED ENERGY FLOW (IEF) MILP (Incremental PWL + Line Pack)
# =============================================================================

"""
    solve_ief_step(sys, status_t; mode=:coupled_lp, M_prev=nothing, P_seg=4,
                   w_elec=1.0, w_gas=10.0)

Solves the single-hour causal Integrated Energy Flow (IEF) joint load-shedding MILP:
  - mode = :isolated     -> Power-only DC-OPF (ignores gas network & compressor)
  - mode = :coupled_nolp -> Coupled Power-Gas MILP with steady-state Weymouth (q_in == q_out)
  - mode = :coupled_lp   -> Coupled Power-Gas MILP with dynamic line pack:
                              M_k^t = M_k^{t-1} + dt * (q_k^{+,t} - q_k^{-,t})
                              M_k^t = C_{1,k} * v_bar_k^t
  - Non-convex Weymouth equation pi_u - pi_v = K_k * q_bar * |q_bar| is reformulated via
    the locally ideal Incremental Piecewise-Linear (PWL) MILP (Correa-Posada &
    Sanchez-Martin 2015, IEEE TPWRS 30(6), eqs. 15-19).
  - Electric compressor C1 models active boost (u_comp=1), discharge check-valve shut-in
    (u_comp=0, y_byp=0), and passive bypass once downstream depressurizes (y_byp=1).
  - Firm residential gas priority w_gas = 10.0 > 1/phi_gfg = 5.26 MW/kSm^3 ensures
    interruptible GFGs curtail before firm city gas loads shed.
"""
function solve_ief_step(
    sys,
    status_t::AbstractVector{<:Integer};
    mode::Symbol=:coupled_lp,
    M_prev::Union{Nothing, Vector{Float64}}=nothing,
    P_seg::Int=4,
    w_elec::Float64=1.0,
    w_gas::Float64=10.0,
)
    mode in (:isolated, :coupled_nolp, :coupled_lp) ||
        error("Unsupported IEF mode: $mode. Expected :isolated, :coupled_nolp, or :coupled_lp.")

    nB = length(sys.buses)
    nG = length(sys.gens)
    nL = length(sys.lines)
    nGN = length(sys.gas_nodes)
    nP = length(sys.pipelines)
    S_base = 100.0
    PI_SCALE = 1000.0 # Scale squared pressure pi_tilde = pi / 1000 [10^3 bar^2]
    coupled = (mode != :isolated)
    use_lp = (mode == :coupled_lp)

    if use_lp && isnothing(M_prev)
        error("M_prev must be provided when mode == :coupled_lp.")
    end

    a_v, b_v, _ = chebyshev_sqrt_fit(32.0, 59.0)

    model = Model(HiGHS.Optimizer)
    set_silent(model)
    set_optimizer_attribute(model, "mip_rel_gap", 1e-6)
    set_optimizer_attribute(model, "threads", 1)

    # --- Power Variables ---
    @variable(model, sys.gens[g].Pmin <= p_gen[g=1:nG] <= sys.gens[g].Pmax)
    @variable(model, 0.0 <= p_shed[b=1:nB] <= sys.buses[b].Pd)
    @variable(model, -pi <= theta[b=1:nB] <= pi)
    fix(theta[1], 0.0; force=true) # Reference slack bus angle
    @variable(model, f_line[l=1:nL])
    for l in 1:nL
        if status_t[l] == 1
            set_lower_bound(f_line[l], -sys.lines[l].Fmax)
            set_upper_bound(f_line[l],  sys.lines[l].Fmax)
        else
            fix(f_line[l], 0.0; force=true)
        end
    end

    # --- Gas & Bidirectional Coupling Variables ---
    if coupled
        @variable(model, (sys.gas_nodes[m].vmin^2)/PI_SCALE <= pi_t[m=1:nGN] <= (sys.gas_nodes[m].vmax^2)/PI_SCALE)
        @variable(model, 0.0 <= q_well[m=1:nGN] <= sys.gas_nodes[m].Qs_max)
        @variable(model, 0.0 <= q_shed[m=1:nGN] <= sys.gas_nodes[m].Dg)

        comp = sys.comp
        M_p = comp.kappa * comp.Qmax
        @variable(model, 0.0 <= q_comp <= comp.Qmax)
        @variable(model, u_comp, Bin)
        @variable(model, y_byp, Bin)
        @variable(model, 0.0 <= p_comp <= comp.P_aux_MW + M_p)

        # Precompute PWL breakpoints for f_k(q) = (K_k / PI_SCALE) * q * |q|
        # Main coastal pipelines P2, P3 allow gentle reverse tee equalization [-0.5*Qmax, Qmax]
        # when C1 check valve closes; tie pipes P4, P5 allow symmetric [-Qmax, Qmax].
        pwl_Q = [
            (p.bidir && p.id in (2, 3)) ? collect(range(-0.5 * p.Qmax, p.Qmax; length=P_seg+1)) :
            (p.bidir ? collect(range(-p.Qmax, p.Qmax; length=P_seg+1)) :
                       collect(range(0.0,     p.Qmax; length=P_seg+1)))
            for p in sys.pipelines
        ]
        pwl_DP = [(sys.pipelines[k].K / PI_SCALE) .* (pwl_Q[k] .* abs.(pwl_Q[k])) for k in 1:nP]

        @variable(model, pwl_Q[k][1]  <= q_in[k=1:nP]    <= pwl_Q[k][end])
        @variable(model, pwl_Q[k][1]  <= q_out[k=1:nP]   <= pwl_Q[k][end])
        @variable(model, pwl_Q[k][1]  <= q_avg[k=1:nP]   <= pwl_Q[k][end])
        @variable(model, pwl_DP[k][1] <= dp_weym[k=1:nP] <= pwl_DP[k][end])
        @variable(model, 0.0 <= M_lp[k=1:nP]  <= 1e4)
        @variable(model, 0.0 <= M_def[k=1:nP] <= 1e4)
        @variable(model, 0.0 <= delta_pwl[k=1:nP, p=1:P_seg] <= 1.0)
        @variable(model, zeta_pwl[k=1:nP, p=1:(P_seg-1)], Bin)
    end

    # --- Power Nodal Balance & DC Power Flow ---
    for b in 1:nB
        gen_in = sum(p_gen[g] for g in 1:nG if sys.gens[g].bus == b; init=0.0)
        flow_in = sum(f_line[l] for l in 1:nL if sys.lines[l].v == b; init=0.0)
        flow_out = sum(f_line[l] for l in 1:nL if sys.lines[l].u == b; init=0.0)
        comp_load = (coupled && b == sys.comp.power_bus) ? p_comp : 0.0
        @constraint(model, gen_in + flow_in - flow_out + p_shed[b] - comp_load == sys.buses[b].Pd)
    end
    for l in 1:nL
        if status_t[l] == 1
            ln = sys.lines[l]
            @constraint(model, f_line[l] == (S_base / ln.x_pu) * (theta[ln.u] - theta[ln.v]))
        end
    end

    # --- Natural Gas Network, Compressor, Dynamic Line Pack & Incremental PWL Weymouth ---
    if coupled
        comp = sys.comp
        c_u, c_v = comp.gas_u, comp.gas_v
        g2 = comp.gamma_max^2
        M_pi_byp = (sys.gas_nodes[c_v].vmax^2 - sys.gas_nodes[c_u].vmin^2) / PI_SCALE
        M_pi_cmp = (sys.gas_nodes[c_v].vmax^2) / PI_SCALE
        M_p = comp.kappa * comp.Qmax

        # Electric compressor consumption: p_ge = eta_e2g * Hp_g = P_aux*u + kappa*q when ON
        @constraint(model, p_comp >= comp.P_aux_MW * u_comp + comp.kappa * q_comp - M_p * (1.0 - u_comp))
        @constraint(model, p_comp >= comp.P_aux_MW * u_comp)
        @constraint(model, p_comp <= (comp.P_aux_MW + M_p) * u_comp)

        # Operating modes: active boost (u_comp=1), check-valve shut-in (0,0), passive bypass (y_byp=1)
        @constraint(model, u_comp + y_byp <= 1.0)
        @constraint(model, q_comp <= comp.Qmax * (u_comp + y_byp))
        @constraint(model, pi_t[c_v] - pi_t[c_u] <= M_pi_byp * (1.0 - y_byp))
        @constraint(model, pi_t[c_v] - g2 * pi_t[c_u] <= M_pi_cmp * (1.0 - u_comp))

        # Gas nodal mass conservation (GFG fuel demand: q_eg,g = C * eta_g2e,g * p_e,g)
        for m in 1:nGN
            pin_m  = sum(q_out[k] for k in 1:nP if sys.pipelines[k].v == m; init=0.0)
            pout_m = sum(q_in[k]  for k in 1:nP if sys.pipelines[k].u == m; init=0.0)
            gfg_m  = sum(sys.gens[g].phi * p_gen[g] for g in 1:nG if sys.gens[g].is_gfg && sys.gens[g].gas_node == m; init=0.0)
            c_net  = (m == c_v ? q_comp : 0.0) - (m == c_u ? q_comp : 0.0)
            @constraint(model, q_well[m] + pin_m - pout_m + c_net + q_shed[m] - gfg_m == sys.gas_nodes[m].Dg)
        end

        # Pipeline dynamics & Incremental PWL Weymouth (Correa-Posada & Sanchez-Martin 2015, eqs. 15-19)
        for (k, pipe) in enumerate(sys.pipelines)
            @constraint(model, q_avg[k] == 0.5 * (q_in[k] + q_out[k]))

            if use_lp
                # M_k^t = C_{1,k} * v_bar_k^t, with Chebyshev linear fit v(pi) = a_v*pi + b_v
                cp = 0.5 * pipe.C1 * a_v * PI_SCALE
                @constraint(model, M_lp[k] == cp * (pi_t[pipe.u] + pi_t[pipe.v]) + pipe.C1 * b_v)
                # Compressible pipeline mass balance (dt = 1 h)
                @constraint(model, M_lp[k] == M_prev[k] + (q_in[k] - q_out[k]))
                # Line-pack deficit below nominal operating target M_init[k]
                @constraint(model, M_def[k] >= sys.M_init[k] - M_lp[k])
            else
                @constraint(model, q_in[k] == q_out[k])
                fix(M_lp[k], 0.0; force=true)
                fix(M_def[k], 0.0; force=true)
            end

            qs, dps = pwl_Q[k], pwl_DP[k]
            @constraint(model, q_avg[k]   == qs[1]  + sum((qs[p+1]  - qs[p])  * delta_pwl[k, p] for p in 1:P_seg))
            @constraint(model, dp_weym[k] == dps[1] + sum((dps[p+1] - dps[p]) * delta_pwl[k, p] for p in 1:P_seg))
            for p in 1:(P_seg - 1)
                @constraint(model, delta_pwl[k, p+1] <= zeta_pwl[k, p])
                @constraint(model, zeta_pwl[k, p]    <= delta_pwl[k, p])
            end
            @constraint(model, pi_t[pipe.u] - pi_t[pipe.v] == dp_weym[k])
        end
    end

    # --- Objective: Minimize Weighted Joint Load Shedding (+ tiny tie-breakers) ---
    obj_expr = w_elec * sum(p_shed) + 1e-4 * sum(p_gen)
    if coupled
        obj_expr += w_gas * sum(q_shed) + 1e-4 * sum(q_well) - 1e-4 * sum(pi_t) - 2e-3 * u_comp
        if use_lp
            # Line-pack deficit shadow value omega_LP = 0.25 MW-eq/kSm^3 satisfies the operational
            # double inequality: p_comp/dM_1h (0.11) < omega_LP (0.25) < w_elec/phi_gfg (4.76).
            # Regulates line pack toward nominal M_init without over-packing or opportunistic shutdowns.
            obj_expr += 0.25 * sum(M_def)
        end
    end
    @objective(model, Min, obj_expr)

    optimize!(model)
    st = termination_status(model)
    st == MOI.OPTIMAL || error("IEF MILP failed to reach optimality: status=$st (mode=$mode)")

    dns_e = sum(value.(p_shed))
    pg_val = value.(p_gen)
    if coupled
        dns_g = sum(value.(q_shed))
        u_val = value(u_comp)
        yb_val = value(y_byp)
        v_val = [sqrt(max(0.0, PI_SCALE * value(pi_t[m]))) for m in 1:nGN]
        M_now = use_lp ? value.(M_lp) : zeros(nP)
    else
        dns_g, u_val, yb_val = 0.0, 1.0, 0.0
        v_val = zeros(nGN)
        M_now = zeros(nP)
    end

    return (DNS_e=dns_e, DNS_g=dns_g, P_g=pg_val, u_comp=u_val, y_byp=yb_val, v_node=v_val, M_now=M_now)
end

"""
    simulate_horizon(sys, line_status; mode=:coupled_lp, P_seg=4, steady_cache=nothing)

Runs T-hour causal sequential IEF simulation for a given binary line availability matrix
`line_status` (size nL x T). Uses exact topology memoization for steady-state modes
(:isolated, :coupled_nolp) and carries forward pipeline line pack M_k^t for :coupled_lp.
"""
function simulate_horizon(
    sys,
    line_status::Matrix{Int};
    mode::Symbol=:coupled_lp,
    P_seg::Int=4,
    steady_cache::Union{Nothing, Dict{Tuple{Symbol, Tuple{Vararg{Int}}}, NamedTuple}}=nothing,
)
    T = size(line_status, 2)
    nG, nGN = length(sys.gens), length(sys.gas_nodes)
    DNS_e = zeros(T)
    DNS_g = zeros(T)
    P_g = zeros(nG, T)
    u_c = ones(T)
    y_b = zeros(T)
    v_n = zeros(nGN, T)
    lp_tot = zeros(T)
    M_curr = copy(sys.M_init)

    for t in 1:T
        st_col = @view line_status[:, t]
        if mode != :coupled_lp && !isnothing(steady_cache)
            key = (mode, Tuple(st_col))
            if !haskey(steady_cache, key)
                steady_cache[key] = solve_ief_step(sys, st_col; mode=mode, P_seg=P_seg)
            end
            r = steady_cache[key]
        else
            r = solve_ief_step(sys, st_col; mode=mode, M_prev=M_curr, P_seg=P_seg)
            if mode == :coupled_lp
                M_curr = r.M_now
            end
        end
        DNS_e[t] = r.DNS_e
        DNS_g[t] = r.DNS_g
        P_g[:, t] .= r.P_g
        u_c[t] = r.u_comp
        y_b[t] = r.y_byp
        v_n[:, t] .= r.v_node
        lp_tot[t] = sum(r.M_now)
    end

    return (DNS_e=DNS_e, DNS_g=DNS_g, P_g=P_g, u_comp=u_c, y_byp=y_b, v_node=v_n, lp_total=lp_tot)
end

# =============================================================================
# SECTION 4: RESILIENCE QUANTIFICATION (Phi-Lambda-E-Pi) & SEQUENTIAL MCS
# =============================================================================

"""
    compute_phi_lambda_e_pi(DNS_e; threshold_MW=1.0)

Computes Panteli et al. (2017) IEEE TPWRS operational resilience trapezoid indices:
  - EENS [MWh]:  Accumulated Demand Not Supplied = sum(DNS_e * dt)
  - Lambda [MW]: Maximum performance degradation (peak DNS)
  - Phi [MW/h]:  Degradation rate during Phase II (-Lambda / (t_pe - t_e + 1))
  - E [h]:       Duration of severe post-disturbance degraded state (Phase III)
  - Pi [MW/h]:   Restoration rate during Phase IV (Lambda / (t_pr - t_r))
"""
function compute_phi_lambda_e_pi(DNS_e::Vector{Float64}; threshold_MW::Float64=1.0)
    T = length(DNS_e)
    EENS = sum(DNS_e)
    Lam = maximum(DNS_e)
    if Lam <= threshold_MW
        return (EENS=EENS, Lambda=Lam, Phi=0.0, E=0.0, Pi=0.0, t_e=0, t_pe=0, t_r=0, t_pr=0)
    end
    active = findall(x -> x > threshold_MW, DNS_e)
    t_e = first(active)
    high = findall(x -> x >= 0.90 * Lam, DNS_e)
    t_pe = first(high)
    t_r = last(high)
    after = findall(t -> t > t_r && DNS_e[t] <= threshold_MW, 1:T)
    t_pr = isempty(after) ? T : first(after)
    dt_deg = max(1, t_pe - t_e + 1)
    dt_res = max(1, t_pr - t_r)
    return (
        EENS=EENS, Lambda=Lam, Phi=-Lam / dt_deg,
        E=Float64(t_r - t_pe + 1), Pi=Lam / dt_res,
        t_e=t_e, t_pe=t_pe, t_r=t_r, t_pr=t_pr,
    )
end

"""
    sample_line_trajectories(rng, sys, pi_step, max_wind; T=48) -> (status, FL, RC)

Spatial-Temporal Sequential MCS state sampler (Zhang et al. 2019; Billinton & Li 1994):
  - At each hour t, an intact line fails if U ~ Uniform(0,1) < pi_step[l, t].
  - Once failed, repair begins ONLY after local gust speed drops below V_safe_repair (20 m/s),
    with repair duration T_rep ~ round(Exponential(MTTR_l)) clipped to [3, 24] h.
"""
function sample_line_trajectories(
    rng::AbstractRNG,
    sys,
    pi_step::Matrix{Float64},
    max_wind::Matrix{Float64};
    T::Int=48,
)
    nL = length(sys.lines)
    status = ones(Int, nL, T)
    failed = falses(nL)

    for l in 1:nL
        is_up = true
        rem_rep = 0
        for t in 1:T
            if is_up
                if rand(rng) < pi_step[l, t]
                    is_up = false
                    failed[l] = true
                    rem_rep = clamp(round(Int, rand(rng, Exponential(sys.lines[l].mttr))), 3, 24)
                    status[l, t] = 0
                end
            else
                status[l, t] = 0
                if max_wind[l, t] < sys.hurr.V_safe_repair
                    rem_rep -= 1
                    if rem_rep <= 0
                        is_up = true
                    end
                end
            end
        end
    end

    FL = count(failed)
    RC = sum(sys.lines[l].rc_kUSD for l in 1:nL if failed[l]; init=0.0)
    return status, FL, RC
end

"""
    run_spatial_temporal_smcs(sys; N_max=250, min_samples=50, cov_tol=0.05, T=48, seed=202505)

Executes Spatial-Temporal Sequential Monte Carlo Simulation comparing:
  - Case (A) :isolated     — Isolated Power Grid (ignores gas network)
  - Case (B) :coupled_nolp — Coupled Power-Gas WITHOUT Line Pack (steady-state Weymouth)
  - Case (C) :coupled_lp   — Coupled Power-Gas WITH Dynamic Line Pack
Stops early once sample count >= min_samples and CoV(EENS_e, Case C) <= cov_tol (Billinton & Li 1994, §5.3).
"""
function run_spatial_temporal_smcs(
    sys;
    N_max::Int=250,
    min_samples::Int=50,
    cov_tol::Float64=0.05,
    T::Int=48,
    seed::Int=202505,
)
    pi_step, pi_cum, max_wind, mean_rain = compute_hourly_line_hazard(sys; T=T)
    rng = MersenneTwister(seed)
    steady_cache = Dict{Tuple{Symbol, Tuple{Vararg{Int}}}, NamedTuple}()

    modes = (:isolated, :coupled_nolp, :coupled_lp)
    eens_e = Dict(m => Float64[] for m in modes)
    eens_g = Dict(m => Float64[] for m in modes)
    dns_acc = Dict(m => zeros(T) for m in modes)
    fl_hist = Int[]
    rc_hist = Float64[]
    comp_trips = 0

    N_run = 0
    for s in 1:N_max
        N_run = s
        st, fl, rc = sample_line_trajectories(rng, sys, pi_step, max_wind; T=T)
        push!(fl_hist, fl)
        push!(rc_hist, rc)
        if any(t -> (st[1, t] + st[3, t] + st[4, t]) == 0, 1:T)
            comp_trips += 1
        end

        if fl == 0
            for m in modes
                push!(eens_e[m], 0.0)
                push!(eens_g[m], 0.0)
            end
            continue
        end

        res_a = simulate_horizon(sys, st; mode=:isolated, steady_cache=steady_cache)
        res_b = simulate_horizon(sys, st; mode=:coupled_nolp, steady_cache=steady_cache)
        ea, eb = sum(res_a.DNS_e), sum(res_b.DNS_e)
        egb = sum(res_b.DNS_g)

        push!(eens_e[:isolated], ea);      push!(eens_g[:isolated], 0.0);     dns_acc[:isolated] .+= res_a.DNS_e
        push!(eens_e[:coupled_nolp], eb);  push!(eens_g[:coupled_nolp], egb); dns_acc[:coupled_nolp] .+= res_b.DNS_e

        # Exact equivalence check: if steady-state gas coupling is non-binding (eb == ea and egb == 0),
        # dynamic line pack produces identical zero-gas-curtailment dispatch without extra MILP solves.
        if abs(eb - ea) < 1e-3 && egb < 1e-3
            push!(eens_e[:coupled_lp], eb); push!(eens_g[:coupled_lp], egb); dns_acc[:coupled_lp] .+= res_b.DNS_e
        else
            res_c = simulate_horizon(sys, st; mode=:coupled_lp)
            push!(eens_e[:coupled_lp], sum(res_c.DNS_e))
            push!(eens_g[:coupled_lp], sum(res_c.DNS_g))
            dns_acc[:coupled_lp] .+= res_c.DNS_e
        end

        if s >= min_samples && s % 25 == 0
            mu_c = mean(eens_e[:coupled_lp])
            cov_c = std(eens_e[:coupled_lp]) / (sqrt(s) * max(1e-9, mu_c))
            @printf("  [SMCS s=%3d] EENS(C)=%7.1f MWh, CoV=%.2f%%\n", s, mu_c, 100 * cov_c)
            if cov_c <= cov_tol
                break
            end
        end
    end

    summary = Dict{Symbol, NamedTuple}()
    for m in modes
        mu = mean(eens_e[m])
        cov_m = std(eens_e[m]) / (sqrt(N_run) * max(1e-9, mu))
        dns_mean = dns_acc[m] ./ N_run
        trap = compute_phi_lambda_e_pi(dns_mean; threshold_MW=2.0)
        summary[m] = (EENS_e=mu, CoV=cov_m, EENS_g=mean(eens_g[m]), trap=trap, DNS_mean=dns_mean)
    end

    return (N=N_run, E_FL=mean(fl_hist), E_RC=mean(rc_hist),
            comp_trip_pct=100.0 * comp_trips / N_run,
            summary=summary, pi_cum=pi_cum, max_wind=max_wind)
end

# =============================================================================
# SECTION 5: MAIN DRIVER (Deterministic Case Study + SMCS + Publication Plots)
# =============================================================================

function main()
    sys = build_default_system()
    T = 48

    println("============================================================================")
    println("  RESILIENCE ASSESSMENT OF INTERDEPENDENT POWER-NATURAL GAS SYSTEMS")
    println("  6-Bus Power + 6-Node Gas Test System | Holland Hurricane + Dynamic IEF")
    println("============================================================================")

    # 1. Deterministic Canonical Scenario: Bus-2 Compressor Isolation (t=9..19h) + L5 Outage
    det_status = ones(Int, length(sys.lines), T)
    det_status[1,  8:19] .= 0  # L1 (1-2) out t=8..19
    det_status[3,  9:21] .= 0  # L3 (2-4) out t=9..21
    det_status[4,  9:23] .= 0  # L4 (2-5) out t=9..23 -> Bus 2 isolated t=9..19 (11h)
    det_status[5, 10:20] .= 0  # L5 (3-4) out t=10..20

    println("\n[1] Deterministic Hurricane Scenario (Bus-2 Isolation t=9..19h):")
    det_res = Dict{Symbol, NamedTuple}()
    for m in (:isolated, :coupled_nolp, :coupled_lp)
        r = simulate_horizon(sys, det_status; mode=m)
        det_res[m] = r
        tr = compute_phi_lambda_e_pi(r.DNS_e)
        @printf("    %-13s | EENS_e=%7.1f MWh | Lambda=%5.1f MW | Phi=%7.2f MW/h | E=%4.1f h | Pi=%6.2f MW/h\n",
                string(m), tr.EENS, tr.Lambda, tr.Phi, tr.E, tr.Pi)
    end

    # 2. Spatial-Temporal Sequential Monte Carlo Simulation (cov_tol=0.02 reproduces full N=250 benchmark)
    println("\n[2] Running Spatial-Temporal Sequential MCS (N_max=250, cov_tol=0.02)...")
    mc = run_spatial_temporal_smcs(sys; N_max=250, min_samples=50, cov_tol=0.02, T=T, seed=202505)

    @printf("\n    Infrastructure Indices (N=%d): E[FL] = %.2f lines | E[RC] = \$%.1f kUSD | C1-Trip = %.1f%%\n",
            mc.N, mc.E_FL, mc.E_RC, mc.comp_trip_pct)
    println("    Operational Resilience Indices (Expected Trapezoid):")
    for m in (:isolated, :coupled_nolp, :coupled_lp)
        s = mc.summary[m]
        @printf("    %-13s | EENS_e=%7.1f MWh (CoV=%.2f%%) | Lambda=%5.1f MW | Phi=%6.2f MW/h | E=%4.1f h | Pi=%5.2f MW/h\n",
                string(m), s.EENS_e, 100 * s.CoV, s.trap.Lambda, s.trap.Phi, s.trap.E, s.trap.Pi)
    end

    # 3. Generate Figures
    t_grid = 1:T
    p1 = plot(t_grid, 520.0 .- det_res[:isolated].DNS_e, label="Case (A) Isolated Power", lw=2.2, ls=:dash, color=:steelblue)
    plot!(p1, t_grid, 520.0 .- det_res[:coupled_nolp].DNS_e, label="Case (B) Coupled No Line Pack", lw=2.2, color=:crimson)
    plot!(p1, t_grid, 520.0 .- det_res[:coupled_lp].DNS_e, label="Case (C) Coupled With Line Pack", lw=2.5, color=:forestgreen)
    xlabel!(p1, "Time [h]"); ylabel!(p1, "Served Electric Load [MW]")
    title!(p1, "Deterministic Resilience Trapezoid: Line-Pack Buffering (4 h Delay)")

    p2 = plot(t_grid, det_res[:coupled_lp].lp_total, label="Total Line Pack M(t) [kSm3]", lw=2.4, color=:navy)
    xlabel!(p2, "Time [h]"); ylabel!(p2, "Stored Gas Line Pack [kSm3]")
    title!(p2, "Dynamic Line-Pack Depletion & Post-Repair Repressurization")

    p3 = plot(t_grid, mc.summary[:isolated].DNS_mean, label="Case (A) Isolated", lw=2.2, ls=:dash, color=:steelblue)
    plot!(p3, t_grid, mc.summary[:coupled_nolp].DNS_mean, label="Case (B) Coupled No LP", lw=2.2, color=:crimson)
    plot!(p3, t_grid, mc.summary[:coupled_lp].DNS_mean, label="Case (C) Coupled With LP", lw=2.5, color=:forestgreen)
    xlabel!(p3, "Time [h]"); ylabel!(p3, "Expected DNS(t) [MW]")
    title!(p3, "Spatial-Temporal SMCS Expected Demand Not Supplied")

    fig = plot(p1, p2, p3, layout=(3, 1), size=(900, 950))
    savefig(fig, "resilience_ief_results.png")
    println("\nSaved summary figure to resilience_ief_results.png")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
