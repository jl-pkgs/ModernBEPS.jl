export simulate_irrigated, simulate_site

# 仅重新分配入渗后的余水，保留土壤求解器实际接受的入渗量。
function _retain_pond!(state, capacity, dt)
    excess = state.z_water + state.runoff * dt  # [m]
    state.z_water = min(excess, capacity)
    state.runoff = max(0.0, excess - capacity) / dt  # [m s⁻¹]
    nothing
end

const DEFAULT_IRRIGATION_STEP_S = DEFAULT_BONAN_WET_STEP_S  # [s] 人工供水
# 显式关闭灌溉分段时，保留历史试验的单步水势算法。
_irrigation_solver(step) = isnothing(step) ? SolveSM_Bonan : DEFAULT_SM_SOLVER

# 站名区分共用同一植被参数表的农田和草地。
_bonan_solver(solver) = solver === SolveSM_Bonan || solver === SolveSM_BonanConservative
_auto_irrigate(site, solver) = _bonan_solver(solver) && startswith(site, "CRO_")

"""
    simulate_site(forcing, lai, dates; site, SolveSM_fn=SolveSM_BonanConservative, spinup_days=0, irrigate=true, kwargs...)

Run a ChinaFlux site with the usual four outputs. Only a Bonan solver at a CRO_ station
uses automatic irrigation when `SM_obs` is absent. Use `irrigate=false` for rainfed crops.
Grasslands may share the crop parameter table.
The irrigated ET table includes hourly net irrigation as `irrigation_mm`.
"""
function simulate_site(forcing, lai, dates; site, spinup_days=0, irrigate::Bool=true,
    irrigation_step_s=DEFAULT_IRRIGATION_STEP_S, SolveSM_fn=_irrigation_solver(irrigation_step_s), kwargs...)
    if irrigate && _auto_irrigate(site, SolveSM_fn) && isnothing(get(kwargs, :SM_obs, nothing))
        flux, et, states, caches, water = simulate_irrigated(forcing, lai, dates;
            spinup_days, irrigation_step_s, SolveSM_fn, kwargs...)
        et.irrigation_mm = water
        return flux, et, states, caches
    end
    simulate(forcing, lai, dates; SolveSM_fn, kwargs...)
end

# Keep the management rule fixed when calibrating plant water stress.
const DEFAULT_IRRIGATION_SUCTION_CM = 3300.0

function irrigation_thresholds(ps, suction_cm=DEFAULT_IRRIGATION_SUCTION_CM)
    isfinite(suction_cm) && suction_cm > 0 || throw(ArgumentError("expected positive suction [cm]"))
    (; fc, wp) = root_availability(ps)
    critical = map(1:4) do i
        θ = ModelParams.Retention_θ(-suction_cm, ps.hydraulic.layers[i])
        wp[i] < θ < fc[i] ||
            throw(ArgumentError("irrigation threshold must lie between wilting and field capacity in layer $i"))
        max(0.70 * fc[i], θ)
    end
    (; critical, fc)
end

# Use net storage over the top four layers (0–75 cm on the standard grid).
function irrigation_request(st, thresholds)
    st.z_snow <= 0 && st.z_water < 1e-6 && st.Tsoil_c[1] > 5 || return 0.0
    deficit(target) = 1000 * sum(i -> st.dz[i] * (target[i] - st.θ[i]), 1:4)  # mm
    deficit(thresholds.critical) > 0 ? deficit(thresholds.fc) : 0.0
end

# Give natural water priority. Only its net flux belongs in the pond/runoff balance.
function irrigate_bonan!(st, ps, inf, dt, rate, max_step=DEFAULT_IRRIGATION_STEP_S,
    solver=_irrigation_solver(max_step))
    offer = inf
    if rate > 0 && st.r_rain_g <= 0 && st.z_water <= 0 &&
        st.z_snow <= 0 && st.Tsoil_c[1] > 0
        (; K_sat, θ_sat, ψ_sat, b) = ps.hydraulic
        capacity = cal_infiltration(st.θ, st.dz, K_sat, θ_sat, ψ_sat, b,
            st.f_water[1], 0.0, (inf + rate) / 360000, dt)
        offer = max(inf, capacity)
    end
    if offer > inf && !isnothing(max_step)
        _bonan_substeps!(st, ps, offer, dt, max_step)
    else
        solver(st, ps, offer, dt)
    end
    added = max(0.0, st.inf - inf) * dt / 360  # cm/h → mm
    st.inf = min(st.inf, inf)
    added
end

"""
    simulate_irrigated(forcing, lai, dates; ps, state, spinup_days=0, irrigation_step_s=30, kwargs...)

Opt-in Bonan simulation for irrigated crops. Returns the four `simulate` outputs
and hourly additional infiltration [mm], not measured irrigation or gross demand.
Use contiguous hourly forcing starting at local midnight (`dates` may be UTC).
No irrigation on the first day (rain history) or during `spinup_days`.
No irrigation records, SM observations or flux data are used.

At the start of each model day, require effective LAI ≥ 0.5, previous-day rain
< 5 mm, warm (> 5 °C), snow-free, unponded topsoil and ≥ 7 days since the last
trigger. Irrigate when storage in the top four layers falls below the sum of
layer thresholds (the wetter of the management suction and 70% of field capacity).
`irrigation_suction_cm` defaults to 3300 cm, independent of `ps.ψ_min` and
the optional linear `field_capacity` stress response.
Offer the net shortfall to field capacity over 12 hours. Saturation and
infiltration capacity limit supply. Skip wet/frozen substeps; unused water
is not applied. Root compensation is optional, as in `simulate`.

The default `SolveSM_BonanConservative` conserves water during natural infiltration,
dry periods and irrigation. Use `SolveSM_fn=SolveSM_Bonan` to replay the legacy
pressure step outside irrigation. During irrigation use steps no longer than
`irrigation_step_s` [s], halving a trial step if a layer would change by more than
1% of its pore volume. For historical single-step runs, `irrigation_step_s=nothing`
selects `SolveSM_Bonan` unless a solver is specified; it is incompatible with
explicit `SolveSM_BonanConservative`.
"""
function simulate_irrigated(forcing, lai, dates; ps, state, spinup_days::Int=0,
    irrigation_suction_cm=DEFAULT_IRRIGATION_SUCTION_CM, irrigation_step_s=DEFAULT_IRRIGATION_STEP_S,
    clumping=nothing, kstep=360.0, SolveSM_fn=_irrigation_solver(irrigation_step_s), kwargs...)
    n = forcing.ntime
    length(dates) == n && length(lai) >= cld(n, 24) ||
        throw(DimensionMismatch("expected hourly dates and daily LAI"))
    all(i -> dates[i] - dates[i-1] == Hour(1), 2:n) ||
        throw(ArgumentError("irrigation requires continuous hourly forcing"))
    ps.N >= 4 && state.n_layer == ps.N || throw(ArgumentError("need at least four matching soil layers"))
    spinup_days >= 0 || throw(ArgumentError("spinup_days must be nonnegative"))
    isnothing(irrigation_step_s) || (isfinite(irrigation_step_s) && irrigation_step_s > 0) ||
        throw(ArgumentError("expected a positive irrigation step [s] or nothing"))
    haskey(kwargs, :depletion) && throw(ArgumentError("remove depletion: irrigation now uses critical storage"))
    0 < kstep <= 3600 && rem(3600, kstep) == 0 || throw(ArgumentError("kstep must divide one hour"))
    isnothing(get(kwargs, :SM_obs, nothing)) || throw(ArgumentError("SM_obs bypasses soil water dynamics"))
    isnothing(get(kwargs, :ponding_mm, nothing)) ||
        throw(ArgumentError("use simulate for ponding_mm without automatic irrigation"))
    _bonan_solver(SolveSM_fn) || throw(ArgumentError("irrigation requires a Bonan solver"))
    SolveSM_fn === SolveSM_BonanConservative && isnothing(irrigation_step_s) &&
        throw(ArgumentError("legacy irrigation is incompatible with full conservation"))

    thresholds = irrigation_thresholds(ps, irrigation_suction_cm)
    Ω = isnothing(clumping) ? ps.veg.Ω : clumping
    added = zeros(n)
    steps_per_hour = Int(3600 / kstep)
    step_index = Ref(0)
    last_event = Ref(-7)
    rate = Ref(0.0)
    function solve!(st, model, inf, dt)
        hour, sub = divrem(step_index[], steps_per_hour)  # zero-based
        step_index[] += 1
        day, local_hour = divrem(hour, 24)
        if local_hour == 0 && sub == 0
            rate[] = 0.0
            if day >= max(1, spinup_days) && day - last_event[] >= 7 &&
                Ω * lai[day+1] >= 0.5 && sum(@view forcing.Prcp[hour-23:hour]) < 5
                amount = irrigation_request(st, thresholds)
                rate[] = amount / 120  # mm over 12 hours → cm/h
                amount > 0 && (last_event[] = day)
            end
        end
        added[hour+1] += irrigate_bonan!(st, model, inf, dt, local_hour < 12 ? rate[] : 0.0,
            irrigation_step_s, SolveSM_fn)
        nothing
    end
    result = simulate(forcing, lai, dates; ps, state, clumping, kstep=Float64(kstep),
        SolveSM_fn=solve!, kwargs...)
    (result..., added)
end
