# Opt in with `using BEPS; include("src/SM_assimilation.jl")`.
import BEPS
using Dates: Date, DateTime, Day, Hour

const SM_ASSIM_DEFAULTS = (
    min_daily_rise=0.02, max_daily_rise=0.20, min_model_deficit=0.01, max_rain_mm=1.0,
)

_sm_assim_valid(x) = x isa Real && isfinite(x) && 0 <= x <= 1

"""
    align_daily_sm_obs(daily_sm, obs_dates, dates)

Align a layer-by-day matrix of daily mean volumetric soil moisture [m³/m³]
with hourly `DateTime`s in the same time zone. Each observation day is placed
at 00:00 the following day, never within the day being averaged. Return a
layer-by-hour `Float64` matrix filled with `NaN` elsewhere; missing or invalid
values and timestamps outside the simulation are skipped. `DateTime` labels in
`obs_dates` are interpreted as calendar dates, with one column per date.
"""
function align_daily_sm_obs(daily_sm::AbstractMatrix, obs_dates::AbstractVector,
    dates::AbstractVector{DateTime})
    size(daily_sm, 2) == length(obs_dates) ||
        throw(DimensionMismatch("daily_sm columns must match obs_dates"))
    days = Date.(obs_dates)
    allunique(days) || throw(ArgumentError("obs_dates must contain one label per day"))
    allunique(dates) || throw(ArgumentError("dates must contain unique times"))

    hour_index = Dict(t => i for (i, t) in enumerate(dates))
    aligned = fill(NaN, size(daily_sm, 1), length(dates))
    for (j, day) in enumerate(days)
        i = get(hour_index, DateTime(day + Day(1)), 0)
        i == 0 && continue
        for layer in axes(daily_sm, 1)
            x = daily_sm[layer, j]
            _sm_assim_valid(x) && (aligned[layer, i] = x)
        end
    end
    aligned
end

function _sm_assim_check_clock(dates, ntime, name)
    length(dates) == ntime || throw(DimensionMismatch("$name must match forcing.ntime"))
    all(t -> t isa DateTime && t == floor(t, Hour), dates) &&
        all(i -> dates[i] - dates[i - 1] == Hour(1), 2:ntime) ||
        throw(ArgumentError("$name must contain consecutive hourly DateTimes on the hour"))
end

function _sm_assim_little_rain(forcing, i, max_rain_mm)
    # The two adjacent daily means include the preceding 48 hours. Also screen
    # the current forcing hour: its infiltration is already set at the callback.
    rain_mm = 0.0
    for j in i-48:i
        rain = forcing.Prcp[j] # [mm] over the hourly forcing interval
        isfinite(rain) && rain >= 0 || return false
        if rain > 0 && !(forcing.Tair[j] > 0) # snow or unknown rain/snow phase
            return false
        end
        rain_mm += rain
        rain_mm <= max_rain_mm || return false
    end
    true
end

_sm_assim_has_snow(st) = st.z_snow > 0 || any(>(0), st.m_snow)

function _sm_assim_correct!(st, ps, obs, i, min_daily_rise, max_daily_rise, min_model_deficit)
    (; θ_res, θ_sat) = ps.hydraulic
    added_mm = 0.0
    for layer in 1:st.n_layer
        previous, current = obs[layer, i - 24], obs[layer, i]
        _sm_assim_valid(previous) && _sm_assim_valid(current) || continue
        rise = current - previous
        min_daily_rise <= rise <= max_daily_rise || continue
        st.Tsoil_c[layer] > 0 && st.ice_ratio[layer] == 0 || continue

        target = min(current, θ_sat[layer])
        before = st.θ[layer]
        target - before >= min_model_deficit || continue
        after = min(target, before + rise)
        after >= θ_res[layer] || continue
        st.θ[layer] = after
        st.θ_prev[layer] = after # pre-solver snapshot for the post-solver ice adjustment
        added_mm += (st.θ[layer] - before) * st.dz[layer] * 1000 # [m] → [mm]
    end
    added_mm
end

"""
    simulate_sm_assim(forcing, lai, dates; ps, state, SM_obs=nothing,
                      sm_dates=dates, SolveSM_fn=BEPS.SolveSM_BonanConservative, kwargs...)

Run `BEPS.simulate` with optional daily soil-moisture assimilation. Pass a
layer-by-hour `SM_obs` matrix [m³/m³] with daily means labelled at **the next
00:00** (see `align_daily_sm_obs`); other hours are ignored. `NaN` and `missing`
are skipped. For observations in a different time zone from the model, pass
matching hourly `DateTime`s in `sm_dates` for observation timing only.

A layer is corrected once, before the first soil-water solve of the hour, if
consecutive daily means rise by `min_daily_rise` to `max_daily_rise` (default
0.02–0.20 m³/m³) and the model is drier than the observation (capped at its
saturation bound) by at least `min_model_deficit` (0.01 m³/m³). The increase
cannot exceed the observed daily rise; skip the layer if the result would be
below the model's lower bound. No future observations are used. Frozen layers
are skipped, as are events without 48 hours of forcing history or affected by
snow, melt or ponded water. Total precipitation across the two observation
days plus the current hour must not exceed `max_rain_mm` (1 mm). Thresholds
cannot identify every in-range sensor spike or distinguish irrigation from
other unrecorded water sources.

Return the four `BEPS.simulate` results and an hourly vector of actual added
soil water [mm]. This is a state adjustment, not observed irrigation or a
surface infiltration flux. With `SM_obs=nothing` the original model is run
unchanged and the fifth result is zero. All other model options are forwarded.
"""
function simulate_sm_assim(forcing, lai, dates;
    ps, state, SM_obs::Union{Nothing,AbstractMatrix}=nothing, sm_dates=dates,
    SolveSM_fn=BEPS.DEFAULT_SM_SOLVER, kstep=360.0,
    min_daily_rise=SM_ASSIM_DEFAULTS.min_daily_rise,
    max_daily_rise=SM_ASSIM_DEFAULTS.max_daily_rise,
    min_model_deficit=SM_ASSIM_DEFAULTS.min_model_deficit,
    max_rain_mm=SM_ASSIM_DEFAULTS.max_rain_mm, kwargs...)
    ntime = forcing.ntime
    added_mm = zeros(ntime)
    if SM_obs === nothing
        result = BEPS.simulate(forcing, lai, dates; ps, state, SolveSM_fn, kstep, kwargs...)
        return (result..., added_mm)
    end

    size(SM_obs) == (state.n_layer, ntime) ||
        throw(DimensionMismatch("SM_obs must have size (state.n_layer, forcing.ntime)"))
    _sm_assim_check_clock(dates, ntime, "dates")
    sm_dates === dates || _sm_assim_check_clock(sm_dates, ntime, "sm_dates")
    0 < min_daily_rise <= max_daily_rise <= 1 && 0 < min_model_deficit <= 1 &&
        isfinite(max_rain_mm) && max_rain_mm >= 0 ||
        throw(ArgumentError("invalid soil-moisture assimilation thresholds"))
    isfinite(kstep) && 0 < kstep <= BEPS.step ||
        throw(ArgumentError("kstep must be positive and no greater than one hour"))
    nsubsteps = round(Int, BEPS.step / kstep) # same clock as inter_prg_jl

    i, substep = 1, 1
    last_wet_hour = _sm_assim_has_snow(state) || state.z_water > 1e-9 ? 1 : 0
    function solve_with_assim!(st, model, inf, dt)
        # Ponding is stored after runoff. Infiltration in excess of throughfall
        # also detects meltwater that infiltrated before ponding could be saved.
        if _sm_assim_has_snow(st) || st.z_water > 1e-9 || inf > 360000 * st.r_rain_g + 1e-9
            last_wet_hour = i
        end
        if substep == 1 && i > 48 && last_wet_hour < i - 48 &&
            sm_dates[i] == DateTime(Date(sm_dates[i])) && _sm_assim_little_rain(forcing, i, max_rain_mm)
            added_mm[i] = _sm_assim_correct!(st, model, SM_obs, i,
                min_daily_rise, max_daily_rise, min_model_deficit)
        end
        SolveSM_fn(st, model, inf, dt)
        if substep == nsubsteps
            i += 1
            substep = 1
        else
            substep += 1
        end
        nothing
    end

    result = BEPS.simulate(forcing, lai, dates;
        ps, state, SolveSM_fn=solve_with_assim!, kstep, kwargs...)
    return (result..., added_mm)
end
