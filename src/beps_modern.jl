"""
    simulate(forcing, lai, dates; ps, state, ...)

Run BEPS simulation using the modern `ParamBEPS + StateBEPS` API.

# Arguments
- `forcing`     : `MetSeries` with hourly meteorological data
- `lai`         : daily LAI vector (length = number of days)
- `dates`       : `DateTime` vector matching `forcing` length
- `ps`          : `ParamBEPS` model parameters
- `state`       : `StateBEPS` initial state (copied internally, external value unchanged)
- `lon`, `lat`  : longitude and latitude [°]
- `pressure`    : surface air pressure [kPa], scalar or hourly vector (default 101.325)
- `field_capacity`: optional soil water content [m³ m⁻³] for a linear stress ramp
                    from wilting to half the available water. Omit for matric stress.
- `clumping`    : optional canopy clumping-index override; defaults to `ps.veg.Ω`
- `SM_obs`      : hourly soil moisture [m³/m³], `nlayer × ntime` matrix. Prescribing θ
                  updates pressure head ψ [cm] and skips the soil water solver.
- `TS_obs`      : hourly soil temperature [°C], `nlayer × ntime` matrix. Prescribed
                  temperatures drive all substeps. Ice fraction follows `get_ice_ratio`
                  (zero for dry layers) without changing the prescribed temperatures.
- `VARS_STATE` : state variables to save (default `DEFAULT_STATE_EXPORT`)
- `VARS_CACHE` : `LeafCache` variables to save (default `DEFAULT_CACHE_EXPORT`)
- `legacy_temperature_bounds`: retain calibrated leaf-temperature bounds `[-3, +5]°C`
                               (default `true`); `false` enables damped unconstrained updates
- `relaxation` : damping factor used when `legacy_temperature_bounds=false` (default `0.5`)
- `max_temperature_step`: trust-region limit per leaf-temperature update [°C] (default `5`)
- `ground_skin`: close the snow-free surface energy balance against the centre
                 of soil layer 1, without a separate skin heat store (default `false`)
- `conserve_shortwave`: partition the incident beam and diffuse flux once across
                        both plant layers and the ground (default `false`)
- `scatter_shortwave`: redistribute intercepted beam within each plant layer;
                       implies `conserve_shortwave` (default `false`)
- `gross_gpp`: report gross assimilation in GPP and the leaf assimilation cache;
               stomata still use net assimilation (default `false` for C parity)
- `mean_fluxes`: average radiation, heat, water and carbon rates over equal substeps
                 instead of using the last one; state and cache stay instantaneous
                 (default `false`)
- `couple_ground_longwave`: use the previous substep surface temperature in ground
                            longwave radiation (experimental; default `false`)
- `canopy_aerodynamic_resistance_share`: fraction of canopy area sharing aerodynamic
                                          resistance (experimental; default `0`)
- `canopy_air_node`: solve one canopy-air temperature and vapour-pressure node
                      (experimental; default `false`)
- `shared_heat_diagnostic`: diagnose leaf and ground sensible heat through one
                            steady canopy-air node. Requires `canopy_air_node=true`;
                            leaves prognostic state, ET and GPP unchanged (default `false`).
- `heat_node`: place the shared diagnostic node at `:overstory` (default),
               `:understory`, or the interlayer resistance `:midpoint`.
               Total ground-to-reference resistance is unchanged.
- `leaf_heat_response`: keep layer temperatures fixed (`:fixed`, default), or
                        diagnose one linearized energy step at the shared node
                        with the solver's relaxation (`:relaxed`) or without damping
                        (`:full`). Neither step updates model state or water fluxes.

Aerodynamic calibration parameters are managed by `ModelParams` under
`ps.veg`: `kB_inv`, `rb_scale`, and `ra_g_min`.

# Returns
`(df_flux, df_ET, states, caches)` — hourly flux DataFrames, a `StateSeries`,
and a `CacheSeries`
"""
function simulate(forcing::MetSeries, lai::Vector, dates::AbstractVector;
  ps::ParamBEPS, state::StateBEPS,
  lon::FT=120.0, lat::FT=20.0,
  pressure::Union{Real, AbstractVector}=101.325,
  clumping::Union{Nothing, Real}=nothing,
  kstep::Float64=360.0,
  fix_snowpack=true, fix_annual_Ta=true,
  SolveSM_fn=SolveSM_BEPS,
  SM_obs::Union{Nothing, AbstractMatrix}=nothing,
  TS_obs::Union{Nothing, AbstractMatrix}=nothing,
  VARS_STATE::Vector{Symbol}=DEFAULT_STATE_EXPORT,
  VARS_CACHE::Vector{Symbol}=DEFAULT_CACHE_EXPORT, kw...) where {FT<:AbstractFloat}

  state = deepcopy(state) # 避免外部状态被修改
  met = Met()
  mid_flux = Flux()
  mid_ET = ETFlux()
  cache = LeafCache()

  ntime = forcing.ntime
  pressure isa AbstractVector && length(pressure) != ntime &&
    throw(DimensionMismatch("pressure length must equal forcing.ntime"))
  fluxes = FluxSeries(; ntime)
  fluxes_ET = ETSeries(; ntime)

  SF, VF = split_vars(VARS_STATE)
  states = StateSeries(SF, VF, layer, ntime)

  CF = split_cache_vars(VARS_CACHE)
  caches = CacheSeries(CF, 4, ntime)

  Ta_annual = mean(forcing.Tair)
  jdays = dayofyear.(dates)
  hours = hour.(dates)

  fix_sm = SM_obs !== nothing
  fix_Tsoil = TS_obs !== nothing
  fix_Tsoil && size(TS_obs) != (state.n_layer, ntime) &&
    throw(DimensionMismatch("TS_obs must have size (state.n_layer, forcing.ntime)"))

  Ω = FT(isnothing(clumping) ? ps.veg.Ω : clumping)
  0 < Ω <= 1 || throw(ArgumentError("clumping must be within (0, 1], got $Ω"))
  for i = 1:ntime
    jday = jdays[i]
    hour = hours[i]

    if fix_sm
      state.θ_prev .= state.θ
      state.θ[1:ps.N] .= @view SM_obs[:, i]
      fix_Tsoil || _rescale_ice_ratio!(state)
      profile = ps.hydraulic.profile
      for j in 1:ps.N
        state.ψ[j] = ModelParams.Retention_ψ(state.θ[j], profile[j])
      end
    end
    if fix_Tsoil
      state.Tsoil_c[1:state.n_layer] .= @view TS_obs[:, i]
    end

    fill_met!(met, forcing, i) # 驱动数据
    k = ceil(Int, i / 24)
    _lai = lai[k]

    pressure_i = FT(pressure isa Real ? pressure : pressure[i])
    20 <= pressure_i <= 120 || throw(ArgumentError(
      "pressure must be in kPa and within [20, 120], got $pressure_i"))
    inter_prg_jl(jday, hour, lon, lat, _lai, Ω,
      met, ps, state, mid_flux, mid_ET, cache; kstep,
      fix_snowpack, fix_annual_Ta, Ta_annual, fix_sm, fix_Tsoil,
      pressure=pressure_i, SolveSM_fn, kw...)

    fluxes[i] = mid_flux
    fluxes_ET[i] = mid_ET
    save_state!(states, state, i, SF, VF)
    save_cache!(caches, cache, i, CF)
  end
  DataFrame(fluxes), DataFrame(fluxes_ET), states, caches
end

beps_modern(args...; kwargs...) = simulate(args...; kwargs...)


export simulate, beps_modern
