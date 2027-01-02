"""
    simulate(forcing, lai, dates; ps, state, ...)

Run BEPS simulation using the modern `ParamBEPS + StateBEPS` API.

Group process options in named tuples: `iteration=(maxn=40,)`,
`radiation=(solar_midpoint=true,)`, `aerodynamics=(couple_momentum=true,)`,
`canopy=(canopy_air_node=:implicit,)`, `soil=(snow_phase=true,)`,
`output=(mean_fluxes=true,)`. Flat keywords remain valid; do not specify
the same key twice. See `BEPS.STEP_DEFAULTS` and docs/manual/inter_prg.typ.

# Drivers and state
- `forcing`     : `MetSeries` with hourly meteorological data
- `lai`         : daily LAI vector (length = number of days)
- `dates`       : `DateTime` vector matching `forcing` length
- `ps`          : `ParamBEPS` model parameters
- `state`       : `StateBEPS` initial state (copied internally, external value unchanged)
- `lon`, `lat`  : longitude and latitude [°]
- `pressure`    : surface air pressure [kPa], scalar or hourly vector (default 101.325)
- `clumping`    : optional canopy clumping-index override; defaults to `ps.veg.Ω`
- `sai`         : daily (overstory, understory) stem area indices [m² m⁻²], aligned
                  with `lai`. Omit to retain 20% of each layer's maximum LAI.

# Time step, water management and observations
- `kstep`: soil and canopy substep [s] (default 360). Use an exact divisor of 3600.
- `SolveSM_fn`  : `SolveSM_BonanConservative` by default. Use `SolveSM_Bonan` for the legacy pressure step or `SolveSM_BEPS` for the original explicit solver.
  `simulate` does not enable automatic irrigation. `SM_obs` bypasses the soil solver.
- `root_availability`: optional Campbell thresholds from `BEPS.root_availability(ps)`
                       for redistributing transpiration among soil layers.
- `root_stress_mask`: optional daily Boolean vector, aligned with `lai`. On true
                      days use the redistributed uptake weights for canopy stress
                      as well. Requires `root_availability`; omitted by default.
- `ponding_mm`: optional daily surface-water management, one named tuple per LAI
                day, with `0 ≤ trigger ≤ target ≤ capacity` [mm]. A zero capacity
                uses normal drainage. With a positive capacity, retain excess
                water after infiltration and discharge only overflow. On the first
                hour of each LAI day, refill below the trigger to the target
                if snow-free and unfrozen. The ET table reports gross surface
                input as `pond_fill_mm` [mm per hour]. No standing-water heat
                storage or heat import is included. See the paddy sensitivity study.
- `SM_obs`      : hourly soil moisture [m³/m³], `nlayer × ntime` matrix. Prescribing θ
                  updates pressure head ψ [cm] and skips the soil water solver.
- `TS_obs`      : hourly soil temperature [°C], `nlayer × ntime` matrix. Prescribed
                  temperatures drive all substeps. Ice fraction follows `get_ice_ratio`
                  (zero for dry layers) without changing the prescribed temperatures.
- `VARS_STATE` : state variables to save (default `DEFAULT_STATE_EXPORT`)
- `VARS_CACHE` : `LeafCache` variables to save (default `DEFAULT_CACHE_EXPORT`)

# Process options

## `iteration`
- `atol`: temperature convergence tolerance [°C] (default 0.02).
- `maxn`: maximum canopy iterations per substep (default 10).
- `relaxation` : damping factor for the air node, implicit leaf updates and unbounded
                 sequential leaf updates (default `0.5`)
- `max_temperature_step`: trust-region limit per leaf-temperature update [°C] (default `5`)
- `legacy_temperature_bounds`: retain calibrated leaf-temperature bounds `[-3, +5]°C`
                               (default `true`); `false` enables damped unconstrained updates

## `radiation`
- `solar_midpoint`: use the centre of each hourly interval for solar geometry when
                    UTC timestamps denote its start. Leaves meteorological values,
                    LAI day boundaries and output timestamps unchanged (default `false`).
- `conserve_shortwave`: partition the incident beam and diffuse flux once across
                        both plant layers and the ground (default `false`)
- `scatter_shortwave`: redistribute intercepted beam within each plant layer;
                       implies `conserve_shortwave` (default `false`)
- `longwave_transfer`: `:legacy` retains the original longwave partition. The optional
                       two-layer diffuse calculation conserves longwave energy,
                       including interlayer reflections. `:leaf` uses green leaf
                       area for attenuation and `:plant` includes stems.
- `couple_ground_longwave`: use the previous substep surface temperature in ground
                            longwave radiation (experimental; default `false`)

## `aerodynamics`
- `canopy_aerodynamic_resistance_share`: area exponent in [0, 1] for sharing aerodynamic
  resistance (default 0). Must be zero when a canopy air node is used.
- `couple_momentum`: update friction velocity and Monin–Obukhov stability
                    together for the aerodynamic path (experimental, default
                    `false`). Leaf boundary resistances keep the neutral profile.
- `secant_momentum`: damp oscillations of the H input to stability with a
                    bounded secant step. Requires `couple_momentum=true` and
                    `canopy_air_node=:implicit`. Also checks the unrelaxed H
                    residual against max(0.1 W m⁻², ρ cp atol / R_air).
- `ground_resistance`: apply `ra_g_min` [s m⁻¹] as the minimum for the full
  ground-to-reference path (`:total`, default) or only the segment below
  the understory (`:lower`). With `:series` it is an added resistance
  at the ground surface. All use the original calm-wind fallback.

Aerodynamic calibration parameters are managed by `ModelParams` under
`ps.veg`: `kB_inv`, `rb_scale`, `ra_g_min`, and `b_free` (natural convection,
rough-surface default 0.0038 m s⁻¹ K⁻¹ᐟ³, experimental nodes only).

## `canopy`
- `canopy_air_node` (experimental): `false` (default) uses reference air, `true`
  iterates canopy temperature and vapour pressure sequentially. `:implicit` solves the
  two balances together with four leaf temperatures at each iteration. It uses LAI
  for transpiration and PAI for heat and interception regardless of `couple_leaf_area`.
  It can change ET, GPP and soil state. Use `maxn=40` for a tighter iteration
  check than the historical ten iterations, and monitor `converged` with `heat_observer`.
- `heat_node`: place the shared diagnostic node at `:overstory` (default),
  `:understory`, or the interlayer resistance `:midpoint`. The experimental
  `:distributed` node averages the exponential resistance profile assuming
  uniform heat sources between canopy heights. It avoids placing the air
  node at the soil surface when `z_canopy_u == 0`. All four options retain
  the total wind-driven resistance from the ground to the reference height.
- `ground_skin`: close the snow-free surface energy balance against the centre
                 of soil layer 1, without a separate skin heat store (default `false`).
  `:coupled` requires `canopy_air_node=:implicit` and joins the snow-free skin
  temperature and evaporation to the canopy air balances at `heat_node`. Pond evaporation
  is limited by the water present at the start of the substep. Snow keeps the original
  surface solver. With `couple_ground_longwave=true`, the snow-free skin also feeds
  back to longwave radiation during iteration.
- `couple_leaf_area`: weight stomatal water loss by green area in the leaf energy
                      iteration, retaining wet exchange on all plant area (default false).
- `coupled_leaf_gas` (experimental, default `false`): with `canopy_air_node=:implicit`,
  evaluate photosynthetic rates at each leaf temperature. Solve dry-leaf surface
  humidity, conductance and assimilation at a common intercellular CO₂ concentration
  for all rate limitations on that leaf. This changes ET, GPP and soil state.

## `soil`
- `fix_Ta_annual`: use the forcing-period mean air temperature for the deep boundary
  (default true). The flat alias `fix_annual_Ta` is also accepted.
- `fix_snowpack`: retain snow density across substeps (default true); false replays the legacy reset.
- `snow_phase`: apply latent heat to the active snow layer above 2 cm and
                retain its post-melt temperature (default false). Use `:conductive`
                to also exchange heat at the snow–soil interface for depths >5 cm.
- `soil_evap_fc`: optional surface field capacity [m³ m⁻³]. Scale soil evaporation
                  resistance by available water instead of saturation. Independent
                  of root stress and the soil water solver.
- `field_capacity`: optional soil water content [m³ m⁻³] for a linear stress ramp
                    from wilting to half the available water. Omit for matric stress.

## `output`
- `mean_fluxes`: average radiation, heat, water and carbon rates over equal substeps
                 instead of using the last one; state and cache stay instantaneous
                 (default `false`)
- `gross_gpp`: report gross assimilation in GPP and the leaf assimilation cache;
               stomata still use net assimilation (default `false` for C parity)
- `shared_heat_diagnostic`: diagnose H at one steady leaf–ground air node (default
  `false`). Requires `canopy_air_node=true` or `:implicit`. The diagnostic itself
  leaves the prognostic state, ET, GPP and net radiation unchanged.
- `leaf_heat_response`: `:fixed` (default) holds leaf temperatures fixed.
  `:relaxed` and `:full` make a damped or full linearized layer temperature update.
  `:moist` solves temperature and vapour pressure with sunlit and shaded leaves
  in each layer and a fixed ground evaporation rate. It respects
  `legacy_temperature_bounds` and limits vapour pressure to saturation.
  Temperature limits may leave a leaf energy residual. The reconstructed latent
  flux is internal to the H diagnostic and does not replace the model's LH.
  Both `:implicit` and `:moist` use the greater of wind-driven and buoyant exchange
  at their respective nodes. Only the common path changes. The `:moist` diagnostic
  solves the effective resistance using its own virtual temperature difference.
- `heat_observer`: optional callback on each substep sampled for output (all substeps
  with `mean_fluxes=true`, otherwise the final one). Receives an immutable snapshot
  with iteration count and convergence, heat fluxes [W m⁻²], canopy temperature [°C],
  vapour pressure [kPa], and the `:moist` inputs and solution when applicable.
  `H_leaves`, `H_surface` and `H_can_air` precede the shared diagnostic.
  When `surface_coupled` is true, `H_can_air` also includes surface exchange.
  `Ho`, `Hu`, `Hg` and `H_top` refer to the output. Absent nodes have value `nothing`.
- `soil_observer` : optional `f(state, dt_seconds)` after each soil update. Read the state in place
  without changing or retaining it. In irrigated runs `state.inf` excludes `et.irrigation_mm`.

# Returns
`(df_flux, df_ET, states, caches)` — hourly flux DataFrames, a `StateSeries`,
and a `CacheSeries`
"""
function simulate(forcing::MetSeries, lai::Vector, dates::AbstractVector;
  ps::ParamBEPS, state::StateBEPS,
  lon::FT=120.0, lat::FT=20.0,
  pressure::Union{Real, AbstractVector}=101.325,
  clumping::Union{Nothing, Real}=nothing,
  sai::Union{Nothing, AbstractVector{NTuple{2,FT}}}=nothing,
  kstep::Float64=360.0,
  SolveSM_fn=DEFAULT_SM_SOLVER, ponding_mm=nothing,
  iteration=(;), radiation=(;), aerodynamics=(;), canopy=(;), soil=(;), output=(;),
  root_availability=nothing, root_stress_mask::Union{Nothing,AbstractVector{Bool}}=nothing,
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
  if !isnothing(root_stress_mask)
    isnothing(root_availability) && throw(ArgumentError("root_stress_mask requires root_availability"))
    length(root_stress_mask) == length(lai) ||
      throw(DimensionMismatch("root_stress_mask must match daily lai"))
  end
  if !isnothing(sai)
    length(sai) == length(lai) || throw(DimensionMismatch("sai must match daily lai"))
    all(pair -> all(x -> isfinite(x) && x >= 0, pair), sai) ||
      throw(ArgumentError("stem areas must be finite and nonnegative"))
  end
  pond_fill = if !isnothing(ponding_mm)
    isnothing(SM_obs) || throw(ArgumentError("ponding_mm requires simulated soil moisture"))
    length(ponding_mm) == length(lai) == cld(ntime, 24) && length(dates) == ntime ||
      throw(DimensionMismatch("ponding_mm must match daily LAI and hourly forcing"))
    all(i -> dates[i] - dates[i-1] == Hour(1), 2:ntime) ||
      throw(ArgumentError("ponding_mm requires continuous hourly forcing"))
    for rule in ponding_mm
      0 <= rule.trigger <= rule.target <= rule.capacity && isfinite(rule.capacity) ||
        throw(ArgumentError("expected 0 ≤ trigger ≤ target ≤ capacity [mm]"))
    end
    zeros(FT, ntime)
  end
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

  options = _step_options(ps; kw..., kstep, SolveSM_fn, root_availability,
    fix_sm, fix_Tsoil, Ta_annual, iteration, radiation, aerodynamics, canopy, soil, output)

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
    pond_capacity = 0.0  # [m]
    if !isnothing(ponding_mm)
      rule = ponding_mm[k]
      pond_capacity = rule.capacity / 1000
      if mod(i - 1, 24) == 0 && state.z_water < rule.trigger / 1000 &&
         state.z_snow <= 0 && state.Tsoil_c[1] > 0
        pond_fill[i] = rule.target - 1000 * state.z_water
        state.z_water = rule.target / 1000
      end
    end
    inputs = (; jday, hour, lon, lat, lai=_lai, Ω, pressure=pressure_i, pond_capacity,
      sai=isnothing(sai) ? nothing : sai[k],
      couple_root_stress=!isnothing(root_stress_mask) && root_stress_mask[k])
    inter_prg_jl(inputs, met, ps, state, mid_flux, mid_ET, cache, options)

    fluxes[i] = mid_flux
    fluxes_ET[i] = mid_ET
    save_state!(states, state, i, SF, VF)
    save_cache!(caches, cache, i, CF)
  end
  et = DataFrame(fluxes_ET)
  isnothing(pond_fill) || (et.pond_fill_mm = pond_fill)
  DataFrame(fluxes), et, states, caches
end

beps_modern(args...; kwargs...) = simulate(args...; kwargs...)


export simulate, beps_modern
