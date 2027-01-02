# Process switches, not calibratable parameters. Each option has one owner.
const STEP_DEFAULTS = (
  iteration = (
    atol = 0.02,                   # [°C]
    maxn = 10,
    relaxation = 0.5,
    max_temperature_step = 5.0,    # [°C]
    legacy_temperature_bounds = true,
  ),
  radiation = (
    solar_midpoint = false,
    conserve_shortwave = false,
    scatter_shortwave = false,
    longwave_transfer = :legacy,
    couple_ground_longwave = false,
  ),
  aerodynamics = (
    canopy_aerodynamic_resistance_share = 0.0,
    couple_momentum = false,
    secant_momentum = false,
    ground_resistance = :total,
  ),
  canopy = (
    canopy_air_node = false,
    heat_node = :overstory,
    ground_skin = false,
    couple_leaf_area = false,
    coupled_leaf_gas = false,
  ),
  soil = (
    fix_Ta_annual = true,
    fix_snowpack = true,
    snow_phase = false,
    soil_evap_fc = nothing,        # [m³ m⁻³]
    field_capacity = nothing,      # [m³ m⁻³]
  ),
  output = (
    mean_fluxes = false,
    gross_gpp = false,
    shared_heat_diagnostic = false,
    leaf_heat_response = :fixed,
    heat_observer = nothing,
    soil_observer = nothing,
  ),
)

# Legacy flat keywords are accepted only at the boundary. Never silently
# override a grouped option, or drop a misspelled or misplaced keyword.
function _option_group(defaults, overrides::NamedTuple, flat)
  for key in keys(overrides)
    haskey(defaults, key) || throw(ArgumentError("unexpected $key; expected one of $(keys(defaults))"))
    haskey(flat, key) && throw(ArgumentError("duplicate option: $key"))
  end
  NamedTuple{keys(defaults)}(merge(defaults, flat, overrides))
end

function _step_options(ps; kstep::Float64=360.0, SolveSM_fn=DEFAULT_SM_SOLVER,
  fix_sm::Bool=false, fix_Tsoil::Bool=false, Ta_annual::Float64=10.0,
  root_availability=nothing, fix_annual_Ta=nothing,
  iteration=(;), radiation=(;), aerodynamics=(;), canopy=(;), soil=(;), output=(;), kw...)

  flat = if isnothing(fix_annual_Ta)
    (; kw...)
  else
    haskey(kw, :fix_Ta_annual) && throw(ArgumentError("use only one spelling of fix_Ta_annual"))
    (; kw..., fix_Ta_annual=fix_annual_Ta)
  end
  for key in keys(flat)
    any(group -> haskey(group, key), STEP_DEFAULTS) ||
      throw(ArgumentError("unknown simulation option: $key"))
  end

  overrides = (; iteration, radiation, aerodynamics, canopy, soil, output)
  groups = map(STEP_DEFAULTS, overrides) do defaults, supplied
    _option_group(defaults, supplied, flat)
  end
  _check_process_options(groups, ps.veg)

  groups.iteration.maxn isa Integer || throw(ArgumentError("maxn must be an integer"))
  0 < kstep <= step || throw(ArgumentError("kstep must be in (0, 3600] seconds"))
  kloop = round(Int, step / kstep)
  groups.output.mean_fluxes && !(kloop * kstep ≈ step) &&
    throw(ArgumentError("mean_fluxes requires equal substeps spanning one hour"))

  boundary = (; fix_sm, fix_Tsoil, Ta_annual, root_availability, SolveSM_fn)
  (; kstep, kloop, boundary, groups...)
end

function _check_mode(group, key, choices)
  value = group[key]
  any(x -> x === value, choices) || throw(ArgumentError("$key=$value; expected one of $choices"))
end

function _check_process_options(groups, veg)
  (; canopy, aerodynamics, output) = groups
  implicit_air = canopy.canopy_air_node === :implicit
  shared = output.shared_heat_diagnostic
  share = aerodynamics.canopy_aerodynamic_resistance_share

  _check_mode(groups.radiation, :longwave_transfer, (:legacy, :leaf, :plant))
  _check_mode(groups.soil, :snow_phase, (false, true, :conductive))
  _check_mode(aerodynamics, :ground_resistance, (:total, :lower, :series))
  _check_mode(canopy, :canopy_air_node, (false, true, :implicit))
  _check_mode(canopy, :ground_skin, implicit_air ? (false, true, :coupled) : (false, true))
  _check_mode(output, :leaf_heat_response, shared ? (:fixed, :relaxed, :full, :moist) : (:fixed,))

  if canopy.canopy_air_node === false
    0 <= share <= 1 || throw(ArgumentError("canopy_aerodynamic_resistance_share must be in [0, 1]"))
    shared && throw(ArgumentError("shared_heat_diagnostic requires a canopy air node"))
  else
    iszero(share) || throw(ArgumentError("canopy_air_node excludes canopy_aerodynamic_resistance_share"))
  end
  if aerodynamics.secant_momentum && !(implicit_air && aerodynamics.couple_momentum)
    throw(ArgumentError("secant_momentum requires couple_momentum and canopy_air_node=:implicit"))
  end
  if !shared && canopy.ground_skin !== :coupled && canopy.heat_node !== :overstory
    throw(ArgumentError("heat_node requires shared_heat_diagnostic or ground_skin=:coupled"))
  end
  if implicit_air || output.leaf_heat_response === :moist
    isfinite(veg.b_free) && veg.b_free > 0 || throw(ArgumentError("b_free must be finite and positive"))
  end
  if canopy.coupled_leaf_gas
    implicit_air || throw(ArgumentError("coupled_leaf_gas requires canopy_air_node=:implicit"))
    veg.g0_w > 0 && veg.g1_w >= 0 && veg.VCmax25 >= 0 ||
      throw(ArgumentError("coupled_leaf_gas requires g0_w > 0, g1_w ≥ 0 and VCmax25 ≥ 0"))
  end
  nothing
end
