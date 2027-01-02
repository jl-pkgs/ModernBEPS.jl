# see `VARS_SCALAR` and `VARS_VECTOR` for details
const DEFAULT_STATE_EXPORT = [
  :z_water, :ρ_snow, :z_snow, :r_rain_g, :f_soilwater,
  :θ, :Tsoil_c, :ETi]

# Please use `simulate` instead
# This function is only for testing the consistency between C and Julia versions,
# and will be deprecated in the future.
function beps_main(forcing::MetSeries, lai::Vector, dates;
  lon::FT=120.0, lat::FT=20.0,
  VegType::Union{AbstractString,Integer}="default",
  SoilType::Union{AbstractString,Integer}="silty_clay_loam",
  clumping::FT=0.85,
  Tsoil0::FT=2.2, θ0::FT=0.4115, z_snow0::FT=0.0,
  r_drainage::FT=0.5, r_root_decay::FT=0.95,
  VARS_STATE::Vector{Symbol}=DEFAULT_STATE_EXPORT,
  version="julia", fix_snowpack=true, fix_Ta_annual=true,
  kw...) where {FT<:AbstractFloat}

  ntime = forcing.ntime
  met = Met()
  mid_flux = Flux()
  mid_ET = ETFlux()
  cache = LeafCache()

  fluxes = FluxSeries(; ntime)
  fluxes_ET = ETSeries(; ntime)
  SF, VF = split_vars(VARS_STATE)
  states = StateSeries(SF, VF, layer, ntime)
  # states = nothing

  ## 初始化参数和状态变量
  Ta = forcing.Tair[1]

  # 使用统一的 setup 函数初始化
  VegCode = find_VegType(VegType)
  SoilCode = find_SoilType(SoilType)
  
  soil, state, params = setup_model(VegType, SoilType;
    version, Ta, Tsoil=Tsoil0, θ0, z_snow=z_snow0, r_drainage, r_root_decay, FT)
  state_n = deepcopy(state)
  theta = par2theta(params.veg; clumping, VegType=VegCode)

  Ta_annual = mean(forcing.Tair)
  # 保留与 C 版本相同的土壤水算法。
  options = if version == "julia"
    _step_options(params; fix_Ta_annual, fix_snowpack, Ta_annual, SolveSM_fn=SolveSM_BEPS)
  end
  jdays = dayofyear.(dates)
  hours = hour.(dates) .+ 1  # 转为1-based (1:24)

  for i = 1:ntime
    # add a progress
    jday = jdays[i]
    hour = hours[i]

    fill_met!(met, forcing, i) # 驱动数据
    k = ceil(Int, i / 24)
    _lai = lai[k]

    # /***** start simulation modules *****/
    if version == "julia"
      inputs = (; jday, hour, lon, lat, lai=_lai, Ω=clumping, pressure=FT(101.325),
        sai=nothing, couple_root_stress=false, pond_capacity=0.0)
      inter_prg_jl(inputs, met, params, state, mid_flux, mid_ET, cache, options)
      save_state!(states, state, i, SF, VF)
    elseif version == "c"
      inter_prg_c(jday, hour, lon, lat, _lai, clumping,
        met, theta, state, state_n, soil, mid_flux, mid_ET, cache;)
      state .= state_n # state variables
    end

    fluxes[i] = mid_flux
    fluxes_ET[i] = mid_ET
  end
  DataFrame(fluxes), DataFrame(fluxes_ET), states
end
