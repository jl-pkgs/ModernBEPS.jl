include("Coupling/CanopyRadiation.jl")
include("Coupling/CanopySolver.jl")
include("Coupling/SurfaceExchange.jl")

"""
    inter_prg_jl(jday, hour, lon, lat, lai, Ω, forcing, ps, state, flux, et, leaf; ...)

推进 BEPS 一小时。气象、几何和光合参数每小时准备一次。
子步数按 `round(Int, 3600 / kstep)` 计算，建议选用能整除 3600 s 的步长。
连续调用时可复用同一站点的 `surface::SurfaceCache`。
`canopy_energy=:legacy` 沿用原方案，`:conservative` 使用守恒辐射与叶温求解。
"""
@inline function inter_prg_jl(args...; canopy_energy::Symbol=:legacy, kw...)
  _inter_prg_jl(_energy_mode(canopy_energy), args...; kw...)
end

# 每小时分派一次，子步内的几何参数与求解方式保持类型稳定。
function _inter_prg_jl(mode::Val, jday::Int, hour::Int, lon::T, lat::T, lai::T, Ω::T,
  forcing::Met, ps::ParamBEPS{T}, state::StateBEPS,
  flux::Flux, et::ETFlux, leaf::LeafCache;
  kstep::Float64=360.0, atol::Float64=0.02, maxn::Int=10,
  fix_sm::Bool=false, fix_Tsoil::Bool=false, fix_Ta_annual::Bool=true,
  fix_snowpack::Bool=true, Ta_annual::Float64=10.0,
  SolveSM_fn=SolveSM_BEPS, surface::SurfaceCache=SurfaceCache(), kw...) where {T}

  isfinite(kstep) && kstep > 0 || throw(ArgumentError("kstep 必须是有限正数 [s]"))
  nsub = round(Int, step / kstep)
  nsub > 0 || throw(ArgumentError("每小时至少需要一个子步，当前 kstep = $kstep s"))

  env = prepare_hour!(leaf, surface, state, forcing, ps.veg, jday, hour, lon, lat, lai, Ω, mode)
  T_bottom = fix_Ta_annual ? Ta_annual : forcing.Tair  # [°C]
  et.Qhc_o = state.Qhc_o  # 首个子步沿用上一小时末的上层冠层感热 [W m⁻²]

  for k in 1:nsub
    k > 1 && (state.Tsnow_p .= state.Tsnow_c)
    flux.Net_Rad = advance_substep!(state, et, leaf, surface, ps, env, kstep;
      atol, maxn, fix_snowpack, T_bottom, fix_Tsoil, fix_sm, SolveSM_fn)
  end
  finish_hour!(flux, et, state, leaf.GPP, surface, forcing.Tair)
end

# 按求解器类型 F 编译，避免每个子步转发 SolveSM_fn 时分配内存。
function advance_substep!(state, et, leaf, surface, ps, env, kstep;
  atol, maxn, fix_snowpack, T_bottom, fix_Tsoil, fix_sm, SolveSM_fn::F) where {F}
  (; forcing, met) = env
  (; Tair, RH) = forcing

  # 穿透雨 [m s⁻¹] 在本子步参与入渗。
  state.r_rain_g = intercept_precipitation!(state, surface, env, kstep, fix_snowpack)
  ground_albedo!(surface, state.θ_prev, ps.hydraulic, ps.veg)
  soil_water_factor_v2(state, ps; Tsoil=fix_Tsoil ? state.Tsoil_c : state.Tsoil_p)
  f_soilwater = min(state.f_soilwater, 1.0)

  canopy = canopy_exchange!(leaf, surface, env, et.Qhc_o, f_soilwater; atol, maxn)
  canopy_water!(state, et, leaf, surface, env, kstep)

  # 地表能量平衡给出土壤热传导的上边界通量 [W m⁻²]。
  state.G[1] = ground_exchange!(state, et, surface, ps, forcing, canopy, kstep; fix_Tsoil)
  melt_snow!(state, surface, Tair, kstep)

  # 上层感热反馈到下一子步。只有原方案对输出感热额外限幅。
  et.Qhc_o, et.Qhc_u, et.Qhg = sensible_heat_jl(leaf.Tc_new, state.Tsnow_c.T_surf,
    Tair, RH, leaf.Gh, canopy.Gheat_g, leaf.PAI; met, limit=isnothing(env.geometry))

  UpdateHeatFlux(state, T_bottom, kstep; fix_Tsoil)
  Root_Water_Uptake(state, et.Trans_o, et.Trans_u, et.Evap_soil)
  UpdateSoilMoisture(state, ps, kstep; fix_sm, SolveSM_fn)
  return canopy.Net_Rad
end

function prepare_hour!(leaf, surface, state, forcing, veg, jday, hour, lon, lat, lai, Ω,
  ::Val{mode}=Val(:legacy)) where {mode}
  (; Tair, RH, Rs) = forcing
  (; z_canopy_o, z_canopy_u, z_wind, g0_w, g1_w, VCmax25, N_leaf, slope_Vc) = veg
  CosZs = s_coszs(jday, hour, lat, lon)
  Vcmax_sunlit, Vcmax_shaded = VCmax(lai, Ω, CosZs, VCmax25, N_leaf, slope_Vc)
  lai_o, lai_u, stem_o, stem_u = _canopy_areas(veg, lai)
  if mode == :legacy
    lai2!(Ω, CosZs, stem_o, stem_u, lai_o, lai_u, leaf.LAI, leaf.PAI)
  elseif !veg.has_understory
    lai_u, stem_u = 0.0, 0.0
  end
  geo = (; z_canopy_o, z_canopy_u, z_wind, Ω, lai_o, lai_u,
    pai_o=lai_o + stem_o, pai_u=lai_u + stem_u)
  geometry = mode == :conservative ? _canopy_geometry!(leaf, geo, CosZs) : nothing
  biophys = (; g0_w, g1_w, Vcmax_sunlit, Vcmax_shaded)
  met = meteo_pack_jl(Tair, RH)
  sky = _longwave_forcing(Tair, RH, lai_o, lai_u, Ω, forcing.Rln_in)
  precip = forcing.Prcp / step / 1000  # [mm h⁻¹] → [m s⁻¹]

  _canopy_constants!(leaf, forcing, geo)
  leaf.Tc_old .= Tair - 0.5
  surface.ρ_snow[] = state.ρ_snow
  surface.A_snow .= 0.0  # Tair ≥ 0 °C 时 snowpack_stage1_jl 不写覆雪面积
  surface.α_v .= Rs <= 0 ? 0.0 : veg.α_canopy_vis
  surface.α_n .= Rs <= 0 ? 0.0 : veg.α_canopy_nir
  state.z_water < 0.001 && (state.z_water = 0.0)  # [m] 仅在小时开始时处理
  clamp!(state.Tsnow_p, state.Tsnow_c, Tair)
  clamp!(state.Tsnow_c, state.Tsnow_c, Tair)
  return (; forcing, met, precip, CosZs, geo, biophys, sky, geometry)
end

# BEPS 用末子步的瞬时速率换算整小时 ET 和 GPP。
function finish_hour!(flux, et, state, GPP, surface, Tair)
  state.Qhc_o = et.Qhc_o
  state.ρ_snow = surface.ρ_snow[]
  update_ET!(et, flux, Tair)
  flux.gpp_o_sunlit = GPP.o_sunlit
  flux.gpp_u_sunlit = GPP.u_sunlit
  flux.gpp_o_shaded = GPP.o_shaded
  flux.gpp_u_shaded = GPP.u_shaded
  rate = GPP.o_sunlit + GPP.o_shaded + GPP.u_sunlit + GPP.u_shaded
  flux.GPP = rate * 12 * step * 1e-6  # [μmol m⁻² s⁻¹] → [gC m⁻²]
  flux.z_water = state.z_water
  flux.inf = state.inf
  flux.z_snow = state.z_snow
  flux.ρ_snow = state.ρ_snow
  return nothing
end
