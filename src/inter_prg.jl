include("Coupling/CanopySolver.jl")
include("Coupling/SurfaceExchange.jl")
include("Coupling/BEPSSequential.jl")

"""
    inter_prg_jl(jday, hour, lon, lat, lai, Ω, forcing, ps, state, flux, et, cache; ...)

推进 BEPS 一小时。气象、几何和光合参数每小时准备一次，物理过程按
`kstep` [s] 推进。连续调用时可复用同一站点的 `surface::SurfaceCache`。
"""
function inter_prg_jl(jday::Int, hour::Int, lon::T, lat::T, lai::T, Ω::T,
  forcing::Met, ps::ParamBEPS{T}, state::StateBEPS,
  mid_flux::Flux, mid_ET::ETFlux, cache::LeafCache;
  kstep::Float64=360.0, atol::Float64=0.02, maxn::Int=10,
  fix_sm::Bool=false, fix_Tsoil::Bool=false, fix_Ta_annual::Bool=true,
  fix_snowpack::Bool=true, Ta_annual::Float64=10.0,
  SolveSM_fn=SolveSM_BEPS, surface::SurfaceCache=SurfaceCache(), kw...) where {T}

  isfinite(kstep) && kstep > 0 || throw(ArgumentError("kstep 必须是有限正数 [s]"))
  nsub = round(Int, step / kstep)
  nsub > 0 || throw(ArgumentError("每小时至少需要一个子步，当前 kstep = $kstep s"))
  env = prepare_hour!(cache, surface, state, forcing, ps.veg, jday, hour, lon, lat, lai, Ω)
  T_bottom = fix_Ta_annual ? Ta_annual : forcing.Tair  # [°C]
  scheme = BEPSSequential(; kstep, atol, maxn, fix_sm, fix_Tsoil, fix_snowpack,
    T_bottom, SolveSM_fn)

  mid_ET.Qhc_o = state.Qhc_o
  for k in 1:nsub
    k > 1 && (state.Tsnow_p .= state.Tsnow_c)
    mid_flux.Net_Rad = advance_substep!(scheme, state, ps, env, cache, surface, mid_ET)
  end
  finish_hour!(mid_flux, mid_ET, state, cache.GPP, surface, forcing.Tair)
end

function prepare_hour!(cache, surface, state, forcing, veg, jday, hour, lon, lat, lai, Ω)
  (; Tair, RH, Rs) = forcing
  (; z_canopy_o, z_canopy_u, z_wind, g0_w, g1_w, VCmax25, N_leaf, slope_Vc) = veg
  CosZs = s_coszs(jday, hour, lat, lon)
  Vcmax_sunlit, Vcmax_shaded = VCmax(lai, Ω, CosZs, VCmax25, N_leaf, slope_Vc)
  lai_o, lai_u, stem_o, stem_u = lai2!(veg, Ω, CosZs, lai, cache.LAI, cache.PAI)
  geo = (; z_canopy_o, z_canopy_u, z_wind, Ω, lai_o, lai_u,
    pai_o=lai_o + stem_o, pai_u=lai_u + stem_u)
  biophys = (; g0_w, g1_w, Vcmax_sunlit, Vcmax_shaded)
  met = meteo_pack_jl(Tair, RH)
  precip = forcing.Prcp / step / 1000  # [mm h⁻¹] → [m s⁻¹]

  _canopy_constants!(cache, forcing, geo)
  cache.Tc_old .= Tair - 0.5
  surface.ρ_snow[] = state.ρ_snow
  surface.A_snow .= 0.0  # 无降雪时 snowpack_stage1_jl 不写覆雪面积
  surface.α_v .= Rs <= 0 ? 0.0 : veg.α_canopy_vis
  surface.α_n .= Rs <= 0 ? 0.0 : veg.α_canopy_nir
  state.z_water < 0.001 && (state.z_water = 0.0)  # [m] 仅在小时开始时处理
  clamp!(state.Tsnow_p, state.Tsnow_c, Tair)
  clamp!(state.Tsnow_c, state.Tsnow_c, Tair)
  return (; forcing, met, precip, CosZs, geo, biophys)
end

# 沿用 BEPS 末子步通量和整小时换算，避免重构时改变输出定义。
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
