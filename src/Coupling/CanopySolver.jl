@inline function _energy_mode(mode)
  mode === :legacy && return Val(:legacy)
  mode === :conservative && return Val(:conservative)
  throw(ArgumentError("unknown canopy_energy: $mode"))
end

# 地面净辐射 [W m⁻²]、传热导度 [m s⁻¹]、下层冠温 [°C] 和总净辐射 [W m⁻²]。
function canopy_exchange!(leaf, surface, env, H_canopy_o, f_soilwater; atol, maxn)
  (; A_snow, Tc) = surface
  (; lai_o, lai_u) = env.geo
  perc_snow_o = lai_o > 0 ? A_snow.o / lai_o / 2 : 0.0
  perc_snow_u = lai_u > 0 ? A_snow.u / lai_u / 2 : 0.0
  Tc.g = env.forcing.Tair

  radiation = _prepare_canopy!(leaf, env, surface, perc_snow_o, perc_snow_u)
  Rn_o, Rn_u, Rn_g, ra_g, _ = _iterate_canopy!(leaf, env, surface, radiation,
    H_canopy_o, f_soilwater; atol, maxn)
  return (; Rn_g, Gheat_g=1 / ra_g, Tc_u=Tc.u, Net_Rad=Rn_o + Rn_u + Rn_g)
end

function _iterate_canopy!(leaf, env, surface, radiation, H_canopy_o, f_soilwater; atol, maxn)
  (; Tc_old, Tc_new) = leaf

  n_iter = 0
  while true
    n_iter += 1
    aero = _canopy_aerodynamics!(leaf, env.geo, H_canopy_o)
    Rn_o, Rn_u, Rn_g = _canopy_longwave!(leaf, surface.Tc, env, radiation)
    _leaf_gas_exchange!(leaf, env, aero, f_soilwater, radiation.is_daytime)
    H_canopy_o = _canopy_temperature!(leaf, env, surface)

    converged = all(i -> abs(Tc_new[i] - Tc_old[i]) < atol, eachindex(Tc_old))
    if converged || n_iter > maxn
      leaf.canopy_converged = converged
      if !isnothing(env.geometry)
        # 稳定度反馈未收敛时固定最后一轮导度，单独求解辐射和叶温。
        if !converged
          H_canopy_o = _finish_temperature!(leaf, env, surface, radiation, atol)
        end
        Tc_old .= Tc_new
        Rn_o, Rn_u, Rn_g = _canopy_longwave!(leaf, surface.Tc, env, radiation)
      end
      !converged && (Tc_old .= env.forcing.Tair)
      multiply!(leaf.GPP, leaf.Ac, leaf.LAI)
      leaf.Rn_g = Rn_g
      return Rn_o, Rn_u, Rn_g, aero.ra_g, H_canopy_o
    end
    Tc_old .= Tc_new
  end
end

function _finish_temperature!(leaf, env, surface, radiation, atol)
  (; Tc_old, Tc_new) = leaf
  H = 0.0
  for _ in 1:10
    Tc_old .= Tc_new
    _canopy_longwave!(leaf, surface.Tc, env, radiation)
    H = _canopy_temperature!(leaf, env, surface)
    all(i -> abs(Tc_new[i] - Tc_old[i]) < atol, eachindex(Tc_old)) && break
  end
  return H
end

function _canopy_constants!(leaf, forcing, geo)
  (; z_canopy_o, z_canopy_u, z_wind, Ω, pai_o) = geo
  (; Tair, Uz) = forcing
  T_leaf_K = Tair + 273.13  # [K] 沿用 BEPS 用气温近似叶温的计算
  PhotoConsts!(leaf.pc, T_leaf_K)
  AeroConsts!(leaf.ac, z_canopy_o, z_canopy_u, z_wind, Ω, Tair, Uz, pai_o)
  return nothing
end

# 覆雪和地表反照率随子步变化，短波辐射在叶温迭代前更新一次。
function _prepare_canopy!(leaf, env, surface, perc_snow_o, perc_snow_u)
  (; forcing, geo, CosZs) = env
  (; PAI, Ci_old, Gs_old, Gs_new, Ac, Ci_new, Cs_new, Cs_old) = leaf
  (; Rs) = forcing
  (; Ω, lai_o, lai_u, pai_o, pai_u) = geo
  (; frac_snow, α_v_sw, α_n_sw, α_v, α_n) = surface

  PAI_o_sum = PAI.o_sunlit + PAI.o_shaded
  PAI_u_sum = PAI.u_sunlit + PAI.u_shaded
  if isnothing(env.geometry)
    Rns_o, Rns_u, Rns_g = netRadiation_SW!(Rs, CosZs, lai_o, lai_u, pai_o, pai_u, PAI, Ω,
      α_v_sw[], α_n_sw[], α_v, α_n,
      perc_snow_o, perc_snow_u, frac_snow.g, leaf.Rns, leaf.Ra)
  else
    sw = _canopy_shortwave!(leaf, env, surface, perc_snow_o, perc_snow_u)
    Rns_o, Rns_u, Rns_g = sw.o, sw.u, sw.g
  end

  Ci_old .= 0.7 * CO2_air
  is_daytime = CosZs > 0
  if is_daytime
    init_leaf_dbl2(Gs_old, 1.0 / 200.0, 1.0 / 300.0)
  else
    Gs_new .= 0.0001
    Ac .= 0.0
    Ci_new .= Ci_old
    Cs_new .= CO2_air
    Cs_old .= Cs_new
    Gs_old .= Gs_new
  end

  return (; PAI_o_sum, PAI_u_sum, is_daytime, Rns_o, Rns_u, Rns_g)
end

@inline function _canopy_aerodynamics!(leaf, geo, H_canopy_o)
  (; ac, Gh, Gw_wet) = leaf
  (; z_wind, z_canopy_o, z_canopy_u) = geo
  ra_o, ra_u, ra_g = ra_updateH(H_canopy_o, z_wind, z_canopy_o, z_canopy_u,
    ac.ustar, ac.coef_L, ac.gamma_u, ac.exp_u, ac.exp_g_u)
  Ga_o = 1.0 / ra_o
  Ga_u = 1.0 / (ra_o + ra_u)
  Gb_o = 1.0 / ac.rb_o
  Gb_u = 1.0 / ac.rb_u

  init_leaf_dbl2(Gh,
    1.0 / (1.0 / Ga_o + 0.5 / Gb_o),
    1.0 / (1.0 / Ga_u + 0.5 / Gb_u))
  init_leaf_dbl2(Gw_wet,
    1.0 / (1.0 / Ga_o + 1.0 / Gb_o + 100),
    1.0 / (1.0 / Ga_u + 1.0 / Gb_u + 100))
  return (; Ga_o, Ga_u, Gb_o, Gb_u, ra_g)
end

@inline function _canopy_longwave!(leaf, Tc, env, radiation)
  (; Tc_old, PAI, Rns, Rnl, Rn) = leaf
  (; pai_o, pai_u) = env.geo
  (; PAI_o_sum, PAI_u_sum, Rns_o, Rns_u, Rns_g) = radiation

  # 按植物面积加权求上下层温度 [°C]，地面温度由调用方给定。
  Tc.o = PAI_o_sum == 0 ? env.forcing.Tair : (Tc_old.o_sunlit * PAI.o_sunlit + Tc_old.o_shaded * PAI.o_shaded) / PAI_o_sum
  Tc.u = PAI_u_sum == 0 ? env.forcing.Tair : (Tc_old.u_sunlit * PAI.u_sunlit + Tc_old.u_shaded * PAI.u_shaded) / PAI_u_sum
  if !isnothing(env.geometry)
    lw = _canopy_thermal!(leaf, env, Tc.g, Tc_old)
    return Rns_o + lw.o, Rns_u + lw.u, Rns_g + lw.g
  end
  return netRadiation_LW!(Tc, env.sky, pai_o, pai_u, PAI,
    Rns_o, Rns_u, Rns_g, Rns, Rnl, Rn)
end

@inline function _leaf_gas_exchange!(leaf, env, aero, f_soilwater, is_daytime)
  Tair = env.forcing.Tair
  (; Gw, Gc, Gs_old, Gs_new, Tc_old, leleaf, Rns, Ci_old, Ci_new, Cs_old, Cs_new, Ac, pc) = leaf
  (; ρₐ, cp, VPD, ea, Δ, γ) = env.met
  (; g0_w, g1_w, Vcmax_sunlit, Vcmax_shaded) = env.biophys
  (; Ga_o, Ga_u, Gb_o, Gb_u) = aero

  # 上轮气孔导度用于估算潜热，本轮更新后的导度用于求叶温。
  update_Gw!(Gw, Gs_old, Ga_o, Ga_u, Gb_o, Gb_u)
  latent_heat!(leleaf, Gw, VPD, Δ, Tc_old, Tair, ρₐ, cp, γ)
  if is_daytime
    photosynthesis(Tc_old, Rns, Ci_old, leleaf,
      Tair, ea, f_soilwater, g0_w, g1_w,
      Gb_o, Gb_u, Vcmax_sunlit, Vcmax_shaded,
      Gs_new, Ac, Ci_new; version="julia", pc)
    Ci_old .= Ci_new
    Cs_old .= Cs_new
    Gs_old .= Gs_new
  end
  update_Gw!(Gw, Gs_new, Ga_o, Ga_u, Gb_o, Gb_u)
  update_Gc!(Gc, Gs_new, Ga_o, Ga_u, Gb_o, Gb_u)
  return nothing
end

# 求解每单位植物面积的 Rn - H - LE = 0。长波出射项对温度的导数参与牛顿迭代。
@inline function _leaf_energy_step(leaf, env, i, layer, wet)
  Ta = env.forcing.Tair
  leaf.PAI[i] == 0 && return Ta
  (; ρₐ, cp, VPD, Δ, γ) = env.met
  T = leaf.Tc_old[i]
  # 气孔蒸腾按 LAI 折算，湿表面蒸发和感热按 PAI 折算。
  p = (layer.f * leaf.Gw[i] + wet * leaf.Gw_wet[i]) / γ
  H_LE = ρₐ * cp * (leaf.Gh[i] * (T - Ta) + p * (VPD + Δ * (T - Ta)))
  # 扣除同类叶片相互照射的部分，其余入射通量在本轮固定。
  self = (1 - layer.diffuse / layer.pai) * (leaf.PAI[i] / layer.pai)
  slope = ρₐ * cp * (leaf.Gh[i] + p * Δ) + 8 * ε_canopy * (1 - self) * blackbody(T) / (T + 273.15)
  return T + (leaf.Rn[i] - H_LE) / slope
end

@inline function _canopy_temperature!(leaf, env, surface)
  (; frac_water, frac_snow) = surface
  Tair = env.forcing.Tair
  (; Gw, Gw_wet, Gh, Rn, Tc_new, PAI) = leaf
  (; ρₐ, cp, VPD, Δ, γ) = env.met
  if isnothing(env.geometry)
    Leaf_Temperatures_jl(Tair, Δ, γ, VPD, cp,
      Gw, Gw_wet, Gh, frac_water, frac_snow, Rn, Tc_new)
  else
    (; o, u) = env.geometry
    wet_o = frac_water.o + frac_snow.o
    wet_u = frac_water.u + frac_snow.u
    Tc_new.o_sunlit = _leaf_energy_step(leaf, env, 1, o, wet_o)
    Tc_new.o_shaded = _leaf_energy_step(leaf, env, 2, o, wet_o)
    Tc_new.u_sunlit = _leaf_energy_step(leaf, env, 3, u, wet_u)
    Tc_new.u_shaded = _leaf_energy_step(leaf, env, 4, u, wet_u)
  end

  # 上层感热通量 [W m⁻²] 反馈给下一轮空气动力阻力计算。
  H_o_sunlit = (Tc_new.o_sunlit - Tair) * ρₐ * cp * Gh.o_sunlit
  H_o_shaded = (Tc_new.o_shaded - Tair) * ρₐ * cp * Gh.o_shaded
  return H_o_sunlit * PAI.o_sunlit + H_o_shaded * PAI.o_shaded
end

"""
    solve_canopy_energy_balance!(cache, met, forcing, geo_params, snow_params,
        biophys_params, Tc, H_canopy_o, CosZs, f_soilwater, frac_water;
        atol=0.02, maxn=10, canopy_energy=:legacy)

逐子步联立求解上下层阳叶和阴叶的温度、气孔导度和光合速率。
`canopy_energy=:conservative` 根据输入的层总面积重建阳阴叶划分。
联合迭代超限时固定末轮导度求叶温，`cache.canopy_converged` 标记为 false。
四类叶温变化均小于 `atol` [°C] 时收敛。返回上下层与地面净辐射
[W m⁻²]、地面空气动力阻力 [s m⁻¹] 和上层冠层感热通量 [W m⁻²]。
"""
function solve_canopy_energy_balance!(
  cache::LeafCache, met::NamedTuple, forcing::Met,
  geo_params, snow_params, biophys_params,
  Tc::Layer3{T}, H_canopy_o::Float64, CosZs::T, f_soilwater::T, frac_water::Layer2{T};
  atol::Float64=0.02, maxn::Int=10, canopy_energy::Symbol=:legacy
) where {T}
  # 独立调用沿用原接口，小时驱动在 prepare_hour! 中初始化一次。
  _canopy_constants!(cache, forcing, geo_params)
  (; lai_o, lai_u, Ω) = geo_params
  sky = _longwave_forcing(forcing.Tair, forcing.RH, lai_o, lai_u, Ω, forcing.Rln_in)
  _energy_mode(canopy_energy)
  geometry = canopy_energy == :conservative ? _canopy_geometry!(cache, geo_params, CosZs) : nothing
  env = (; met, forcing, geo=geo_params, biophys=biophys_params, CosZs, sky, geometry)
  (; perc_snow_o, perc_snow_u, frac_snow) = snow_params
  radiation = _prepare_canopy!(cache, env, snow_params, perc_snow_o, perc_snow_u)
  surface = (; Tc, frac_water, frac_snow)
  return _iterate_canopy!(cache, env, surface, radiation, H_canopy_o, f_soilwater; atol, maxn)
end
