"""
    solve_canopy_energy_balance!(cache, met, forcing, geo_params, snow_params,
        biophys_params, Tc, H_canopy_o, CosZs, f_soilwater, frac_water;
        atol=0.02, maxn=10)

逐子步联立求解上下层阳叶和阴叶的温度、气孔导度和光合速率。
四类叶温变化均小于 `atol` [°C] 时收敛。返回上下层与地面净辐射
[W m⁻²]、地面空气动力阻力 [s m⁻¹] 和上层冠层感热通量 [W m⁻²]。
"""
function solve_canopy_energy_balance!(
  cache::LeafCache, met::NamedTuple, forcing::Met,
  geo_params, snow_params, biophys_params,
  Tc::Layer3{T}, H_canopy_o::Float64, CosZs::T, f_soilwater::T, frac_water::Layer2{T};
  atol::Float64=0.02, maxn::Int=10
) where {T}
  # 独立调用沿用原接口，小时驱动在 prepare_hour! 中初始化一次。
  _canopy_constants!(cache, forcing, geo_params)
  env = (; met, forcing, geo=geo_params, biophys=biophys_params, CosZs)
  return solve_canopy_energy_balance!(cache, env, snow_params, Tc, H_canopy_o,
    f_soilwater, frac_water; atol, maxn)
end

function _canopy_constants!(cache, forcing, geo)
  (; z_canopy_o, z_canopy_u, z_wind, Ω, pai_o) = geo
  (; Tair, Uz) = forcing
  T_leaf_K = Tair + 273.13  # [K] 沿用 BEPS 用气温近似叶温的计算
  PhotoConsts!(cache.pc, T_leaf_K)
  AeroConsts!(cache.ac, z_canopy_o, z_canopy_u, z_wind, Ω, Tair, Uz, pai_o)
  return nothing
end

function solve_canopy_energy_balance!(cache, env, snow_params, Tc, H_canopy_o,
  f_soilwater, frac_water; atol, maxn)
  (; met, forcing, geo, biophys, CosZs) = env
  (; Tc_old, Tc_new) = cache
  fixed = _prepare_canopy!(cache, forcing, geo, snow_params, CosZs)

  n_iter = 0
  while true
    n_iter += 1
    aero = _canopy_aerodynamics!(cache, geo, H_canopy_o)
    radiation_o, radiation_u, radiation_g =
      _canopy_longwave!(cache, Tc, forcing, geo, fixed)
    _leaf_gas_exchange!(cache, met, forcing.Tair, biophys, f_soilwater,
      aero, fixed.is_daytime)
    H_canopy_o = _canopy_temperature!(cache, met, forcing.Tair, frac_water, snow_params.frac_snow)

    # 保留原迭代边界。收敛时不回写 Tc_old，超限时只重置下一子步的初值。
    converged = _canopy_converged(Tc_old, Tc_new, atol)
    if converged || n_iter > maxn
      if !converged
        Tc_old .= forcing.Tair
      end
      multiply!(cache.GPP, cache.Ac, cache.LAI)
      return radiation_o, radiation_u, radiation_g, aero.ra_g, H_canopy_o
    end
    Tc_old .= Tc_new
  end
end

# 含水和覆雪比例随子步变化，短波辐射每个子步计算一次。
function _prepare_canopy!(cache, forcing, geo, snow, CosZs)
  (; PAI, Ci_old, Gs_old, Gs_new, Ac, Ci_new, Cs_new, Cs_old) = cache
  (; Rs) = forcing
  (; Ω, lai_o, lai_u, pai_o, pai_u) = geo
  (; perc_snow_o, perc_snow_u, frac_snow, α_v_sw, α_n_sw, α_v, α_n) = snow

  PAI_o_sum = PAI.o_sunlit + PAI.o_shaded
  PAI_u_sum = PAI.u_sunlit + PAI.u_shaded
  is_daytime = CosZs > 0
  Rns_o, Rns_u, Rns_g = netRadiation_SW!(Rs, CosZs, lai_o, lai_u, pai_o, pai_u, PAI, Ω,
    α_v_sw[], α_n_sw[], α_v, α_n,
    perc_snow_o, perc_snow_u, frac_snow.g, cache.Rns, cache.Ra)

  Ci_old .= 0.7 * CO2_air
  init_leaf_dbl2(Gs_old, 1.0 / 200.0, 1.0 / 300.0)
  if !is_daytime
    Gs_new .= 0.0001
    Ac .= 0.0
    Ci_new .= CO2_air * 0.7
    Cs_new .= CO2_air
    Ci_old .= Ci_new
    Cs_old .= Cs_new
    Gs_old .= Gs_new
  end

  return (; PAI_o_sum, PAI_u_sum, is_daytime, Rns_o, Rns_u, Rns_g)
end

@inline function _canopy_aerodynamics!(cache, geo, H_canopy_o)
  (; ac, Gh, Gw_wet) = cache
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

@inline function _canopy_longwave!(cache, Tc, forcing, geo, fixed)
  (; Tc_old, PAI, Rns, Rnl, Rn) = cache
  (; Tair, RH, Rln_in) = forcing
  (; lai_o, lai_u, pai_o, pai_u, Ω) = geo
  (; PAI_o_sum, PAI_u_sum, Rns_o, Rns_u, Rns_g) = fixed

  # 按植物面积加权求上下层温度 [°C]，地面温度由调用方给定。
  Tc.o = (Tc_old.o_sunlit * PAI.o_sunlit + Tc_old.o_shaded * PAI.o_shaded) / PAI_o_sum
  Tc.u = (Tc_old.u_sunlit * PAI.u_sunlit + Tc_old.u_shaded * PAI.u_shaded) / PAI_u_sum
  return netRadiation_LW!(Tc, lai_o, lai_u, pai_o, pai_u, PAI, Ω, Tair, RH,
    Rln_in, Rns_o, Rns_u, Rns_g, Rns, Rnl, Rn)
end

@inline function _leaf_gas_exchange!(cache, met, Tair, biophys, f_soilwater, aero, is_daytime)
  (; Gw, Gc, Gs_old, Gs_new, Tc_old, leleaf, Rns, Ci_old, Ci_new, Cs_old, Cs_new, Ac, pc) = cache
  (; ρₐ, cp, VPD, ea, Δ, γ) = met
  (; g0_w, g1_w, Vcmax_sunlit, Vcmax_shaded) = biophys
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

@inline function _canopy_temperature!(cache, met, Tair, frac_water, frac_snow)
  (; Gw, Gw_wet, Gh, Rn, Tc_new, PAI) = cache
  (; ρₐ, cp, VPD, Δ, γ) = met
  Leaf_Temperatures_jl(Tair, Δ, γ, VPD, cp,
    Gw, Gw_wet, Gh, frac_water, frac_snow, Rn, Tc_new)

  # 上层感热通量 [W m⁻²] 反馈给下一轮空气动力阻力计算。
  H_o_sunlit = (Tc_new.o_sunlit - Tair) * ρₐ * cp * Gh.o_sunlit
  H_o_shaded = (Tc_new.o_shaded - Tair) * ρₐ * cp * Gh.o_shaded
  return H_o_sunlit * PAI.o_sunlit + H_o_shaded * PAI.o_shaded
end

@inline function _canopy_converged(Tc_old, Tc_new, atol)
  return abs(Tc_new.o_sunlit - Tc_old.o_sunlit) < atol &&
         abs(Tc_new.o_shaded - Tc_old.o_shaded) < atol &&
         abs(Tc_new.u_sunlit - Tc_old.u_sunlit) < atol &&
         abs(Tc_new.u_shaded - Tc_old.u_shaded) < atol
end
