# 雨雪先截留，冠层蒸发和地面融冻在各自的能量平衡求解后更新。
function intercept_precipitation!(surface, state, env, kstep, fix_snowpack)
  (; Tair) = env.forcing
  (; lai_o, lai_u, Ω) = env.geo
  (; ρ_snow, α_v_sw, α_n_sw, m_snow, m_water, frac_snow, frac_water, A_snow) = surface
  !fix_snowpack && (ρ_snow[] = 0.0)
  α_v_sw[], α_n_sw[] = 0.0, 0.0
  state.z_snow = snowpack_stage1_jl(Tair, env.precip, lai_o, lai_u, Ω,
    state.m_snow, m_snow, frac_snow, A_snow, state.z_snow, ρ_snow, α_v_sw, α_n_sw; kstep)
  return rainfall_stage1_jl(Tair, env.precip, frac_water, m_water, state.m_water,
    lai_o, lai_u, Ω; kstep)  # 穿透雨 [m s⁻¹]
end

function ground_albedo!(surface, θ_prev, hydraulic, veg)
  θ = θ_prev[2]  # BEPS 用第二层含水量计算土壤反照率
  (; θ_res, θ_sat) = hydraulic
  (; α_soil_sat, α_soil_dry) = veg
  α_g = if θ < θ_res[2] * 0.5
    α_soil_dry
  else
    (θ - θ_res[2] * 0.5) / (θ_sat[2] - θ_res[2] * 0.5) *
      (α_soil_sat - α_soil_dry) + α_soil_dry
  end
  surface.α_v.g = 2.0 / 3.0 * α_g
  surface.α_n.g = 4.0 / 3.0 * α_g
  return nothing
end

function canopy_exchange!(leaf, surface, env, H_canopy_o, f_soilwater, atol, maxn)
  (; A_snow, frac_snow, frac_water, α_v_sw, α_n_sw, α_v, α_n, Tc) = surface
  perc_snow_o = A_snow.o / env.geo.lai_o / 2
  perc_snow_u = A_snow.u / env.geo.lai_u / 2
  snow = (; perc_snow_o, perc_snow_u, frac_snow, frac_water, α_v_sw, α_n_sw, α_v, α_n)
  Tc.g = env.forcing.Tair
  Rn_o, Rn_u, Rn_g, ra_g, _ = solve_canopy_energy_balance!(
    leaf, env, snow, Tc, H_canopy_o, f_soilwater, frac_water; atol, maxn)

  # 地面净辐射 [W m⁻²]、地面至参考高度的传热导度 [m s⁻¹]、下层冠温 [°C]
  return (; Rn_g, Gheat_g=1 / ra_g, Tc_u=Tc.u, Net_Rad=Rn_o + Rn_u + Rn_g)
end

function canopy_water!(et, surface, m_water_prev, leaf, forcing, kstep)
  (; Tair, RH) = forcing
  (; Tc_new, Gw, LAI, Gw_wet, PAI) = leaf
  (; frac_water, frac_snow, m_water, m_snow) = surface
  et.Trans_o, et.Trans_u = transpiration_jl(Tc_new, Tair, RH, Gw, LAI)
  et.Eil_o, et.Eil_u, et.EiS_o, et.EiS_u = evaporation_canopy_jl(
    Tc_new, Tair, RH, Gw_wet, PAI, frac_water, frac_snow)
  rainfall_stage2_jl(et.Eil_o, et.Eil_u, m_water; kstep)
  m_water_prev .= m_water
  snowpack_stage2_jl(et.EiS_o, et.EiS_u, m_snow; kstep)
  return nothing
end

function ground_exchange!(et, surface, state, ps, forcing, canopy, kstep)
  (; Tair, RH) = forcing
  (; Rn_g, Gheat_g, Tc_u) = canopy
  (; frac_snow, m_snow, ρ_snow) = surface
  (; Tsnow_p, Tsnow_c, z_water, z_snow) = state
  et.Evap_soil, et.Evap_SW, et.Evap_SS, state.z_water, state.z_snow =
    evaporation_soil_jl(Tair, Tsnow_p.T_surf, RH, Rn_g, Gheat_g,
      frac_snow, z_water, z_snow, ρ_w * z_water, m_snow,
      ρ_snow[], state.θ_prev[1], ps.hydraulic.θ_sat[1]; kstep)
  state.G[1] = surface_temperature!(state, ps, Tsnow_p, Tsnow_c,
    Rn_g, Tc_u, Tair, RH, state.z_snow, state.z_water,
    ρ_snow[], frac_snow.g, Gheat_g, et.Evap_soil, et.Evap_SW, et.Evap_SS; kstep)
  return nothing
end

function melt_snow!(state, surface, Tair, kstep)
  state.z_snow, state.z_water = snowpack_stage3_jl(Tair,
    state.Tsnow_c.T_snow0, state.Tsnow_p.T_snow0,
    surface.ρ_snow[], state.z_snow, state.z_water, surface.m_snow; kstep)
  m_snow_prev = state.m_snow::Layer3{FT}
  m_snow_prev .= surface.m_snow
  return nothing
end
