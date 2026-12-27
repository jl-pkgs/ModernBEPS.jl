"""BEPS 顺序耦合。求解器作为具体类型保存，避免子步内动态派发。"""
Base.@kwdef struct BEPSSequential{S}
  kstep::Float64      # 子步长 [s]
  atol::Float64       # 叶温收敛阈值 [°C]
  maxn::Int
  fix_sm::Bool
  fix_Tsoil::Bool
  fix_snowpack::Bool
  T_bottom::Float64   # 土壤深层边界温度 [°C]
  SolveSM_fn::S
end

# 只在此处规定子步的过程顺序。et 的瞬时字段随子步更新，小时总量在 finish_hour! 计算。
function advance_substep!(scheme::BEPSSequential, state, ps, env, leaf, surface, et)
  (; kstep, fix_snowpack, fix_sm, fix_Tsoil, SolveSM_fn) = scheme

  rain = intercept_precipitation!(surface, state, env, kstep, fix_snowpack)
  ground_albedo!(surface, state.θ_prev, ps.hydraulic, ps.veg)
  soil_water_factor_v2(state, ps)

  canopy = canopy_exchange!(leaf, surface, env, et.Qhc_o,
    min(state.f_soilwater, 1.0), scheme.atol, scheme.maxn)
  canopy_water!(et, surface, state.m_water::Layer2{FT}, leaf, env.forcing, kstep)
  ground_exchange!(et, surface, state, ps, env.forcing, canopy, kstep)
  melt_snow!(state, surface, env.forcing.Tair, kstep)

  et.Qhc_o, et.Qhc_u, et.Qhg = sensible_heat_jl(leaf.Tc_new, state.Tsnow_c.T_surf,
    env.forcing.Tair, env.forcing.RH, leaf.Gh, canopy.Gheat_g, leaf.PAI)
  UpdateHeatFlux(state, scheme.T_bottom, kstep; fix_Tsoil)
  Root_Water_Uptake(state, et.Trans_o, et.Trans_u, et.Evap_soil)
  state.r_rain_g = rain
  UpdateSoilMoisture(state, ps, kstep; fix_sm, SolveSM_fn)
  return canopy.Net_Rad
end
