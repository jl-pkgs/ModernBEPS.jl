# soil moisture transport is governed by infiltration, runoff, gradient diffusion, 
# gravity, and root
# extraction through canopy transpiration.  The net water applied to the
# surface layer is the snowmelt plus precipitation plus the throughfall
# of canopy dew minus surface runoff and evaporation.
# Bonan uses free drainage. The explicit BEPS control retains its zero-flow bottom.
include("Modules.jl")
include("SolveSM_BEPS.jl")
include("SolveSM_Bonan.jl")

const DEFAULT_SM_SOLVER = SolveSM_BonanConservative
_default_sm_solver(::StateBEPS, ::ParamBEPS) = DEFAULT_SM_SOLVER
_default_sm_solver(::Union{StateBEPS,Soil}, ::Union{ParamBEPS,Soil}) = SolveSM_BEPS


# !deprecated：兼容 Soil 结构体
UpdateSoilMoisture(soil::Soil, kstep::Float64) = UpdateSoilMoisture(soil, soil, kstep)


"""
    UpdateSoilMoisture(st, ps, kstep; fix_sm=false, fix_Tsoil=false, SolveSM_fn=SolveSM_BonanConservative)

更新土壤水分状态 `st.θ`，JAX 风格 `(st, ps)` 签名。

包含两个阶段：
1. **土壤入渗与输水**：计算潜在入渗率 [cm/h]，由求解器确定实际入渗率 `st.inf`。
2. **地表水量分配**：未入渗的水按原比例分为积水和径流，再更新各层冰比例。

# 关键字
- `fix_sm=true`：仅更新地表积水，不改变土壤水分状态（观测土壤水模式）。
- `fix_Tsoil=true`：水分求解后按指定土温诊断冰比例，不再按含水量变化缩放。
- `SolveSM_fn`：`StateBEPS` 与 `ParamBEPS` 默认使用全时段守恒的 `SolveSM_BonanConservative`。
  可传 `SolveSM_Bonan` 复现旧水势算法，或传 `SolveSM_BEPS` 复现原显式算法。旧 `Soil` 接口仍使用显式算法。
"""
function UpdateSoilMoisture(st::S, ps::P, kstep::Float64;
  fix_sm::Bool=false, fix_Tsoil::Bool=false, SolveSM_fn=_default_sm_solver(st, ps)) where {
  S<:Union{StateBEPS,Soil},P<:Union{ParamBEPS,Soil}}

  n = st.n_layer
  (; θ_sat, K_sat, b, ψ_sat) = get_hydraulic(ps)
  (; θ, θ_prev, f_water, Tsoil_c, dz, z_water, r_rain_g) = st
  r_drainage = ps.r_drainage

  θ_prev .= θ

  # ===== 1. 潜在入渗与土壤输水 =====
  update_SoilWaterFrac!(f_water, Tsoil_c; n)
  inf = cal_infiltration(θ, dz, K_sat, θ_sat, ψ_sat, b, f_water[1], z_water, r_rain_g, kstep)
  st.inf = inf
  fix_sm || SolveSM_fn(st, ps, inf, kstep)

  # ===== 2. 按实际入渗分配地表余水，包括饱和时被拒绝的入渗 =====
  excess = max(0.0, z_water / kstep + r_rain_g - st.inf / 360000.0) # [m s⁻¹]
  st.z_water = excess * kstep * r_drainage
  if st isa StateBEPS
    st.runoff = excess * (1 - r_drainage)
  end
  fix_sm && return # 观测土壤水模式只更新地表水

  fix_Tsoil ? Update_ice_ratio(st; fix_Tsoil) : _rescale_ice_ratio!(st)
end

# Preserve volumetric ice when total water changes, up to the new water content.
function _rescale_ice_ratio!(st)
  (; θ, θ_prev, ice_ratio) = st
  for i in 1:st.n_layer
    ice_ratio[i] = θ[i] > 0 ? min(1.0, (ice_ratio[i] * θ_prev[i]) / θ[i]) : 0.0
  end
end
