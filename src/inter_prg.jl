"""
The inter-module function between main program and modules

# Arguments

- `clumping`  : clumping index
- `param`     : parameter array according to land cover types
- `soilp`     : soil coefficients according to land cover types and soil textures
- `mid_flux`  : results struct
"""
function inter_prg_jl(jday::Int, hour::Int, lon::T, lat::T,
  lai::T, Ω::T,
  forcing::Met, ps::ParamBEPS{T}, state::StateBEPS,
  mid_flux::Flux, mid_ET::ETFlux, cache::LeafCache;
  # 内循环参数
  kstep::Float64=360.0, atol::Float64=0.02, maxn::Int=10,
  relaxation::Float64=0.5, max_temperature_step::Float64=5.0,
  legacy_temperature_bounds::Bool=true,
  # 过程参数
  fix_sm::Bool=false, fix_Tsoil::Bool=false,
  fix_Ta_annual::Bool=true,
  fix_snowpack::Bool=true, Ta_annual::Float64=10.0,
  pressure::T=T(101.325), couple_ground_longwave::Bool=false,
  canopy_aerodynamic_resistance_share::T=zero(T),
  canopy_air_node::Bool=false, shared_heat_diagnostic::Bool=false,
  leaf_heat_response::Symbol=:fixed, heat_node::Symbol=:overstory,
  ground_skin::Bool=false, conserve_shortwave::Bool=false, scatter_shortwave::Bool=false,
  gross_gpp::Bool=false, mean_fluxes::Bool=false,
  field_capacity=nothing,
  SolveSM_fn=SolveSM_BEPS,
  kw...) where {T}

  @unpack Tc_old, Tc_new, Gh, Gw, Gw_wet,
  GPP, LAI, PAI = cache
  0 <= canopy_aerodynamic_resistance_share <= 1 || throw(ArgumentError(
    "canopy_aerodynamic_resistance_share must be within [0, 1]"))
  canopy_air_node && canopy_aerodynamic_resistance_share > 0 && throw(ArgumentError(
    "canopy_air_node and canopy_aerodynamic_resistance_share are mutually exclusive"))

  shared_heat_diagnostic && !canopy_air_node && throw(ArgumentError(
    "shared_heat_diagnostic requires canopy_air_node=true"))
  if heat_node !== :overstory
    shared_heat_diagnostic && heat_node in (:midpoint, :understory) ||
      throw(ArgumentError("heat_node requires :overstory or a shared node with :midpoint or :understory"))
  end
  if leaf_heat_response !== :fixed
    shared_heat_diagnostic && leaf_heat_response in (:relaxed, :full) ||
      throw(ArgumentError("leaf_heat_response requires :fixed or a shared node with :relaxed or :full"))
  end

  CosZs::T = s_coszs(jday, hour, lat, lon)
  # ===== 1. 参数提取和计算 =====
  (; α_canopy_vis, α_canopy_nir,
    α_soil_sat, α_soil_dry, z_canopy_o, z_canopy_u, z_wind,
    kB_inv, rb_scale, ra_g_min,
    g0_w, g1_w, VCmax25, N_leaf, slope_Vc) = ps.veg
  θ_res = ps.hydraulic.θ_res
  θ_sat = ps.hydraulic.θ_sat

  Vcmax_sunlit, Vcmax_shaded = VCmax(lai, Ω, CosZs, VCmax25, N_leaf, slope_Vc)
  lai_o, lai_u, stem_o, stem_u = lai2!(ps.veg, Ω, CosZs, lai, LAI, PAI)

  # ===== 2. 气象变量初始化 =====
  (; Rs, Rln_in, Tair, RH, Uz) = forcing
  precip = forcing.Prcp / step / 1000  # [mm/hr] → [m/s]
  met = meteo_pack_jl(Tair, RH; pressure) # 变量类型转换

  # ===== 3. 表面状态初始化 =====
  Tc_old .= Tair - 0.5

  # 雪水状态 [kg/m² or m]
  m_snow_pre, m_water_pre = state.m_snow, state.m_water
  m_snow, m_water = Layer3(0.0), Layer2()
  z_snow = state.z_snow
  z_water = max(0.0, state.z_water) # Carry sub-millimetre ponding across hourly steps.

  # 雪覆盖和反照率 [-]
  frac_snow, A_snow, frac_water = Layer3(0.0), Layer2(), Layer2()
  α_v = Rs <= 0 ? Layer3() : Layer3(α_canopy_vis)
  α_n = Rs <= 0 ? Layer3() : Layer3(α_canopy_nir)
  ρ_snow, α_v_sw, α_n_sw = init_dbl(state.ρ_snow), init_dbl(), init_dbl()
  Tc = Layer3()

  # 土壤临时变量和中间变量
  radiation_o = radiation_u = radiation_g = ra_g = 0.0

  # ET 相关局部变量
  Trans_o, Trans_u = 0.0, 0.0
  Eil_o, Eil_u = 0.0, 0.0
  EiS_o, EiS_u = 0.0, 0.0
  Evap_soil, Evap_SW, Evap_SS = 0.0, 0.0, 0.0
  Qhc_o, Qhc_u, Qhg = state.Qhc_o, 0.0, 0.0  # Qhc_o 从 state 初始化
  r_rain_g = 0.0

  pai_o = lai_o + stem_o
  pai_u = lai_u + stem_u

  geo_params = (; z_canopy_o, z_canopy_u, z_wind, Ω, lai_o, lai_u, pai_o, pai_u,
    kB_inv, rb_scale, ra_g_min, canopy_aerodynamic_resistance_share, canopy_air_node)
  biophys_params = (; g0_w, g1_w, Vcmax_sunlit, Vcmax_shaded)

  # 对雪面温度进行限制
  prev = state.Tsnow_p # 基于地址的修改
  curr = state.Tsnow_c
  clamp!(prev, curr, Tair)
  clamp!(curr, curr, Tair)

  # ===== 4. 亚小时循环 =====
  if fix_Tsoil
    # Diagnose ice before the first substep computes κ and Cv from the new profile.
    copyto!(state.Tsoil_p, 1, state.Tsoil_c, 1, state.n_layer)
    Update_ice_ratio(state; fix_Tsoil)
  end
  kloop = round(Int, step / kstep) # default, 360秒/步, 10步/小时
  mean_fluxes && !(kloop > 0 && kloop * kstep ≈ step) &&
    throw(ArgumentError("mean_fluxes requires equal substeps spanning one hour"))
  et_sum = zero(SVector{12, Float64})
  gpp_sum = zero(SVector{4, Float64})
  rn_sum = 0.0
  @inbounds for k = 1:kloop
    k > 1 && (prev .= curr) # 更新 prev 为上一子时间步的值（k≥3时）

    !fix_snowpack && (ρ_snow[] = 0.0) # TODO: exact as C
    α_v_sw[], α_n_sw[] = 0.0, 0.0

    # /*****  Snowpack stage 1 by X. Luo  *****/
    z_snow = snowpack_stage1_jl(Tair, precip, lai_o, lai_u, Ω,
      m_snow_pre, m_snow, frac_snow, A_snow,
      z_snow, ρ_snow, α_v_sw, α_n_sw; kstep)

    # /*****  Rainfall stage 1 by X. Luo  *****/
    r_rain_g = rainfall_stage1_jl(Tair, precip, frac_water, m_water, m_water_pre, lai_o, lai_u, Ω; kstep)

    # 土壤反照率计算 [-]
    α_g = if state.θ_prev[2] < θ_res[2] * 0.5
      α_soil_dry
    else
      (state.θ_prev[2] - θ_res[2] * 0.5) / (θ_sat[2] - θ_res[2] * 0.5) *
      (α_soil_sat - α_soil_dry) + α_soil_dry
    end
    α_v.g = 2.0 / 3.0 * α_g
    α_n.g = 4.0 / 3.0 * α_g

    # /*****  Soil water factor module by L. He  *****/
    soil_water_factor_v2(state, ps; field_capacity, fix_Tsoil)
    f_soilwater = min(state.f_soilwater, 1.0) # used in `photosynthesis`

    # 感热通量初值用于空气动力学导度计算 [W/m²]
    H_canopy_o = Qhc_o  # 使用上一步的值

    perc_snow_o = A_snow.o / lai_o / 2 # 上层冠层雪覆盖分数
    perc_snow_u = A_snow.u / lai_u / 2 # 下层冠层雪覆盖分数

    Tc.g = couple_ground_longwave ? prev.T_surf : Tair

    # 能量平衡迭代求解冠层温度
    # /*****  Canopy Energy Balance Iteration extracted by AI Agent  *****/
    snow_params = (; perc_snow_o, perc_snow_u, frac_snow, frac_water, α_v_sw, α_n_sw, α_v, α_n)

    radiation_o, radiation_u, radiation_g, ra_g, _, Tcan, ecan, ra_o, ra_u = solve_canopy_energy_balance!(
      cache, met, forcing, geo_params, snow_params, biophys_params,
      Tc, H_canopy_o, CosZs, f_soilwater, frac_water;
      atol, maxn, relaxation, max_temperature_step, legacy_temperature_bounds,
      conserve_shortwave, scatter_shortwave, gross_gpp
    )
    RHcan = clamp(100 * ecan / cal_es(Tcan), 0.0, 100.0)
    Tleaf_air = canopy_air_node ? Tcan : Tair
    RHleaf_air = canopy_air_node ? RHcan : RH

    Trans_o, Trans_u = transpiration_jl(
      Tc_new, Tleaf_air, RHleaf_air, Gw, LAI; pressure) # X. Luo

    # /*****  Evaporation and sublimation from canopy by X. Luo  *****/
    Eil_o, Eil_u, EiS_o, EiS_u = evaporation_canopy_jl(
      Tc_new, Tleaf_air, RHleaf_air, Gw_wet, PAI, frac_water, frac_snow; pressure)

    rainfall_stage2_jl(Eil_o, Eil_u, m_water; kstep) # X. Luo
    m_water_pre .= m_water

    snowpack_stage2_jl(EiS_o, EiS_u, m_snow; kstep) # X. Luo

    # /*****  Evaporation from soil module by X. Luo  *****/
    # ra_g 是地表到参考高度的总阻抗 (地表→下层冠层→上层冠层→参考高度)
    Gheat_g = 1 / ra_g  # 地表空气动力学传热导度 [m/s]
    mass_water_g = ρ_w * z_water  # 地表水质量 [kg/m²]

    Evap_soil, Evap_SW, Evap_SS, z_water, z_snow =
      evaporation_soil_jl(Tair, prev.T_surf, RH, radiation_g, Gheat_g,
        frac_snow, z_water, z_snow, mass_water_g, m_snow,
        ρ_snow[], state.θ_prev[1], θ_sat[1]; kstep, pressure)

    # /*****  Surface temperature by X. Luo  *****/
    state.G[1] = surface_temperature!(state, ps, prev, curr,
      radiation_g, Tc.u, Tair, RH, z_snow, z_water,
      ρ_snow[], frac_snow.g, Gheat_g,
      Evap_soil, Evap_SW, Evap_SS; kstep, pressure, ground_skin, fix_Tsoil)

    # /*****  Snowpack stage 3 by X. Luo  *****/
    z_snow, z_water = snowpack_stage3_jl(Tair, curr.T_snow0, prev.T_snow0,
      ρ_snow[], z_snow, z_water, m_snow; kstep)
    m_snow_pre .= m_snow
    state.z_snow = z_snow

    # /*****  Sensible heat flux by X. Luo  *****/
    if canopy_air_node
      SH = sensible_heat(Tc_new, Tcan, met.ρₐ, met.cp, Gh)
      Qhc_o = SH.o_sunlit * PAI.o_sunlit + SH.o_shaded * PAI.o_shaded
      Qhc_u = SH.u_sunlit * PAI.u_sunlit + SH.u_shaded * PAI.u_shaded
      Qhg = sensible_heat(curr.T_surf, Tair, met.ρₐ, met.cp, Gheat_g)
    else
      Qhc_o, Qhc_u, Qhg = sensible_heat_jl(
        Tc_new, curr.T_surf, Tair, RH, Gh, Gheat_g, PAI; pressure)
    end
    _Ta_annual = fix_Ta_annual ? Ta_annual : Tair # fix kdd, v20260502
    if fix_Tsoil
      _soil_heat_flux!(state, state.Tsoil_c, _Ta_annual)
    else
      UpdateHeatFlux(state, _Ta_annual, kstep)
    end

    # /*****  Soil water module by L. He  *****/
    Root_Water_Uptake(state, Trans_o, Trans_u, Evap_soil)

    state.r_rain_g = r_rain_g
    state.z_water = z_water

    UpdateSoilMoisture(state, ps, kstep; fix_sm, fix_Tsoil, SolveSM_fn)
    z_water = state.z_water

    # Average output rates only; the next substep needs the instantaneous state.
    if mean_fluxes || k == kloop
      # Diagnose H without feeding the reconstructed node back into stability or ET.
      Ho, Hu, Hg = Qhc_o, Qhc_u, Qhg
      if shared_heat_diagnostic
        # Move the exchange point, not the endpoints of the ground-to-air path.
        ra_node = heat_node_resistance(heat_node, ra_o, ra_u, ra_g)
        Ho, Hu, Hg, _ = shared_sensible_heat(Tc_new, curr.T_surf, Tair,
          met.ρₐ * met.cp, Gh, PAI, ra_node, ra_g)
        if leaf_heat_response !== :fixed
          a, b = layer_heat_slopes(cache, SVector(lai_o, lai_u), Ω, Tc, Tcan, met, frac_water, frac_snow)
          LE = met.λ .* SVector(Trans_o + Eil_o, Trans_u + Eil_u) + λ_snow .* SVector(EiS_o, EiS_u)
          A = SVector(radiation_o, radiation_u) - LE
          ΔH, ΔHg, _ = heat_response(SVector(Ho, Hu), A, a, b, met.ρₐ * met.cp, ra_node, ra_g)
          step_fraction = leaf_heat_response === :full ? 1.0 : relaxation
          Ho += step_fraction * ΔH[1]
          Hu += step_fraction * ΔH[2]
          Hg += step_fraction * ΔHg
        end
      end
      et_sum += SVector(Trans_o, Trans_u, Eil_o, Eil_u, EiS_o, EiS_u,
        Evap_soil, Evap_SW, Evap_SS, Ho, Hu, Hg)
      gpp_sum += SVector{4}(GPP)
      rn_sum += radiation_o + radiation_u + radiation_g
    end
  end  # end of sub-hourly loop

  # ===== 5. 时间步结束：状态更新 =====
  state.Qhc_o = Qhc_o
  state.m_water .= m_water
  state.m_snow .= m_snow
  state.ρ_snow = ρ_snow[]

  # ===== 6. 输出结果汇总 =====
  n = mean_fluxes ? kloop : 1
  (mid_ET.Trans_o, mid_ET.Trans_u, mid_ET.Eil_o, mid_ET.Eil_u, mid_ET.EiS_o, mid_ET.EiS_u,
    mid_ET.Evap_soil, mid_ET.Evap_SW, mid_ET.Evap_SS, mid_ET.Qhc_o, mid_ET.Qhc_u, mid_ET.Qhg) = et_sum / n
  update_ET!(mid_ET, mid_flux, Tair)

  mid_flux.Net_Rad = rn_sum / n
  (mid_flux.gpp_o_sunlit, mid_flux.gpp_o_shaded,
    mid_flux.gpp_u_sunlit, mid_flux.gpp_u_shaded) = gpp_sum / n

  mid_flux.z_water = z_water
  mid_flux.inf = state.inf
  mid_flux.z_snow = z_snow
  mid_flux.ρ_snow = ρ_snow[]

  rate = mid_flux.gpp_o_sunlit + mid_flux.gpp_o_shaded + mid_flux.gpp_u_sunlit + mid_flux.gpp_u_shaded
  mid_flux.GPP = rate * 12 * step * 1e-6  # [umol m-2 s-1] -> [gC m-2]
  nothing
end


"""
    solve_canopy_energy_balance!(cache, met, forcing, geo_params, snow_params, biophys_params,
        Tc, H_canopy_o, CosZs, f_water)

# Arguments
- `atol`: Absolute tolerance for Tc convergence (default: 0.02°C)
- `maxn`: Maximum number of iterations (default: 10)
- `relaxation`: Leaf-temperature under-relaxation factor (default: 0.5)
- `max_temperature_step`: Trust-region limit per raw temperature update (default: 5°C)
- `legacy_temperature_bounds`: Retain the calibrated `[-3, +5]°C` bounds (default: true)

Aerodynamic parameters `kB_inv`, `rb_scale`, and `ra_g_min` are managed by
`ModelParams` through `ps.veg`.

Iteratively solves the canopy energy balance to determine canopy temperatures and fluxes.
Extracted from `inter_prg_jl` to improve readability and maintainability.
"""
function solve_canopy_energy_balance!(
  cache::LeafCache, met::NamedTuple, forcing::Met,
  geo_params, snow_params, biophys_params,
  Tc::Layer3{T}, H_canopy_o::Float64, CosZs::T, f_soilwater::T, frac_water::Layer2{T};
  atol::Float64=0.02, maxn::Int=10,
  relaxation::Float64=0.5, max_temperature_step::Float64=5.0,
  legacy_temperature_bounds::Bool=true, conserve_shortwave::Bool=false,
  scatter_shortwave::Bool=false, gross_gpp::Bool=false
) where {T}

  # Unpack required variables
  @unpack pc, ac, Ra, Cs_old, Cs_new, Ci_old,
  Tc_old, Tc_new, Gs_old, Gc, Gh, Gw, Gw_wet,
  Gs_new, Ci_new, Ac, GPP, LAI, Rn, Rns, Rnl,
  leleaf, PAI = cache

  (; ρₐ, cp, VPD, ea, Δ, γ) = met
  (; Tair, RH, Uz, Rln_in) = forcing
  (; z_canopy_o, z_canopy_u, z_wind, Ω, lai_o, lai_u, pai_o, pai_u,
    kB_inv, rb_scale, ra_g_min, canopy_aerodynamic_resistance_share,
    canopy_air_node) = geo_params
  (; perc_snow_o, perc_snow_u, frac_snow, α_v_sw, α_n_sw, α_v, α_n) = snow_params
  (; g0_w, g1_w, Vcmax_sunlit, Vcmax_shaded) = biophys_params

  Rs = forcing.Rs # Directly use shortwave radiation

  # /*****  短波辐射（迭代内不变，提前计算一次）  *****/
  PAI_o_sum = PAI.o_sunlit + PAI.o_shaded
  PAI_u_sum = PAI.u_sunlit + PAI.u_shaded
  is_daytime = CosZs > 0

  Rns_o, Rns_u, Rns_g = netRadiation_SW!(Rs, CosZs, lai_o, lai_u, pai_o, pai_u, PAI, Ω,
    α_v_sw[], α_n_sw[], α_v, α_n,
    perc_snow_o, perc_snow_u, frac_snow.g, Rns, Ra; conserve_shortwave, scatter_shortwave)

  radiation_o = radiation_u = radiation_g = ra_g = ra_o = ra_u = 0.0
  n_iter = 0
  Tcan, ecan = Tair, ea

  Ci_old .= 0.7 * CO2_air
  init_leaf_dbl2(Gs_old, 1.0 / 200.0, 1.0 / 300.0)

  # 光合作用相关常量，不随迭代改变
  if !is_daytime
    Gs_new .= 0.0001
    Ac .= 0.0
    Ci_new .= CO2_air * 0.7
    Cs_new .= CO2_air
    # Cc_new .= CO2_air * 0.7 * 0.8
    Ci_old .= Ci_new
    Cs_old .= Cs_new
    Gs_old .= Gs_new
  end

  T_leaf_K = Tair + 273.13 # TODO, 认为leaf温度为Tair, error root
  PhotoConsts!(pc, T_leaf_K) # 计算光合的常量
  AeroConsts!(ac, z_canopy_o, z_canopy_u, z_wind, Ω, Tair, Uz, pai_o;
    ρ_air=ρₐ, cp_air=cp, rb_scale)

  while true
    n_iter += 1
    # /***** Aerodynamic conductance module by G.Mo  *****/
    # ra_o, ra_u, ra_g, Ga_o, Gb_o, Ga_u, Gb_u = aerodynamic_conductance_jl(
    #   z_canopy_o, z_canopy_u, z_wind,
    #   Ω, Tair, Uz, H_canopy_o, pai_o, pai_u)
    ra_o, ra_u, ra_g = ra_updateH(
      H_canopy_o, z_wind, z_canopy_o, z_canopy_u,
      ac.ustar, ac.coef_L, ac.gamma_u, ac.exp_u, ac.exp_g_u;
      kB_inv, ra_g_min)
    Ga_o = 1.0 / ra_o
    Ga_u = 1.0 / (ra_o + ra_u)
    Gb_o = 1.0 / ac.rb_o
    Gb_u = 1.0 / ac.rb_u

    # ra is shared by the canopy; legacy code applies it independently to every leaf.
    # ponytail: bulk shared-ra approximation; use an explicit canopy-air node if adopted.
    share = canopy_aerodynamic_resistance_share
    if canopy_air_node
      GaH_o = GaH_u = GaW_o = GaW_u = Inf
    else
      GaH_o = Ga_o / max(PAI_o_sum, 1.0)^share
      GaH_u = Ga_u / max(PAI_u_sum, 1.0)^share
      GaW_o = Ga_o / max(lai_o, 1.0)^share
      GaW_u = Ga_u / max(lai_u, 1.0)^share
    end

    # 热量传输导度 [m/s]
    init_leaf_dbl2(Gh,
      1.0 / (1.0 / GaH_o + 0.5 / Gb_o),
      1.0 / (1.0 / GaH_u + 0.5 / Gb_u))
    # 水汽传输导度（湿表面）[m/s]
    init_leaf_dbl2(Gw_wet,
      1.0 / (1.0 / GaH_o + 1.0 / Gb_o + 100),
      1.0 / (1.0 / GaH_u + 1.0 / Gb_u + 100))

    # 上下层冠层平均温度 [°C]
    Tc.o = (Tc_old.o_sunlit * PAI.o_sunlit + Tc_old.o_shaded * PAI.o_shaded) / PAI_o_sum
    Tc.u = (Tc_old.u_sunlit * PAI.u_sunlit + Tc_old.u_shaded * PAI.u_shaded) / PAI_u_sum

    # /*****  长波辐射（依赖 Tc，每次迭代更新）  *****/
    radiation_o, radiation_u, radiation_g = netRadiation_LW!(
      Tc, lai_o, lai_u, pai_o, pai_u, PAI, Ω, Tair, RH,
      Rln_in, Rns_o, Rns_u, Rns_g, Rns, Rnl, Rn)

    # /*****  Photosynthesis module by B. Chen  *****/
    Tleaf_air = canopy_air_node ? Tcan : Tair
    eleaf_air = canopy_air_node ? ecan : ea
    Δleaf = canopy_air_node ? cal_slope(Tcan) : Δ
    VPDleaf = max(cal_es(Tleaf_air) - eleaf_air, 0.0)
    update_Gw!(Gw, Gs_old, GaW_o, GaW_u, Gb_o, Gb_u) # 水汽导度
    latent_heat!(leleaf, Gw, VPDleaf, Δleaf, Tc_old, Tleaf_air, ρₐ, cp, γ)

    if is_daytime
      photosynthesis(Tc_old, Rns, Ci_old, leleaf,
        Tleaf_air, eleaf_air, f_soilwater, g0_w, g1_w,
        Gb_o, Gb_u, Vcmax_sunlit, Vcmax_shaded,
        Gs_new, Ac, Ci_new; version="julia", pc, gross_gpp) # TODO: 未来若采用T_leaf, 则应移除pc

      Ci_old .= Ci_new
      Cs_old .= Cs_new
      Gs_old .= Gs_new
    end

    update_Gw!(Gw, Gs_new, GaW_o, GaW_u, Gb_o, Gb_u)
    update_Gc!(Gc, Gs_new, GaW_o, GaW_u, Gb_o, Gb_u)

    # /***** Leaf temperatures module by L. He  *****/
    Leaf_Temperatures_jl(Tleaf_air, Δleaf, γ, VPDleaf, cp,
      Gw, Gw_wet, Gh, frac_water, frac_snow, Rn, Tc_new;
      ρ_air=ρₐ, constrain=legacy_temperature_bounds)
    if legacy_temperature_bounds
      # Preserve calibrated bounds, but reject non-finite candidates.
      relax_leaf_temperatures!(Tc_new, Tc_old, 1.0, Inf)
    else
      relax_leaf_temperatures!(Tc_new, Tc_old, relaxation, max_temperature_step)
    end

    Tcan_prev, ecan_prev = Tcan, ecan
    if canopy_air_node
      # ponytail: one bulk canopy node; split layers and connect ground if this A/B succeeds.
      gh_sum = Gh.o_sunlit * PAI.o_sunlit + Gh.o_shaded * PAI.o_shaded +
               Gh.u_sunlit * PAI.u_sunlit + Gh.u_shaded * PAI.u_shaded
      ghT_sum = Gh.o_sunlit * PAI.o_sunlit * Tc_new.o_sunlit +
                Gh.o_shaded * PAI.o_shaded * Tc_new.o_shaded +
                Gh.u_sunlit * PAI.u_sunlit * Tc_new.u_sunlit +
                Gh.u_shaded * PAI.u_shaded * Tc_new.u_shaded
      Tcan_raw = (Ga_o * Tair + ghT_sum) / (Ga_o + gh_sum)

      wet_o, wet_u = frac_water.o + frac_snow.o, frac_water.u + frac_snow.u
      w_o_sunlit = Gw.o_sunlit * LAI.o_sunlit + Gw_wet.o_sunlit * PAI.o_sunlit * wet_o
      w_o_shaded = Gw.o_shaded * LAI.o_shaded + Gw_wet.o_shaded * PAI.o_shaded * wet_o
      w_u_sunlit = Gw.u_sunlit * LAI.u_sunlit + Gw_wet.u_sunlit * PAI.u_sunlit * wet_u
      w_u_shaded = Gw.u_shaded * LAI.u_shaded + Gw_wet.u_shaded * PAI.u_shaded * wet_u
      gw_sum = w_o_sunlit + w_o_shaded + w_u_sunlit + w_u_shaded
      gwe_sum = w_o_sunlit * cal_es(Tc_new.o_sunlit) +
                w_o_shaded * cal_es(Tc_new.o_shaded) +
                w_u_sunlit * cal_es(Tc_new.u_sunlit) +
                w_u_shaded * cal_es(Tc_new.u_shaded)
      ecan_raw = (Ga_o * ea + gwe_sum) / (Ga_o + gw_sum)

      Tcan = Tcan_prev + relaxation * (Tcan_raw - Tcan_prev)
      ecan = clamp(ecan_prev + relaxation * (ecan_raw - ecan_prev),
        0.0, cal_es(Tcan))
    end

    # 计算冠层感热通量用于下次迭代 [W/m²]
    H_o_sunlit = (Tc_new.o_sunlit - Tleaf_air) * ρₐ * cp * Gh.o_sunlit
    H_o_shaded = (Tc_new.o_shaded - Tleaf_air) * ρₐ * cp * Gh.o_shaded
    H_canopy_o = canopy_air_node ? ρₐ * cp * Ga_o * (Tcan - Tair) :
      H_o_sunlit * PAI.o_sunlit + H_o_shaded * PAI.o_shaded

    # 检查冠层温度是否收敛 (精度0.02°C)
    converged = abs(Tc_new.o_sunlit - Tc_old.o_sunlit) < atol &&
                abs(Tc_new.o_shaded - Tc_old.o_shaded) < atol &&
                abs(Tc_new.u_sunlit - Tc_old.u_sunlit) < atol &&
                abs(Tc_new.u_shaded - Tc_old.u_shaded) < atol &&
                (!canopy_air_node ||
                 (abs(Tcan - Tcan_prev) < atol && abs(ecan - ecan_prev) < 1e-4))
    if converged
      Tc_old .= Tc_new
      break
    elseif n_iter >= maxn
      # 使用最后一个与辐射、导度计算一致的有限状态，避免未收敛候选值泄漏。
      Tc_new .= Tc_old
      if canopy_air_node
        Tcan, ecan = Tcan_prev, ecan_prev
      end
      H_o_sunlit = (Tc_new.o_sunlit - Tleaf_air) * ρₐ * cp * Gh.o_sunlit
      H_o_shaded = (Tc_new.o_shaded - Tleaf_air) * ρₐ * cp * Gh.o_shaded
      H_canopy_o = canopy_air_node ? ρₐ * cp * Ga_o * (Tcan - Tair) :
        H_o_sunlit * PAI.o_sunlit + H_o_shaded * PAI.o_shaded
      break
    else
      Tc_old .= Tc_new
    end
  end
  multiply!(GPP, Ac, LAI)
  return radiation_o, radiation_u, radiation_g, ra_g, H_canopy_o, Tcan, ecan, ra_o, ra_u
end
