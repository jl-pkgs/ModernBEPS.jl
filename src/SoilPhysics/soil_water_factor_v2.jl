# Function to compute soil water stress factor
function soil_water_factor_v2(st::S, ps::P; field_capacity=nothing, fix_Tsoil::Bool=false) where {
  S<:Union{StateBEPS,Soil},P<:Union{ParamBEPS,Soil}}
  (; ψ_min, alpha) = ps
  (; θ_sat, θ_res, ψ_sat, b) = get_hydraulic(ps)

  θ = st.θ
  Tsoil = fix_Tsoil ? st.Tsoil_c : st.Tsoil_p
  n = st.n_layer

  t1 = -0.02
  t2 = 2.0

  if abs(st.ψ[1]) <= 0.000001
    for i in 1:n
      st.ψ[i] = cal_ψ(θ[i], θ_sat[i], ψ_sat[i], b[i])
    end
  end

  for i in 1:n
    st.f_stress[i] = if isnothing(field_capacity)
      # He 2017 JGR-B, Eq. 4; both suction heads are in cm.
      ψ_cm = max(-st.ψ[i], 0.0)
      ψ_cm > ψ_min ? 1.0 / (1 + ((ψ_cm - ψ_min) / ψ_min)^alpha) : 1.0
    else
      # BEPS uses θ_res as the wilting point. Stress starts at 50% depletion.
      θ_res[i] < field_capacity <= θ_sat[i] ||
        throw(ArgumentError("field_capacity must be above wilting and at most saturation"))
      clamp(2 * (θ[i] - θ_res[i]) / (field_capacity - θ_res[i]), 0.0, 1.0)
    end
    st.f_temp[i] = Tsoil[i] > 0.0 ? 1.0 - exp(t1 * Tsoil[i]^t2) : 0

    st.f_stress[i] *= st.f_temp[i]
    st.w_root[i] = FW_VERSION == 1 ? st.f_root[i] * st.f_stress[i] : st.f_root[i]
  end

  w_root_sum = sum(st.w_root) # 每层的土壤水分限制因子

  if w_root_sum < 0.000001
    # No active layer: do not reuse yesterday's uptake weights for a dry profile.
    if !isnothing(field_capacity)
      copyto!(st.w_norm, 1, st.f_root, 1, n)
    end
    st.f_soilwater = 0.1
  else
    f_stress_sum = 0.0
    for i in 1:n
      st.w_norm[i] = st.w_root[i] / w_root_sum
      f_stress_sum += st.f_stress[i] * st.w_norm[i]
    end
    st.f_soilwater = max(0.1, f_stress_sum)
  end
end
soil_water_factor_v2(p::Soil) = soil_water_factor_v2(p, p)
