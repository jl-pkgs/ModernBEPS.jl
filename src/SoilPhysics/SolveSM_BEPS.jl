"""
    SolveSM_BEPS(st, ps, inf, kstep; bottom_flux=0.0, on_clip=nothing)

显式土壤水求解。`bottom_flux` 为步内固定的底部通量 [cm h⁻¹]，向下为正，默认封闭。
可用 `on_clip(i, ΔS, Δt)` 记录每个自适应子步的限幅，
其中 i 为土层编号，ΔS 为限幅造成的有符号储量变化 [mm]，Δt 为子步长度 [s]。
仅在限幅改变含水量时调用。观测器不改变入渗量或求解结果。
"""
function SolveSM_BEPS(st::S, ps::P, inf::Float64, kstep::Float64; bottom_flux::Float64=0.0, on_clip=nothing) where {
  S<:Union{StateBEPS,Soil},P<:Union{ParamBEPS,Soil}}

  n = st.n_layer
  (; θ_sat, K_sat, ψ_sat, b, θ_res) = get_hydraulic(ps)
  (; dz, f_water, Kavg, Kmid, ψ, θ, ETi, r_waterflow) = st

  st.inf = inf  # [cm h⁻¹] 显式方案按传入量扣水，直接调用也要记录入渗。
  r_waterflow[n] = bottom_flux  # 不沿用前一步或其他求解器的底部通量。
  total_t, max_Fb = 0.0, 0.0
  @inbounds while total_t < kstep
    # 为了解决相互依赖的关系，循环寻找稳态
    # the unsaturated soil water retention. LHe
    # Hydraulic conductivity: Bonan, Table 8.2, Campbell 1974, K = K_sat*(θ/θ_sat)^(2b+3)
    for i in 1:n
      ψ[i] = cal_ψ(θ[i], θ_sat[i], ψ_sat[i], b[i])
      Kmid[i] = f_water[i] * cal_K(θ[i], θ_sat[i], K_sat[i], b[i]) # Hydraulic conductivity, [cm/h]
    end

    # Fb, flow speed. Dancy's law. LHE.
    # check the r_waterflow further. LHE
    for i in 1:n-1
      # 不同层土壤深度不同，能否这样写？
      # K * ψ * b / (b + 3): ?
      # the unsaturated hydraulic conductivity of soil layer
      Kavg[i] = (Kmid[i] * ψ[i] + Kmid[i+1] * ψ[i+1]) / (ψ[i] + ψ[i+1]) * (b[i] + b[i+1]) / (b[i] + b[i+1] + 6) # 计算平均的一种方案？
      # [(ψ[i] + z_i) - (ψ[i+1] + z_i+1)] / (z_i - z_i+1) = 1 - (ψ[i+1] - ψ[i]) / Δz
      _Δz_cm = (dz[i] + dz[i+1]) / 2 * 100.0
      grad_ψ = 1 - (ψ[i+1] - ψ[i]) / _Δz_cm
      Q = Kavg[i] * grad_ψ # [cm h-1]

      # `Q_max`出现了单位不匹配的问题，导致Q_max未发挥作用
      Q_max = ((θ_sat[i+1] - θ[i+1]) * dz[i+1] / kstep + ETi[i+1]) * 360000.0 # [m s-1] -> [cm h-1]
      Q = min(Q, Q_max)

      r_waterflow[i] = Q
      max_Fb = max(max_Fb, abs(Q))
    end

    Δt = guess_step(max_Fb) # this_step
    total_t += Δt
    total_t > kstep && (Δt -= (total_t - kstep))
    inf_ms = inf / 360000.0

    # from there: kstep is replaced by this_step. LHE
    for i in 1:n
      if i == 1
        θ[i] += (inf_ms - r_waterflow[i] / 360000.0 - ETi[i]) * Δt / dz[i] # [cm h-1] -> [m s-1]
      else
        θ[i] += ((r_waterflow[i-1] - r_waterflow[i]) / 360000.0 - ETi[i]) * Δt / dz[i]
      end
      trial = θ[i]
      θ[i] = clamp(trial, θ_res[i], θ_sat[i])
      if !isnothing(on_clip) && θ[i] != trial
        on_clip(i, (θ[i] - trial) * dz[i] * 1000, Δt)
      end
    end
  end
end
