import ModelParams: soil_moisture_Q0!, Retention_ψ


"""
    SolveSM_Bonan(st, ps, inf, kstep; conserve=false)

Bonan-Q0 implicit Crank-Nicolson step for BEPS soil moisture.

`inf` [cm/h]: potential infiltration; `st.inf` records net infiltration (negative for return flow).
`kstep` [s]: external timestep
`conserve=true` uses the bounded time-centred face fluxes for storage in unsaturated
layers as well. The irrigation module combines this with shorter supply steps.

Returns `(Q0, QN, ΔS, ΔS - (QN - Q0) * dt)` in cm/h and cm, with upward-positive fluxes.
"""
function SolveSM_Bonan(st::StateBEPS, ps::ParamBEPS, inf::Float64, kstep::Float64;
  conserve::Bool=false)
  (; θ, ψ, θ_prev, ψ_prev, ∂θ∂ψ, K, K₊ₕ, tri,
    ibeg, Δz_cm, Δz₊ₕ_cm) = st
  (; hydraulic) = ps

  N = Int(st.n_layer)   # Cint → Int64 (soil_moisture_Q0! requires Int)
  # 从旧 Soil 转换或手工构造的状态可能仅有 dz [m]，首次求解时补齐厘米网格。
  if iszero(Δz_cm[N]) || iszero(Δz₊ₕ_cm[N])
    _init_bonan_grid!(st, ps)
  end
  FT = Float64

  Q0 = FT(-inf)                          # negative = downward infiltration
  sink = @view(st.ETi[1:N]) .* FT(3.6e5) # ETi [m/s] → sink [cm/h]

  result = soil_moisture_Q0!(
    θ, ψ, θ_prev, ψ_prev, ∂θ∂ψ, K, K₊ₕ, tri,
    hydraulic, sink, Q0;
    ibeg, N, Δz_cm, Δz₊ₕ_cm, dt=FT(kstep)
  )
  st.inf = inf
  saturated = any(ibeg:N) do i
    max(θ_prev[i], θ[i]) >= hydraulic.θ_sat[i] || iszero(∂θ∂ψ[i])
  end
  conserve || saturated || return result

  # At saturation the retention curve is flat: pressure changes no longer
  # measure storage. Use the same Crank–Nicolson face fluxes to update θ.
  dt = kstep / 3600  # [h]
  QN = result[2]
  ΔS = saturated_storage!(st, hydraulic, sink, -QN, dt, N)
  -st.inf, QN, ΔS, ΔS - (QN + st.inf) * dt
end

function saturated_storage!(st, hydraulic, sink, drainage, dt, n)
  (; θ, θ_prev, ψ, ψ_next, Δz_cm, Δz₊ₕ_cm, K₊ₕ, r_waterflow) = st
  (; layers, θ_sat) = hydraulic
  # A fully saturated predictor has no storage term to anchor the pressure.
  full = all(i -> iszero(st.∂θ∂ψ[i]), 1:n)
  for i in 1:n
    initial = Retention_ψ(θ_prev[i], layers[i])
    ψ_next[i] = full ? initial : (initial + ψ[i]) / 2
  end

  # Bound each proposed face flux by the water and empty pores above it.
  # Positive downwards [cm h⁻¹]; only the surface supply may be rejected.
  # Net water release (negative root sink) can force return flow at saturation.
  min_inflow = min(0.0, drainage + sum(sink))
  lower, upper = min_inflow, st.inf
  for i in 1:n-1
    lower -= (θ_sat[i] - θ_prev[i]) * Δz_cm[i] / dt + sink[i]
    upper += θ_prev[i] * Δz_cm[i] / dt - sink[i]
    gradient = 1 + (ψ_next[i] - ψ_next[i+1]) / Δz₊ₕ_cm[i]
    r_waterflow[i] = clamp(K₊ₕ[i] * gradient, lower, upper)
  end

  # Work back from the prescribed drainage. The inflow accepted by a layer
  # is the outflow of its upper neighbour, including any backflow.
  ΔS = 0.0
  outflow = drainage
  for i in n:-1:1
    dz = Δz_cm[i]
    offer = i == 1 ? st.inf : r_waterflow[i-1]
    required = outflow + sink[i]
    trial = θ_prev[i] + (offer - required) * dt / dz
    θ[i] = clamp(trial, 0.0, θ_sat[i])
    change = (θ[i] - θ_prev[i]) * dz
    ΔS += change
    outflow = θ[i] == trial ? offer : required + change / dt
    i > 1 && (r_waterflow[i-1] = outflow)

    # Retain positive pressure heads in saturated layers only.
    head = Retention_ψ(θ[i], layers[i])
    ψ[i] = !full && θ[i] == θ_sat[i] ? max(ψ[i], head) : head
  end
  st.inf = clamp(outflow, min_inflow, st.inf)
  ΔS
end

const DEFAULT_BONAN_WET_STEP_S = 30.0  # [s] 仅在有入渗时预先分段

# 初始超饱和量与步长无关。自下而上填充空隙，剩余水返至地表。
# 向上通量为负，按一个内部步长 h 折算，与后续输水一起计入外步平均。
function _return_excess!(θ, hydraulic, faces, h)
  (; θ_sat, dz_cm) = hydraulic
  excess = 0.0  # [cm]
  for i in length(faces):-1:1
    iszero(excess) && θ[i] <= θ_sat[i] && continue
    room = (θ_sat[i] - θ[i]) * dz_cm[i]
    if excess >= room
      θ[i] = θ_sat[i]
      excess -= room
    else
      θ[i] += excess / dz_cm[i]
      excess = 0.0
    end
    i > 1 && (faces[i-1] = -excess * 3600 / h)  # [cm h⁻¹]
  end
  -excess * 3600 / h
end

# 强补水时，线性化比水容量与非线性持水曲线可给出不同的储水增量。
# 分段求解，逐层按界面通量更新。归还外层步初状态和时均通量，
# 使冰比例、土柱收支和小时净补水使用同一个时间区间。
function _bonan_substeps!(st, ps::ParamBEPS{FT,N}, offer, dt, max_step) where {FT,N}
  m = ceil(Int, dt / max_step)
  h = dt / m  # [s]
  θ0 = ntuple(i -> st.θ[i], Val(N))
  ψ0 = ntuple(i -> st.ψ[i], Val(N))
  # 层间可以补水，但整柱净耗水不能超过初始储水与地表供水之和。
  sink = 100 * sum(@view st.ETi[1:N])  # [cm s⁻¹]
  supply = sum(i -> θ0[i] * ps.hydraulic.dz_cm[i], 1:N) + offer * dt / 3600  # [cm]
  sink * dt <= supply + 1e-12 ||
    throw(DomainError(sink * dt, "net soil water demand exceeds storage and supply ($supply cm)"))

  faces = zeros(MVector{N,Float64})  # [cm h⁻¹], 向下为正
  accepted = _return_excess!(st.θ, ps.hydraulic, faces, h)
  # 以 h 为时间单位。湿润锋跨越干湿突变层时，每次最多改变 1% 的孔隙水量。
  left = Float64(m)
  w = 1.0
  while left > 0
    _, qn, _, residual = SolveSM_Bonan(st, ps, offer, h * w; conserve=true)
    if any(i -> !(abs(st.θ[i] - st.θ_prev[i]) <= 0.01 * ps.hydraulic.θ_sat[i]), 1:N)
      copyto!(st.θ, 1, st.θ_prev, 1, N)
      copyto!(st.ψ, 1, st.ψ_prev, 1, N)
      w *= 0.5
      h * w > 1e-8 || error("Bonan step failed to resolve the wetting front")
      continue
    end
    # 自由排水及未接纳的入渗也会减少可供水量，不得用地表通量限幅掩盖亏缺。
    deficit = residual + sink * h * w  # [cm]
    abs(deficit) <= 1e-12 || throw(DomainError(deficit, "infeasible Bonan water balance [cm]"))
    accepted += w * st.inf
    for i in 1:N-1
      faces[i] += w * st.r_waterflow[i]
    end
    faces[N] -= w * qn
    left -= w
    w = min(1.0, 2w, left)
  end
  for i in 1:N
    st.θ_prev[i] = θ0[i]
    st.ψ_prev[i] = ψ0[i]
    st.r_waterflow[i] = faces[i] / m
  end
  st.K[N] = st.K₊ₕ[N] = st.r_waterflow[N]  # 自由排水 [cm h⁻¹]
  st.inf = min(offer, accepted / m)
  nothing
end

"""
    SolveSM_BonanConservative(st, ps, inf, kstep)

默认的全时段守恒 Bonan-Q0 求解器。所有时段用界面通量更新含水量，入渗时步长
不超过 30 s。若任一层储水变化超过其孔隙体积的 1%，将该步减半重算。
初始超饱和水先向上层和地表回流，计入外步平均通量，不参与步长判定。
输入与返回值的单位和符号同 `SolveSM_Bonan`。末项包含根系与蒸发耗水。
若整柱可供水量不足以满足指定的净耗水量，则抛出 `DomainError`。
"""
function SolveSM_BonanConservative(st::StateBEPS, ps::ParamBEPS, inf::Float64, kstep::Float64)
  isfinite(kstep) && kstep > 0 || throw(ArgumentError("expected a positive Bonan step [s]"))
  limit = inf > 0 ? DEFAULT_BONAN_WET_STEP_S : kstep
  _bonan_substeps!(st, ps, inf, kstep, limit)
  n = Int(st.n_layer)
  storage = sum(i -> (st.θ[i] - st.θ_prev[i]) * st.Δz_cm[i], 1:n)  # [cm]
  drainage = st.K[n]  # [cm h⁻¹]
  -st.inf, -drainage, storage, storage - (st.inf - drainage) * (kstep / 3600)
end
