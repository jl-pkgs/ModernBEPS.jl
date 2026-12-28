import ModelParams: soil_moisture_Q0!, Retention_ψ


"""
    SolveSM_Bonan(st, ps, inf, kstep)

Bonan-Q0 implicit Crank-Nicolson step for BEPS soil moisture.

`inf` [cm/h]: potential infiltration; `st.inf` records net infiltration (negative for return flow).
`kstep` [s]: external timestep

Returns `(Q0, QN, ΔS, ΔS - (QN - Q0) * dt)` in cm/h and cm, with upward-positive fluxes.
"""
function SolveSM_Bonan(st::StateBEPS, ps::ParamBEPS, inf::Float64, kstep::Float64)
  (; θ, ψ, θ_prev, ψ_prev, ∂θ∂ψ, K, K₊ₕ, tri,
    ibeg, Δz_cm, Δz₊ₕ_cm) = st
  (; hydraulic) = ps

  N = Int(st.n_layer)   # Cint → Int64 (soil_moisture_Q0! requires Int)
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
  saturated || return result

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
