# 附属于`aerodynamic_conductance.jl`而生
@with_kw mutable struct AeroConsts{T}
  ustar::T = 0.0         # friction velocity at reference height [m s-1]
  coef_L::T = 0.0        # coefficient in inverse Monin-Obukhov length: L⁻¹ = coef_L * SH_o_p
  rb_o::T = 200.0        # overstory leaf boundary layer resistance [s m-1]
  rb_u::T = 200.0        # understory leaf boundary layer resistance [s m-1]
  gamma_u::T = 1.0       # attenuation factor for understory wind profile [-]
  exp_u::T = 1.0         # exp(gamma_u * (1 - h_u / h_o)) for ra_u
  exp_g_u::T = 1.0       # exp(4 * (1 - h_u / h_o)) for ground-air resistance
  lai_o_pow075::T = 1.0  # cached lai_o^0.75 term used in gamma_u
  Le_cuberoot::T = 1.0   # cached (lai_o * clumping)^(1/3) for overstory attenuation
end


"""
    safe_wind_ref(z_wind, h; d_frac=0.8, z0m_frac=0.08, n_above=4.0)

确保风速参考高度高于 `d + n_above*z0m`，避免
`log((z - d) / z0m)` 非法或分母过小。

若原始高度不足，仅抬升参考高度，不改变风速值。
返回 `(z_eff, adjusted)`。

https://chatgpt.com/c/6a41e554-b11c-83ee-a81c-2ff537aeb0a7
"""
function safe_wind_ref(z_wind::T, h::T; d_frac::T=0.8, z0m_frac::T=0.08, n_above::T=4.0) where {T}
  d = d_frac * h
  z0m = z0m_frac * h
  z_safe = d + n_above * z0m
  z_wind >= z_safe ? (z_wind, false) : (z_safe, true)
end

pow_075(x::T) where {T<:Real} = x^0.75
cuberoot(x::T) where {T<:Real} = x^(1.0 / 3.0)

exp_u_terms(canopy_height_o::T, canopy_height_u::T, gamma_u::T) where {T<:Real} =
  exp(gamma_u * (1 - canopy_height_u / canopy_height_o))

exp_g_terms(canopy_height_o::T, canopy_height_u::T) where {T<:Real} =
  exp(4.0 * (1 - canopy_height_u / canopy_height_o))

"""
    aero_exp_terms(canopy_height_o, canopy_height_u, z_wind, clumping, Tair, wind_sp, lai_o)

Precompute the aerodynamic terms that are independent of the canopy-energy
iteration state (e.g., `SH_o_p` and `L`-dependent stability correction).

Workflow:
1. Compute geometric/wind primitives (`d`, `z0`, `ustar`) from canopy height and wind forcing.
2. Build `coef_L`, which maps sensible heat to inverse Monin-Obukhov length:
   `L⁻¹ = coef_L * SH_o_p`.
3. Precompute expensive nonlinear terms (`lai_o^0.75`, `(lai_o*clumping)^(1/3)`,
   and several `exp(...)` factors) used repeatedly in resistance formulas.
4. Estimate overstory/understory boundary-layer resistances (`rb_o`, `rb_u`)
   from wind profile and Reynolds/Nusselt relationships.

The returned tuple is designed to be cached in `AeroConsts` and reused across
sub-iterations, minimizing repeated `^`/`exp` work while keeping the runtime
path in `aerodynamic_conductance_jl` compact.
"""
function aero_exp_terms(canopy_height_o::T, canopy_height_u::T, z_wind::T, clumping::T,
  Tair::T, wind_sp::T, lai_o::T;
  ρ_air::T=T(1.225), cp_air::T=T(1010.0), rb_scale::T=one(T)) where {T<:Real}
  k = T(0.4)
  g = T(9.8)

  lai_o_pow075 = pow_075(lai_o)
  gamma_u = 0.1 + lai_o_pow075
  exp_u = exp_u_terms(canopy_height_o, canopy_height_u, gamma_u)
  exp_g_u = exp_g_terms(canopy_height_o, canopy_height_u)
  Le = lai_o * clumping
  Le_cuberoot = cuberoot(Le)

  if !(isfinite(wind_sp) && wind_sp > 0)
    rb_fallback = rb_scale * T(200.0)
    return zero(T), zero(T), rb_fallback, rb_fallback, lai_o_pow075, Le_cuberoot, gamma_u, exp_u, exp_g_u
  end

  # displacement height (m)
  d = 0.8 * canopy_height_o
  # roughness length (m)
  z0 = 0.08 * canopy_height_o
  # 确保参考高度在 d+z0 之上（再分析10m风 + 高冠层时 d > z_wind，log(负值) → DomainError）
  z_eff, _ = safe_wind_ref(z_wind, canopy_height_o; d_frac=T(0.8), z0m_frac=T(0.08))
  log_zh_z0 = log((z_eff - d) / z0)
  ustar = wind_sp * k / log_zh_z0 # friction velocity (m/s)
  coef_L = -(k * g) / (ρ_air * cp_air * (Tair + T(273.15)) * ustar^3)

  nu_lower = (13.3 + Tair * 0.07) / 1000000
  alfaw = (18.9 + Tair * 0.07) / 1000000
  uh = 1.1 * ustar / k

  gamma_o = (0.167 + 0.179 * uh) * Le_cuberoot
  ud = uh * exp(-gamma_o * (1 - d / canopy_height_o))
  Nu_o = cal_Nu(ud, nu_lower)
  rb_o = rb_scale * min(T(40.0), T(0.5) * T(0.1) / (alfaw * Nu_o))

  un_d = uh * exp(-gamma_u * (1 - canopy_height_u * 0.8 / canopy_height_o))
  Nu_u = cal_Nu(un_d, nu_lower)
  rb_u = rb_scale * min(T(40.0), T(0.5) * T(0.1) / (alfaw * Nu_u))

  return ustar, coef_L, rb_o, rb_u, lai_o_pow075, Le_cuberoot, gamma_u, exp_u, exp_g_u
end


function AeroConsts!(ac::AeroConsts{T},
  canopy_height_o::T, canopy_height_u::T, z_wind::T, clumping::T,
  Tair::T, wind_sp::T, lai_o::T;
  ρ_air::T=T(1.225), cp_air::T=T(1010.0), rb_scale::T=one(T)) where {T<:Real}

  ustar, coef_L, rb_o, rb_u, lai_o_pow075, Le_cuberoot, gamma_u, exp_u, exp_g_u =
    aero_exp_terms(canopy_height_o, canopy_height_u, z_wind, clumping, Tair, wind_sp, lai_o;
      ρ_air, cp_air, rb_scale)

  @pack! ac = ustar, coef_L, rb_o, rb_u, lai_o_pow075, Le_cuberoot, gamma_u, exp_u, exp_g_u
  nothing
end



@inline function stability_Ψh(ζ::T) where {T<:Real}
  ζ >= 0 ? -5 * ζ : 2 * log((1 + sqrt(1 - 16 * ζ)) / 2)
end

@inline stability_ϕh(ζ::T) where {T<:Real} = ζ > 0 ? 1 + 5 * ζ : (1 - 16 * ζ)^(-0.5)

# Paulson (1970) 的积分形式。沿用热稳定函数的 16、5 与 ζ 的范围。
@inline function stability_Ψm(ζ::T) where {T<:AbstractFloat}
  ζ >= 0 && return -5ζ
  x = sqrt(sqrt(1 - 16ζ))
  2log((1 + x) / 2) + log((1 + x^2) / 2) - 2atan(x) + T(π) / 2
end

"""
    wind_stability(ζn, r)

给定用中性摩擦速度计算的 ζn = (z-d)/L 和 r = z₀ₘ/(z-d)，返回
(修正后摩擦速度与中性值之比 q, ζ)。稳定层结只取与中性连续的分支。
"""
function wind_stability(ζn::T, r::T) where {T<:AbstractFloat}
  iszero(ζn) && return (one(T), zero(T))
  a = -log(r)
  if ζn > 0
    # q = 1/(1+cζ)，ζ q³ = ζn。在 ζ = 1/(2c) 折返，大于极值时取转折点。
    c = 5(1 - r) / a
    limit = min(one(T), inv(2c))
    qmin = inv(1 + c * limit)
    ζn >= limit * qmin^3 && return (qmin, limit)
    q = (1 + 2cos(acos(clamp(1 - T(13.5) * c * ζn, -one(T), one(T))) / 3)) / 3
    return q, ζn / q^3
  end

  # 不稳定支在 [-2,0] 单调。牛顿法同时使用两端的动量梯度。
  lo, hi = T(-2), zero(T)
  ζ = max(lo, ζn)
  for _ in 1:12
    D = a - stability_Ψm(ζ) + stability_Ψm(r * ζ)
    q = a / D
    f = ζ * q^3 - ζn
    (ζ == lo && f >= 0 || abs(f) <= 8eps(T) * max(one(T), abs(ζn))) && return q, ζ
    δϕ = inv(sqrt(sqrt(1 - 16ζ))) - inv(sqrt(sqrt(1 - 16r * ζ)))
    step = f / (q^3 * (1 - 3δϕ / D))
    if f > 0
      hi = ζ
    else
      lo = ζ
    end
    ζ = lo < ζ - step < hi ? ζ - step : (lo + hi) / 2
  end
  q = a / (a - stability_Ψm(ζ) + stability_Ψm(r * ζ))
  q, ζ
end

"""
    ra_updateH(canopy_height_o, canopy_height_u, zh, log_zh_z0, inv_k_ustar, ustar,
      SH_o_p, n, coef_L, gamma_u, exp_u, exp_g_u)

Update aerodynamic resistances (`ra_o`, `ra_u`, `ra_g`) for current sensible
heat flux `SH_o_p`. This function isolates the iteration-dependent stability
part so the main aerodynamic function stays easier to read.
"""
function ra_updateH(SH_o_p::FT, z_wind, canopy_height_o::FT, canopy_height_u::FT,
  ustar::FT, coef_L::FT, gamma_u::FT, exp_u::FT, exp_g_u::FT;
  kB_inv::FT=log(FT(10.0)), ra_g_min::FT=FT(120.0), couple_momentum::Bool=false,
  ground_resistance::Symbol=:total)

  if !(isfinite(ustar) && ustar > 0 && isfinite(coef_L))
    return FT(200.0), FT(200.0), FT(600.0)
  end

  d = FT(0.8) * canopy_height_o
  z0m = FT(0.08) * canopy_height_o
  z0h = exp(-kB_inv) * z0m
  z_eff, _ = safe_wind_ref(z_wind, canopy_height_o; d_frac=FT(0.8), z0m_frac=FT(0.08))
  zh = z_eff - d
  log_zh_z0h = log(zh / z0h)

  k = FT(0.4)
  # ζ = (z-d)/L. Limit ζ, not the dimensional inverse length.
  inv_L::FT = coef_L * SH_o_p
  if couple_momentum
    q, ζ = wind_stability(zh * inv_L, z0m / zh)
    ustar *= q
    ζ0 = ζ * (z0h / zh)
  else
    ζ = clamp(zh * inv_L, FT(-2.0), FT(1.0))
    ζ0 = clamp(z0h * inv_L, FT(-2.0), FT(1.0))
  end
  inv_k_ustar = inv(k * ustar)

  # Businger-Dyer integrated heat-stability correction.
  ra_neutral::FT = inv_k_ustar * log_zh_z0h
  ra_corrected::FT = inv_k_ustar *
                     (log_zh_z0h - stability_Ψh(ζ) + stability_Ψh(ζ0))
  ra_o::FT = isfinite(ra_corrected) && ra_corrected > 0 ? ra_corrected : ra_neutral

  ϕh::FT = stability_ϕh(ζ)
  kh_o = FT(0.41) * ustar * (canopy_height_o - d) / ϕh
  ra_u = canopy_height_o / (gamma_u * kh_o) * (exp_u - 1)

  # kh_u = kh_o * exp(-4 * (1 - canopy_height_u / canopy_height_o))
  ra_g = canopy_height_o / (FT(4.0) * kh_o) * (exp(FT(4.0)) - exp_g_u)
  ra_g += ra_u + ra_o
  ra_g = ground_heat_path(ground_resistance, ra_g, ra_o + ra_u, ra_g_min)
  return ra_o, ra_u, ra_g
end

# total 含地表至参考高度的整条风阻力，above 为下层冠层以上的公共段 [s m⁻¹]。
# :lower 把下限移到地表支路，:series 将同一数值解释为附加的表面阻力。
@inline function ground_heat_path(mode, total, above, minimum)
  mode === :total && return max(minimum, total)
  mode === :lower && return max(above + minimum, total)
  mode === :series && return total + minimum
  throw(ArgumentError("ground_resistance must be :total, :lower or :series"))
end

export safe_wind_ref
