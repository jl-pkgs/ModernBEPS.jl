# 水汽平衡两侧同除以 1.6：g 为气孔 CO₂ 导度，gb_h 为边界层水汽导度 / 1.6 [mol m⁻² s⁻¹]。
# h = h₀ + (1 − h₀) g/(g + gb_h)，g = g₀ + k h。取二次方程的正根。
@inline function leaf_surface_gas(k, g₀, gb_h, h₀)
  b = g₀ + k - gb_h
  q = gb_h * (g₀ + k * h₀)
  D = sqrt(b^2 + 4q)
  g = b >= 0 ? (b + D) / 2 : 2q / (D - b)
  h = h₀ + (1 - h₀) * g / (g + gb_h)
  g, h
end

# 以净同化 A [μmol m⁻² s⁻¹] 为未知量。每次都在同一个 Ci [ppm] 比较三种限制。
function leaf_assimilation(gb, Ca, g₀, m, Rd, V, J, Γ, K, h₀, gb_h=gb)
  upper = min(V / 2, J * (Ca - Γ) / (4Ca + 8Γ), V * (Ca - Γ) / (Ca + K)) - Rd
  if upper <= 0
    # 暗呼吸时气孔保持 g₀，各限制分别有解析根。
    (J == 0 || V == 0) && return -Rd
    Ac = solve_quad(Ca, gb, g₀, V, K, Γ, 1.0, Rd)
    Aj = solve_quad(Ca, gb, g₀, J, 8Γ, Γ, 4.0, Rd)
    return clamp(min(Ac, Aj, V / 2 - Rd), -Rd, 0.0)
  end

  lo, hi = 0.0, min(upper, gb * (Ca - Γ))
  # 极干时湿度正反馈可能导致多解。先在 A/(Cs g) 的峰值处检查残差，
  # 若已低于补偿点或供碳不足，就在此之前找低导度分支。
  A = hi
  u = g₀ / gb_h
  z = 1 - h₀ - u
  if z > 0 && m > 0
    x = (u + sqrt(u^2 + z * u * h₀)) / z  # 峰值处 x = g/gb_h
    y = gb_h * (x - u) * (1 + x) / (m * (x + h₀))  # A/Cs
    A = min(hi, Ca * y / (1 + y / gb))
  end
  for iter in 1:60
    Cs = Ca - A / gb
    k = m * A / Cs
    g, h = leaf_surface_gas(k, g₀, gb_h, h₀)
    Ci = Cs - A / g
    if Ci <= Γ
      hi = A
      A = (lo + hi) / 2
      continue
    end

    j, c = J / (4Ci + 8Γ), V / (Ci + K)
    rate = (Ci - Γ) * min(j, c)
    F = min(rate, V / 2) - Rd - A
    abs(F) < 1e-10 && return A
    if F > 0
      lo = A
    else
      hi = A
    end

    # 限制项切换时导数不连续，牛顿步越界或进展慢则二分。
    dg = m * Ca * h / (Cs^2 * (1 - k * (1 - h₀) * gb_h / (g + gb_h)^2))
    dCi = -1 / gb - 1 / g + A * dg / g^2
    slope = rate >= V / 2 ? 0.0 : j < c ? j * 3Γ / (Ci + 2Γ) : c * (K + Γ) / (Ci + K)
    trial = A + F / (1 - slope * dCi)
    A = iter <= 10 && lo < trial < hi ? trial : (lo + hi) / 2
  end
  A
end

function coupled_photosynthesis_jl(Tleaf, Rsn, ea, gb_w, Vcmax25, β, g0_w, g1_w,
  _ci, Tcan, _le, Ca=CO2_air; pc=nothing, gross_gpp=false)
  # 边界层导度按冠层空气温度换算，生化速率和饱和水汽压使用该类叶温。
  Tk_air = Tcan + 273.13                                # [K]
  gb_mol = m_umol(gb_w, Tk_air)                         # H₂O [mol m⁻² s⁻¹]
  gb, gb_h = gb_mol / 1.4, gb_mol / 1.6
  g₀, m = g0_w / 1.6, g1_w * β / 1.6
  h₀ = clamp(ea / cal_es(Tleaf), 0.0, 1.0)
  Γ, K, fr, fj, fv = init_photo_consts(Tleaf + 273.13)
  PPFD = 4.55 * 0.5 * Rsn                               # [μmol m⁻² s⁻¹]
  PPFD < 0.5 && (PPFD = 0.0)
  Rd = Vcmax25 * 0.004657 * (PPFD > 5 ? 0.4 : 1.0) * fr
  V = Vcmax25 * fv
  Jmax = max(0.0, 2.39 * Vcmax25 - 14.2) * fj
  J = PPFD > 0 ? Jmax * PPFD / (PPFD + 2.1 * Jmax) : 0.0
  An = leaf_assimilation(gb, Ca, g₀, m, Rd, V, J, Γ, K, h₀, gb_h)
  uptake = max(0.0, An)
  Cs = Ca - An / gb
  g, _ = leaf_surface_gas(m * uptake / Cs, g₀, gb_h, h₀)
  Ci = Cs - An / g
  umol_m(1.6g, Tk_air), gross_gpp ? max(0.0, An + Rd) : uptake, Ci
end
