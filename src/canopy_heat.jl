# 同一空气节点上的阳叶、阴叶、地表交换。x = Tmix − Ta [K]，e 为节点水汽压 [kPa]。
# 叶气温差 d = Tleaf − Tmix [K]，H = a d，LE = v (s₀ + Δ (x + d) − e)。
# w 与 v 的区别是升华按等质量液水换算，只用于水汽收支。
function solve_moist_node(a, v, w, emission, rn, Tleaf, Ta, Ts, ea, Eg, s₀, Δ,
  ρcp, γ, R, rg, bounds; ground=nothing)

  isfinite(R) && 0 < R <= rg || throw(ArgumentError("expected finite R and 0 < R <= rg"))
  # 线性叶能量方程。零面积叶类不参与交换。
  den = max.(a + emission + Δ .* v, floatmin(Float64))
  source = (rn + emission .* (Tleaf .- Ta) - s₀ .* v) ./ den
  kt = (emission + Δ .* v) ./ den
  ke = v ./ den

  # 消去地表支路，避免除以 rg − R。rg = Inf 表示仅求冠层内部交换。
  heat = ρcp / R                            # [W m⁻² K⁻¹]
  soil = ρcp / rg * (Ts - Ta)              # [W m⁻²]
  share = 1 - R / rg
  vapour = heat / γ                        # [W m⁻² kPa⁻¹]
  supply = vapour * ea + Eg + sum(w) * s₀  # [W m⁻²]

  # 无雪表面参与迭代时，地表感热和蒸发也响应 x、e。
  he = wx = 0.0
  if !isnothing(ground)
    heat += ground.hx
    soil = ground.h0
    share = 1.0
    he, wx = ground.he, ground.wx
    vapour += ground.we
    supply += ground.w0
  end

  # 受限叶类固定 d，其余叶类满足 d = b − k x + u e。
  b, k, u = source, kt, ke
  for _ in 1:8
    # 液态雾滴凝结放热 H_cond [W m⁻²]，不含结冰或凝华。
    # x = x₀ + β e + share H_cond / Z，D e = S + K x − H_cond。
    Z = heat + share * sum(a .* k)
    x₀ = (soil + share * sum(a .* b)) / Z
    β = (he + share * sum(a .* u)) / Z
    D = vapour + sum(w .* (1 .- Δ .* u))
    K = wx + Δ * sum(w .* (1 .- k))
    S = supply + Δ * sum(w .* b)
    e = max(0.0, (S + K * x₀) / (D - K * β))
    x = x₀ + β * e
    H_cond = 0.0
    if e > cal_es(Ta + x)
      x, e, H_cond = saturated_node_pressure(Ta, x, e, share / Z, β, D, K)
    end
    raw = source - kt .* x + ke .* e
    d = clamp.(raw, bounds...)
    fixed = raw .!= d
    next_b = ifelse.(fixed, d, source)
    next_k = ifelse.(fixed, 0.0, kt)
    next_u = ifelse.(fixed, 0.0, ke)
    if next_b == b && next_k == k && next_u == u
      return (; x, e, d, H_cond)
    end
    b, k, u = next_b, next_k, next_u
  end
  # 极端输入下若受限叶类反复切换，直接求解带限幅的两个标量方程。
  _bracket_moist_node(source, kt, ke, a, w, Δ, Ta, soil, heat, share,
    supply, vapour + sum(w), bounds, he, wx)
end

# 从未约束解出发，沿两个守恒方程给出的直线求与饱和曲线的交点。
function saturated_node_pressure(Ta, x, e, α, β, D, K)
  de = (K * α - 1) / (D - K * β)  # [kPa / (W m⁻²)]
  dx = α + β * de                 # [K / (W m⁻²)]
  lo, hi = 0.0, D * (e - cal_es(Ta + x))
  # 叶温受限时凝结放热可提高水汽供给，初始估计并非严格上界。
  for _ in 1:32
    e + de * hi <= cal_es(Ta + x + dx * hi) && break
    hi *= 2
  end
  for _ in 1:48
    q = (lo + hi) / 2
    if e + de * q > cal_es(Ta + x + dx * q)
      lo = q
    else
      hi = q
    end
  end
  x += dx * hi
  x, cal_es(Ta + x), hi
end

function _bracket_moist_node(b, k, u, a, w, Δ, Ta, soil, heat, share, supply, loss, bounds, he, wx)
  x_min, x_max = (soil .+ share * sum(a) .* bounds) ./ heat
  # 各叶类均取温差上限，先估算无凝结时的温升上界。
  K = wx + Δ * sum(w)
  e_max = (supply + Δ * sum(w) * last(bounds) + K * x_max) / (loss - K * he / heat)
  x_max += he * max(e_max, 0.0) / heat
  x, e, d, H_cond = x_max, 0.0, b, 0.0
  bracketed = false
  for _ in 1:64
    # 饱和时直接结算多余水汽；未饱和时才需要对水汽压二分。
    e = cal_es(Ta + x)
    d = clamp.(b - k .* x + u .* e, bounds...)
    H_cond = max(0.0, supply + wx * x + Δ * sum(w .* (d .+ x)) - loss * e)
    if iszero(H_cond)
      lo, hi = 0.0, e
      for _ in 1:52
        e = (lo + hi) / 2
        d = clamp.(b - k .* x + u .* e, bounds...)
        if loss * e > supply + wx * x + Δ * sum(w .* (d .+ x))
          hi = e
        else
          lo = e
        end
      end
    end
    if heat * x >= soil + he * e + share * (sum(a .* d) + H_cond)
      bracketed = true
      x_max = x
    elseif bracketed
      x_min = x
    else
      x_max += max(1.0, x_max - x_min)
    end
    x = bracketed ? (x_min + x_max) / 2 : x_max
  end
  (; x, e, d, H_cond)
end

function moist_leaf_terms(cache, Tleaf, Ω, Ta, Ts, Tc, ec, met, water, snow,
  Eg, pressure, R, rg, bounded; leaf_only=false)
  (; Gh, Gw, Gw_wet, PAI, LAI, Rn) = cache
  pai, lai, t = SVector{4}(PAI), SVector{4}(LAI), SVector{4}(Tleaf)
  ρcp = met.ρₐ * met.cp
  a = ρcp .* SVector{4}(Gh) .* pai                  # [W m⁻² K⁻¹]
  rn = SVector{4}(Rn) .* pai                        # [W m⁻²]

  # 复用蒸腾和截留蒸发的温湿度、面积及汽化潜热基准。
  air = meteo_pack_jl(Tc, clamp(100 * ec / cal_es(Tc), 0.0, 100.0); pressure)
  gv = air.cp * air.ρₐ / air.γ
  wet = SVector{4}(Gw_wet) .* pai
  liquid = SVector{4}(Gw) .* lai + wet .* SVector(water.o, water.o, water.u, water.u)
  vl = (gv * met.λ / air.λ) .* liquid
  vi = gv .* wet .* SVector(snow.o, snow.o, snow.u, snow.u)
  v = vl + vi                                       # [W m⁻² kPa⁻¹]
  w = vl + (met.λ / λ_snow) .* vi
  s₀ = air.es + air.Δ * (Ta - Tc)                   # [kPa]

  # 净辐射对叶温的局部响应，按层分摊。:leaf 仅让绿叶遮挡长波。
  area = SVector(pai[1] + pai[2], pai[3] + pai[4])
  optical = leaf_only ? SVector(lai[1] + lai[2], lai[3] + lai[4]) : area
  cover = 1 .- exp.(-0.5 .* Ω .* optical ./ (0.537 .+ 0.025 .* optical))
  o, u = cover ./ max.(area, floatmin(Float64))
  emission = (8 * 0.98 * 5.67e-8) .* (t .+ 273.15).^3 .* pai .* SVector(o, o, u, u)
  bounds = bounded ? (-3.0, 5.0) : (-Inf, Inf)
  (; a, v, w, emission, rn, t, Ta, Ts, met.ea, Eg, s₀, air.Δ, ρcp, met.γ, R, rg, bounds)
end

function moist_leaf_exchange(terms)
  (; a, ρcp, Ts, Ta, R, rg) = terms
  (; x, e, d, H_cond) = solve_moist_node(values(terms)...)
  H = a .* d
  Hg = (ρcp * (Ts - Ta) - R * (sum(H) + H_cond)) / rg
  (; H, Hg, H_cond, Tmix=Ta + x, emix=e, Tleaf=(Ta + x) .+ d, d)
end

# 将 Kondo & Ishida (1997) 的湿表面关系用于空气节点。只在浮力交换更强时替代强迫对流。
function buoyant_resistance(R, b, T, e, Ta, ea, pressure)
  virtual(T, e) = (T + 273.15) * (1 + 0.61 * ea2q(clamp(e, 0.0, pressure), pressure))
  ΔTv = virtual(T, e) - virtual(Ta, ea)            # [K]
  ΔTv <= 0 && return R
  min(R, inv(b * cbrt(ΔTv)))                       # [s m⁻¹]
end

# 诊断节点温湿度决定浮力，浮力又决定公共阻力。保留地表至节点的串联阻力。
function ventilated_leaf_exchange(t, b, pressure)
  effective(u) = buoyant_resistance(t.R, b, u.Tmix, u.emix, t.Ta, t.ea, pressure)
  node = moist_leaf_exchange(t)
  effective(node) == t.R && return node, t
  lo, hi = 0.0, t.R
  terms = t
  for _ in 1:44
    R = (lo + hi) / 2
    terms = (; t..., R, rg=t.rg - t.R + R)
    node = moist_leaf_exchange(terms)
    if effective(node) < R
      hi = R
    else
      lo = R
    end
    hi - lo < 1e-10 * R && break
  end
  node, terms
end

# 无雪地表无独立储热。用土壤第一层中心温度与表面间的导热系数 ks [W m⁻² K⁻¹]。
function snowfree_skin(state, ps, z_water, λ, dt, field_capacity)
  UpdateThermal_κ(state, ps)
  UpdateThermal_Cv(state, ps)
  ks = 2state.κ[1] / state.dz[1]
  (; θ_sat, θ_res) = ps.hydraulic
  rs = soil_vapour_resistance(state.θ_prev[1], θ_sat[1], field_capacity, θ_res[1])
  pond = z_water > 0
  # 与原积水蒸发相同，上限为当前积水量，下限为每子步凝结 0.002 mm。
  limits = pond ? (-0.002 * λ / dt, ρ_w * z_water * λ / dt) : (0.0, Inf)
  (; ks, T1=state.Tsoil_c[1], rs=pond ? 100.0 : rs, pond, limits)
end

# 消去表面温度 Ts = Ta + x + r Hg。Hg = h0 - hx x + he e，
# LEg = w0 + wx x - we e，均为 W m⁻²。rg = R 时仍有有限解。
function skin_response(skin, Rn, Ta, s₀, Δ, ρcp, γ, R, rg)
  (; ks, T1, rs) = skin
  r = (rg - R) / ρcp
  v = ρcp / (γ * (rg - R + rs))           # [W m⁻² kPa⁻¹]
  q = Rn + ks * (T1 - Ta)                  # [W m⁻²]
  den = 1 + r * (ks + Δ * v)
  h0 = (q - v * s₀) / den
  hx, he = (ks + Δ * v) / den, v / den
  we = he * (1 + r * ks)
  (; h0, hx, he, w0=we * s₀ + he * Δ * r * q, wx=he * Δ, we, r, q)
end

function coupled_skin_exchange(t, skin, Rn)
  (; a, Ta, s₀, Δ, ρcp, γ, R, rg) = t
  g = skin_response(skin, Rn, Ta, s₀, Δ, ρcp, γ, R, rg)
  (; x, e, d, H_cond) = solve_moist_node(values(t)...; ground=g)
  Eg = g.w0 + g.wx * x - g.we * e
  if !(skin.limits[1] <= Eg <= skin.limits[2])
    # 供水受限时固定蒸发量，将土壤导热阻力串联到地表支路，重新求解。
    Eg = clamp(Eg, skin.limits...)
    Ts = skin.T1 + (Rn - Eg) / skin.ks
    node = moist_leaf_exchange((; t..., Ts, Eg, rg=rg + ρcp / skin.ks))
    return (; node..., Tsurf=Ts - node.Hg / skin.ks, Eg)
  end
  Hg = g.h0 - g.hx * x + g.he * e
  Tmix = Ta + x
  (; H=a .* d, Hg, H_cond, Tmix, emix=e, Tleaf=Tmix .+ d, d, Tsurf=Tmix + g.r * Hg, Eg)
end

# 在最终接受的冠层空气状态下只结算一次地表通量，迭代中不扣水。
function finish_skin(skin, Rn, Tcan, ecan, met, R, rg)
  g = skin_response(skin, Rn, Tcan, cal_es(Tcan), cal_slope(Tcan),
    met.ρₐ * met.cp, met.γ, R, rg)
  Eg = clamp(g.w0 - g.we * ecan, skin.limits...)
  Hg = (g.q - Eg) / (1 + g.r * skin.ks)
  Ts = Tcan + g.r * Hg
  (; Hg, Ts, G=skin.ks * (Ts - skin.T1), evap=Eg / met.λ)
end
