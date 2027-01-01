include("canopy_heat.jl")

function latent_heat(Ta::Float64, Ts::Float64, gw::Float64, met::NamedTuple)
  (; VPD, Δ, γ, cp, ρₐ) = met
  (VPD + Δ * (Ts - Ta)) * ρₐ * cp * gw / γ
  # (met.VPD + met.slope * (Ts - Ta)) * met.ρₐ * met.cp * gw / met.γ
end

function latent_heat!(leleaf::Leaf, Gw::Leaf, VPD, slope, Tc_old::Leaf, Tair, ρₐ, cp, γ)
  leleaf.o_sunlit = Gw.o_sunlit * (VPD + slope * (Tc_old.o_sunlit - Tair)) * ρₐ * cp / γ
  leleaf.o_shaded = Gw.o_shaded * (VPD + slope * (Tc_old.o_shaded - Tair)) * ρₐ * cp / γ
  leleaf.u_sunlit = Gw.u_sunlit * (VPD + slope * (Tc_old.u_sunlit - Tair)) * ρₐ * cp / γ
  leleaf.u_shaded = Gw.u_shaded * (VPD + slope * (Tc_old.u_shaded - Tair)) * ρₐ * cp / γ
end

function transpiration_jl(T_leaf::Leaf, Ta::Float64, RH::Float64,
  Gtrans::Leaf, lai::Leaf; pressure::Float64=101.325)

  met = meteo_pack_jl(Ta, RH; pressure)
  (; ρₐ, cp, VPD, λ, Δ, γ) = met

  T = Leaf() # transpiration
  # Luo, 2018, JGR-Biogeosciences
  T.o_sunlit = (VPD + Δ * (T_leaf.o_sunlit - Ta)) * ρₐ * cp * Gtrans.o_sunlit / γ
  T.o_shaded = (VPD + Δ * (T_leaf.o_shaded - Ta)) * ρₐ * cp * Gtrans.o_shaded / γ
  T.u_sunlit = (VPD + Δ * (T_leaf.u_sunlit - Ta)) * ρₐ * cp * Gtrans.u_sunlit / γ
  T.u_shaded = (VPD + Δ * (T_leaf.u_shaded - Ta)) * ρₐ * cp * Gtrans.u_shaded / γ

  trans_o = (T.o_sunlit * lai.o_sunlit + T.o_shaded * lai.o_shaded) / λ
  trans_u = (T.u_sunlit * lai.u_sunlit + T.u_shaded * lai.u_shaded) / λ

  trans_o, trans_u
end



function sensible_heat(T_w::FT, T_a::FT, ρₐ::FT, cp::FT, gH::FT)::FT
  (T_w - T_a) * ρₐ * cp * gH
end

function sensible_heat(T_leaf::Leaf, T_a::FT, ρₐ::FT, cp::FT, gH::Leaf)
  SH = Leaf()
  SH.o_sunlit = (T_leaf.o_sunlit - T_a) * ρₐ * cp * gH.o_sunlit
  SH.o_shaded = (T_leaf.o_shaded - T_a) * ρₐ * cp * gH.o_shaded
  SH.u_sunlit = (T_leaf.u_sunlit - T_a) * ρₐ * cp * gH.u_sunlit
  SH.u_shaded = (T_leaf.u_shaded - T_a) * ρₐ * cp * gH.u_shaded
  SH
end

# Resistance from the diagnostic air node to the reference height [s m⁻¹].
# A collapsed or inverted canopy has no positive interlayer path.
function heat_node_resistance(node, ra_o, ra_u, ra_g, exp_u=nothing)
  node === :overstory && return ra_o
  lower = min(ra_g, ra_o + max(ra_u, 0.0))
  node === :understory && return lower
  node === :midpoint && return (ra_o + lower) / 2
  node === :distributed && !isnothing(exp_u) ||
    throw(ArgumentError("expected a known heat node and an attenuation factor for :distributed"))
  ra_o + mean_path_fraction(exp_u) * (lower - ra_o)
end

# 热源沿两参考高度之间的垂向距离均匀分布。沿用 ra_u 的指数廓线，
# 对归一化阻力 expm1(αs)/expm1(α) 在 s ∈ [0,1] 上求平均。exp_u = exp(α)。
function mean_path_fraction(exp_u::T) where {T<:AbstractFloat}
  exp_u > 0 || throw(ArgumentError("expected positive exp_u"))
  α = log(exp_u)
  # 两高度重合或衰减很小时，直接相减会丢失有效数字。
  abs(α) < T(0.01) && return T(0.5) - α * (inv(T(12)) - α^2 / T(720))
  inv(α) - inv(exp_u - one(T))
end

# Steady heat exchange at fixed leaf and surface temperatures. Ground resistance
# includes the path from canopy air to the reference height.
function shared_sensible_heat(Tleaf::Leaf, Ts, Ta, ρcp, Gh::Leaf, pai::Leaf, ra_o, ra_g)
  0 < ra_o <= ra_g || throw(ArgumentError("expected 0 < ra_o <= ra_g"))
  g = Gh .* pai                             # [m s-1] per unit ground area
  r = ra_g - ra_o                           # [s m-1] ground to canopy air
  dT = Tleaf .- Ta
  source = sum(g .* dT)
  total = inv(ra_o) + sum(g)
  # Eliminate the ground branch without dividing by r, even for r = 0.
  denom = 1 + r * total
  ΔTcan = (r * source + (Ts - Ta)) / denom
  Hground = ρcp * (total * (Ts - Ta) - source) / denom
  H = ρcp .* g .* (dT .- ΔTcan)
  return H[1] + H[2], H[3] + H[4], Hground, Ta + ΔTcan
end

# Linearized layer losses per unit ground area [W m⁻² K⁻¹]. Hold canopy
# vapour pressure and incident longwave fixed; both leaf faces emit.
function layer_heat_slopes(cache, lai, Ω, T, Tcan, met, water, snow)
  pair(x) = SVector(x[1] + x[2], x[3] + x[4])
  (; Gh, Gw, Gw_wet, PAI, LAI) = cache
  ρcp = met.ρₐ * met.cp
  wet = SVector(water.o + snow.o, water.u + snow.u)
  gv = pair(Gw .* LAI) + wet .* pair(Gw_wet .* PAI)
  latent = (ρcp * cal_slope(Tcan) / met.γ) .* gv
  cover = 1 .- exp.(-0.5 .* Ω .* lai ./ (0.537 .+ 0.025 .* lai))
  emission = (8 * 0.98 * 5.67e-8) .* cover .* (SVector(T.o, T.u) .+ 273.15).^3
  ρcp .* pair(Gh .* PAI), latent + emission
end

# One simultaneous temperature correction about the fixed-leaf node.
# A = Rn - LE [W m⁻²]; a, b are sensible and other loss slopes, respectively.
function heat_response(H, A, a, b, ρcp, ra_o, ra_g)
  f = a ./ max.(a + b, floatmin(Float64))
  source = f .* (A - H)
  k = f .* b
  r = ra_g - ra_o
  # Eliminate the ground branch without dividing by r (possibly zero).
  scale = sum(source) / (ρcp + r * (ρcp / ra_o + sum(k)))
  ΔTc = r * scale
  source - k .* ΔTc, -ρcp * scale, ΔTc
end

function sensible_heat_jl(T_leaf::Leaf, T_ground::FT, Ta::FT, RH::FT,
  Gheat::Leaf, Gheat_g::FT, lai::Leaf; pressure::FT=FT(101.325))

  met = meteo_pack_jl(Ta, RH; pressure)
  (; ρₐ, cp) = met # cp: specific heat of moist air above canopy

  SH = sensible_heat(T_leaf, Ta, ρₐ, cp, Gheat)
  SH_o::FT = SH.o_sunlit * lai.o_sunlit + SH.o_shaded * lai.o_shaded
  SH_u::FT = SH.u_sunlit * lai.u_sunlit + SH.u_shaded * lai.u_shaded

  SH_g::FT = (T_ground - Ta) * ρₐ * cp * Gheat_g

  SH_o, SH_u, SH_g
end


function Leaf_Temperature_jl(Tair::Float64, Δ::Float64, γ::Float64, VPD::Float64, cp::Float64,
  Gw::Float64, Gw_wet::Float64, Gh::Float64, Xc_sl::Float64, Rn::Float64,
  constrain::Bool=true; ρ_air::Float64=ρₐ)

  p_star = (Gw + Gw_wet * Xc_sl) / γ
  Tc = Tair + (Rn - VPD * ρ_air * cp * p_star) /
              (ρ_air * cp * (Gh + Δ * p_star))

  constrain && (Tc = clamp(Tc, Tair - 3.0, Tair + 5.0))
  return Tc
end

@inline function relax_leaf_temperature(Tc_raw::T, Tc_old::T,
  relaxation::T, max_step::T) where {T<:AbstractFloat}
  isfinite(Tc_raw) || return Tc_old
  Tc_old + relaxation * clamp(Tc_raw - Tc_old, -max_step, max_step)
end

function relax_leaf_temperatures!(Tc_new::Leaf, Tc_old::Leaf,
  relaxation::Float64, max_step::Float64)
  Tc_new.o_sunlit = relax_leaf_temperature(Tc_new.o_sunlit, Tc_old.o_sunlit, relaxation, max_step)
  Tc_new.o_shaded = relax_leaf_temperature(Tc_new.o_shaded, Tc_old.o_shaded, relaxation, max_step)
  Tc_new.u_sunlit = relax_leaf_temperature(Tc_new.u_sunlit, Tc_old.u_sunlit, relaxation, max_step)
  Tc_new.u_shaded = relax_leaf_temperature(Tc_new.u_shaded, Tc_old.u_shaded, relaxation, max_step)
  nothing
end


function Leaf_Temperatures_jl(Tair::Float64, Δ::Float64, γ::Float64,
  VPD::Float64, cp::Float64,
  Gw::Leaf, Gw_wet::Leaf, Gh::Leaf,
  Xcl::Layer2{Float64}, Xcs::Layer3{Float64},
  # Xcs_o::Float64, Xcl_o::Float64,
  # Xcs_u::Float64, Xcl_u::Float64,
  Rn::Leaf, Tc::Leaf;
  ρ_air::Float64=ρₐ, constrain::Bool=true)

  args = (Tair, Δ, γ, VPD, cp)
  Tc.o_sunlit = Leaf_Temperature_jl(args...,
    Gw.o_sunlit, Gw_wet.o_sunlit, Gh.o_sunlit, Xcs.o + Xcl.o, Rn.o_sunlit,
    constrain; ρ_air)

  Tc.o_shaded = Leaf_Temperature_jl(args...,
    Gw.o_shaded, Gw_wet.o_shaded, Gh.o_shaded, Xcs.o + Xcl.o, Rn.o_shaded,
    constrain; ρ_air)

  Tc.u_sunlit = Leaf_Temperature_jl(args...,
    Gw.u_sunlit, Gw_wet.u_sunlit, Gh.u_sunlit, Xcs.u + Xcl.u, Rn.u_sunlit,
    constrain; ρ_air)

  Tc.u_shaded = Leaf_Temperature_jl(args...,
    Gw.u_shaded, Gw_wet.u_shaded, Gh.u_shaded, Xcs.u + Xcl.u, Rn.u_shaded,
    constrain; ρ_air)
end
