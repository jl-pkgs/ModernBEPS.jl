const ε_canopy = 0.98
const ε_ground = 0.96

# 各层假设叶、茎均匀混合，使用同一遮蔽几何。sun 是单位地面的受光植物面积。
@inline function _canopy_layer(pai, lai, Ω, μ, above)
  k = μ > 0 ? 0.5 * Ω / μ : 0.0
  intercepted = -expm1(-k * pai)
  sun = clamp(2μ * above * intercepted, 0.0, pai)
  diffuse = -expm1(-0.5 * Ω * pai / (0.537 + 0.025 * lai))
  f = pai > 0 ? lai / pai : 0.0
  return (; pai, sun, f, intercepted, diffuse)
end

function _canopy_geometry!(leaf, geo, μ)
  (; lai_o, lai_u, pai_o, pai_u, Ω) = geo
  o = _canopy_layer(pai_o, lai_o, Ω, μ, 1.0)
  u = _canopy_layer(pai_u, lai_u, Ω, μ, 1 - o.intercepted)
  (; PAI, LAI) = leaf
  PAI.o_sunlit, PAI.o_shaded = o.sun, pai_o - o.sun
  PAI.u_sunlit, PAI.u_shaded = u.sun, pai_u - u.sun
  LAI.o_sunlit, LAI.o_shaded = o.f * o.sun, o.f * PAI.o_shaded
  LAI.u_sunlit, LAI.u_shaded = u.f * u.sun, u.f * PAI.u_shaded
  return (; o, u)
end

# 两个半透明层与地面的漫射交换。t 为透过率，r 为反射率，up/down 为层自身源项。
# 先消去地面与下层间的往返反射，再解两冠层间的上下行通量 [W m⁻²]。
@inline function _diffuse_exchange(sky, o, u, ground_source, ground_reflectance)
  g = ground_reflectance
  inv_g = 1 / max(1 - g * u.r, eps(Float64))
  source = (ground_source + g * u.down) * inv_g
  reflectance = g * u.t * inv_g
  up0 = u.up + u.t * source
  r = u.r + u.t * reflectance
  down = (o.t * sky + o.down + o.r * up0) / max(1 - o.r * r, eps(Float64))
  up = up0 + r * down
  up_g = source + reflectance * down
  down_g = u.t * down + u.r * up_g + u.down
  out = o.r * sky + o.t * up + o.up
  return (; out, incoming_o=sky + up, incoming_u=down + up_g, down_g)
end

@inline function _solar_layer(layer, α, beam)
  direct = beam * layer.intercepted
  return (; t=1 - layer.diffuse, r=α * layer.diffuse, up=α * direct, down=0.0,
    absorbed=(1 - α) * direct, transmitted=beam * (1 - layer.intercepted), a=(1 - α) * layer.diffuse)
end

# 直射产生的散射只在本层预算内重分配，剩余直射由阳面吸收。
@inline function _sun_shade(layer, direct, diffuse, scatter)
  (; sun, pai) = layer
  pai == 0 && return (0.0, 0.0)
  beam = sun > 0 ? max(0.0, direct - scatter) : 0.0
  background = (diffuse + (direct - beam)) / pai
  return (sun > 0 ? background + beam / sun : 0.0, background)
end

function _canopy_shortwave!(leaf, env, surface, snow_o, snow_u)
  (; Rs) = env.forcing
  (; CosZs, geometry, geo) = env
  (; α_v_sw, α_n_sw, α_v, α_n, frac_snow) = surface
  (; Rns, Ra) = leaf
  snow = (α_v_sw[] + α_n_sw[]) / 2
  albedo(v, n, f) = clamp((1 - f) * (v + n) / 2 + f * snow, 0.0, 1.0)
  αo = albedo(α_v.o, α_n.o, snow_o)
  αu = albedo(α_v.u, α_n.u, snow_u)
  αg = albedo(α_v.g, α_n.g, frac_snow.g)
  _split_solar!(Ra, max(Rs, 0.0), CosZs)
  # 小时平均短波与瞬时太阳高度可能不匹配。水平直射不超过大气顶入射量。
  beam = min(Ra.Rs_dir, 1367 * max(CosZs, 0.0))
  sky = max(Rs, 0.0) - beam
  Ra.Rs_dir, Ra.Rs_df = beam, sky
  o = _solar_layer(geometry.o, αo, beam)
  u = _solar_layer(geometry.u, αu, o.transmitted)
  sw = _diffuse_exchange(sky, o, u, αg * u.transmitted, αg)
  Ra.Rns_o_dir, Ra.Rns_o_df = o.absorbed, o.a * sw.incoming_o
  Ra.Rns_u_dir, Ra.Rns_u_df = u.absorbed, u.a * sw.incoming_u
  Ra.Rns_g_dir, Ra.Rns_g_df = (1 - αg) * u.transmitted, (1 - αg) * sw.down_g

  scatter = 0.21 * geo.Ω * exp(-max(CosZs, 0.0))
  Rns.o_sunlit, Rns.o_shaded = _sun_shade(geometry.o, Ra.Rns_o_dir, Ra.Rns_o_df,
    scatter * beam * max(0.0, 1.1 - 0.1 * geo.lai_o))
  Rns.u_sunlit, Rns.u_shaded = _sun_shade(geometry.u, Ra.Rns_u_dir, Ra.Rns_u_df,
    scatter * o.transmitted * max(0.0, 1.1 - 0.1 * geo.lai_u))
  return (; o=Ra.Rns_o_dir + Ra.Rns_o_df, u=Ra.Rns_u_dir + Ra.Rns_u_df,
    g=Ra.Rns_g_dir + Ra.Rns_g_df, reflected=sw.out)
end

# 长波同样考虑上下层间及地面反射。按各类叶片发射功率加权，保留 T⁴ 的非线性。
@inline function _thermal_layer(layer, sun, shade)
  (; pai, diffuse) = layer
  a = ε_canopy * diffuse
  β = pai > 0 ? a / pai : 0.0
  mean_B = pai > 0 ? (layer.sun * sun + (pai - layer.sun) * shade) / pai : 0.0
  emission = a * mean_B
  return (; t=1 - diffuse, r=(1 - ε_canopy) * diffuse, up=emission, down=emission, a, β, mean_B)
end

function _canopy_thermal!(leaf, env, Tg, T)
  (; geometry, sky) = env
  (; Rnl, Rn, Rns) = leaf
  Bos, Boh = blackbody(T.o_sunlit), blackbody(T.o_shaded)
  Bus, Buh = blackbody(T.u_sunlit), blackbody(T.u_shaded)
  o = _thermal_layer(geometry.o, Bos, Boh)
  u = _thermal_layer(geometry.u, Bus, Buh)
  ground = ε_ground * blackbody(Tg)
  lw = _diffuse_exchange(sky.Rl_air, o, u, ground, 1 - ε_ground)

  # 层内被遮挡的方向看到本层平均热辐射。层内交换按面积积分后为零。
  net(l, incoming, B) = l.a == 0 ? 0.0 :
    l.β * (incoming - 2B) + 2 * (ε_canopy - l.β) * (l.mean_B - B)
  Rnl.o_sunlit = net(o, lw.incoming_o, Bos)
  Rnl.o_shaded = net(o, lw.incoming_o, Boh)
  Rnl.u_sunlit = net(u, lw.incoming_u, Bus)
  Rnl.u_shaded = net(u, lw.incoming_u, Buh)
  Rn .= Rns .+ Rnl
  return (; o=o.a * lw.incoming_o - 2 * o.up, u=u.a * lw.incoming_u - 2 * u.up,
    g=ε_ground * lw.down_g - ground, upward=lw.out)
end
