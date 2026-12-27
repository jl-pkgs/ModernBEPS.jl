using BEPS, Test

@testset "inter_prg_jl 过程调度" begin
  # 顺序驱动同一土柱，覆盖昼夜、截留、降雪和回暖；不依赖序列化的气象文件。
  ps = ParamBEPS(25, 8)
  initial, _ = setup(ps; Ta=12.0, Tsoil=12.0, θ0=0.31)
  cases(rain) = (
    (4,  Met(Rs=730.0, Tair=26.0, RH=56.0, Prcp=0.0,  Uz=2.8)),
    (6,  Met(Rs=90.0,  Tair=14.0, RH=94.0, Prcp=rain, Uz=1.5)),
    (15, Met(Rs=0.0,   Tair=-4.0, RH=75.0, Prcp=4.0,  Uz=1.8)),
    (18, Met(Rs=0.0,   Tair=-3.0, RH=85.0, Prcp=0.0,  Uz=2.4)),
    (3,  Met(Rs=530.0, Tair=7.0,  RH=58.0, Prcp=0.0,  Uz=2.2)),
    (5,  Met(Rs=620.0, Tair=23.0, RH=45.0, Prcp=0.0,  Uz=3.1)),
  )

  function replay(; reuse, rain=20.0, kw...)
    st, flux, et = deepcopy(initial), Flux(), ETFlux()
    leaf, surface = LeafCache(), BEPS.SurfaceCache()
    map(cases(rain)) do (hour, met)
      opts = reuse ? (; surface) : (;)
      BEPS.inter_prg_jl(172, hour, 120.0, 30.0, 3.0, 0.85, met,
        ps, st, flux, et, leaf; Ta_annual=11.0, opts..., kw...)
      (; flux.GPP, flux.Trans, flux.Evap, flux.Net_Rad, flux.SH, flux.LH,
        st.z_snow, st.z_water, st.ρ_snow, st.Qhc_o, st.inf, G_top=st.G[1],
        θ=copy(st.θ), Tsoil=copy(st.Tsoil_c), Tc=copy(leaf.Tc_new))
    end
  end

  @testset "复用地表缓存与原调用方式一致" begin
    y = replay(; reuse=true)
    @test y == replay(; reuse=false)
    # 另测小时末积水不足 1 mm 的分支，下一小时首步应清零。
    small = replay(; reuse=true, rain=12.0)
    @test 0 < small[2].z_water < 0.001 < y[2].z_water
    @test small == replay(; reuse=false, rain=12.0)
    @test replay(; reuse=true, kstep=600.0, SolveSM_fn=SolveSM_Bonan) ==
          replay(; reuse=false, kstep=600.0, SolveSM_fn=SolveSM_Bonan)

    # 地表能量平衡传给土壤的热通量 [W m⁻²]，取自清理前的 468595e。
    @test y[2].G_top ≈ 20.286741325543204 rtol=1e-8  # 降雨
    @test y[5].G_top ≈ 16.877975589794456 rtol=1e-8  # 回暖

    # master c75db72 的逐时参考值。ET 和 GPP 沿用末子步速率换算。
    @test y[1].GPP ≈ 1.660491003836878 rtol=1e-8
    @test y[1].Trans ≈ 0.5252991298275295 rtol=1e-8
    @test y[2].z_water ≈ 0.0016078953782571394 rtol=1e-8
    @test y[3].GPP == y[4].GPP == 0.0
    @test y[3].z_snow ≈ 0.004034254788691619 rtol=1e-8
    @test y[5].Evap ≈ 0.42137589859942504 rtol=1e-8
    @test y[6].Qhc_o ≈ -98.91364123390181 rtol=1e-8
    @test y[6].θ[1] ≈ 0.39249197512118666 rtol=1e-8
    @test y[6].Tsoil[1] ≈ 13.171476820854036 rtol=1e-8
  end

  @testset "地表反照率取决于第二层含水量" begin
    surface = BEPS.SurfaceCache()
    (; hydraulic, veg) = ps
    θ = copy(initial.θ_prev)
    θ[1] = hydraulic.θ_sat[1]
    θ[2] = 0.0
    BEPS.ground_albedo!(surface, θ, hydraulic, veg)
    @test surface.α_v.g ≈ 2 / 3 * veg.α_soil_dry
    @test surface.α_n.g ≈ 4 / 3 * veg.α_soil_dry
  end

  @testset "冠层独立求解与子步调用一致" begin
    hour, forcing = first(cases(0.0))
    leaf, surface = LeafCache(), BEPS.SurfaceCache()
    env = BEPS.prepare_hour!(leaf, surface, deepcopy(initial), forcing, ps.veg,
      172, hour, 120.0, 30.0, 3.0, 0.85)
    surface.frac_water .= 0.25
    (; frac_snow, α_v_sw, α_n_sw, α_v, α_n) = surface
    snow = (; perc_snow_o=0.0, perc_snow_u=0.0, frac_snow, α_v_sw, α_n_sw, α_v, α_n)
    other = deepcopy(leaf)
    Tc = deepcopy(surface.Tc)
    Tc.g = forcing.Tair
    Rn_o, Rn_u, Rn_g, ra_g, _ = BEPS.solve_canopy_energy_balance!(
      other, env.met, forcing, env.geo, snow, env.biophys, Tc, 0.0, env.CosZs,
      0.8, surface.frac_water)
    canopy = BEPS.canopy_exchange!(leaf, surface, env, 0.0, 0.8; atol=0.02, maxn=10)
    @test canopy == (; Rn_g, Gheat_g=1 / ra_g, Tc_u=Tc.u, Net_Rad=Rn_o + Rn_u + Rn_g)
    @test leaf.Tc_new == other.Tc_new
    @test leaf.GPP == other.GPP
  end

  @testset "子步与指定土壤水分" begin
    steps = Float64[]
    function record_step!(st, p, inf, dt)
      push!(steps, dt)
      SolveSM_BEPS(st, p, inf, dt)
    end
    replay(; reuse=true, kstep=600.0, SolveSM_fn=record_step!)
    @test steps == fill(600.0, 6 * length(cases(20.0)))
    empty!(steps)
    fixed = replay(; reuse=true, fix_sm=true, SolveSM_fn=record_step!)
    @test isempty(steps)
    @test all(x -> x.θ == initial.θ, fixed)
    @test fixed[2].inf > 0  # 指定含水量时仍计算入渗，未必有剩余积水
    @test_throws ArgumentError replay(; reuse=true, kstep=7200.0)
  end
end
