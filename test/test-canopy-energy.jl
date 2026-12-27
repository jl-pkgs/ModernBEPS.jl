using BEPS, Test, Dates

@testset "守恒冠层能量平衡" begin
  @testset "长波交换" begin
    leaf = LeafCache()
    for (pai_o, pai_u) in ((0., 0.), (2., 0.), (0., 1.), (4., 0.7))
      geo = (; pai_o, pai_u, lai_o=0.8pai_o, lai_u=0.7pai_u, Ω=0.85)
      geometry = BEPS._canopy_geometry!(leaf, geo, 0.6)
      sky = (; Rl_air=BEPS.blackbody(20.0))
      env = (; geometry, sky)
      # 等温黑体天空、植被和地面之间没有净长波交换。
      leaf.Tc_new .= 20.0
      lw = BEPS._canopy_thermal!(leaf, env, 20.0, leaf.Tc_new)
      @test maximum(abs, (lw.o, lw.u, lw.g)) < 1e-10
      leaf.Tc_new .= (32., 24., 22., 19.)
      lw = BEPS._canopy_thermal!(leaf, env, 26.0, leaf.Tc_new)
      @test lw.o + lw.u + lw.g + lw.upward ≈ sky.Rl_air atol=1e-10
      pai_u == 0 && @test leaf.Rnl.u_shaded == 0.0
      @test sum(leaf.Rnl .* leaf.PAI) ≈ lw.o + lw.u atol=1e-10
    end
  end

  @testset "叶片能量与分层通量" begin
    for (veg, wind, wet, snow, maxn) in (
      (25, 2.8, 0., 0., 10), ("ENF", 0., 0.3, 0., 10),
      ("ENF", 3., 0., 0.6, 10), ("ENF", 1., 0.2, 0., 0))
      ps = ParamBEPS(veg, 8)
      Ta = snow > 0 ? -5.0 : 25.0
      st, _ = setup(ps; Ta, Tsoil=Ta, θ0=0.31)
      leaf, surface = LeafCache(), BEPS.SurfaceCache()
      m = Met(; Tair=Ta, RH=60., Rs=680., Uz=wind)
      env = BEPS.prepare_hour!(leaf, surface, st, m, ps.veg,
        172, 4, 120., 30., 3., ps.veg.Ω, Val(:conservative))
      surface.frac_water .= wet
      surface.frac_snow .= snow
      surface.α_v_sw[], surface.α_n_sw[] = 0.94, 0.80
      (; frac_snow, α_v_sw, α_n_sw, α_v, α_n) = surface
      params = (; perc_snow_o=0., perc_snow_u=0., frac_snow, α_v_sw, α_n_sw, α_v, α_n)
      other = deepcopy(leaf)
      Tc = Layer3(Ta)
      o, u, g, _, _ = BEPS.solve_canopy_energy_balance!(other, env.met, m, env.geo,
        params, env.biophys, Tc, 0., env.CosZs, 0.8, surface.frac_water;
        canopy_energy=:conservative, atol=0.001, maxn)
      c = BEPS.canopy_exchange!(leaf, surface, env, 0., 0.8; atol=0.001, maxn)
      @test leaf.Tc_new == other.Tc_new
      @test leaf.canopy_converged == (maxn > 0)
      @test c.Net_Rad ≈ o + u + g
      @test leaf.Rn_g == c.Rn_g
      @test all(isfinite, leaf.Tc_new)
      et = ETFlux()
      BEPS.canopy_water!(st, et, leaf, surface, env, 360.)
      H_o, H_u, _ = sensible_heat_jl(leaf.Tc_new, Ta, Ta, m.RH, leaf.Gh,
        c.Gheat_g, leaf.PAI; limit=false)
      @test o ≈ H_o + env.met.λ * (et.Trans_o + et.Eil_o) + BEPS.λ_snow * et.EiS_o atol=0.02
      @test u ≈ H_u + env.met.λ * (et.Trans_u + et.Eil_u) + BEPS.λ_snow * et.EiS_u atol=0.02
      if !ps.veg.has_understory
        @test u == H_u == et.Trans_u == leaf.PAI.u_sunlit == leaf.PAI.u_shaded == 0
      end
    end
  end

  @testset "模式选择与空下层" begin
    ps = ParamBEPS(25, 8)
    state, _ = setup(ps; Ta=15., Tsoil=10., θ0=0.31)
    met = MetSeries(; ntime=3, Tair=[15., -2., 8.], RH=fill(70., 3),
      Rs=[700., 0., 500.], Uz=fill(2., 3), Prcp=[2., 5., 0.], Rln_in=fill(310., 3))
    dates = DateTime(2010, 6, 21, 3):Hour(1):DateTime(2010, 6, 21, 5)
    run_model(; kw...) = simulate(met, [3.], dates; ps, state, lon=120., lat=30., kw...)
    @test isequal(run_model(), run_model(; canopy_energy=:legacy))
    @test_throws ArgumentError run_model(; canopy_energy=:other)
    f, e, _, _ = run_model(; canopy_energy=:conservative)
    @test all(isfinite, f.SH) && all(isfinite, f.LH)
    @test all(iszero, e.Trans_u) && all(iszero, e.Eil_u) && all(iszero, e.EiS_u)
  end
end

@testset "相同气象下土壤干燥对蒸腾与冠层感热的反馈" begin
  ps = ParamBEPS(25, 4)
  dates = [DateTime(2010, 6, 21, 4)]
  forcing = MetSeries(; ntime=1, Tair=[25.], RH=[50.], Rs=[650.],
    Uz=[2.], Prcp=[0.], Rln_in=[370.])
  function response(θ0)
    state, _ = setup(ps; Ta=25., Tsoil=25., θ0)
    f, e, s, c = simulate(forcing, [3.], dates; ps, state, lon=120., lat=30.,
      canopy_energy=:conservative, SolveSM_fn=SolveSM_Bonan)
    return (; stress=s.scalars.f_soilwater[1], gs=c.Gs_new[1, 1], Tc=c.Tc_new[1, 1],
      trans=f.Trans[1], Hc=e.Qhc_o[1] + e.Qhc_u[1])
  end
  wet, dry = response(0.30), response(0.13)
  @test dry.stress < wet.stress
  @test dry.gs < wet.gs
  @test dry.trans < wet.trans
  @test dry.Tc > wet.Tc
  @test dry.Hc > wet.Hc
end
