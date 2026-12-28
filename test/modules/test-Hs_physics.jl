using Dates

@testset "Hs physical consistency" begin
  @testset "moist-air density" begin
    met = meteo_pack_jl(20.0, 50.0)
    met_low_pressure = meteo_pack_jl(20.0, 50.0; pressure=80.0)

    @test 1.15 < met.ρₐ < 1.25
    @test met_low_pressure.ρₐ < met.ρₐ
    @test met_low_pressure.γ < met.γ
  end

  @testset "pressure forcing" begin
    leaf = Leaf(21.0)
    conductance = Leaf(0.02)
    lai = Leaf(1.0)
    H_standard = first(sensible_heat_jl(
      leaf, 20.0, 20.0, 50.0, conductance, 0.01, lai))
    H_low_pressure = first(sensible_heat_jl(
      leaf, 20.0, 20.0, 50.0, conductance, 0.01, lai; pressure=70.0))
    @test 0 < H_low_pressure < H_standard

    forcing = MetSeries(;
      ntime=1, Rs=[500.0], Rln_in=[NaN], Tair=[20.0], RH=[50.0],
      Prcp=[0.0], Uz=[2.0])
    ps = ParamBEPS("CRO", "loam")
    dates = [DateTime(2020, 6, 21, 12)]
    run(p) = first(simulate(forcing, [2.0], dates;
      ps, state=InitState0(ps, forcing), pressure=p,
      lon=120.0, lat=35.0, maxn=1)[1].SH)
    @test isfinite(run(70.0))
    @test run(70.0) != run(101.325)
    @test_throws ArgumentError run(70_000.0)
    @test_throws DimensionMismatch simulate(forcing, [2.0], dates;
      ps, state=InitState0(ps, forcing), pressure=[70.0, 70.0])

    run_clumping(Ω) = first(simulate(forcing, [2.0], dates;
      ps, state=InitState0(ps, forcing), clumping=Ω,
      lon=120.0, lat=35.0, maxn=1)[1].SH)
    @test run_clumping(0.6) != run_clumping(0.9)
    @test_throws ArgumentError run_clumping(1.1)

    run_shared(share) = first(simulate(forcing, [6.0], dates;
      ps, state=InitState0(ps, forcing),
      canopy_aerodynamic_resistance_share=share,
      lon=120.0, lat=35.0, maxn=1)[1].SH)
    shared_default = first(simulate(forcing, [6.0], dates;
      ps, state=InitState0(ps, forcing),
      lon=120.0, lat=35.0, maxn=1)[1].SH)
    @test run_shared(0.0) == shared_default
    @test isfinite(run_shared(1.0))
    @test run_shared(1.0) != shared_default
    @test_throws ArgumentError run_shared(1.1)

    run_node() = first(simulate(forcing, [6.0], dates;
      ps, state=InitState0(ps, forcing), canopy_air_node=true,
      lon=120.0, lat=35.0, maxn=20)[1].SH)
    @test isfinite(run_node())
    @test run_node() != shared_default
    @test_throws ArgumentError simulate(forcing, [6.0], dates;
      ps, state=InitState0(ps, forcing), canopy_air_node=true,
      canopy_aerodynamic_resistance_share=0.5)
  end

  @testset "Businger-Dyer heat resistance" begin
    h, h_u, z_wind = 2.0, 0.2, 10.0
    Tair, wind, Ω, lai = 20.0, 3.0, 0.8, 4.0
    met = meteo_pack_jl(Tair, 50.0)
    aero = BEPS.aero_exp_terms(h, h_u, z_wind, Ω, Tair, wind, lai;
      ρ_air=met.ρₐ, cp_air=met.cp)
    ustar, coef_L = aero[1:2]
    gamma_u, exp_u, exp_g_u = aero[7:9]

    resistance(H) = BEPS.ra_updateH(
      H, z_wind, h, h_u, ustar, coef_L, gamma_u, exp_u, exp_g_u)

    ra_stable = first(resistance(-50.0))
    ra_neutral = first(resistance(0.0))
    ra_unstable, _, ra_ground = resistance(50.0)
    ra_low_kB = first(BEPS.ra_updateH(
      0.0, z_wind, h, h_u, ustar, coef_L, gamma_u, exp_u, exp_g_u;
      kB_inv=1.0))
    ra_high_kB, _, ra_ground_high = BEPS.ra_updateH(
      0.0, z_wind, h, h_u, ustar, coef_L, gamma_u, exp_u, exp_g_u;
      kB_inv=5.0, ra_g_min=300.0)
    aero_scaled = BEPS.aero_exp_terms(h, h_u, z_wind, Ω, Tair, wind, lai;
      ρ_air=met.ρₐ, cp_air=met.cp, rb_scale=1.5)

    @test ra_stable > ra_neutral > ra_unstable > 0
    @test ra_high_kB > ra_low_kB
    @test ra_ground >= 120.0
    @test ra_ground_high >= 300.0
    @test aero_scaled[3] ≈ 1.5 * aero[3]
    @test aero_scaled[4] ≈ 1.5 * aero[4]

    d, z0h = 0.8h, 0.1 * 0.08h
    zh = z_wind - d
    inv_L = coef_L * 50.0
    ζ = clamp(zh * inv_L, -2.0, 1.0)
    ζ0 = clamp(z0h * inv_L, -2.0, 1.0)
    expected = (log(zh / z0h) - BEPS.stability_Ψh(ζ) +
                BEPS.stability_Ψh(ζ0)) / (0.4 * ustar)
    @test ra_unstable ≈ expected rtol=1e-12
  end

  @testset "leaf energy balance and relaxation" begin
    Tair, Δ, γ, VPD, cp = 20.0, 0.145, 0.066, 1.0, 1005.0
    Gw, Gw_wet, Gh, wet_fraction, Rn = 0.005, 0.01, 0.02, 0.0, 1000.0
    ρ_air = meteo_pack_jl(Tair, 50.0).ρₐ

    Tc = BEPS.Leaf_Temperature_jl(Tair, Δ, γ, VPD, cp,
      Gw, Gw_wet, Gh, wet_fraction, Rn, false; ρ_air)
    Tc_bounded = BEPS.Leaf_Temperature_jl(Tair, Δ, γ, VPD, cp,
      Gw, Gw_wet, Gh, wet_fraction, Rn, true; ρ_air)
    p_star = (Gw + Gw_wet * wet_fraction) / γ
    H = ρ_air * cp * Gh * (Tc - Tair)
    LE = ρ_air * cp * p_star * (VPD + Δ * (Tc - Tair))

    @test Tc > Tair + 5.0
    @test Tc_bounded == Tair + 5.0
    @test H + LE ≈ Rn rtol=1e-12
    @test BEPS.relax_leaf_temperature(Tc, Tair, 0.5, 5.0) ≈ Tair + 2.5
    @test BEPS.relax_leaf_temperature(NaN, Tair, 0.5, 5.0) == Tair

    Tc_new, Tc_old = Leaf(NaN), Leaf(Tair)
    BEPS.relax_leaf_temperatures!(Tc_new, Tc_old, 1.0, Inf)
    @test all(==(Tair), Tc_new)
  end

  @testset "sensible heat is not silently clipped" begin
    Tair, RH = 20.0, 50.0
    H_o, H_u, _ = sensible_heat_jl(
      Leaf(0.0), 20.0, Tair, RH, Leaf(0.02), 0.01, Leaf(10.0))

    @test H_o < -200.0
    @test H_u < -200.0
  end
end
