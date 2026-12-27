using BEPS, Test

@testset "冠层短波与阳阴叶面积守恒" begin
  function check_sw(pai_o, pai_u; μ=0.65, Rs=650.0,
    α=Layer3(0.20, 0.16, 0.30), snow=Layer3(0.0))
    leaf, surface = LeafCache(), BEPS.SurfaceCache()
    geo = (; pai_o, pai_u, lai_o=0.8 * pai_o, lai_u=0.9 * pai_u, Ω=0.85)
    geometry = BEPS._canopy_geometry!(leaf, geo, μ)
    env = (; geo, geometry, CosZs=μ, forcing=Met(; Rs))
    surface.α_v .= α
    surface.α_n .= α
    surface.α_v_sw[], surface.α_n_sw[] = 0.94, 0.80
    surface.frac_snow .= snow
    sw = BEPS._canopy_shortwave!(leaf, env, surface, snow.o, snow.u)

    (; PAI, LAI, Rns, Ra) = leaf
    @test all(i -> 0 ≤ LAI[i] ≤ PAI[i], eachindex(LAI))
    # 两层合并后，阳面总面积应等于同一 PAI 的单层结果。
    sunlit = μ > 0 ? -2μ * expm1(-0.5 * geo.Ω * (pai_o + pai_u) / μ) : 0.0
    @test PAI.o_sunlit + PAI.u_sunlit ≈ sunlit
    @test all(x -> isfinite(x) && x ≥ 0, Rns)
    @test all(x -> x ≥ 0, values(sw))
    @test Ra.Rs_dir + Ra.Rs_df ≈ Rs atol=1e-10
    @test Ra.Rs_dir ≤ 1367 * max(μ, 0.0)
    @test sw.o + sw.u + sw.g + sw.reflected ≈ Rs atol=1e-10
    for (sun, shade, pai, lai, absorbed) in
        ((1, 2, pai_o, geo.lai_o, sw.o), (3, 4, pai_u, geo.lai_u, sw.u))
      @test PAI[sun] + PAI[shade] ≈ pai
      @test LAI[sun] + LAI[shade] ≈ lai
      @test PAI[sun] * Rns[sun] + PAI[shade] * Rns[shade] ≈ absorbed atol=1e-10
      if PAI[sun] == 0
        @test Rns[sun] == 0
      else
        @test 0 ≤ Rns[sun] - Rns[shade] ≤ 0.5 * 1367 + 1e-10
      end
    end
    return sw
  end

  @testset "低太阳高度和稀疏冠层" begin
    for μ in (-0.01, 0.0, 1e-10, 0.002)
      check_sw(3.5, 0.3; μ, Rs=15.0)
    end
    check_sw(1e-10, 0.01)
    check_sw(0.0, 0.4)
    check_sw(2.0, 0.0; μ=-0.3, Rs=0.0)
  end

  @testset "积雪和反射边界" begin
    bare = check_sw(0.0, 0.0; snow=Layer3(0.0, 0.0, 0.5))
    @test bare.reflected ≈ 650 * (0.30 + 0.87) / 2
    @test check_sw(2.0, 0.7; α=Layer3(0.0)).reflected == 0
    dry = check_sw(8.0, 2.0)
    snowy = check_sw(8.0, 2.0; snow=Layer3(0.9, 0.6, 1.0))
    @test snowy.reflected > dry.reflected
    @test check_sw(1.0, 0.4; α=Layer3(0.2, 0.15, 1.0)).g == 0
  end

  @testset "单层冠层与地面间的多次反射" begin
    # 全漫射时，到达地面的辐射是以 αg * r 为公比的几何级数。
    sw = check_sw(2.0, 0.0; μ=0.0, Rs=50.0)
    t = exp(-0.5 * 0.85 * 2.0 / (0.537 + 0.025 * 1.6))
    r = 0.20 * (1 - t)
    @test sw.g ≈ 50 * t * (1 - 0.30) / (1 - 0.30 * r)
    @test sw.reflected ≈ 50 * (r + 0.30 * t^2 / (1 - 0.30 * r))
  end
end
