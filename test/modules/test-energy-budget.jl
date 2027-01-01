using BEPS, Dates, Test

@testset "Shortwave budget" begin
    for cosz in (-0.2, 0.0, 0.01, 0.6), Ω in (0.5, 1.0)
        _, pai = lai2(Ω, cosz, 0.5, 0.2, 2.0, 0.4)
        leaf, ra = Leaf(), Radiation()
        α = Layer3(0.1, 0.2, 0.3)
        o, u, g = BEPS.netRadiation_SW!(600.0, cosz, 2.0, 0.4, 2.5, 0.6, pai, Ω,
            0.9, 0.8, α, α, 0.0, 0.0, 0.0, leaf, ra; conserve_shortwave=true)
        @test all(isfinite, leaf)
        @test min(o, u, g) >= 0
        @test o ≈ leaf.o_sunlit * pai.o_sunlit + leaf.o_shaded * pai.o_shaded
        @test u ≈ leaf.u_sunlit * pai.u_sunlit + leaf.u_shaded * pai.u_shaded
        @test o / 0.9 + u / 0.8 + g / 0.7 ≈ (cosz > 0 ? 600.0 : 0.0)

        mixed = Leaf()
        totals = BEPS.netRadiation_SW!(600.0, cosz, 2.0, 0.4, 2.5, 0.6, pai, Ω,
            0.9, 0.8, α, α, 0.0, 0.0, 0.0, mixed, ra; scatter_shortwave=true)
        @test all(isapprox.(totals, (o, u, g)))
        @test o ≈ mixed.o_sunlit * pai.o_sunlit + mixed.o_shaded * pai.o_shaded
        @test u ≈ mixed.u_sunlit * pai.u_sunlit + mixed.u_shaded * pai.u_shaded
        if cosz == 0.6
            @test leaf.o_shaded < mixed.o_shaded < mixed.o_sunlit < leaf.o_sunlit
            @test leaf.u_shaded < mixed.u_shaded < mixed.u_sunlit < leaf.u_sunlit
        end
    end
end

@testset "Gross vs net assimilation" begin
    uptake(rs, gross) = BEPS.photosynthesis_jl(25.0, rs, 1.5, 0.6, 60.0, 1.0,
        0.0175, 8.0, 266.0, 25.0, 0.0; gross_gpp=gross)
    gs, net, ci = uptake(400.0, false)
    gs2, gross, ci2 = uptake(400.0, true)
    @test (gs, ci) == (gs2, ci2)
    rd = 60 * 0.004657 * BEPS.PhotoConsts(25.0 + 273.13).Rd_factor
    @test gross - net ≈ 0.4 * rd
    @test uptake(1.0, false)[2] == 0
    @test 0 < uptake(1.0, true)[2] < rd
    @test uptake(0.0, true)[2] == 0
end

@testset "Snow-free ground energy balance" begin
    ps = ParamBEPS("CRO", "loam")
    state, _ = setup(ps; Ta=20.0, Tsoil=18.0)
    T1 = 18.0
    state.Tsoil_c[1] = T1  # prescribed temperature, distinct from the previous step
    state.Tsoil_p[2] = 5.0
    met = meteo_pack_jl(20.0, 50.0; pressure=80.0)
    for Rn in (-60.0, 500.0)
        G = BEPS.surface_temperature!(state, ps, state.Tsnow_p, state.Tsnow_c,
            Rn, 20.0, 20.0, 50.0, 0.0, 0.0, 200.0, 0.0, 0.01,
            1e-5, 0.0, 0.0; pressure=80.0, ground_skin=true)
        Ts = state.Tsnow_c.T_surf
        H = met.ρₐ * met.cp * 0.01 * (Ts - 20.0)
        @test Rn ≈ H + G + 1e-5 * BEPS.cal_lambda(20.0) atol=1e-9
        @test G ≈ state.κ[1] * (Ts - T1) / (state.dz[1] / 2)
        @test state.Tsoil_c[1] == T1
        Rn > 0 && @test G > 100  # clipping G would violate the balance
    end
end

@testset "Shared heat node" begin
    leaf = Leaf(28.0, 21.0, 25.0, 19.0)
    pai = Leaf(1.2, 1.5, 0.1, 0.4)
    gh = Leaf(0.03, 0.025, 0.01, 0.02)
    ρcp, Ta, Ts, ra = 1200.0, 20.0, 16.0, 50.0
    heat(area, rg) = BEPS.shared_sensible_heat(leaf, Ts, Ta, ρcp, gh, area, ra, rg)
    ho, hu, hg, tc = heat(pai, 180.0)
    @test ho + hu + hg ≈ ρcp * (tc - Ta) / ra
    @test hg ≈ ρcp * (Ts - tc) / (180.0 - ra)
    @test ho ≈ ρcp * (0.03 * 1.2 * (28 - tc) + 0.025 * 1.5 * (21 - tc))
    @test heat(Leaf(), 180.0)[3] ≈ ρcp * (Ts - Ta) / 180
    @test heat(pai, ra)[4] ≈ Ts
    @test_throws ArgumentError heat(pai, 30.0)
end

@testset "Shared heat exchange height" begin
    ra, ru, rg = 40.0, 60.0, 180.0
    @test BEPS.heat_node_resistance(:understory, ra, -1.0, rg) == ra
    @test BEPS.heat_node_resistance(:understory, ra, 200.0, rg) == rg
    ρcp, Ta, Ts = 1200.0, 20.0, 23.0
    for (node, expected) in ((:overstory, ra), (:midpoint, ra + ru / 2), (:understory, ra + ru))
        r = BEPS.heat_node_resistance(node, ra, ru, rg)
        @test r == expected
        # With no foliage the location of the intermediate node is immaterial.
        _, _, bare, _ = BEPS.shared_sensible_heat(Leaf(), Ts, Ta, ρcp, Leaf(), Leaf(), r, rg)
        @test bare ≈ ρcp * (Ts - Ta) / rg
        ho, hu, hg, tc = BEPS.shared_sensible_heat(Leaf(25.0), Ts, Ta, ρcp, Leaf(0.02), Leaf(0.5), r, rg)
        ΔH, ΔHg, ΔTc = BEPS.heat_response([ho, hu], [130.0, 40.0], [24.0, 24.0], [9.0, 5.0], ρcp, r, rg)
        @test ho + hu + hg + sum(ΔH) + ΔHg ≈ ρcp * (tc + ΔTc - Ta) / r
        @test hg + ΔHg ≈ ρcp * (Ts - tc - ΔTc) / (rg - r)
    end
end

@testset "Layer heat slopes" begin
    cache = LeafCache(; LAI=Leaf(0.8, 0.2, 0.0, 0.0), PAI=Leaf(1.0, 0.5, 0.0, 0.0),
        Gh=Leaf(0.02), Gw=Leaf(0.003), Gw_wet=Leaf(0.01))
    T, Ω = 20.0, 0.8
    met = BEPS.meteo_pack_jl(T, 50.0)
    a, b = BEPS.layer_heat_slopes(cache, [1.0, 0.0], Ω, Layer3(T), T, met,
        Layer2(0.2, 0.0), Layer3(0.1, 0.0))
    ρcp = met.ρₐ * met.cp
    @test a ≈ [ρcp * 0.02 * 1.5, 0.0]
    cover = 1 - exp(-0.5 * Ω / (0.537 + 0.025))
    ε = 1e-3
    emission = cover * (BEPS.cal_Rln(0.98, T + ε) - BEPS.cal_Rln(0.98, T - ε)) / ε
    latent = ρcp * BEPS.cal_slope(T) / met.γ * (0.003 + 0.01 * 1.5 * 0.3)
    @test b ≈ [emission + latent, 0.0] rtol=1e-8
end

@testset "Linearized canopy heat response" begin
    H = [60.0, -10.0]
    A = [100.0, -25.0]
    a, b = [45.0, 20.0], [15.0, 4.0]
    ρcp, ra = 1200.0, 40.0
    for r in (0.0, 100.0)
        ΔH, ΔHg, ΔTc = BEPS.heat_response(H, A, a, b, ρcp, ra, ra + r)
        ΔT = ΔH ./ a .+ ΔTc
        @test H + ΔH ≈ A - b .* ΔT
        @test sum(ΔH) + ΔHg ≈ ρcp * ΔTc / ra atol=1e-12
        @test r * ΔHg ≈ -ρcp * ΔTc
    end
    @test BEPS.heat_response(H, H, a, b, ρcp, ra, ra) == (zeros(2), 0.0, 0.0)
    @test BEPS.heat_response(H, A, zero(a), zero(b), ρcp, ra, ra) == (zeros(2), 0.0, 0.0)
end

@testset "Energy options in simulate" begin
    met = MetSeries(; ntime=1, Rs=[600.0], Rln_in=[350.0], Tair=[20.0],
        RH=[50.0], Prcp=[0.0], Uz=[3.0])
    ps = ParamBEPS("CRO", "loam")
    state = InitState0(ps, met)
    run_energy(; kw...) = simulate(met, [2.0], [DateTime(2020, 6, 21, 4)];
        ps, state, lon=120.0, lat=35.0, kw...)
    base, et, _, _ = run_energy()
    @test base.SH == run_energy(; ground_skin=false, conserve_shortwave=false)[1].SH
    @test et.Qhg != run_energy(; ground_skin=true)[2].Qhg
    @test base.Net_Rad != run_energy(; conserve_shortwave=true)[1].Net_Rad
    f, e, _, _ = run_energy(; conserve_shortwave=true, canopy_air_node=true, ground_skin=true)
    @test isfinite(only(f.SH))
    @test f.SH ≈ e.Qhc_o + e.Qhc_u + e.Qhg

    opts = (; canopy_air_node=true, scatter_shortwave=true)
    net, _, _, _ = run_energy(; opts...)
    gross, _, states, cache = run_energy(; opts..., gross_gpp=true)
    @test only(gross.GPP) > only(net.GPP)
    @test gross.SH == net.SH && gross.LH == net.LH

    avg, water, final, leaves = run_energy(; opts..., gross_gpp=true, mean_fluxes=true)
    @test final.vectors.θ == states.vectors.θ && leaves.Gs_new == cache.Gs_new
    shared, rates, soil, canopy = run_energy(; opts..., gross_gpp=true, mean_fluxes=true,
        shared_heat_diagnostic=true)
    @test shared.SH != avg.SH
    @test shared.SH ≈ rates.Qhc_o + rates.Qhc_u + rates.Qhg
    @test shared.GPP == avg.GPP && shared.LH == avg.LH && shared.Net_Rad == avg.Net_Rad
    @test soil.vectors.θ == final.vectors.θ && canopy.Tc_new == leaves.Tc_new
    @test_throws ArgumentError run_energy(; shared_heat_diagnostic=true)
    @test_throws ArgumentError run_energy(; opts..., leaf_heat_response=:full)
    @test_throws ArgumentError run_energy(; opts..., shared_heat_diagnostic=true, leaf_heat_response=:bad)
    responses = map((:relaxed, :full)) do response
        flux, components, s, c = run_energy(; opts..., gross_gpp=true, mean_fluxes=true,
            shared_heat_diagnostic=true, leaf_heat_response=response)
        @test flux.SH ≈ components.Qhc_o + components.Qhc_u + components.Qhg
        @test flux.SH != shared.SH
        for field in (:Trans, :Evap, :GPP, :LH, :Net_Rad)
            @test flux[!, field] == shared[!, field]
        end
        @test s.vectors.θ == soil.vectors.θ && c.Tc_new == canopy.Tc_new
        flux.SH
    end
    @test responses[1] ≈ (shared.SH + responses[2]) / 2
    @test_throws ArgumentError run_energy(; opts..., heat_node=:understory)
    @test_throws ArgumentError run_energy(; opts..., shared_heat_diagnostic=true, heat_node=:bad)
    for node in (:midpoint, :understory)
        flux, rates, s, c = run_energy(; opts..., gross_gpp=true, mean_fluxes=true,
            shared_heat_diagnostic=true, leaf_heat_response=:full, heat_node=node)
        @test flux.SH != responses[2]
        @test flux.SH ≈ rates.Qhc_o + rates.Qhc_u + rates.Qhg
        @test flux.GPP == avg.GPP && flux.LH == avg.LH && flux.Net_Rad == avg.Net_Rad
        @test s.vectors.θ == final.vectors.θ && c.Tc_new == leaves.Tc_new
    end
    @test avg.SH != gross.SH
    @test avg.SH ≈ water.Qhc_o + water.Qhc_u + water.Qhg
    @test avg.GPP ≈ (avg.gpp_o_sunlit + avg.gpp_o_shaded + avg.gpp_u_sunlit + avg.gpp_u_shaded) * 0.0432
    @test run_energy(; opts..., kstep=3600.0, mean_fluxes=true)[1] == run_energy(; opts..., kstep=3600.0)[1]
    @test_throws ArgumentError run_energy(; mean_fluxes=true, kstep=350.0)
end

include("test-moist-node.jl")
