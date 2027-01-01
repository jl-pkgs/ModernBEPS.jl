using BEPS, Dates, Test

@testset "Available water and uptake weights" begin
    ps = ParamBEPS("CRO", "loam")
    s = InitState0(ps, MetSeries(; ntime=1, Tair=[25.0]))
    fc = SOIL_PARAMS[find_SoilType("loam")].θ_vfc
    wp = ps.hydraulic.θ_res[1]
    s.Tsoil_p .= 25.0
    for (fraction, response) in ((0.0, 0.0), (0.25, 0.5), (0.5, 1.0), (1.0, 1.0))
        s.θ .= wp + fraction * (fc - wp)
        s.w_norm .= NaN
        soil_water_factor_v2(s, ps; field_capacity=fc)
        @test s.f_stress[1:5] ≈ response .* s.f_temp[1:5]
        @test sum(s.w_norm[1:5]) ≈ 1.0
        @test s.f_soilwater ≈ max(0.1, response * s.f_temp[1])
    end
    s.θ[1] = wp
    soil_water_factor_v2(s, ps; field_capacity=fc)
    @test s.w_norm[1] == 0
    @test sum(s.w_norm[2:5]) ≈ 1.0
    for invalid in (wp, 0.99, NaN)
        @test_throws ArgumentError soil_water_factor_v2(s, ps; field_capacity=invalid)
    end
end

@testset "Daily stem area and leaf energy coupling" begin
    n = 48
    dates = collect(DateTime(2020, 6, 20):Hour(1):DateTime(2020, 6, 21, 23))
    met = MetSeries(; ntime=n, Rs=fill(400.0, n), Rln_in=fill(350.0, n),
        Tair=fill(20.0, n), RH=fill(50.0, n), Prcp=zeros(n), Uz=fill(3.0, n))
    ps = ParamBEPS("CRO", "loam")
    state = InitState0(ps, met)
    run(; kw...) = simulate(met, [2.0, 2.0], dates; ps, state, lon=120.0, lat=35.0,
        canopy_air_node=true, conserve_shortwave=true, VARS_CACHE=[:LAI, :PAI, :Tc_new], kw...)
    fixed = (0.2 * ps.veg.LAI_max_o, 0.2 * ps.veg.LAI_max_u)
    @test run()[1] == run(; sai=fill(fixed, 2), field_capacity=nothing,
        couple_leaf_area=false, snow_phase=false, soil_evap_fc=nothing)[1]
    for invalid in (-0.1, Inf, NaN)
        @test_throws ArgumentError run(; sai=fill((invalid, 0.0), 2))
    end
    @test_throws DimensionMismatch run(; sai=[fixed])
    @test_throws ArgumentError run(; snow_phase=:unknown)
    @test run(; snow_phase=true)[1] == run(; snow_phase=:conductive)[1]
    sai = [(0.0, 0.0), (0.3, 0.2)]
    f, _, _, c = run(; sai)
    g, _, s, coupled = run(; sai, couple_leaf_area=true)
    @test c.LAI == coupled.LAI && c.PAI == coupled.PAI
    @test vec(sum(c.PAI .- c.LAI; dims=2)) ≈ repeat([0.0, 0.5]; inner=24)
    @test f.LH[1:24] ≈ g.LH[1:24] atol=1e-8
    @test f.LH[25:48] != g.LH[25:48]
    @test c.Tc_new != coupled.Tc_new
    @test all(isfinite, s.vectors.θ)
    @test all(isfinite, g.GPP)
end

@testset "Snow phase mass and energy" begin
    density = 250.0
    for (depth, active) in ((0.03, 0.03), (0.05, 0.05), (0.20, 0.02)),
            (temp, water) in ((3.0, 0.0), (-2.0, 0.01), (-2.0, 1e-6), (-2.0, 0.0))
        land = SnowLand{Float64}(; T_snow0=temp, T_surf=temp)
        snow = Layer3(0.0, 0.0, density * depth)
        cover = min(1.0, depth / 0.05)
        z, pond = BEPS.snow_phase_change!(land, snow, density, depth, water, cover)
        melt = (pond - water) * BEPS.ρ_w
        @test pond >= 0 && z >= 0 && snow.g ≈ density * z
        @test snow.g + pond * BEPS.ρ_w ≈ density * depth + water * BEPS.ρ_w
        @test melt * 3.34e5 ≈ 2228.261 * density * active * (temp - land.T_snow0) atol=1e-9
        @test land.T_surf ≈ temp - cover * (temp - land.T_snow0) atol=1e-12
        if temp > 0 || water == 0.01
            @test land.T_snow0 ≈ 0 atol=1e-12
        else
            @test pond ≈ 0 atol=1e-12
        end
    end
end

@testset "Snow–soil interface flux" begin
    density = 250.0
    κ = BEPS.cal_κ_snow(density)
    function transfer(depth, bottom, soil; mode=:conductive)
        old = SnowLand{Float64}(; T_snow1=bottom, T_snow2=bottom, T_mix0=-5.0)
        new = SnowLand{Float64}()
        g, _ = BEPS.surface_temperature_jl!(0.0, -4.0, -4.0, 60.0,
            depth, 0.0, density, 1.0, 0.05, 1.2, 2e6, 2e6, 0.01,
            0.0, 0.0, 0.0, 0.0, 8.0, soil, old, new; snow_phase=mode)
        g, new
    end
    for depth in (0.051, 0.20), (bottom, soil) in ((-2.0, -6.0), (-3.0, -3.0), (-6.0, 1.0))
        g, new = transfer(depth, bottom, soil)
        dz = depth - 0.04
        @test min(bottom, soil) <= new.T_snow2 <= max(bottom, soil)
        @test g ≈ (new.T_snow2 - soil) / (dz / (2κ) + 0.025 / 1.2)
        @test g ≈ 1.2 * (new.T_mix0 - soil) / 0.025 atol=1e-12
        # Initially isothermal bottom pair: the lower snow layer loses exactly G Δt.
        @test 2228.261 * density * dz * (bottom - new.T_snow2) ≈ g * 360 atol=1e-9
    end
    for depth in (0.0, 0.02, 0.05)
        @test transfer(depth, -2.0, 1.0) == transfer(depth, -2.0, 1.0; mode=true)
    end
end

@testset "Surface available water and evaporation" begin
    evap(θ, fc) = first(evaporation_soil_jl(20.0, 20.0, 50.0, 200.0, 0.02,
        Layer3(0.0), 0.0, 0.0, 0.0, Layer3(0.0), 250.0, θ, 0.45;
        soil_evap_fc=fc, wilting=0.1))
    @test evap(0.05, 0.3) == evap(0.1, 0.3) < evap(0.2, 0.3) < evap(0.3, 0.3)
    @test evap(0.3, 0.3) == evap(0.4, 0.3) ≈ evap(0.45, nothing)
    @test evap(0.2, 0.3) ≈ evap(0.225, nothing)
    for fc in (0.1, 0.46, NaN)
        @test_throws ArgumentError evap(0.2, fc)
    end
end

@testset "Dry canopy budget per ground area" begin
    met = MetSeries(; ntime=1, Rs=[180.0], Rln_in=[400.0], Tair=[20.0],
        RH=[70.0], Prcp=[0.0], Uz=[3.0])
    ps = ParamBEPS("CRO", "loam")
    state = InitState0(ps, met)
    fields = [:LAI, :PAI, :Gw, :Gh, :Rn, :Tc_new]
    _, _, _, c = simulate(met, [1.5], [DateTime(2020, 6, 21, 4)]; ps, state,
        lon=120.0, lat=35.0, couple_leaf_area=true, conserve_shortwave=true,
        sai=[(0.5, 0.0)], VARS_CACHE=fields)
    air = BEPS.meteo_pack_jl(20.0, 70.0)
    ΔT = c.Tc_new .- 20.0
    active = (-3 .< ΔT .< 5) .& (c.PAI .> c.LAI)
    @test any(active)
    heat = c.Gh .* ΔT .* c.PAI
    water = c.Gw .* (air.VPD .+ air.Δ .* ΔT) .* c.LAI ./ air.γ
    residual = c.Rn .* c.PAI .- air.ρₐ * air.cp .* (heat .+ water)
    @test maximum(abs, residual[active]) < 1e-9
end
