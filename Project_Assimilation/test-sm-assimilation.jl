using BEPS, Dates, Test
include(joinpath(@__DIR__, "..", "src", "sm_assimilation.jl"))

@testset "Daily soil-moisture assimilation" begin
    obs_days = Date(2020, 6, 1):Day(1):Date(2020, 6, 4)
    dates = DateTime(first(obs_days)):Hour(1):DateTime(2020, 6, 4, 23)
    ntime = length(dates)
    state, ps = setup(25, 4; Ta=20.0, θ0=0.18)
    nlayer = Int(state.n_layer)
    state.θ[1:nlayer] .= 0.18
    state.θ_prev .= state.θ
    lai = fill(2.0, length(obs_days))
    function met_series(; Prcp=zeros(ntime), Tair=fill(20.0, ntime))
        MetSeries(; ntime, Rs=fill(180.0, ntime), Rln_in=fill(330.0, ntime), Tair,
            RH=fill(55.0, ntime), Prcp, Uz=fill(2.0, ntime))
    end
    forcing = met_series()
    options = (; ps, state, kstep=900.0, VARS_STATE=[:θ, :z_snow])
    baseline_obs = fill(NaN, nlayer, length(obs_days))
    baseline_obs[1, 1:2] .= (0.20, 0.27)
    obs = align_daily_sm_obs(baseline_obs, obs_days, dates)
    no_flow!(st, model, inf, dt) = nothing

    @testset "Causal daily alignment" begin
        values = Union{Missing,Float64}[0.20 0.30 missing 0.60; NaN 1.2 0.33 0.40]
        aligned = align_daily_sm_obs(values, DateTime.(obs_days) .+ Hour(12), dates)
        @test findall(isfinite.(aligned[1, :])) == [25, 49]
        @test aligned[1, [25, 49]] == [0.20, 0.30]
        @test findall(isfinite.(aligned[2, :])) == [73]
        @test aligned[2, 73] == 0.33
        @test all(isnan, align_daily_sm_obs(values[:, 1:1], obs_days[1:1], dates[1:24]))
        @test_throws ArgumentError align_daily_sm_obs(values, fill(first(obs_days), 4), dates)
        @test_throws DimensionMismatch align_daily_sm_obs(values, obs_days[1:2], dates)
        @test_throws DimensionMismatch simulate_sm_assim(forcing, lai, dates; options..., SM_obs=obs[1:1, :])
        @test_throws ArgumentError simulate_sm_assim(forcing, lai, dates; options..., SM_obs=obs,
            sm_dates=dates .+ Minute(30))
    end

    @testset "Disabled and all-missing parity" begin
        reference = simulate(forcing, lai, dates; options...)
        for sm in (nothing, fill(missing, size(obs)))
            wrapped = simulate_sm_assim(forcing, lai, dates; options..., SM_obs=sm)
            @test isequal(wrapped[1:4], reference)
            @test iszero(wrapped[5])
        end
    end

    @testset "Layer bounds, first substep and separate local clock" begin
        sat = ps.hydraulic.θ_sat[2]
        daily = copy(baseline_obs)
        daily[2, 1:2] .= (sat - 0.08, sat + 0.03)
        daily[3, 1:2] .= (0.20, 0.21) # below the rise threshold
        daily[4, 1:2] .= (0.11, 0.15) # already wetter in the model
        daily[5, 1:2] .= (0.20, 0.80) # implausible spike
        aligned = align_daily_sm_obs(daily, obs_days, dates)
        aligned[3, 50] = 0.38 # must ignore off-midnight input
        bound_state = deepcopy(state)
        bound_state.θ[2] = sat - 0.06
        bound_state.θ_prev .= bound_state.θ
        before = bound_state.θ[1:nlayer]
        expected = [0.25, sat, 0.18, 0.18, 0.18]
        calls = Ref(0)
        function record!(st, model, inf, dt)
            calls[] += 1
            if calls[] == 48 * 4 + 1
                @test st.θ[1:nlayer] ≈ expected
                @test st.θ_prev == st.θ
                @test inf == 0.0
            end
            nothing
        end
        _, _, states, _, added = simulate_sm_assim(forcing, lai, dates .- Hour(8);
            options..., state=bound_state, sm_dates=dates, SM_obs=aligned, SolveSM_fn=record!)
        @test calls[] == 4 * ntime
        @test findall(>(0), added) == [49]
        @test added[49] ≈ 1000 * sum((expected .- before) .* state.dz[1:nlayer])
        @test states.vectors.θ[48, :] == before
        @test states.vectors.θ[49, :] ≈ expected
        @test bound_state.θ[1:nlayer] == before

        too_dry = deepcopy(state)
        too_dry.θ[1] = 0.06
        too_dry.θ_prev .= too_dry.θ
        dry_obs = copy(obs)
        dry_obs[1, [25, 49]] .= (0.10, 0.14)
        result = simulate_sm_assim(forcing, lai, dates;
            options..., state=too_dry, SM_obs=dry_obs, SolveSM_fn=no_flow!)
        @test iszero(result[5]) # the allowed rise cannot reach the soil's lower bound
    end

    @testset "Rain, snow, frozen layers and missing days" begin
        for rain_hour in (1, 48, 49) # older observation day, newer day, current hour
            rain = zeros(ntime)
            rain[rain_hour] = 1.1
            result = simulate_sm_assim(met_series(; Prcp=rain), lai, dates;
                options..., SM_obs=obs, SolveSM_fn=no_flow!)
            @test iszero(result[5])
        end
        rain = zeros(ntime)
        rain[1] = 0.2
        light_rain = simulate_sm_assim(met_series(; Prcp=rain), lai, dates;
            options..., SM_obs=obs, SolveSM_fn=no_flow!)
        @test light_rain[5][49] ≈ 1000 * (obs[1, 49] - obs[1, 25]) * state.dz[1]
        air = copy(forcing.Tair)
        air[1] = -2.0
        @test iszero(simulate_sm_assim(met_series(; Prcp=rain, Tair=air), lai, dates;
            options..., SM_obs=obs, SolveSM_fn=no_flow!)[5])

        snow_state = deepcopy(state)
        snow_state.m_snow.g = 0.05
        snow_state.z_snow = snow_state.m_snow.g / snow_state.ρ_snow
        _, _, snowy, _, added = simulate_sm_assim(forcing, lai, dates;
            options..., state=snow_state, SM_obs=obs, SolveSM_fn=no_flow!)
        @test snowy.scalars.z_snow[49] == 0 # no snow remains at the candidate time
        @test iszero(added)

        # The legacy surface routine diagnoses layer 1 temperature itself;
        # use layer 2 to exercise a prescribed frozen soil layer.
        ts = fill(20.0, size(obs))
        ts[2, 49] = -3.0
        frozen_obs = copy(obs)
        frozen_obs[1, :] .= NaN
        frozen_obs[2, :] .= obs[1, :]
        @test iszero(simulate_sm_assim(forcing, lai, dates;
            options..., SM_obs=frozen_obs, TS_obs=ts, SolveSM_fn=no_flow!)[5])

        daily = copy(baseline_obs)
        daily[1, 2:3] .= (NaN, 0.32) # never compare across the missing day
        gap = align_daily_sm_obs(daily, obs_days, dates)
        @test iszero(simulate_sm_assim(forcing, lai, dates;
            options..., SM_obs=gap, SolveSM_fn=no_flow!)[5])
    end

    @testset "Both physical soil-water solvers continue after correction" begin
        dry_state, _ = setup(ps; Ta=20.0, θ0=0.14)
        dry_options = (; options..., state=dry_state)
        site = "CRO_test"
        _, irrigated_et, _, _ = simulate_site(forcing, lai, dates;
            dry_options..., site, SolveSM_fn=BEPS.SolveSM_Bonan)
        @test sum(irrigated_et.irrigation_mm[1:48]) > 0

        for solver in (BEPS.SolveSM_BEPS, BEPS.SolveSM_Bonan)
            control = simulate(forcing, lai, dates; dry_options..., SolveSM_fn=solver)
            _, et, states, _, added = simulate_sm_assim(forcing, lai, dates;
                dry_options..., site, SM_obs=obs, SolveSM_fn=solver)
            @test !hasproperty(et, :irrigation_mm)
            @test findall(>(0), added) == [49]
            rise = obs[1, 49] - obs[1, 25]
            deficit = obs[1, 49] - control[3].vectors.θ[48, 1]
            @test added[49] ≈ 1000 * min(rise, deficit) * dry_state.dz[1]
            @test states.vectors.θ[1:48, :] == control[3].vectors.θ[1:48, :]
            @test all(isfinite, states.vectors.θ)
            @test states.vectors.θ[49, 1] > control[3].vectors.θ[49, 1]
            @test states.vectors.θ[50, 1] != states.vectors.θ[49, 1]
        end
    end

    @testset "Consecutive increments and causal response" begin
        daily = copy(baseline_obs)
        daily[1, 3] = 0.33
        aligned = align_daily_sm_obs(daily, obs_days, dates)
        flux, et, states, _, added = simulate_sm_assim(forcing, lai, dates;
            options..., SM_obs=aligned, SolveSM_fn=no_flow!)
        @test findall(>(0), added) == [49, 73]
        @test added[[49, 73]] ≈ 1000 * state.dz[1] .* diff(daily[1, 1:3])

        daily[1, 3] = 0.25 # available only from hour 73
        perturbed = align_daily_sm_obs(daily, obs_days, dates)
        flux2, et2, states2, _, added2 = simulate_sm_assim(forcing, lai, dates;
            options..., SM_obs=perturbed, SolveSM_fn=no_flow!)
        past = 1:72
        @test added2[past] == added[past]
        @test states2.vectors.θ[past, :] == states.vectors.θ[past, :]
        @test isequal(flux2[past, :], flux[past, :])
        @test isequal(et2[past, :], et[past, :])
        @test iszero(added2[73])
    end

    @testset "Ponding gate" begin
        rain = zeros(ntime)
        rain[24] = 0.8 # [mm], below the rain threshold
        light_rain = met_series(; Prcp=rain)
        _, _, _, _, drained = simulate_sm_assim(light_rain, lai, dates;
            options..., SM_obs=obs, SolveSM_fn=no_flow!)
        @test drained[49] > 0

        slow_drain = deepcopy(ps)
        slow_drain.hydraulic.K_sat[1] = 1e-6 # force ponding under the same rain
        _, _, ponded, _, added = simulate_sm_assim(light_rain, lai, dates;
            options..., ps=slow_drain, SM_obs=obs, SolveSM_fn=no_flow!, VARS_STATE=[:z_water])
        @test ponded.scalars.z_water[24] > 0
        @test iszero(ponded.scalars.z_water[49])
        @test iszero(added)
    end
end
