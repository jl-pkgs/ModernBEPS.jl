using BEPS, Test, Dates, DataFrames

ntime = 6
forcing = MetSeries{Float64}(; ntime)
forcing.Tair .= 15.0
forcing.Prcp .= 1.0
dates = collect(DateTime(2020, 1, 1):Hour(1):DateTime(2020, 1, 1, ntime - 1))

model = ParamBEPS(25, 8)
state = InitState0(model, forcing)

@testset "Bonan crop irrigation" begin
    n = 10 * 24
    met = MetSeries(; ntime=n, Rs=fill(350.0, n), Rln_in=fill(350.0, n),
        Tair=fill(20.0, n), RH=fill(50.0, n), Prcp=zeros(n), Uz=fill(3.0, n))
    clock = range(DateTime(2020, 6, 1, 16); step=Hour(1), length=n)
    ps = ParamBEPS("CRO", "loam")
    st = InitState0(ps, met)
    roots = BEPS.root_availability(ps)
    st.θ[1:ps.N] .= roots.wp
    st.θ_prev .= st.θ
    st.ψ .= 0.0
    st.Tsoil_c .= 20.0
    st.Tsoil_p .= 20.0
    initial = copy(st.θ)
    lai = fill(2.0, 10)
    opts = (; ps, state=st, VARS_STATE=[:θ], VARS_CACHE=Symbol[])
    base = simulate(met, lai, clock; opts..., SolveSM_fn=SolveSM_Bonan)
    off = simulate_irrigated(met, lai, clock; opts..., spinup_days=10)
    @test isequal(off[1], base[1])
    @test off[3].vectors.θ == base[3].vectors.θ
    @test all(iszero, off[5])

    # Calibrating plant physiology must not move the management threshold.
    default = BEPS.irrigation_thresholds(ps)
    @test default.critical ≈ 0.70 .* roots.fc[1:4]
    sensitive = deepcopy(ps)
    sensitive.ψ_min = 500.0
    @test BEPS.irrigation_thresholds(sensitive) == default
    @test BEPS.irrigation_thresholds(ps, 3300.0) == default
    critical = BEPS.irrigation_thresholds(ps, 500.0).critical
    h = ps.hydraulic
    @test all(i -> BEPS.cal_ψ(critical[i], h.θ_sat[i], h.ψ_sat[i], h.b[i]) ≈ -500.0, 1:4)
    for suction in (0.0, -500.0, 100.0, NaN, Inf)
        @test_throws ArgumentError simulate_irrigated(met, lai, clock; opts..., irrigation_suction_cm=suction)
    end

    # Trigger on net deficit to the critical level, but refill to field capacity.
    profile = (; z_snow=0.0, z_water=0.0, Tsoil_c=[20.0], dz=[0.05, 0.10, 0.20, 0.40, 1.25],
        θ=[0.25, 0.25, 0.25, 0.25, 0.0])
    limits = (; fc=fill(0.375, 4), critical=fill(0.25, 4))
    @test BEPS.irrigation_request(profile, limits) == 0
    profile.θ[1] = 0.125
    @test BEPS.irrigation_request(profile, limits) ≈ 100.0
    profile.θ[4] = 0.30
    @test BEPS.irrigation_request(profile, limits) == 0

    wet = simulate_irrigated(met, lai, clock; opts...)
    water = wet[5]
    @test simulate_irrigated(met, lai, clock; opts..., irrigation_suction_cm=3300.0)[5] == water
    @testset "ChinaFlux station routing" begin
        # Grass and crop sites can share the same ParamVeg table.
        crop = simulate_site(met, lai, clock; opts..., site="CRO_test", SolveSM_fn=SolveSM_Bonan)
        grass = simulate_site(met, lai, clock; opts..., site="GRA_test", SolveSM_fn=SolveSM_Bonan)
        control = simulate_site(met, lai, clock; opts..., site="CRO_test", SolveSM_fn=SolveSM_BEPS)
        @test crop[2].irrigation_mm == water
        @test crop[3].vectors.θ == wet[3].vectors.θ
        @test !hasproperty(grass[2], :irrigation_mm)
        @test grass[3].vectors.θ == base[3].vectors.θ
        @test !hasproperty(control[2], :irrigation_mm)
        @test isequal(control[1], simulate(met, lai, clock; opts..., SolveSM_fn=SolveSM_BEPS)[1])

        calibrated = deepcopy(ps)
        BEPS.update!(calibrated, [[:hydraulic, :profile, :b, 1]], [10.0])
        SM_obs = repeat(roots.wp, 1, n)
        SM_obs[1, :] .= 0.25
        SM_obs[1, 2:2:end] .+= 0.01
        _, et_obs, states_obs, _ = simulate_site(met, lai, clock;
            opts..., ps=calibrated, site="CRO_test", SolveSM_fn=SolveSM_Bonan,
            SM_obs, VARS_STATE=[:θ, :ψ])
        @test !hasproperty(et_obs, :irrigation_mm)
        @test states_obs.vectors.θ == SM_obs'
        @test states_obs.vectors.ψ[1, 1] ≈ -5221.59 atol=0.01  # cm, calibrated Campbell profile

        dates_utc = collect(clock)
        params = [ps.veg.Ω]
        routing = (; paths=[[:veg, :Ω]], lon=120.0, lat=20.0,
            site="CRO_test", SolveSM_fn=SolveSM_Bonan)
        predicted = BEPS.predict(params, ps, met, lai, dates_utc; routing...)
        expected = simulate_irrigated(met, lai, clock; ps, state=InitState0(ps, met))
        @test predicted[2].irrigation_mm == expected[5]

        # Observed water content belongs in the score, not in the site simulation.
        dates_local = dates_utc .+ Hour(8)
        days = 1:length(lai)
        obs = DataFrame(; date=Date.(dates_local[1:24:end]), lai, GPP_obs=2.0 .+ days,
            ET_obs=1.0 .+ days, Hs_obs=10.0 .* days, SM_5cm=0.20 .+ 0.01 .* days,
            TS_5cm=20.0 .+ days)
        depths = (; depths_SM=[0.05], depths_TS=[0.05])
        score = goodness(params, ps, met, lai, dates_utc; routing..., depths..., FluxDay=obs)
        @test isequal(score, BEPS_GOF(predicted[1], predicted[3], dates_local, obs; depths...))
    end
    deficit = 1000 * sum(i -> st.dz[i] * (roots.fc[i] - base[3].vectors.θ[24, i]), 1:4)
    @test all(iszero, water[1:24])
    @test 40 < sum(water[25:36]) <= deficit + 1e-8
    @test all(iszero, water[37:192])
    @test wet[3].vectors.θ[36, 1] > base[3].vectors.θ[36, 1]
    @test st.θ == initial
    @test all(iszero, simulate_irrigated(met, lai, clock; opts..., clumping=0.1)[5])
    met.Prcp[24] = 5.0
    @test all(iszero, simulate_irrigated(met, lai, clock; opts...)[5][1:48])
    @test_throws ArgumentError simulate_irrigated(met, lai, clock; opts..., depletion=0)
    @test_throws ArgumentError simulate_irrigated(met, lai, clock; opts..., SM_obs=zeros(5, n))

    # Ponding during a scheduled event must leave only natural infiltration.
    ponded = deepcopy(st)
    ponded.θ[1:ps.N] .= 0.25
    ponded.z_water = 1e-4  # m
    plain = deepcopy(ponded)
    dt = 180.0  # s
    scheduled_rate = 0.2  # cm/h
    added = Ref(NaN)
    function scheduled!(st, ps, inf, dt)
        added[] = BEPS.irrigate_bonan!(st, ps, inf, dt, scheduled_rate)
    end
    BEPS.UpdateSoilMoisture(ponded, ps, dt; SolveSM_fn=scheduled!)
    BEPS.UpdateSoilMoisture(plain, ps, dt; SolveSM_fn=SolveSM_Bonan)
    @test added[] == 0
    @test ponded.inf > 0
    @test (ponded.θ, ponded.inf, ponded.z_water, ponded.runoff) ==
        (plain.θ, plain.inf, plain.z_water, plain.runoff)

    # A full column can accept only the amount drained; rejected irrigation is not runoff.
    st.θ[1:ps.N] .= ps.hydraulic.θ_sat
    st.θ_prev .= st.θ
    st.f_water .= 1.0
    st.ETi .= 0.0
    st.r_rain_g = 0.0
    rate = ps.hydraulic.K_sat[1]  # cm/h
    accepted = BEPS.irrigate_bonan!(st, ps, 0.0, 180.0, rate)
    @test accepted ≈ ps.hydraulic.K_sat[ps.N] * 180 / 360
    @test st.inf == 0.0
    @test st.θ[1:ps.N] ≈ ps.hydraulic.θ_sat
end

##
@testset "soilwater standalone + calibration helpers" begin
  ntime = 6
  forcing = MetSeries{Float64}(; ntime)
  forcing.Tair .= 15.0
  forcing.Prcp .= 1.0
  dates = collect(DateTime(2020, 1, 1):Hour(1):DateTime(2020, 1, 1, ntime - 1))

  model = ParamBEPS(25, 8)
  state = InitState0(model, forcing)

  df = simulate_SM(forcing, dates; ps=model, state)
  @test nrow(df) == ntime
  @test "inf" in names(df)
  @test "z_water" in names(df)
  @test "θ1" in names(df)

  paths = [[:r_drainage]]
  theta = [model.r_drainage]
  df_pred = predict_SM(theta, model, forcing, dates; paths)
  @test nrow(df_pred) == ntime
  @test "inf" in names(df_pred)

  depths_SM = Float64[0.05, 0.15, 0.30, 0.60, 1.0]
  vars_SM = map(_sm_varname, depths_SM)
  nlayer = Int(model.N)
  θ_cols = [Symbol(:θ, j) for j in 1:nlayer]
  SM_sim_mat = hcat([df_pred[!, c] for c in θ_cols]...)
  SM_sim = interp_depths(SM_sim_mat, depths_SM)
  SM_obs = DataFrame()
  for j in eachindex(vars_SM)
    SM_obs[!, vars_SM[j]] = SM_sim[:, j]
  end

  gof = goodness_SM(theta, model, forcing, dates; paths, SM_obs, depths_SM)
  @test nrow(gof) == length(depths_SM)
  @test "KGE" in names(gof)
end
