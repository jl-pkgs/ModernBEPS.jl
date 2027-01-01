using BEPS, Dates, Test
using DataFrames: DataFrame, select, Not
include("../Project_ChinaFlux/sm_calibration.jl")

@testset "ChinaFlux 土壤水率定：剖面同步" begin
    model = with_kvexp(ParamBEPS(25, 8))
    paths = sm_paths(model, [0.05, 0.10, 0.25])
    theta0 = parameters(model; paths).value
    theta = [0.415, 0.45, 0.46, -45.0, 5.1, 0.35, 0.015]

    function check_profile(ps)
        (; profile, layers, kv, dz_cm) = ps.hydraulic
        z = cumsum(dz_cm) .- dz_cm ./ 2
        @test profile.K_sat ≈ kv.kv .* exp.(-kv.f .* z)
        for field in (:θ_sat, :ψ_sat, :b, :K_sat)
            @test getproperty.(layers, field) == getproperty(profile, field)
        end
    end

    # 固定初态和入渗，单独检查 Bonan 内部的水力参数。
    function step_sm(ps)
        st, _ = setup(ps)
        st.θ[1:5] .= [0.38, 0.35, 0.33, 0.37, 0.38]
        SolveSM_Bonan(st, ps, 0.10, 360.0)
        return st.θ[1:5]
    end

    check_profile(model)
    # 通用更新只改指定层；全剖面共享参数是站点率定的约束。
    layered = deepcopy(model)
    update!(layered, [[:hydraulic, :kv, :kv, 2], [:hydraulic, :kv, :f, 2]], [0.35, 0.015])
    check_profile(layered)
    @test layered.hydraulic.K_sat[2] ≈ 0.35 * exp(-0.015 * 10)
    @test layered.hydraulic.K_sat[1] == model.hydraulic.K_sat[1]
    ref = step_sm(model)
    @test step_sm(sm_candidate(model, paths, theta0)) == ref
    candidate = sm_candidate(model, paths, theta)
    check_profile(candidate)
    @test candidate.hydraulic.θ_sat[1:3] == theta[1:3]
    @test candidate.hydraulic.θ_sat[4:5] == model.hydraulic.θ_sat[4:5]
    @test all(==(-45.0), candidate.hydraulic.ψ_sat)
    @test all(==(5.1), candidate.hydraulic.b)
    @test all(==(0.35), candidate.hydraulic.kv.kv)
    @test all(==(0.015), candidate.hydraulic.kv.f)
    @test step_sm(candidate) != ref

    b_path = [[:hydraulic, :profile, :b, 1]]
    step_b(b) = step_sm(sm_candidate(model, b_path, [b]))
    @test step_b(5.0) != step_b(6.0)
    @test_throws DimensionMismatch sm_candidate(model, paths, theta[2:end])
    @test parameters(model; paths).value == theta0
    @test step_sm(model) == ref
end

@testset "ChinaFlux 土壤水率定：站点路由与并行隔离" begin
    model = ParamBEPS("CRO", "clay")
    model.hydraulic.θ_sat[1] = 0.30
    # 使初态接近管理吸力对应的含水量，便于在短期干旱中触发灌溉。
    model.hydraulic.ψ_sat[1] = -100.0
    model.hydraulic.b[1] = 15.0
    model = with_kvexp(model)
    depths_SM, depths_TS = [0.05], [0.05]
    paths = sm_paths(model, depths_SM)
    theta0 = parameters(model; paths).value
    theta = copy(theta0)
    theta[1] = 0.28
    @test first(sm_parameters(model; paths).bound[1]) == nextfloat(model.hydraulic.θ_res[1])
    for invalid in (0.25, model.hydraulic.θ_res[1], 1.01, Inf, NaN)
        @test_throws DomainError sm_candidate(model, paths, [invalid; theta[2:end]])
    end
    bad_model = deepcopy(model)
    bad_model.hydraulic.θ_res[1] = 0.50
    @test_throws ArgumentError sm_parameters(bad_model; paths)
    bad_model.hydraulic.θ_sat[2] = bad_model.hydraulic.θ_res[2]
    @test_throws DomainError sm_candidate(bad_model, [paths[2]], [theta[2]])
    edge_model = deepcopy(model)
    edge_model.hydraulic.θ_res[2] = 0.0
    edge_model.hydraulic.θ_sat[2] = 1.0
    @test !isnothing(sm_candidate(edge_model, paths, theta; penalize=true))
    edge_model.hydraulic.θ_res[2] = -0.01  # 未率定的层也须检查
    @test_throws DomainError sm_candidate(edge_model, paths, theta)
    @test isnothing(sm_candidate(edge_model, paths, theta; penalize=true))

    nday = 12
    ntime = nday * 24
    forcing = MetSeries(; ntime, Rs=fill(500.0, ntime), Rln_in=fill(350.0, ntime),
        Tair=fill(25.0, ntime), RH=fill(30.0, ntime), Prcp=zeros(ntime), Uz=fill(3.0, ntime))
    dates = collect(range(DateTime(2020, 5, 31, 16); step=Hour(1), length=ntime))
    dates_local = dates .+ Hour(8)
    lai = fill(2.0, nday)
    obs = DataFrame(date=unique(Date.(dates_local)), lai=lai,
        GPP_obs=range(-5.0, -7.0; length=nday), ET_obs=range(2.0, 4.0; length=nday),
        Hs_obs=range(50.0, 70.0; length=nday), SM_5cm=range(0.25, 0.28; length=nday),
        TS_5cm=range(21.0, 23.0; length=nday))
    obs_before = copy(obs)
    lon, lat = 120.0, 40.0
    kw = (; paths, depths_SM, depths_TS, lon, lat, SolveSM_fn=SolveSM_Bonan)
    evaluate(x; site="CRO_test", FluxDay=obs) =
        eval_sm(x, model, forcing, lai, dates; kw..., site, FluxDay)

    baseline, candidate = evaluate(theta0), evaluate(theta)
    for (x, result) in ((theta0, baseline), (theta, candidate))
        ps = sm_candidate(model, paths, x)
        flux, _, states, _, irrigation = simulate_irrigated(forcing, lai, dates;
            ps, state=InitState0(ps, forcing), lon, lat, SolveSM_fn=kw.SolveSM_fn)
        @test sum(irrigation) > 0
        @test isequal(result, BEPS_GOF(flux, states, dates_local, obs; depths_SM, depths_TS))
        dry = eval_sm(x, model, forcing, lai, dates; kw..., site="CRO_test", FluxDay=obs, irrigate=false)
        @test isequal(dry, evaluate(x; site="GRA_test"))
        @test dry[2].SM_5cm != result[2].SM_5cm
    end
    @test baseline[2].SM_5cm != candidate[2].SM_5cm

    # 改变 SM/TS 观测只影响评分，不改变模拟结果及其灌溉路径。
    shifted = copy(obs)
    shifted.SM_5cm .+= 0.10
    shifted.TS_5cm .-= 5.0
    gof, data_sim, data_obs = evaluate(theta; FluxDay=shifted)
    @test isequal(data_sim, candidate[2])
    @test data_obs.SM_5cm == shifted.SM_5cm
    @test data_obs.TS_5cm == shifted.TS_5cm
    @test gof.SM.KGE != candidate[1].SM.KGE
    @test gof.TS.KGE != candidate[1].TS.KGE

    trials = repeat([theta0, theta], 4)
    tasks = map(trials) do x
        Threads.@spawn evaluate(x)
    end
    @test all(isequal.(fetch.(tasks), repeat([baseline, candidate], 4)))
    @test_throws ArgumentError evaluate(theta; FluxDay=select(obs, Not(:SM_5cm)))
    @test isequal(evaluate(theta0), baseline)
    @test isequal(evaluate(theta), candidate)
    @test parameters(model; paths).value == theta0
    @test isequal(obs, obs_before)
end

@testset "ChinaFlux 土壤水率定：固定日期和深度" begin
    dates = collect(Date(2020, 6, 1):Day(1):Date(2020, 6, 5))
    dates_UTC = collect(range(DateTime(dates[1]) - Hour(8); step=Hour(1), length=24 * 4))
    obs = DataFrame(date=reverse(dates), SM_5cm=[0.9, NaN, 0.4, 0.3, 0.2],
        SM_25cm=[0.8, 0.5, missing, 0.4, -999.0])
    sim = DataFrame(date=dates[1:4], SM_5cm=[0.2, 0.3, 0.5, NaN],
        SM_25cm=[NaN, 0.4, NaN, 0.5])
    depths = [0.05, 0.25]
    for goal in (:MAE, :RMSE)
        support = sm_support(obs, dates_UTC, depths; sm_goal=goal)
        @test length.(getproperty.(support.targets, :obs)) == [3, 2]
        expected = goal == :MAE ? 0.1 / 3 / 2 : 0.1 / sqrt(3) / 2
        @test sm_score(sim, support) ≈ expected
        better = copy(sim)
        better.SM_5cm[3] = 0.4
        @test sm_score(better, support) == 0
        @test sm_score(sim[1:3, :], support) == Inf  # 少一天，不能丢弃第二个深度的日期
        @test sm_score(select(sim, Not(:SM_25cm)), support) == Inf
        for invalid in (NaN, Inf, -999.0, missing)
            invalid_sim = copy(sim)
            invalid_sim.SM_5cm = [0.2, 0.3, invalid, NaN]
            @test sm_score(invalid_sim, support) == Inf
        end
    end
    @test_throws ArgumentError sm_support(obs, dates_UTC, depths; sm_goal=:bias)
    @test_throws ArgumentError sm_support(select(obs, Not(:date)), dates_UTC, depths)
    @test_throws ArgumentError sm_support(obs, dates_UTC, depths; sm_goal=:KGE)
    @test_throws ArgumentError sm_support(vcat(obs, obs[1:1, :]), dates_UTC, depths)
    skill = sm_support(obs, dates_UTC, [0.05]; sm_goal=:NSE)
    @test sm_score(sim, skill) ≈ -0.5
    flat_sim = copy(sim)
    flat_sim.SM_5cm[1:3] .= 0.3
    for goal in (:KGE, :R, :R2)
        @test sm_score(flat_sim, sm_support(obs, dates_UTC, [0.05]; sm_goal=goal)) == Inf
    end
    @test sm_score(flat_sim, skill) ≈ 0 atol=1e-14
    @test sm_score(flat_sim, sm_support(obs, dates_UTC, [0.05]; sm_goal=:RMSE)) ≈ sqrt(0.02 / 3)
    @test sm_score(flat_sim, sm_support(obs, dates_UTC, [0.05]; sm_goal=:MAE)) ≈ 0.2 / 3
    obs.SM_5cm .= 0.3
    for goal in (:NSE, :KGE, :R, :R2)
        @test_throws ArgumentError sm_support(obs, dates_UTC, [0.05]; sm_goal=goal)
    end
    @test sm_score(sim, sm_support(obs, dates_UTC, [0.05]; sm_goal=:RMSE)) == Inf
    sim.SM_5cm[4] = 0.3
    @test isfinite(sm_score(sim, sm_support(obs, dates_UTC, [0.05]; sm_goal=:RMSE)))
    single = sm_support(obs[1:2, :], dates_UTC, [0.05]; sm_goal=:MAE)
    @test length(only(single.targets).obs) == 1
    @test sm_score(sim, single) == 0
end

@testset "ChinaFlux 土壤水率定：真实 SCE-UA 演化与复评" begin
    model = with_kvexp(ParamBEPS("CRO", "clay"))
    depths_SM, depths_TS = [0.05, 0.25], [0.05]
    paths = sm_paths(model, depths_SM)
    theta0 = parameters(model; paths).value
    ntime = 4 * 24
    forcing = MetSeries(; ntime, Rs=fill(350.0, ntime), Rln_in=fill(350.0, ntime),
        Tair=fill(25.0, ntime), RH=fill(60.0, ntime), Prcp=zeros(ntime), Uz=fill(2.0, ntime))
    dates = collect(range(DateTime(2020, 5, 31, 16); step=Hour(1), length=ntime))
    lai = fill(2.0, 4)
    obs = DataFrame(date=unique(Date.(dates .+ Hour(8))), lai=lai,
        GPP_obs=fill(5.0, 4), ET_obs=fill(3.0, 4), Hs_obs=fill(60.0, 4),
        SM_5cm=[0.22, 0.23, NaN, 0.24], SM_25cm=[missing, 0.23, 0.24, 0.25],
        TS_5cm=fill(22.0, 4))
    obs_before = copy(obs)
    calls = Ref(0)
    function counted_bonan(st, ps, inf, dt)
        calls[] += 1
        SolveSM_Bonan(st, ps, inf, dt)
    end
    kw_eval = (; site="GRA_test", lon=120.0, lat=40.0, depths_SM, depths_TS, FluxDay=obs)
    support = sm_support(obs, dates, depths_SM; sm_goal=:RMSE)
    b_path = [[:hydraulic, :profile, :b, 1]]
    sm = [eval_sm([b], model, forcing, lai, dates; paths=b_path, kw_eval...)[2].SM_5cm
          for b in (6.6, 9.9)]
    @test maximum(abs, sm[2] .- sm[1]) > 1e-5
    @test sm[2] == eval_sm([9.9], model, forcing, lai, dates;
        paths=b_path, kw_eval..., SolveSM_fn=SolveSM_BonanConservative)[2].SM_5cm
    kw = (; paths, support, kw_eval..., SolveSM_fn=counted_bonan)
    gof_base, sim_base, _ = eval_sm(theta0, model, forcing, lai, dates;
        paths, kw_eval..., SolveSM_fn=SolveSM_Bonan)
    loss_base = sm_score(sim_base, support)
    @test isfinite(loss_base) && loss_base > 0
    @test loss_base ≈ mean(gof_base.SM.RMSE)
    @test loss_base == loss_sm(theta0, model, forcing, lai, dates; kw...)
    sim_base.SM_5cm[1] = NaN
    @test isfinite(GOF(obs.SM_5cm, sim_base.SM_5cm).RMSE)  # GOF 会丢弃该日
    @test sm_score(sim_base, support) == Inf

    steps = calls[]
    for invalid in (model.hydraulic.θ_res[1], 1.01)
        @test loss_sm([invalid; theta0[2:end]], model, forcing, lai, dates; kw...) == Inf
    end
    @test calls[] == steps  # 非法候选不能启动模拟
    n_pop = 5 * (2 * length(paths) + 1)
    theta = optim_sm_only(model, forcing, lai, dates; kw..., maxn=n_pop + 1)
    @test steps > 0 && calls[] > (n_pop + 1) * steps  # 确实进入复合体演化
    gof, sim, aligned_obs = eval_sm(theta, model, forcing, lai, dates;
        paths, kw_eval..., SolveSM_fn=SolveSM_Bonan)
    @test sm_score(sim, support) < loss_base
    @test sm_score(sim, support) ≈ mean(gof.SM.RMSE)
    @test gof.SM.n_valid == [3, 3]
    @test sim.date == aligned_obs.date == obs.date
    @test all(sm_candidate(model, paths, theta).hydraulic.θ_sat .> model.hydraulic.θ_res)
    @test parameters(model; paths).value == theta0
    @test isequal(obs, obs_before)

    function flat_sm(st, ps, inf, dt)
        st.θ[1:ps.N] .= 0.25
        nothing
    end
    skill = sm_support(obs, dates, depths_SM; sm_goal=:KGE)
    @test_throws "did not find a valid SM calibration" optim_sm_only(model, forcing, lai, dates;
        paths=paths[1:1], support=skill, kw_eval..., SolveSM_fn=flat_sm, maxn=1)
    broken_solver(st, ps, inf, dt) = throw(DomainError(inf, "broken solver"))
    @test_throws "broken solver" loss_sm(theta0, model, forcing, lai, dates;
        paths, support, kw_eval..., SolveSM_fn=broken_solver)
end
