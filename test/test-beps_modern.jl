using BEPS, DataFrames, Test, Dates

LAI = readdlm(path_proj("examples/input/p1_lai.txt"))[:]
forcing = deserialize(path_proj("data/p1_forcing"))
dates = DateTime(2010):Hour(1):DateTime(2010, 12, 31, 23)

VegType, SoilType = 25, 8
kw = (lon=120.5, lat=30.5, clumping=0.85, fix_snowpack=false)

ps = ParamBEPS(VegType, SoilType)
Ta = Float64(forcing.Tair[1])
state0, _ = setup(ps; Ta, Tsoil=2.2, θ0=0.4115, z_snow=0.0)

##
@testset "beps_modern" begin

  # --- 1. 基本运行 ---
  @testset "basic run" begin
    df, df_ET, states, caches = beps_modern(forcing, LAI, dates; ps, state=state0, kw...)
    ntime = forcing.ntime

    @test size(df, 1) == ntime
    @test size(df_ET, 1) == ntime
    @test size(states.vectors.Tsoil_c) == (ntime, 5)
    @test size(states.vectors.θ) == (ntime, 5)
    @test size(caches.Tc_new) == (ntime, 4)
    @test size(caches.Gs_new) == (ntime, 4)
  end

  # --- 2. 物理边界 ---
  @testset "physical bounds" begin
    df, df_ET, states, caches = beps_modern(forcing, LAI, dates; ps, state=state0, kw...)

    @test all(isfinite, states.vectors.Tsoil_c)
    @test all(isfinite, states.vectors.θ)
    @test all(states.vectors.θ .>= 0)
    @test all(states.vectors.θ .<= 1)
    @test all(isfinite, df.GPP)
    @test all(df.GPP .>= 0)
    @test all(isfinite, caches.Tc_new)
    @test all(isfinite, caches.Gs_new)
  end

  # --- 3. 显式导出 LeafCache 字段 ---
  @testset "cache export" begin
    _, _, _, caches = beps_modern(forcing, LAI, dates;
      ps, state=state0, VARS_CACHE=[:GPP, :LAI], kw...)
    ntime = forcing.ntime

    @test size(caches.GPP) == (ntime, 4)
    @test size(caches.LAI) == (ntime, 4)
    @test all(isfinite, caches.GPP)
  end

  # --- 4. 参数变化影响输出 ---
  @testset "parameter sensitivity" begin
    df_ref, _, _, _ = beps_modern(forcing, LAI, dates; ps, state=state0, kw...)

    ps2 = deepcopy(ps)
    ps2.veg.VCmax25 *= 2.0
    df_vcmax, _, _, _ = beps_modern(forcing, LAI, dates; ps=ps2, state=state0, kw...)

    @test size(df_vcmax) == size(df_ref)
    @test sum(df_vcmax.GPP) > sum(df_ref.GPP)  # GPP 随 VCmax25 增大
  end

  # --- 5. 叶温求解器双模式及超限回退 ---
  @testset "leaf-temperature solver modes" begin
    ntime = 24
    forcing_short = MetSeries(; ntime,
      Rs=forcing.Rs[1:ntime], Rln_in=forcing.Rln_in[1:ntime],
      Tair=forcing.Tair[1:ntime], RH=forcing.RH[1:ntime],
      Prcp=forcing.Prcp[1:ntime], Uz=forcing.Uz[1:ntime])

    ps_aero = deepcopy(ps)
    aero_paths = [[:veg, :kB_inv], [:veg, :rb_scale], [:veg, :ra_g_min]]
    BEPS.update!(ps_aero, aero_paths, [3.0, 1.2, 150.0])
    aero_params = BEPS.parameters(ps_aero; paths=aero_paths)
    @test aero_params.value == [3.0, 1.2, 150.0]

    for legacy_temperature_bounds in (true, false)
      _, _, _, caches = simulate(
        forcing_short, LAI[1:1], dates[1:ntime];
        ps=ps_aero, state=state0, maxn=1, legacy_temperature_bounds,
        VARS_CACHE=[:Tc_new], kw...)
      @test all(isfinite, caches.Tc_new)
    end
  end

  @testset "Grouped hourly process options" begin
    met = forcing[1:24]
    run_step(; opts...) = simulate(met, LAI[1:1], dates[1:24]; ps, state=state0, opts...)
    groups = (iteration=(maxn=20, atol=0.02f0), radiation=(solar_midpoint=true,),
      aerodynamics=(couple_momentum=true,), canopy=(canopy_air_node=:implicit,),
      soil=(fix_Ta_annual=false,), output=(mean_fluxes=true,))
    flat = merge(values(groups)...)
    @test (@inferred BEPS._step_options(ps; groups...)) == BEPS._step_options(ps; flat...)
    a, b = run_step(; groups...), run_step(; flat...)
    @test isequal(a[1], b[1]) && isequal(a[2], b[2])
    @test a[3].vectors.θ == b[3].vectors.θ
    @test a[3].vectors.Tsoil_c == b[3].vectors.Tsoil_c

    # The old simulate spelling used to disappear into kw... without effect.
    annual = run_step()[3].vectors.Tsoil_c
    hourly = run_step(soil=(fix_Ta_annual=false,))[3].vectors.Tsoil_c
    @test hourly != annual
    @test run_step(fix_annual_Ta=false)[3].vectors.Tsoil_c == hourly
    @test_throws ArgumentError run_step(maxnn=20)
    @test_throws ArgumentError run_step(soil=(maxn=20,))
    @test_throws ArgumentError run_step(iteration=(maxn=20,), maxn=10)
    @test_throws ArgumentError run_step(fix_Ta_annual=false, fix_annual_Ta=true)
    @test_throws ArgumentError run_step(canopy=(ground_skin=:coupled,))
  end

  # --- 6. state0 不被修改 ---
  @testset "state0 not mutated" begin
    θ_before = copy(state0.θ)
    beps_modern(forcing, LAI, dates; ps, state=state0, kw...)
    @test state0.θ == θ_before
  end

  @testset "Hourly observed soil moisture updates pressure head" begin
    model = ParamBEPS(25, 4)
    state, _ = setup(model; Ta=25.0, θ0=0.40)
    state.ψ .= -123.0  # Nonzero pressure head in a restart [cm].
    met = MetSeries(; ntime=3)
    for i in 1:3
      met[i] = Met(Rs=650.0, Rln_in=370.0, Tair=25.0, RH=50.0, Uz=2.0)
    end
    times = range(DateTime(2010, 6, 21, 3); step=Hour(1), length=3)
    SM_obs = repeat([0.40 0.13 0.40], model.N, 1)
    SM_obs[end, 2] = 0.15

    _, _, states, _ = simulate(met, [3.0], times; ps=model, state, SM_obs,
      lon=120.0, lat=30.0, VARS_STATE=[:θ, :ψ, :f_soilwater],
      SolveSM_fn=(args...) -> error("SM_obs must bypass the soil water solver"))

    (; θ_sat, ψ_sat, b) = model.hydraulic
    ψ_expected = ψ_sat .* (SM_obs ./ θ_sat) .^ (-b)  # Campbell [cm]
    @test states.vectors.θ == SM_obs'
    @test states.vectors.ψ ≈ ψ_expected'
    stress = states.scalars.f_soilwater
    @test stress[1] > stress[2] < stress[3]
    @test all(==(-123.0), state.ψ)
  end

  @testset "Soil ice is diluted once when water content changes" begin
    model = ParamBEPS(25, 4)
    state, _ = setup(model; Ta=-10.0)
    state.θ .= 0.30
    state.θ_prev .= 0.10  # Stale water-solver snapshot in a restart.
    state.ice_ratio .= 0.50
    met = MetSeries(; ntime=1)
    met[1] = Met(Rln_in=270.0, Tair=-10.0, RH=50.0, Uz=2.0)
    function wet_soil!(st, model, inf, dt)
      st.θ[1:model.N-1] .= 0.40
      st.θ[model.N] = 0.0
    end

    SM_obs = fill(0.40, model.N, 1)
    SM_obs[end, 1] = 0.0
    for sm in (nothing, SM_obs)
      _, _, states, _ = simulate(met, [3.0], [DateTime(2010, 1, 1)];
        ps=model, state, SM_obs=sm, SolveSM_fn=wet_soil!, VARS_STATE=[:θ, :Tsoil_c, :ice_ratio])
      (; θ, Tsoil_c, ice_ratio) = states.vectors
      @test all(<(0), Tsoil_c)
      @test θ == SM_obs'
      @test ice_ratio[1, 1:end-1] ≈ fill(0.375, model.N - 1)
      @test ice_ratio[1, end] == 0.0
    end
  end

  @testset "Prescribed soil temperature and freeze–thaw" begin
    model = ParamBEPS(25, 4)
    state, _ = setup(model; Ta=10.0)
    state.θ .= 0.30
    state.ice_ratio .= 0.50
    state.Tsoil_p .= -10.0  # Prescribed temperatures supersede both restart temperatures.
    met = MetSeries(; ntime=3)
    for i in 1:3
      met[i] = Met(Rs=400.0, Rln_in=340.0, Tair=10.0, RH=50.0, Uz=2.0)
    end
    times = range(DateTime(2010, 6, 21, 3); step=Hour(1), length=3)
    cold = collect(range(-2.0; step=-1.0, length=model.N))
    warm = collect(range(5.0; step=1.0, length=model.N))
    TS_obs = hcat(cold, warm, warm)
    SM_obs = fill(0.40, model.N, 3)
    SM_obs[end, :] .= 0.0
    vars = [:θ, :Tsoil_c, :Tsoil_p, :ice_ratio, :f_temp, :f_water, :G, :κ, :Cv]
    layers = 1:model.N

    for kstep in (3600.0, 360.0), sm in (nothing, SM_obs)
      solve! = isnothing(sm) ? (args...) -> nothing : (args...) -> error("fixed SM must bypass the solver")
      _, _, states, _ = simulate(met, [3.0], times; ps=model, state, TS_obs,
        SM_obs=sm, kstep, SolveSM_fn=solve!, VARS_STATE=vars)
      (; θ, Tsoil_c, Tsoil_p, ice_ratio, f_temp, f_water, G, κ, Cv) = states.vectors
      @test Tsoil_c == Tsoil_p == TS_obs'
      @test all(iszero, f_temp[1, :])
      @test f_temp[2, :] ≈ 1 .- exp.(-0.02 .* warm .^ 2)
      @test f_water[:, 1] == [0.1, 1.0, 1.0]
      @test G[1, 2] ≈ 2(cold[1] - cold[2]) / (state.dz[1] / κ[1, 1] + state.dz[2] / κ[1, 2])

      @test θ == (isnothing(sm) ? fill(0.30, 3, model.N) : sm')
      @test ice_ratio[1, :] == (θ[1, :] .> 0)
      @test all(iszero, ice_ratio[2:3, :])

      # With one substep, these are the properties used at the first surface solve.
      ref = deepcopy(state)
      for hour in 1:3
        ref.θ[layers] .= θ[hour, :]
        ref.ice_ratio[layers] .= ice_ratio[hour, :]
        UpdateThermal_κ(ref, model)
        UpdateThermal_Cv(ref, model)
        @test κ[hour, :] ≈ ref.κ[layers]
        @test Cv[hour, :] ≈ ref.Cv[layers]
      end

      if kstep == 3600.0
        # The first surface flux must not depend on the old temperature or ice.
        restart = deepcopy(state)
        restart.Tsoil_c .= 20.0
        restart.ice_ratio .= 0.0
        _, _, other, _ = simulate(met, [3.0], times; ps=model, state=restart,
          TS_obs, SM_obs=sm, kstep, SolveSM_fn=solve!, VARS_STATE=[:G])
        @test other.vectors.G[1, 1] ≈ G[1, 1]
      end
    end

    @testset "Prescribed temperature across drying and rewetting" begin
      initial = deepcopy(state)
      initial.θ[model.N] = 0.0
      profile = [-0.5, 0.0, -1.0, -0.25, -2.0]
      observed = repeat(profile, 1, 3)
      observed[1, :] .= [-0.5, -0.75, -0.25]  # Same sign, different ice fractions.
      new_water = [0.40, 0.30, 0.30, 0.0, 0.35]
      function change_water!(st, model, inf, dt)
        @test st.ice_ratio[4] == (iszero(st.θ[4]) ? 0.0 : 0.25)
        @test st.ice_ratio[5] == (iszero(st.θ[5]) ? 0.0 : 1.0)
        st.θ[layers] .= new_water
      end

      for kstep in (3600.0, 360.0)
        _, _, states, _ = simulate(met, [3.0], times; ps=model, state=initial,
          TS_obs=observed, kstep, SolveSM_fn=change_water!, VARS_STATE=vars)
        (; θ, Tsoil_c, Tsoil_p, ice_ratio) = states.vectors
        @test θ == repeat(new_water', 3, 1)
        @test Tsoil_c == Tsoil_p == observed'
        @test ice_ratio[:, 1] == [0.5, 0.75, 0.25]
        @test ice_ratio[:, 2:end] == repeat([0.0 1.0 0.0 1.0], 3, 1)
      end

      # The standalone heat step uses the same diagnosis, before changing θ.
      initial.Tsoil_c[layers] .= profile
      UpdateThermal_κ(initial, model)
      UpdateHeatFlux(initial, 10.0, 360.0; fix_Tsoil=true)
      @test initial.Tsoil_p[layers] == initial.Tsoil_c[layers] == profile
      @test initial.ice_ratio[layers] == [0.5, 0.0, 1.0, 0.25, 0.0]
    end

    @testset "Restart across a soil moisture jump and thaw" begin
      sm = copy(SM_obs)
      sm[1:end-1, 2:end] .= 0.35
      restart_vars = [:θ, :Tsoil_c, :Tsoil_p, :ice_ratio]
      function run_hours(hours, initial)
        _, _, output, _ = simulate(met[hours], [3.0], times[hours];
          ps=model, state=initial, SM_obs=sm[:, hours], TS_obs=TS_obs[:, hours],
          field_capacity=0.40, VARS_STATE=restart_vars)
        output.vectors
      end

      continuous = run_hours(1:3, state)
      first_hour = run_hours(1:1, state)
      restart = deepcopy(state)
      for field in restart_vars
        getproperty(restart, field)[1:model.N] .= getproperty(first_hour, field)[end, :]
      end
      resumed = run_hours(2:3, restart)
      @test resumed.θ == continuous.θ[2:3, :]
      @test resumed.Tsoil_c == resumed.Tsoil_p == continuous.Tsoil_c[2:3, :]
      @test resumed.θ .* resumed.ice_ratio ≈ (continuous.θ .* continuous.ice_ratio)[2:3, :]
    end
  end

end
