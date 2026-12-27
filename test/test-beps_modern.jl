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

  # --- 5. state0 不被修改 ---
  @testset "state0 not mutated" begin
    θ_before = copy(state0.θ)
    beps_modern(forcing, LAI, dates; ps, state=state0, kw...)
    @test state0.θ == θ_before
  end

  @testset "指定土壤水分时水势和水分胁迫逐时响应" begin
    model = ParamBEPS(25, 4)
    state, _ = setup(model; Ta=25.0, Tsoil=25.0, θ0=0.40)
    state.ψ .= -123.0  # 模拟已有水势的重启状态 [cm]
    met = MetSeries(; ntime=3)
    for i in 1:3
      met[i] = Met(Rs=650.0, Rln_in=370.0, Tair=25.0, RH=50.0, Uz=2.0)
    end
    times = DateTime(2010, 6, 21, 3):Hour(1):DateTime(2010, 6, 21, 5)
    SM_obs = repeat([0.40 0.13 0.40], model.N, 1)
    SM_obs[end, 2] = 0.15
    _, _, s, _ = simulate(met, [3.0], times; ps=model, state, SM_obs,
      lon=120.0, lat=30.0, VARS_STATE=[:θ, :ψ, :f_soilwater])

    (; θ_sat, ψ_sat, b) = model.hydraulic
    ψ = ψ_sat .* (SM_obs ./ θ_sat) .^ (-b)  # Campbell [cm]
    @test s.vectors.θ == SM_obs'
    @test s.vectors.ψ ≈ ψ'
    stress = s.scalars.f_soilwater
    @test stress[1] > stress[2] < stress[3]
    @test all(==(-123.0), state.ψ)
  end

end
