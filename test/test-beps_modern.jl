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

  # --- 6. state0 不被修改 ---
  @testset "state0 not mutated" begin
    θ_before = copy(state0.θ)
    beps_modern(forcing, LAI, dates; ps, state=state0, kw...)
    @test state0.θ == θ_before
  end

end
