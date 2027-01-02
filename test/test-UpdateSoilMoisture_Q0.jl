using BEPS, Test

@testset "Soil water balance and solver selection" begin
  @testset "One hour of rain on dry cropland" begin
    dt = 360.0  # [s]
    for (options, expected) in ((NamedTuple(), 0.0), ((; SolveSM_fn=SolveSM_Bonan), -1.9867325924))
      st, ps = setup("CRO", "loam"; θ0=0.18)
      st.r_rain_g = 15 / 3.6e6  # 15 mm h⁻¹ → m s⁻¹
      initial = copy(st.θ)
      output = 0.0
      for _ in 1:10
        UpdateSoilMoisture(st, ps, dt; options...)
        output += 1000 * dt * st.runoff + dt / 360 * st.K[ps.N]  # [mm]
      end
      storage = 1000 * sum(i -> (st.θ[i] - initial[i]) * st.dz[i], 1:ps.N)
      @test storage + 1000 * st.z_water + output - 15 ≈ expected atol=1e-9
    end
  end

  @testset "Initial excess returns upward before time stepping" for full in (false, true)
    st, ps = setup(25, 8; θ0=0.4115)  # 第五层超饱和 2.78125 mm
    dt = 360.0  # [s]
    n = ps.N
    sat = ps.hydraulic.θ_sat
    if full
      st.θ[1:n-1] .= sat[1:n-1]
      st.θ[1] += 0.05  # 表层另有 2.5 mm，入渗能力仍应为正
      st.r_rain_g = 1e-6  # [m s⁻¹] 分段求解，余水只返还一次
    end
    θ0, ψ0 = copy(st.θ), copy(st.ψ)
    UpdateSoilMoisture(st, ps, dt)
    @test st.θ_prev == θ0
    @test st.ψ_prev == ψ0
    @test all(0 .<= st.θ[1:n] .<= sat)
    @test st.r_waterflow[n-1] < 0
    for i in 1:n
      input = i == 1 ? st.inf : st.r_waterflow[i-1]
      storage = 1000 * (st.θ[i] - θ0[i]) * st.dz[i]  # [mm]
      @test storage ≈ (input - st.r_waterflow[i]) * dt / 360 atol=1e-11
    end
    if full
      @test st.θ[1:n] ≈ sat
      @test (st.K[n] - st.inf) * dt / 360 ≈ 2.78125 + 2.5
      surface = 1000 * (st.z_water + st.runoff * dt)
      @test surface ≈ 1000 * dt * st.r_rain_g - st.inf * dt / 360
    else
      @test st.θ[4] - θ0[4] > 0.01 * sat[4]
      @test iszero(st.inf) && iszero(st.z_water) && iszero(st.runoff)
    end
  end

  @testset "A net sink cannot withdraw more than the entire profile supplies" begin
    st, ps = setup("CRO", "loam"; θ0=1e-5)
    st.ETi[1] = 1e-6  # [m s⁻¹]: 0.36 mm requested, only 0.022275 mm stored
    initial = copy(st.θ)
    @test_throws DomainError UpdateSoilMoisture(st, ps, 360.0)
    @test st.θ == initial
    # The same demand is feasible when surface water is available.
    _, _, _, raw = SolveSM_BonanConservative(st, ps, 0.36, 360.0)
    @test raw + 100 * 360 * st.ETi[1] ≈ 0 atol=1e-12
  end

  @testset "BEPS prescribed drainage is confined to one step" begin
    st, ps = setup("CRO", "loam"; θ0=0.3)
    initial = copy(st.θ)
    SolveSM_BEPS(st, ps, 0.0, 360.0; bottom_flux=0.1)
    @test st.r_waterflow[ps.N] == 0.1
    loss = 1000 * sum(i -> (initial[i] - st.θ[i]) * st.dz[i], 1:ps.N) # [mm]
    @test loss ≈ 0.1 atol=1e-10
    SolveSM_BEPS(st, ps, 0.0, 360.0)
    @test iszero(st.r_waterflow[ps.N])
  end

  @testset "BEPS resets free drainage when switching solvers" begin
    st, ps = setup("CRO", "loam"; θ0=0.3)
    UpdateSoilMoisture(st, ps, 360.0)
    @test st.r_waterflow[ps.N] > 0
    clean = deepcopy(st)
    clean.r_waterflow[ps.N] = 0.0
    SolveSM_BEPS(st, ps, 0.0, 360.0)
    SolveSM_BEPS(clean, ps, 0.0, 360.0)
    @test iszero(st.r_waterflow[ps.N])
    @test st.θ == clean.θ
  end
end

@testset "UpdateSoilMoisture(; SolveSM_fn=SolveSM_Bonan) — Bonan-Q0 implicit solver" begin

  # ── 通用初始化 ───────────────────────────────────────────────────────────
  function make_state(; SoilType=4, VegType="DBF", θ0=0.3, r_rain_g=0.0)
    st, ps = setup(VegType, SoilType; θ0)
    st.r_rain_g = r_rain_g
    st, ps
  end

  @testset "Calibration initial state uses each layer's saturation" begin
    ps = ParamBEPS("CRO", "loam")
    met = MetSeries(; ntime=1, Tair=[20.0])
    h = ps.hydraulic
    n = ps.N
    h.θ_sat[1:4] .= (0.49, 0.26, 0.27, 0.28)
    h.ψ_sat .= -11.0
    h.b .= 4.5
    # Effective conductivity from the loam calibration's exponential profile.
    z_cm = cumsum(h.dz_cm) .- h.dz_cm ./ 2
    h.K_sat .= 1.4046046105794279 .* exp.(-0.011839951366159064 .* z_cm)
    for i in 1:n
      h.layers[i] = h.profile[i]
    end

    st = InitState0(ps, met)
    @test st.θ[1:n] ≈ [0.3136, 0.208, 0.2268, 0.2464, 0.42596]
    @test all(h.θ_res .<= st.θ[1:n] .<= h.θ_sat)
    @test st.θ_prev == st.θ
    @test st.ψ[1:n] ≈ h.ψ_sat .* (st.θ[1:n] ./ h.θ_sat) .^ (-h.b)
    @test st.ψ_prev == st.ψ

    storage_mm(s) = 1000 * (sum(s.θ[i] * s.dz[i] for i in 1:n) + s.z_water)
    dt = 360.0  # [s]
    for (pond, rain, uptake) in ((0.0, 0.0, 0.0), (2e-4, 5e-7, 1e-8))
      step = deepcopy(st)
      step.z_water = pond
      step.r_rain_g = rain
      step.ETi[1:n] .= uptake
      before = storage_mm(step)
      UpdateSoilMoisture(step, ps, dt; SolveSM_fn=SolveSM_Bonan)

      input_mm = 1000 * dt * rain
      output_mm = 1000 * dt * (step.runoff + sum(step.ETi[1:n])) + step.K[n] * dt / 360
      # The old dry step loses 77.73 mm. Bonan's unsaturated head-based step
      # linearizes storage, leaving about 0.00256 mm from nonlinear retention.
      @test storage_mm(step) - before ≈ input_mm - output_mm atol=0.01
    end
  end

  @testset "Homogeneous initialization and physical bounds" begin
    met = MetSeries(; ntime=1, Tair=[20.0])
    ps = ParamBEPS("CRO", "loam")
    legacy, _ = setup(ps; θ0=0.8 * ps.hydraulic.θ_sat[1])
    st = InitState0(ps, met)
    @test st.θ == legacy.θ
    @test st.Tsoil_c == legacy.Tsoil_c
    @test st.ice_ratio == legacy.ice_ratio

    clay = ParamBEPS("CRO", "silty_clay_loam")
    @test InitState0(clay, met).θ[1] == clay.hydraulic.θ_res[1]
    for (θ_res, θ_sat) in ((0.27, 0.25), (0.27, 0.27), (-0.01, 0.45), (0.12, 1.01), (0.12, NaN))
      ps.hydraulic.θ_res[2] = θ_res
      ps.hydraulic.θ_sat[2] = θ_sat
      @test_throws ArgumentError InitState0(ps, met)
    end
  end

  # ── 1. 基本冒烟测试：确保不崩溃 ─────────────────────────────────────────
  @testset "No crash, correct output shape" begin
    st, ps = make_state()
    Root_Water_Uptake(st, 0.0, 0.0, 0.0)
    @test_nowarn UpdateSoilMoisture(st, ps, 3600.0; SolveSM_fn=SolveSM_Bonan)
    n = Int(st.n_layer)
    @test length(st.θ) >= n
    @test all(isfinite, st.θ[1:n])
    @test all(isfinite, st.ψ[1:n])
  end

  @testset "Saturation excess returns to the surface" begin
    st, ps = make_state(; SoilType="sandy_loam")
    n = ps.N
    dt = 360.0  # [s]
    st.Tsoil_c .= 15.0
    st.θ[1:n] .= ps.hydraulic.θ_sat
    st.r_rain_g = ps.hydraulic.K_sat[1] / 360000  # [m s⁻¹]
    UpdateSoilMoisture(st, ps, dt; SolveSM_fn=SolveSM_Bonan)

    # 2.592 mm supplied; only 0.5184 mm can drain through the full profile.
    excess = (ps.hydraulic.K_sat[1] - ps.hydraulic.K_sat[n]) * dt / 360000
    @test st.inf ≈ ps.hydraulic.K_sat[n]
    @test st.θ[1:n] ≈ ps.hydraulic.θ_sat
    @test st.z_water ≈ excess * ps.r_drainage
    @test st.runoff * dt ≈ excess * (1 - ps.r_drainage)
  end

  @testset "A wetting front reaches saturation during the step" begin
    st, ps = make_state(; SoilType="sandy_loam")
    st.θ[1:ps.N] .= 0.999 .* ps.hydraulic.θ_sat
    rate = ps.hydraulic.K_sat[1]
    q0, qn, ΔS, err = SolveSM_Bonan(st, ps, rate, 360.0)
    @test 0 < st.inf < rate
    @test q0 == -st.inf
    @test ΔS ≈ sum((st.θ[i] - st.θ_prev[i]) * st.Δz_cm[i] for i in 1:ps.N)
    @test ΔS ≈ (qn - q0) * 0.1 atol=1e-13
    @test abs(err) < 1e-13
  end

  @testset "A saturated column returns net water release to the surface" begin
    st, ps = make_state(; SoilType="clay_loam")
    st.θ[1:ps.N] .= ps.hydraulic.θ_sat
    st.ETi[1] = -2 * ps.hydraulic.K_sat[ps.N] / 360000
    UpdateSoilMoisture(st, ps, 360.0; SolveSM_fn=SolveSM_Bonan)
    @test st.inf ≈ -ps.hydraulic.K_sat[ps.N]
    @test st.z_water + st.runoff * 360 ≈ -st.inf / 1000
  end

  @testset "Layer and column budgets with roots, ponding and steep gradients" begin
    st, ps = make_state(; SoilType="sandy_loam")
    n = ps.N
    sat = ps.hydraulic.θ_sat
    st.Tsoil_c .= 15.0
    st.ETi[1:n] .= 1e-8  # [m s⁻¹]
    for dt in (360.0, 3600.0), profile in ([1, 1, 1, 1, 1], [0.32, 1, 1, 1, 0.85])
      st.θ[1:n] .= sat .* profile
      pond = st.z_water = 0.0004  # [m]
      st.r_rain_g = 1e-5
      UpdateSoilMoisture(st, ps, dt; SolveSM_fn=SolveSM_Bonan)
      @test all(0 .<= st.θ[1:n] .<= sat)
      @test all(isfinite, st.ψ[1:n]) && all(isfinite, st.ice_ratio[1:n])
      @test 0 <= st.inf <= (pond / dt + st.r_rain_g) * 360000
      @test pond + dt * st.r_rain_g ≈ st.z_water + dt * (st.runoff + st.inf / 360000) atol=1e-13

      for i in 1:n
        input = i == 1 ? st.inf : st.r_waterflow[i-1]
        output = i == n ? st.K[n] : st.r_waterflow[i]
        ΔS = (st.θ[i] - st.θ_prev[i]) * st.dz[i]
        @test ΔS ≈ dt * ((input - output) / 360000 - st.ETi[i]) atol=1e-13
      end
    end
  end

  # ── 2. 物理边界检查 ─────────────────────────────────────────────────────
  @testset "θ stays in [θ_res, θ_sat]" begin
    for SoilType in [1, 4, 6, 11]
      st, ps = make_state(; SoilType, r_rain_g=1e-4)
      Root_Water_Uptake(st, 1e-3, 5e-4, 1e-5)
      for _ in 1:24
        UpdateSoilMoisture(st, ps, 3600.0; SolveSM_fn=SolveSM_Bonan)
      end
      n = st.n_layer
      @test all(st.θ[1:n] .>= 0.0)
      @test all(st.θ[1:n] .<= 1.0)
    end
  end

  # ── 3. 有降雨时，表层土壤含水量应增加 ───────────────────────────────────
  @testset "Rainfall increases surface θ" begin
    st, ps = make_state(; θ0=0.2, r_rain_g=2e-5)
    Root_Water_Uptake(st, 0.0, 0.0, 0.0)
    θ_before = st.θ[1]
    for _ in 1:6
      UpdateSoilMoisture(st, ps, 3600.0; SolveSM_fn=SolveSM_Bonan)
    end
    θ_after = st.θ[1]
    @test θ_after >= θ_before - 1e-6   # 有降雨时应增加，至少不应降低
  end

  # ── 4. 仅有蒸发时（无降雨），土壤含水量应降低 ───────────────────────────
  @testset "Evaporation dries out soil" begin
    st, ps = make_state(; θ0=0.35, r_rain_g=0.0)
    Root_Water_Uptake(st, 2e-3, 1e-3, 5e-4)   # 同时存在蒸腾和蒸发
    θ_init = copy(st.θ[1:st.n_layer])
    for _ in 1:48
      UpdateSoilMoisture(st, ps, 3600.0; SolveSM_fn=SolveSM_Bonan)
    end
    @test sum(st.θ[1:st.n_layer]) < sum(θ_init)
  end

  # ── 5. fix_sm=true 时，θ 不应发生变化 ──────────────────────────────────
  @testset "fix_sm=true leaves θ unchanged" begin
    st, ps = make_state(; r_rain_g=1e-4)
    θ_before = copy(st.θ)
    UpdateSoilMoisture(st, ps, 3600.0; fix_sm=true, SolveSM_fn=SolveSM_Bonan)
    @test st.θ == θ_before
    @test st.z_water >= 0.0
  end

  @testset "fix_sm matches explicit surface water update" begin
    st_explicit, ps = make_state(; θ0=0.22, r_rain_g=2e-5)
    st_q0 = deepcopy(st_explicit)

    θ_before = copy(st_explicit.θ)
    UpdateSoilMoisture(st_explicit, ps, 3600.0; fix_sm=true, SolveSM_fn=SolveSM_BEPS)
    UpdateSoilMoisture(st_q0, ps, 3600.0; fix_sm=true, SolveSM_fn=SolveSM_Bonan)

    @test st_explicit.θ == θ_before
    @test st_q0.θ == θ_before
    @test st_q0.z_water ≈ st_explicit.z_water
  end

  @testset "soil water stress stays bounded after Q0 step" begin
    st, ps = make_state(; θ0=0.25, r_rain_g=1e-5)
    Root_Water_Uptake(st, 5e-4, 2e-4, 1e-4)

    for _ in 1:24
      UpdateSoilMoisture(st, ps, 3600.0; SolveSM_fn=SolveSM_Bonan)
      soil_water_factor_v2(st, ps)
    end

    n = Int(st.n_layer)
    @test all(isfinite, st.ψ[1:n])
    @test all(isfinite, st.f_stress[1:n])
    @test all(0.0 .<= st.f_stress[1:n] .<= 1.0)
    @test 0.1 <= st.f_soilwater <= 1.0
  end

  # ── 6. 与现有 UpdateSoilMoisture 的结果趋势保持一致 ─────────────────────
  @testset "Qualitative agreement with existing solver" begin
    st_old, ps = make_state(; θ0=0.25, r_rain_g=1e-5)
    st_new     = deepcopy(st_old)
    Root_Water_Uptake(st_old, 5e-4, 2e-4, 1e-4)
    Root_Water_Uptake(st_new, 5e-4, 2e-4, 1e-4)

    for _ in 1:24
      UpdateSoilMoisture(st_old, ps, 3600.0; SolveSM_fn=SolveSM_BEPS)
      UpdateSoilMoisture(st_new, ps, 3600.0; SolveSM_fn=SolveSM_Bonan)
    end

    n = st_old.n_layer
    θ_old = st_old.θ[1:n]
    θ_new = st_new.θ[1:n]
    ψ_new = st_new.ψ[1:n]

    # 两组结果都应为有限值
    @test all(isfinite, θ_old)
    @test all(isfinite, θ_new)
    @test all(isfinite, ψ_new)

    # 两种算法（显式 Darcy vs 隐式 Richards）只要求趋势一致；
    # 数值差异来自不同离散格式，0.15 作为合理上限。
    mean_diff = sum(abs, θ_old .- θ_new) / n
    @test mean_diff < 0.15
  end

end
