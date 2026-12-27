using BEPS, Test
include("../Project_ChinaFlux/sm_calibration.jl")

@testset "ChinaFlux 土壤水率定" begin
  model = with_kvexp(ParamBEPS(25, 8))
  paths = sm_paths(model, [0.05, 0.10, 0.25])
  theta0 = parameters(model; paths).value
  theta = [0.415, 0.45, 0.46, -45.0, 5.1, 0.35, 0.015]

  # 固定初态和入渗，单独检查 Bonan 内部的水力参数。
  function step_sm(ps)
    st, _ = setup(ps)
    st.θ[1:5] .= [0.38, 0.35, 0.33, 0.37, 0.38]
    SolveSM_Bonan(st, ps, 0.10, 360.0)
    return st.θ[1:5]
  end

  function check_profile(ps)
    (; profile, layers, kv, dz_cm) = ps.hydraulic
    z = cumsum(dz_cm) .- dz_cm ./ 2
    @test profile.K_sat ≈ kv.kv[1] .* exp.(-kv.f[1] .* z)
    for field in (:θ_sat, :ψ_sat, :b, :K_sat)
      @test getproperty.(layers, field) == getproperty(profile, field)
    end
  end

  check_profile(model)
  ref = step_sm(model)
  @test step_sm(sm_candidate(model, paths, theta0)) == ref
  candidate = sm_candidate(model, paths, theta)
  check_profile(candidate)
  @test candidate.hydraulic.θ_sat[1:3] == theta[1:3]
  @test all(==(-45.0), candidate.hydraulic.ψ_sat)
  @test all(==(5.1), candidate.hydraulic.b)
  @test all(==(0.35), candidate.hydraulic.kv.kv)
  @test all(==(0.015), candidate.hydraulic.kv.f)
  changed = step_sm(candidate)
  @test changed != ref

  # 仅改变 b，排除初始含水量和入渗随 θ_sat 变化的影响。
  b_path = [[:hydraulic, :profile, :b, 1]]
  step_b(b) = step_sm(sm_candidate(model, b_path, [b]))
  @test step_b(5.0) != step_b(6.0)

  trials = repeat([theta0, theta], 4)
  tasks = map(trials) do x
    Threads.@spawn step_sm(sm_candidate(model, paths, x))
  end
  @test fetch.(tasks) == repeat([ref, changed], 4)
  @test parameters(model; paths).value == theta0
  @test step_sm(model) == ref
  @test_throws DimensionMismatch sm_candidate(model, paths, theta[2:end])
end
