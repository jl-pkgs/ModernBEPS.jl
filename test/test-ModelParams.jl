using BEPS, Dates, Test


@testset "Model Parameters" begin
  model = ParamBEPS{Float64}(; N=5)
  params = parameters(model)
  display(model)

  paths = [
    [:r_drainage],
    [:hydraulic, :profile, :b, 4],
    [:hydraulic, :kv, :kv, 2]
  ]
  values = [0.4, 7.0, 0.35]

  update!(model, paths, values; params)
  @test model.r_drainage == 0.4
  (; profile, layers, kv) = model.hydraulic
  @test profile.b[4] == layers[4].b == 7.0
  @test profile.K_sat[2] == layers[2].K_sat == kv.kv[2] == 0.35

  p_hydraulic = filter_params(model, :hydraulic)
  @test all(path -> path[1] === :hydraulic, p_hydraulic.path)
  @test size(p_hydraulic, 1) == 20
end

@testset "Bonan sensitivity to first-layer Campbell b" begin
  model = ParamBEPS(25, 8)
  paths = [[:hydraulic, :profile, :b, 1]]
  candidate = deepcopy(model)
  update!(candidate, paths, [9.9])
  @test candidate.hydraulic.b == [9.9; model.hydraulic.b[2:end]]
  @test getproperty.(candidate.hydraulic.layers, :b) == candidate.hydraulic.b

  ntime = 24
  dates = collect(range(DateTime(2020, 5, 31, 16); step=Hour(1), length=ntime))
  forcing = MetSeries(; ntime, Rs=fill(350.0, ntime), Rln_in=fill(350.0, ntime),
    Tair=fill(15.0, ntime), RH=fill(60.0, ntime), Prcp=ones(ntime), Uz=fill(2.0, ntime))
  # 6 h of steady rainfall [1 mm h⁻¹], with and without canopy coupling.
  θ_sm = [predict_SM([b], model, forcing, dates; paths).θ1[6] for b in (6.6, 9.9)]
  θ_full = [predict([b], model, forcing, [2.0], dates;
    paths, lon=120.0, lat=40.0)[3].vectors.θ[6, 1] for b in (6.6, 9.9)]
  @test θ_sm[2] - θ_sm[1] > 0.01
  @test θ_full[2] - θ_full[1] > 0.01
  @test model.hydraulic.b[1] == model.hydraulic.layers[1].b == 6.6
end
