using BEPS, Dates
using DataFrames: DataFrame
using ModelParams: HydraulicProfile, KvExpLayers
using Statistics: mean

function sm_layer_indices(model, depths_SM)
  centers = cumsum(model.dz) .- model.dz ./ 2
  sort!(unique([argmin(abs.(centers .- d)) for d in depths_SM]))
end

function sm_paths(model, depths_SM)
  layers = sm_layer_indices(model, depths_SM)
  theta_paths = [[:hydraulic, :profile, :θ_sat, i] for i in layers]
  [theta_paths; [
    [:hydraulic, :profile, :ψ_sat, 1],
    [:hydraulic, :profile, :b, 1],
    [:hydraulic, :kv, :kv, 1],
    [:hydraulic, :kv, :f, 1],
  ]]
end

function fit_kvexp(dz, K_sat)
  z = 100 .* (cumsum(dz) .- dz ./ 2)
  y = log.(max.(K_sat, eps(eltype(K_sat))))
  zbar, ybar = mean(z), mean(y)
  slope = sum((z .- zbar) .* (y .- ybar)) / sum((z .- zbar) .^ 2)
  f = clamp(-slope, 0.0, 0.1)
  kv = clamp(exp(ybar + f * zbar), 0.002, 100.0)
  kv, f
end

function with_kvexp(model::ParamBEPS{FT,N}) where {FT,N}
  kv0, f0 = fit_kvexp(model.dz, model.hydraulic.K_sat)
  kv = KvExpLayers{FT,N}(; kv=fill(FT(kv0), N), f=fill(FT(f0), N))
  hydraulic = HydraulicProfile{FT,N}(deepcopy(model.hydraulic.profile), kv, FT.(100 .* model.dz))
  ps = ParamBEPS{FT,N}(hydraulic, deepcopy(model.thermal);
    dz=copy(model.dz), r_drainage=model.r_drainage, ψ_min=model.ψ_min,
    alpha=model.alpha, veg=deepcopy(model.veg))
  return sync_sm_profile!(ps)
end

function sync_sm_profile!(model)
  (; profile, layers, kv, dz_cm) = model.hydraulic
  # ψ_sat、b 和指数衰减参数全剖面共用，θ_sat 保留各层取值。
  for values in (profile.ψ_sat, profile.b, kv.kv, kv.f)
    fill!(values, first(values))
  end

  z = cumsum(dz_cm) .- dz_cm ./ 2  # 层中心深度 [cm]
  profile.K_sat .= kv.kv[1] .* exp.(-kv.f[1] .* z)  # [cm h⁻¹]
  for i in eachindex(layers)
    layers[i] = profile[i]  # Bonan 读取 layers，入渗计算读取 profile
  end
  return model
end

function sm_candidate(model, paths, theta)
  # 并行率定时各候选参数独享模型副本，气象和观测数据共享只读。
  length(paths) == length(theta) || throw(DimensionMismatch("率定参数数量与路径数量不符"))
  ps = deepcopy(model)
  BEPS.update!(ps, paths, theta)
  return sync_sm_profile!(ps)
end

function eval_sm(theta::Vector{FT}, model::ParamBEPS{FT}, forcing::MetSeries{FT},
  lai::Vector{FT}, dates_UTC::Vector{DateTime}; paths, lon::FT, lat::FT,
  depths_SM::Vector{FT}, depths_TS::Vector{FT}, FluxDay::DataFrame,
  SolveSM_fn=SolveSM_BEPS, ignored...) where {FT<:AbstractFloat}

  ps = sm_candidate(model, paths, theta)
  state = InitState0(ps, forcing)
  df_fluxes, _, states, _ = simulate(forcing, lai, dates_UTC;
    ps, state, lon, lat, SolveSM_fn)
  return BEPS_GOF(df_fluxes, states, dates_UTC .+ Hour(8), FluxDay;
    depths_SM, depths_TS)
end
