using BEPS, Dates
using DataFrames: DataFrame
using ModelParams: GOF, HydraulicProfile, KvExpLayers, sceua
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

function sm_candidate(model, paths, theta; penalize=false)
  # 各候选参数独享模型副本，气象和观测数据共享只读。
  length(paths) == length(theta) || throw(DimensionMismatch("率定参数数量与路径数量不符"))
  if !all(isfinite, theta)
    penalize && return nothing
    throw(DomainError(theta, "SM parameters must be finite"))
  end
  ps = deepcopy(model)
  BEPS.update!(ps, paths, theta)
  (; θ_sat, θ_res) = ps.hydraulic
  for i in eachindex(θ_sat, θ_res)
    if !(0 <= θ_res[i] < θ_sat[i] <= 1)
      penalize && return nothing
      throw(DomainError((θ_res[i], θ_sat[i]), "layer $i requires 0 ≤ θ_res < θ_sat ≤ 1"))
    end
  end
  return sync_sm_profile!(ps)
end

function sm_parameters(model::ParamBEPS{FT}; paths) where {FT}
  params = parameters(model; paths)
  params.bound = map(params.path, params.bound) do path, bound
    lo, hi = FT.(bound)
    isfinite(lo) && isfinite(hi) && lo < hi ||
      throw(ArgumentError("invalid SM bounds ($lo, $hi) for $path"))
    if length(path) == 4 && path[1:3] == [:hydraulic, :profile, :θ_sat]
      layer = last(path)
      residual = model.hydraulic.θ_res[layer]
      isfinite(residual) || throw(ArgumentError("non-finite θ_res in layer $layer"))
      lo = max(lo, nextfloat(residual))
      lo < hi || throw(ArgumentError("empty θ_sat search interval ($lo, $hi) in layer $layer"))
    end
    (lo, hi)
  end
  params
end

sm_column(depth) = Symbol("SM_$(round(Int, 100 * depth))cm")
valid_sm_value(x) = !ismissing(x) && isfinite(x) && 0 <= x <= 1

function sm_support(FluxDay, dates_UTC, depths_SM; sm_goal=:KGE)
  sm_goal in (:KGE, :NSE, :R, :R2, :RMSE, :MAE) ||
    throw(ArgumentError("unsupported SM objective: $sm_goal"))
  isempty(depths_SM) && throw(ArgumentError("no SM observation depths"))
  all(d -> isfinite(d) && d >= 0, depths_SM) || throw(ArgumentError("invalid SM depths"))
  vars = sm_column.(depths_SM)
  allunique(vars) || throw(ArgumentError("duplicate SM depth columns"))
  :date in propertynames(FluxDay) || throw(ArgumentError("SM calibration requires observation dates"))
  dates = Date.(FluxDay.date)
  allunique(dates) || throw(ArgumentError("duplicate SM observation dates"))
  sim_days = Set(Date.(dates_UTC .+ Hour(8)))
  overlap = filter(i -> dates[i] in sim_days, sortperm(dates))

  # 固定日期、深度及观测值：候选模拟不能改变任何一个样本。
  error_goal = sm_goal in (:RMSE, :MAE)
  targets = map(vars) do var
    var in propertynames(FluxDay) || throw(ArgumentError("missing SM observation column $var"))
    values = FluxDay[!, var]
    rows = filter(i -> valid_sm_value(values[i]), overlap)
    obs = Float64.(values[rows])
    length(obs) >= (error_goal ? 1 : 3) ||
      throw(ArgumentError("$sm_goal has insufficient observations for $var (n=$(length(obs)))"))
    if !error_goal && all(==(first(obs)), obs)
      throw(ArgumentError("$sm_goal is undefined for constant observations at $var"))
    end
    (; var, dates=dates[rows], obs)
  end
  (; goal=sm_goal, targets)
end

function sm_score(data_sim, support)
  rows = Dict(date => i for (i, date) in enumerate(data_sim.date))
  length(rows) == length(data_sim.date) || throw(ArgumentError("duplicate SM simulation dates"))
  goal = support.goal
  scores = map(support.targets) do target
    target.var in propertynames(data_sim) || return Inf
    idx = [get(rows, date, 0) for date in target.dates]
    any(iszero, idx) && return Inf
    sim = data_sim[idx, target.var]
    all(valid_sm_value, sim) || return Inf
    sim = Float64.(sim)
    # 常数序列的浮点方差不一定为零；相关系数仍无定义。
    goal in (:KGE, :R, :R2) && all(==(first(sim)), sim) && return Inf
    score = getproperty(GOF(target.obs, sim), goal)
    isfinite(score) || return Inf
    goal in (:RMSE, :MAE) ? score : -score
  end
  all(isfinite, scores) ? mean(scores) : Inf
end

function eval_sm(theta::Vector{FT}, model::ParamBEPS{FT}, forcing::MetSeries{FT},
  lai::Vector{FT}, dates_UTC::Vector{DateTime}; paths, lon::FT, lat::FT,
  depths_SM::Vector{FT}, depths_TS::Vector{FT}, FluxDay::DataFrame,
  site, SolveSM_fn=SolveSM_BEPS, penalize=false) where {FT<:AbstractFloat}

  ps = sm_candidate(model, paths, theta; penalize)
  isnothing(ps) && return nothing
  state = InitState0(ps, forcing)
  # 观测仅用于事后 GOF，不传入站点模拟或灌溉。
  df_fluxes, _, states, _ = simulate_site(forcing, lai, dates_UTC;
    ps, state, lon, lat, site, SolveSM_fn)
  obs = DataFrame(FluxDay; copycols=false)
  for var in sm_column.(depths_SM)
    obs[!, var] = [valid_sm_value(x) ? Float64(x) : NaN for x in FluxDay[!, var]]
  end
  return BEPS_GOF(df_fluxes, states, dates_UTC .+ Hour(8), obs; depths_SM, depths_TS)
end

function loss_sm(theta::Vector{FT}, model, forcing, lai, dates_UTC;
  paths, support, kw_eval...) where {FT<:AbstractFloat}

  result = eval_sm(theta, model, forcing, lai, dates_UTC; paths, penalize=true, kw_eval...)
  isnothing(result) ? FT(Inf) : FT(sm_score(result[2], support))
end

function optim_sm_only(model::ParamBEPS{FT}, forcing, lai, dates_UTC;
  paths, support, maxn=200, kw_eval...) where {FT<:AbstractFloat}

  params = sm_parameters(model; paths)
  lb, ub = first.(params.bound), last.(params.bound)
  initial = FT.(params.value)
  all(isfinite, initial) || throw(ArgumentError("non-finite initial SM parameters"))
  # 保留原站点参数做基线；优化种群初值必须落在合法搜索区间内。
  initial = clamp.(initial, lb, ub)
  objective(theta) = loss_sm(theta, model, forcing, lai, dates_UTC; paths, support, kw_eval...)
  # ModelParams 0.2.0 的多个线程复用闭包中的 idx。仅关闭站内并行，站间仍可分工。
  theta, best_loss, _ = sceua(objective, initial, lb, ub; maxn, verbose=true, parallel=false)
  isfinite(best_loss) && all(i -> lb[i] <= theta[i] <= ub[i], eachindex(lb)) ||
    error("SCE-UA did not find a valid SM calibration")
  theta
end
