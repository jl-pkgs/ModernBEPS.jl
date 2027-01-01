export InitState0, predict, goodness, loss, optim, BEPS_GOF

using ModelParams: sceua, of_KGE, of_NSE, GOF
import DataFrames: AbstractDataFrame

include("check_forcing.jl")

function InitState0(model::ParamBEPS{FT}, forcing::MetSeries{FT}) where {FT<:AbstractFloat}
  Ta = forcing.Tair[1]
  (; θ_res, θ_sat, ψ_sat, b) = model.hydraulic
  st = BEPS._init_state(model, Ta, Ta, 0.0, 0.0)
  for i in 1:model.N
    0 <= θ_res[i] < θ_sat[i] <= 1 ||
      throw(ArgumentError("layer $i requires 0 ≤ θ_res < θ_sat ≤ 1"))
    # Keep the 80% saturation baseline without starting below wilting point.
    θ = _SOIL_MOISTURE_DEPTH_FACTORS[i] * (0.8 * θ_sat[i])
    θ = clamp(θ, θ_res[i], θ_sat[i])
    st.θ[i] = st.θ_prev[i] = θ
    # Match the matric head used by BEPS water stress on the first substep.
    st.ψ[i] = st.ψ_prev[i] = cal_ψ(θ, Float64(θ_sat[i]), Float64(ψ_sat[i]), Float64(b[i]))
  end
  st
end


function predict(theta::Vector{FT}, model::ParamBEPS{FT},
  forcing::MetSeries{FT}, lai::Vector{FT}, dates_UTC::Vector{DateTime};
  paths, lon::FT, lat::FT, site="", SolveSM_fn=DEFAULT_SM_SOLVER, irrigate::Bool=true) where {FT<:AbstractFloat}

  model = deepcopy(model)
  params = parameters(model; paths)
  theta_prev = params.value
  BEPS.update!(model, paths, theta)

  state = InitState0(model, forcing)
  df_fluxes, df_ET, states, caches = simulate_site(forcing, lai, dates_UTC;
    ps=model, state, lon, lat, site, SolveSM_fn, irrigate)

  BEPS.update!(model, paths, theta_prev) # 恢复原参数值
  df_fluxes, df_ET, states, caches
end

function goodness(theta::Vector{FT}, model::ParamBEPS{FT},
  forcing::MetSeries{FT}, lai::Vector{FT}, dates_UTC::Vector{DateTime};
  paths, lon::FT, lat::FT, depths_SM::Vector{FT}, depths_TS::Vector{FT}, FluxDay::DataFrame,
  site="", SolveSM_fn=DEFAULT_SM_SOLVER, irrigate::Bool=true, ignored...) where {FT<:AbstractFloat}

  df_fluxes, df_ET, states, caches = predict(theta, model, forcing, lai, dates_UTC;
    paths, lon, lat, site, SolveSM_fn, irrigate)

  dates_local = dates_UTC .+ Hour(8) # [UTC] -> [local]
  gof, data_sim, data_obs = BEPS_GOF(df_fluxes, states, dates_local, FluxDay;
    depths_SM, depths_TS)
  return gof, data_sim, data_obs
end

# dates: UTC时间，需转换为当地时间
function loss(theta::Vector{FT}, model::ParamBEPS{FT}, 
  forcing::MetSeries{FT}, lai::Vector{FT}, dates_UTC::Vector{DateTime}; 
  goal = :NSE, goal_multiplier = -1, 
  kw_loss...) where {FT<:AbstractFloat}
  gof, data_sim, data_obs = goodness(theta, model, forcing, lai, dates_UTC; kw_loss...)
  mean(gof.Flux[1:2, goal]) * goal_multiplier
end


# `dates`: 注意是UTC时间
"""
- `kw`: 
"""
function optim(model, forcing, lai, dates_UTC; paths, maxn=200, kw_loss...)
  _loss(theta) = loss(theta, model, forcing, lai, dates_UTC; paths, kw_loss...)

  params = parameters(model; paths)
  lb = map(x -> FT(x[1]), params.bound)
  ub = map(x -> FT(x[2]), params.bound)

  u0 = params.value
  theta, feval, exitflag = sceua(_loss, u0, lb, ub; maxn, verbose=true, parallel=true)
  theta
end



# GLOBAL: depths_SM, depths_TS
function BEPS_GOF(df_fluxes, states, dates_hour, FluxALL; depths_SM, depths_TS)
  ## 模拟
  FluxALL = copy(FluxALL)
  normalize_flux_obs!(FluxALL)
  obs_dates = _daily_obs_dates(FluxALL)
  (; lai, GPP_obs, ET_obs, Hs_obs) = FluxALL
  vars_TS = map(i -> Symbol("TS_$(Int(round(depths_TS[i] * 100)))cm"), eachindex(depths_TS))
  vars_SM = map(i -> Symbol("SM_$(Int(round(depths_SM[i] * 100)))cm"), eachindex(depths_SM))
  TS_obs = FluxALL[:, vars_TS] |> Matrix
  SM_obs = FluxALL[:, vars_SM] |> Matrix

  ## 观测
  (dates, GPP, ET, Hs) = agg_daily(df_fluxes, dates_hour)

  ## SM GOF
  SM_sim = states.vectors.θ
  TS_sim = states.vectors.Tsoil_c

  SM_day = agg_daily(SM_sim, dates_hour)
  TS_day = agg_daily(TS_sim, dates_hour)

  ## SM & TS
  SM = interp_depths(SM_day, depths_SM)
  TS = interp_depths(TS_day, depths_TS)

  sim_dates = dates
  obs_dates = isnothing(obs_dates) ? sim_dates : obs_dates
  data_sim = hcat(
    DataFrame(; date=sim_dates, GPP, ET, Hs),
    DataFrame(SM, vars_SM),
    DataFrame(TS, vars_TS))
  data_obs = hcat(
    DataFrame(; date=obs_dates, GPP=GPP_obs, ET=ET_obs, Hs=Hs_obs),
    DataFrame(SM_obs, vars_SM),
    DataFrame(TS_obs, vars_TS))

  if length(sim_dates) != length(obs_dates) || sim_dates != obs_dates
    data_sim, data_obs = _align_daily_data(data_sim, data_obs)
  end

  gof_SM = map(i -> (; var=vars_SM[i], GOF(data_obs[!, vars_SM[i]], data_sim[!, vars_SM[i]])...),
    eachindex(depths_SM)) |> DataFrame
  gof_TS = map(i -> (; var=vars_TS[i], GOF(data_obs[!, vars_TS[i]], data_sim[!, vars_TS[i]])...),
    eachindex(depths_TS)) |> DataFrame

  gof_Flux = DataFrame([
    (; var="GPP", GOF(data_obs.GPP, data_sim.GPP)...),
    (; var="ET", GOF(data_obs.ET, data_sim.ET)...),
    (; var="Hs", GOF(data_obs.Hs, data_sim.Hs)...)
  ])

  gof = (; Flux=gof_Flux, SM=gof_SM, TS=gof_TS)
  gof, data_sim, data_obs
end
