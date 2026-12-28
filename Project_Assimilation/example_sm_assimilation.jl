# julia --project=. SM_Assimilation/example_sm_assimilation.jl
using BEPS, Dates, DataFrames
include(joinpath(@__DIR__, "..", "src", "sm_assimilation.jl"))

# Synthetic cropland weather and daily means for one probe mapped to layer 2.
obs_days = Date(2020, 6, 1):Day(1):Date(2020, 6, 4)
dates = DateTime(first(obs_days)):Hour(1):DateTime(last(obs_days), Time(23))
ntime = length(dates)
forcing = MetSeries(; ntime,
    Rs=[max(0, 550 * sinpi((hour(t) - 6) / 12)) for t in dates],
    Rln_in=fill(340.0, ntime), Tair=fill(22.0, ntime), RH=fill(55.0, ntime),
    Prcp=zeros(ntime), Uz=fill(2.0, ntime))
lai = fill(2.0, length(obs_days))
state, ps = setup(25, "loam"; Ta=22.0, θ0=0.19) # vegetation code 25: cropland
probe_layer = 2
daily_sm = fill(NaN, state.n_layer, length(obs_days))
daily_sm[probe_layer, :] .= (0.20, 0.30, 0.28, NaN)
SM_obs = align_daily_sm_obs(daily_sm, obs_days, dates)

options = (; ps, state, VARS_STATE=[:θ], SolveSM_fn=BEPS.SolveSM_Bonan)
_, _, control, _ = simulate(forcing, lai, dates; options...)
flux, _, assimilated, _, added_mm = simulate_sm_assim(forcing, lai, dates; options..., SM_obs)

# Keep state increments separate from the model's infiltration and ET fluxes.
flux[!, :SM_assim_added_mm] = added_mm
comparison = DataFrame(; time=dates,
    SM_obs=SM_obs[probe_layer, :],
    SM_control=control.vectors.θ[:, probe_layer],
    SM_assimilated=assimilated.vectors.θ[:, probe_layer],
    SM_assim_added_mm=flux.SM_assim_added_mm)
show(stdout, comparison[added_mm .> 0, :]); println()
println("Added soil storage: $(round(sum(added_mm); digits=2)) mm (not measured irrigation).")
