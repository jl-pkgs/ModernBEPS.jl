# From BEPS.jl: julia --project SM_Assimilation/example-root-uptake.jl
using BEPS, Dates

state, ps = setup(25, 4; Ta=20.0)
availability = BEPS.root_availability(ps) # Once per hydraulic profile.
state.θ[1:ps.N] .= (availability.wp[1], availability.fc[2:5]...)
state.θ_prev .= state.θ

local_time = DateTime(2020, 6, 1):Hour(1):DateTime(2020, 6, 1, 23)
ntime = length(local_time)
forcing = MetSeries(; ntime, Rs=500 .* max.(0, sinpi.((hour.(local_time) .- 6) ./ 12)),
    Rln_in=fill(350.0, ntime), Tair=fill(24.0, ntime), RH=fill(45.0, ntime),
    Prcp=zeros(ntime), Uz=fill(2.0, ntime))
options = (; ps, state, lon=120.0, lat=30.0, SolveSM_fn=BEPS.SolveSM_Bonan)

baseline, _, _, _ = simulate(forcing, [2.0], local_time .- Hour(8); options...)
uptake, _, _, _ = simulate(forcing, [2.0], local_time .- Hour(8);
    options..., root_availability=availability)

# No added water and no change to the canopy stress formula or to soil evaporation.
# Evolving soil moisture can still lead to different fluxes in later substeps.
for (label, flux) in (("Bonan", baseline), ("Bonan + uptake", uptake))
    println(label, ": ", BEPS.agg_daily(flux, local_time).ET_sim[1], " mm/day ET")
end
