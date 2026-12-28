using BEPS, Dates, Test

function uptake_allocations(st, availability)
    bytes = @allocated begin
        weights = BEPS.root_uptake_weights!(st.ETi, st, availability)
        BEPS.Root_Water_Uptake(st, 2e-4, 1e-4, 5e-5, weights)
    end
    bytes
end

@testset "Conservative root uptake" begin
    state, ps = setup(25, 4; Ta=20.0)
    availability = BEPS.root_availability(ps)
    (; wp, fc) = availability
    n = 1:ps.N
    @test all(0 .< wp .< fc .<= ps.hydraulic.θ_sat[n])
    @test map(BEPS.cal_ψ, wp, ps.hydraulic.θ_sat[n], ps.hydraulic.ψ_sat[n], ps.hydraulic.b[n]) ≈ fill(-15000.0, ps.N)
    @test map(BEPS.cal_ψ, fc, ps.hydraulic.θ_sat[n], ps.hydraulic.ψ_sat[n], ps.hydraulic.b[n]) ≈ fill(-330.0, ps.N)

    @testset "Allocation and native fallback" begin
        st = deepcopy(state)
        st.θ[n] .= (wp[1] - 0.01, (wp[2] + fc[2]) / 2, fc[3], fc[4] + 0.01, wp[5])
        st.w_root[n] .= (0.1, 0.2, 0.0, 0.4, 0.3)
        st.w_norm[n] .= (0.3, 0.2, 0.1, 0.1, 0.3) # Distinct native history.
        history = copy(st.w_norm)
        stress = st.f_soilwater
        trans_o, trans_u, evap = 2e-4, 1e-4, 5e-5
        expected = [0.0, 0.2, 0.0, 0.8, 0.0]
        for (o, u) in ((trans_o, trans_u), (-trans_o, -trans_u))
            weights = BEPS.root_uptake_weights!(st.ETi, st, availability)
            @test weights[n] ≈ expected
            BEPS.Root_Water_Uptake(st, o, u, evap, weights)
            @test st.ETi[1] == evap / BEPS.ρ_w
            @test sum(st.ETi[n]) ≈ (o + u + evap) / BEPS.ρ_w
        end
        uptake_allocations(st, availability) # Compile before measuring.
        @test iszero(uptake_allocations(st, availability))
        @test st.w_norm == history
        @test st.f_soilwater == stress

        st.θ[n] .= wp
        BEPS.Root_Water_Uptake(st, trans_o, trans_u, evap)
        native_sink = copy(st.ETi)
        @test BEPS.root_uptake_weights!(st.ETi, st, availability) === st.w_norm
        @test iszero(uptake_allocations(st, availability))
        @test st.ETi == native_sink
        @test st.w_norm == history

        st.θ[n] .= fc
        st.w_root[n] .= 0
        @test BEPS.root_uptake_weights!(st.ETi, st, availability) === st.w_norm
        st.w_norm .= 0
        @test iszero(uptake_allocations(st, availability))
        @test st.ETi[1] == evap / BEPS.ρ_w && all(iszero, st.ETi[2:end])
    end

    @testset "simulate preserves demand, soil evaporation and native history" begin
        state.θ[n] .= (wp[1], fc[2], (wp[3] + fc[3]) / 2, wp[4], fc[5])
        state.θ_prev .= state.θ
        dates = [DateTime(2020, 6, 1, 4)]
        forcing = MetSeries(; ntime=1, Rs=[500.0], Rln_in=[350.0], Tair=[24.0],
            RH=[45.0], Prcp=[0.0], Uz=[2.0])

        function replay(; kw...)
            substeps = NamedTuple[]
            function record(st, model, inf, dt)
                push!(substeps, (; sink=st.ETi[n], native=st.w_norm[n], θ=st.θ[n], st.f_soilwater, inf))
                nothing # Hold soil water fixed to isolate the current substep's uptake.
            end
            out = simulate(forcing, [2.0], dates; ps, state, SolveSM_fn=record,
                VARS_STATE=[:θ, :f_soilwater, :Tsoil_c], kw...)
            out, substeps
        end

        native_out, native = replay()
        @test isequal(replay(; root_availability=nothing), (native_out, native))
        uptake_out, uptake = replay(; root_availability=availability)
        @test isequal(native_out, uptake_out)
        @test length(native) == length(uptake) == 10
        @test native_out[1].Trans[1] > 0
        @test any(a.sink != b.sink for (a, b) in zip(native, uptake))
        for (a, b) in zip(native, uptake)
            @test a.native == b.native && a.f_soilwater == b.f_soilwater
            @test a.θ == b.θ && a.inf == b.inf == 0
            @test sum(a.sink) ≈ sum(b.sink)
            @test b.sink[4] == 0
        end
        @test uptake[end].sink[1] == uptake_out[2].Evap_soil[1] / BEPS.ρ_w
    end
end
