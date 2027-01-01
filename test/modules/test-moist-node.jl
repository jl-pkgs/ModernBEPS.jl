using BEPS, Dates, StaticArrays, Test

@testset "Distributed heat sources" begin
    ro, ru, rg = 45.0, 200.0, 245.0   # [s m⁻¹] 林下高度为零
    @test BEPS.heat_node_resistance(:understory,ro,ru,rg) == rg
    @test BEPS.heat_node_resistance(:distributed,ro,ru,rg,1.0) == (ro + rg)/2
    for α in (1e-10, 1e-4, 0.009, 0.011, 0.1, 1.4, 3.0, 7.0)
        r = BEPS.heat_node_resistance(:distributed,ro,ru,rg,exp(α))
        # 均匀取样叶源，直接积累到各叶源上方的阻力。
        n = 4096
        gap = sum(expm1(α * ((i-0.5)/n)) / expm1(α) for i in 1:n) / n
        @test (r - ro)/ru ≈ gap atol=2e-8
        @test ro < r < (ro + rg)/2
        @test BEPS.heat_node_resistance(:distributed,ro,ru,400.0,exp(α)) == r
    end
    @test BEPS.mean_path_fraction(1.0f0) === 0.5f0
    @test_throws ArgumentError BEPS.mean_path_fraction(0.0)
    @test_throws ArgumentError BEPS.heat_node_resistance(:distributed,ro,ru,rg)
end

@testset "Ground resistance below the understory" begin
    for FT in (Float32,Float64)
        # 公共段 80 s/m，地表支路 20 s/m，下限 120 s/m。
        path(mode,lower) = BEPS.ground_heat_path(mode,FT(80+lower),FT(80),FT(120))
        @test path(:total,20) === FT(120)
        @test path(:lower,20) === FT(200)
        @test path(:series,20) === FT(220)
        @test path(:total,160) === path(:lower,160) === FT(240)
        @test path(:series,160) === FT(360)
        @test_throws ArgumentError path(:invalid,10)
    end
    args = (0.0,10.0,1.0,0.0,0.4,-0.001,2.0,exp(2.0),exp(4.0))
    a = BEPS.ra_updateH(args...)
    @test a == BEPS.ra_updateH(args...; ground_resistance=:total)
    for mode in (:lower,:series)
        ro,ru,rg = BEPS.ra_updateH(args...;ground_resistance=mode)
        @test (ro,ru) == a[1:2]
        @test rg-ro-ru ≈ 120
        @test BEPS.ra_updateH(args[1:4]...,0.0,args[6:end]...;ground_resistance=mode)==(200.0,200.0,600.0)
    end
end

@testset "Stability feedback" begin
    # H 由 10 前进到 14，残差由 4 变为 −12。割线零点为 11 W m⁻²。
    weight = BEPS.stability_weight(-12.0,4.0,4.0,1.0)
    @test 14.0 - 12.0weight == 11.0
    @test BEPS.stability_weight(12.0,-4.0,-4.0,1.0)==weight
    @test BEPS.stability_weight(-1e6,1.0,1.0,1.0)==0.02
    @test BEPS.stability_weight(2.0,4.0,1.0,0.25)==0.3125
    @test BEPS.stability_weight(1.0,1.0,1.0,1.0)==1.0
end

@testset "Momentum profile at a given heat flux" begin
    for r in (0.0001, 0.04, 0.25)
        @test BEPS.wind_stability(0.0, r) == (1.0, 0.0)
        # 不依赖积分稳定度函数，沿对数高度直接积分局地风速梯度。
        ztop = min(1.0, -log(r) / (10 * (1 - r)))
        for zn in (-1e6, -4.0, -1.0, -0.05, -1e-9, 1e-9, 0.01, 0.034, 0.15, 10.0)
            q, z = BEPS.wind_stability(zn, r)
            @test -2 <= z <= ztop + 2eps(ztop)
            @test zn < 0 ? q > 1 : 0 < q < 1
            if z == -2
                @test z * q^3 >= zn
            elseif z ≈ ztop
                @test z * q^3 <= zn + 1e-12
            else
                @test z * q^3 ≈ zn atol=1e-13
            end
            gradient(y) = y < 0 ? (1 - 16y)^(-0.25) : 1 + 5y
            integral = sum(i -> gradient(z * r^((i - 0.5) / 2048)), 1:2048) / 2048
            @test q * integral ≈ 1 atol=1e-6
        end
    end
end

@testset "Four-leaf heat and water vapour balance" begin
    a = SVector(27.0, 34.0, 10.0, 9.0)   # [W m⁻² K⁻¹]
    v = SVector(38.0, 28.0, 8.0, 4.0)    # [W m⁻² kPa⁻¹]
    w = v .* SVector(1.0, 0.92, 0.96, 1.0)
    l = SVector(3.0, 4.0, 1.6, 1.3)
    t = SVector(23.0, 21.0, 20.0, 19.0)
    rn = SVector(115.0, 63.0, 20.0, 7.0)
    Ta, Ts, ea, Eg, c, γ, R = 20.0, 18.0, 1.1, 24.0, 1200.0, 0.066, 50.0
    s, Δ = BEPS.cal_es(Ta), BEPS.cal_slope(Ta)
    solve(rg; net=rn, ground=Eg, bounds=(-3.0, 5.0)) = BEPS.solve_moist_node(
        a, v, w, l, net, t, Ta, Ts, ea, ground, s, Δ, c, γ, R, rg, bounds)

    # 独立求解未消元的 6 个方程。前四个未知量为各叶气温差，其余为 x 和 e。
    for rg in (R, R + 1e-10, 180.0, 2000.0)
        M = zeros(6, 6)
        y = zeros(6)
        for i in 1:4
            M[i, i] = a[i] + l[i] + Δ * v[i]
            M[i, 5] = l[i] + Δ * v[i]
            M[i, 6] = -v[i]
            y[i] = rn[i] + l[i] * (t[i] - Ta) - s * v[i]
        end
        M[5, 1:4] = -(rg - R) .* a
        M[5, 5] = c * rg / R
        y[5] = c * (Ts - Ta)
        M[6, 1:4] = -Δ .* w
        M[6, 5] = -Δ * sum(w)
        M[6, 6] = c / (γ * R) + sum(w)
        y[6] = c * ea / (γ * R) + Eg + s * sum(w)
        ref = M \ y
        (; x, e, d, H_cond) = solve(rg; bounds=(-Inf, Inf))
        @test iszero(H_cond)
        @test vcat(d, x, e) ≈ ref atol=1e-10
        @test 0 < e < BEPS.cal_es(Ta + x)
    end

    net = SVector(550.0, -210.0, 25.0, 11.0)
    for rg in (R, 180.0, Inf), ground in (-2000.0, 24.0, 2000.0)
        (; x, e, d, H_cond) = solve(rg; net, ground)
        @test d[1] == 5.0 && d[2] == -3.0
        @test all(-3.0 .<= d .<= 5.0)
        @test 0.0 <= e <= BEPS.cal_es(Ta + x) + 1e-12
        H = a .* d
        Hg = (c * (Ts - Ta) - R * (sum(H) + H_cond)) / rg
        @test sum(H) + Hg + H_cond ≈ c / R * x atol=1e-9
        if R < rg < Inf
            @test Hg ≈ c * (Ts - Ta - x) / (rg - R) atol=1e-9
        end
        deficit = s .+ Δ .* (x .+ d) .- e
        gap = net - H - v .* deficit - l .* ((Ta + x) .+ d .- t)
        for i in eachindex(d)
            @test d[i] == 5 ? gap[i] >= 0 : d[i] == -3 ? gap[i] <= 0 : abs(gap[i]) < 1e-9
        end
        excess = ground + sum(w .* deficit) - c / (γ * R) * (e - ea)
        if ground > 1000
            @test e ≈ BEPS.cal_es(Ta + x) atol=1e-10
            @test H_cond > 0
            @test excess ≈ H_cond atol=1e-9
        elseif ground < 0
            @test iszero(e) && excess < 0 && iszero(H_cond)
        else
            @test iszero(H_cond) && abs(excess) < 1e-9
        end
    end
    @test_throws ArgumentError solve(R - 1)
    @test_throws ArgumentError BEPS.solve_moist_node(a, v, w, l, rn, t, Ta, Ts, ea,
        Eg, s, Δ, c, γ, Inf, Inf, (-3.0, 5.0))

    # 无植被与无地表内部阻力均不应产生除零或虚假叶通量。
    cache = LeafCache()
    air = meteo_pack_jl(Ta, 50.0; pressure=78.0)
    for rg in (R, 180.0, Inf)
        terms = BEPS.moist_leaf_terms(cache, cache.Tc_old, 0.8, Ta, Ts, Ta,
            air.ea, air, Layer2(), Layer3(), 0.0, 78.0, R, rg, true)
        node = BEPS.moist_leaf_exchange(terms)
        @test iszero(node.H)
        @test node.Hg ≈ air.cp * air.ρₐ * (Ts - Ta) / rg
        @test node.emix ≈ air.ea
    end
end

@testset "Canopy condensation at RH = $rh%" for rh in (50.0, 99.0)
    met = meteo_pack_jl(20.0, rh; pressure=101.325)
    forcing = Met(10.0, 300.0, 20.0, rh, 0.0, 2.0)
    reference = nothing
    for diagnostic in (false, true)
        state, ps = BEPS.setup("CRO", "loam"; Ta=20.0, Tsoil=20.0, θ0=0.3)
        flux, et = Flux(), ETFlux()
        steps, storage = NamedTuple[], Float64[]
        BEPS.inter_prg_jl(180, 12, 0.0, 40.0, 2.0, 0.8, forcing, ps, state, flux, et, LeafCache();
            canopy_air_node=:implicit, coupled_leaf_gas=true, ground_skin=:coupled,
            mean_fluxes=true, atol=1e-10, maxn=150, shared_heat_diagnostic=diagnostic,
            leaf_heat_response=diagnostic ? :moist : :fixed, heat_observer=x -> push!(steps, x),
            soil_observer=(s, dt) -> push!(storage, s.m_water.o + s.m_water.u))
        @test length(steps) == length(storage) == 10
        for o in steps
            @test o.converged && o.surface_coupled
            @test rh == 99 ? o.H_cond > 0 && o.ecan ≈ BEPS.cal_es(o.Tcan) : iszero(o.H_cond)
            top = met.ρₐ * met.cp / (o.R_air * met.γ) * (o.ecan - met.ea)
            @test o.LE_can + o.LE_g ≈ top atol=1e-8
            @test o.H_leaves + o.H_surface + o.H_cond ≈ o.H_can_air atol=1e-8
            if diagnostic
                @test o.H_top ≈ sum(o.node.H) + o.node.Hg + o.node.H_cond atol=1e-8
                @test o.Ho + o.Hu + o.Hg ≈ o.H_top atol=1e-8
            else
                @test o.Ho + o.Hu + o.Hg ≈ o.H_can_air atol=1e-8
            end
        end
        # 首子步冠层干燥，无截留蒸发；此后按净截留蒸发核对整小时储量 [kg m⁻²]。
        @test first(storage) ≈ 360 * first(steps).H_cond / met.λ atol=1e-12
        @test last(storage) ≈ -3600 * (et.Eil_o + et.Eil_u) atol=1e-12
        @test flux.SH ≈ sum(o.Ho + o.Hu + o.Hg for o in steps) / 10 atol=1e-8
        @test flux.LH ≈ sum(o.LE_can + o.LE_g for o in steps) / 10 atol=1e-8
        # 诊断节点不参与水量结算。
        water = (storage, et.Eil_o, et.Eil_u, flux.LH)
        if diagnostic
            @test water == reference
        else
            reference = water
        end
    end
end

@testset "Moist response in simulate" begin
    dates = collect(DateTime(2019, 12, 31, 16):Hour(1):DateTime(2020, 1, 2, 15))
    rs = repeat(max.(0.0, 850 .* sin.(((0:23) .- 6) .* (π / 12))), 2)
    n = length(dates)
    met = MetSeries(; ntime=n, Rs=rs, Rln_in=fill(NaN, n),
        Tair=repeat([-4.0, 12.0]; inner=24), RH=repeat([92.0, 40.0]; inner=24),
        Prcp=ifelse.(rs .> 800, 0.6, 0.0), Uz=repeat([0.0, 2.0]; inner=24))
    ps = ParamBEPS("CRO", "loam")
    state = InitState0(ps, met)
    run_node(air, heat; kw...) = simulate(met, [0.1, 2.0], dates;
        ps, state, lon=120.0, lat=32.0, pressure=fill(78.0, n),
        canopy_air_node=air, shared_heat_diagnostic=true, heat_node=:understory,
        leaf_heat_response=heat, conserve_shortwave=true, gross_gpp=true, mean_fluxes=true,
        VARS_STATE=[:θ, :Tsoil_c], VARS_CACHE=[:Tc_new, :Gs_new], kw...)
    steady = first(run_node(:implicit, :moist))
    @test isequal(steady, first(run_node(:implicit, :moist; couple_momentum=false)))
    windy = first(run_node(:implicit, :moist; couple_momentum=true))
    @test all(isfinite, windy.SH)
    @test windy.SH[1:24] == steady.SH[1:24]  # 静风保持原有回退
    @test windy.SH[25:end] != steady.SH[25:end]
    @test isequal(windy,first(run_node(:implicit,:moist;couple_momentum=true,secant_momentum=false)))
    @test_throws ArgumentError run_node(:implicit,:moist;secant_momentum=true)
    @test_throws ArgumentError run_node(true,:moist;couple_momentum=true,secant_momentum=true)
    for ground_skin in (false,:coupled)
        it = Int[]
        trace(x) = push!(it,x.n_iter)
        f, e, _, _ = run_node(:implicit,:moist; couple_momentum=true,secant_momentum=true,
            ground_skin,maxn=40,heat_observer=trace)
        @test length(it)==10n && all(1 .<= it .<= 40)
        @test all(isfinite,f.SH+f.LH+f.GPP)
        @test f.SH ≈ e.Qhc_o + e.Qhc_u + e.Qhg
    end
    distributed = first(run_node(:implicit, :moist; heat_node=:distributed, couple_momentum=true))
    @test distributed.SH != windy.SH
    @test_throws ArgumentError run_node(:implicit,:moist;ground_resistance=:invalid)
    for mode in (:lower,:series)
        f, e, _, _ = run_node(:implicit,:moist;ground_resistance=mode,couple_momentum=true)
        @test f.SH[1:24] == windy.SH[1:24]
        @test f.SH[25:end] != windy.SH[25:end]
        @test all(isfinite,f.SH+f.LH) && f.SH ≈ e.Qhc_o+e.Qhc_u+e.Qhg
    end
    for field in (:Trans, :Evap, :GPP, :LH, :Net_Rad, :z_water, :z_snow)
        @test distributed[!, field] == windy[!, field]
    end
    skin, et_skin, _, _ = run_node(:implicit, :moist; heat_node=:distributed,
        ground_skin=:coupled, couple_momentum=true)
    @test all(isfinite, skin.SH)
    @test skin.SH ≈ et_skin.Qhc_o + et_skin.Qhc_u + et_skin.Qhg
    for air in (true, :implicit), bounded in (true, false)
        old, _, s, c = run_node(air, :full; legacy_temperature_bounds=bounded)
        f, e, state_new, leaves = run_node(air, :moist; legacy_temperature_bounds=bounded)
        @test all(isfinite, f.SH) && all(isfinite, f.LH)
        @test f.SH ≈ e.Qhc_o + e.Qhc_u + e.Qhg
        @test f.SH != old.SH
        for field in (:Trans, :Evap, :GPP, :LH, :Net_Rad, :z_water, :z_snow)
            @test old[!, field] == f[!, field]
        end
        @test s.vectors.θ == state_new.vectors.θ && s.vectors.Tsoil_c == state_new.vectors.Tsoil_c
        @test c.Tc_new == leaves.Tc_new && c.Gs_new == leaves.Gs_new
    end
    legacy = first(run_node(:implicit, :moist))
    @test legacy == first(run_node(:implicit, :moist; longwave_transfer=:legacy))
    for transfer in (:leaf, :plant)
        f, et, _, _ = run_node(:implicit, :moist; longwave_transfer=transfer)
        @test all(isfinite, f.SH + f.LH) && f.Net_Rad != legacy.Net_Rad
        @test f.SH ≈ et.Qhc_o + et.Qhc_u + et.Qhg
    end
    @test_throws ArgumentError run_node(true, :moist; longwave_transfer=:wrong)
    # 逐子步记录只读快照，独立重建小时输出并核对两条感热路径。
    for (air, heat) in ((true, :full), (:implicit, :moist))
        items = NamedTuple[]
        f, e, _, _ = run_node(air, heat; heat_observer=x -> push!(items, x))
        @test f == first(run_node(air, heat))
        @test length(items) == 10n
        @test all(x -> 1 <= x.n_iter <= 10 && (x.converged || x.n_iter == 10), items)
        @test all(x -> abs(x.H_top - x.Ho - x.Hu - x.Hg) < 1e-9, items)
        @test all(x -> isnothing(x.node) == isnothing(x.terms) == (heat == :full), items)
        hourly(fun) = vec(sum(reshape(fun.(items), 10, :); dims=1)) ./ 10
        @test hourly(x -> x.H_top) ≈ f.SH
        @test hourly(x -> x.Hg) ≈ e.Qhg
        @test hourly(x -> x.Rn_can + x.Rn_g) ≈ f.Net_Rad
        @test hourly(x -> x.LE_can + x.LE_g) ≈ f.LH
    end
    samples = NamedTuple[]
    base, _, _, _ = simulate(met, [0.1, 2.0], dates; ps, state, lon=120.0, lat=32.0,
        heat_observer=x -> push!(samples, x))
    @test length(samples) == n
    @test all(x -> isnothing(x.H_top) && isnothing(x.H_can_air), samples)
    @test [x.H_leaves + x.H_surface for x in samples] ≈ base.SH
    @test first(run_node(:implicit, :moist)).LH != first(run_node(true, :moist)).LH
    gas = first(run_node(:implicit, :moist; coupled_leaf_gas=true, maxn=40))
    @test all(isfinite, gas.SH) && all(isfinite, gas.LH) && all(isfinite, gas.GPP)
    @test gas.GPP != first(run_node(:implicit, :moist; maxn=40)).GPP
    @test_throws ArgumentError run_node(true, :moist; coupled_leaf_gas=true)
    @test_throws ArgumentError run_node(:unknown, :moist)
    @test_throws ArgumentError run_node(false, :moist)
    @test_throws ArgumentError run_node(:implicit, :moist; canopy_aerodynamic_resistance_share=0.5)
end

@testset "Surface humidity and common intercellular CO₂" begin
    Ca, gb, g₀ = 380.0, 0.42, 0.01
    gb_h = gb * 1.4 / 1.6
    for m in (0.0, 4.0, 10.0), h₀ in (0.0, 0.4, 1.0),
            J in (0.0, 1.0, 70.0, 300.0), K in (100.0, 710.0)
        V, Γ, Rd = 70.0, 38.0, 0.7
        A = BEPS.leaf_assimilation(gb, Ca, g₀, m, Rd, V, J, Γ, K, h₀, gb_h)
        Cs = Ca - A / gb
        g, h = BEPS.leaf_surface_gas(m * max(A, 0.0) / Cs, g₀, gb_h, h₀)
        Ci = Cs - A / g
        @test g ≈ g₀ + m * h * max(A, 0.0) / Cs
        @test (h - h₀) * 1.4gb ≈ (1 - h) * 1.6g atol=1e-14
        @test A + Rd ≈ min(V / 2, J * (Ci - Γ) / (4Ci + 8Γ), V * (Ci - Γ) / (Ci + K)) atol=1e-8
    end
    # 极干时有多个根，取自最低导度出发、尚未跨越 CO₂ 补偿点的解。
    A = BEPS.leaf_assimilation(0.22862146600253372, 307.05203862957836,
        0.00142022100768291, 6.230713432074669, 0.11363465832053646, 47.69624943144799,
        90.14495128840277, 19.711813769162944, 85.51926248745393, 0.0)
    @test A ≈ 0.41902811656 atol=1e-9
    # 很窄的低导度解区间，直接在整个可行域内二分会选中另一个根。
    low = BEPS.leaf_assimilation(0.09356478899656588, 479.6140986901016,
        0.004610002652623686, 6.3805332117012465, 0.1504437180301062, 75.62969603233185,
        51.98764282672272, 28.139634021982392, 214.58897592072128, 0.0031068241450684453)
    @test low ≈ 4.00296950991 atol=1e-7
    solve(T, rs, v, ci, le; gross_gpp=false) = BEPS.coupled_photosynthesis_jl(
        T, rs, 1.2, 0.02, v, 0.75, 0.0175, 8.0, ci, 21.0, le; gross_gpp)
    new = solve(23.0, 320.0, 60.0, 165.0, 35.0)
    @test new == solve(23.0, 320.0, 60.0, 320.0, -10.0)
    @test new != solve(20.0, 320.0, 60.0, 165.0, 35.0)
    gross = solve(23.0, 320.0, 60.0, 165.0, 35.0; gross_gpp=true)
    @test gross[2] > new[2] > 0 && gross[1] == new[1] && gross[3] == new[3]
    # 水汽平衡使用原始导度，CO₂ 扩散分别按边界层和气孔的阻力比换算。
    Tk = 21.0 + 273.13
    gb_w = BEPS.m_umol(0.02, Tk)
    gs_w = BEPS.m_umol(new[1], Tk)
    Cs = Ca - new[2] * 1.4 / gb_w
    h = (gb_w * 1.2 / BEPS.cal_es(23.0) + gs_w) / (gb_w + gs_w)
    @test gs_w ≈ 0.0175 + 8.0 * 0.75 * h * new[2] / Cs
    @test new[3] ≈ Cs - new[2] * 1.6 / gs_w

    # 弱光下净同化为负，仍有正的总光合；净释放使 Ci 高于环境浓度。
    fr = BEPS.init_photo_consts(23.0 + 273.13)[3]
    for (rs, v) in ((0.0, 60.0), (0.5, 60.0), (80.0, 0.0), (240.0, 3.0))
        u = solve(23.0, rs, v, 170.0, 0.0; gross_gpp=true)
        net = solve(23.0, rs, v, 170.0, 0.0)
        PPFD = 4.55 * 0.5 * rs
        Rd = v * 0.004657 * fr * (PPFD > 5 ? 0.4 : 1.0)
        An = u[2] - Rd
        @test rs == 0.5 ? 0 < u[2] < Rd : u[2] == 0
        @test all(isfinite, u) && net == (u[1], 0.0, u[3])
        @test BEPS.m_umol(u[1], Tk) ≈ 0.0175
        @test u[3] ≈ Ca - An * (1.4 / gb_w + 1.6 / 0.0175)
        @test v == 0 ? u[3] == Ca : u[3] > Ca
    end
end

@testset "Snow-free soil, pond and canopy exchange" begin
    Ta, ea, c, γ, R = 20.0, 1.2, 1200.0, 0.066, 50.0
    s₀, Δ = BEPS.cal_es(Ta), BEPS.cal_slope(Ta)
    a = SVector(10.0, 25.0, 8.0, 5.0)
    v = SVector(10.0, 25.0, 5.0, 6.0)
    skin = (; ks=30.0, T1=19.0, rs=300.0, limits=(0.0, Inf))
    for rg in (R, R + 1e-10, 125.0, 2000.0), Rn in (-250.0, 115.0),
            limits in ((0.0, Inf), (-1.0, 2.0))
        p = (; skin..., limits)
        t = (; a, v, w=v, emission=v ./ 6, rn=SVector(52.0, 80.0, 12.0, 7.0),
            t=SVector(24.0, 20.0, 20.0, 19.0), Ta, Ts=Ta, ea, Eg=0.0, s₀, Δ, ρcp=c,
            γ, R, rg, bounds=(-3.0, 5.0))
        node = BEPS.coupled_skin_exchange(t, p, Rn)
        (; Hg, Tmix, Tsurf, emix, Eg, H, Tleaf, H_cond) = node
        @test Tsurf ≈ Tmix + (rg - R) / c * Hg atol=1e-9
        @test Rn ≈ Hg + Eg + p.ks * (Tsurf - p.T1) atol=1e-9
        @test Hg + sum(H) + H_cond ≈ c / R * (Tmix - Ta) atol=1e-9
        @test Eg ≈ clamp(c / (γ * (rg - R + p.rs)) *
            (s₀ + Δ * (Tsurf - Ta) - emix), limits...) atol=1e-9
        supply = Eg + sum(v .* (s₀ .+ Δ .* (Tleaf .- Ta) .- emix))
        @test supply - H_cond ≈ c / (γ * R) * (emix - ea) atol=1e-9
        @test 0 <= emix <= BEPS.cal_es(Tmix) + 1e-10
        @test iszero(H_cond) || (H_cond > 0 && emix ≈ BEPS.cal_es(Tmix))
        @test H ≈ a .* (Tleaf .- Tmix) atol=1e-9
    end
    @test BEPS.soil_vapour_resistance(0.20, 0.4, nothing, 0.1) ≈ 4exp(8.2 - 2.1)
    @test BEPS.soil_vapour_resistance(0.20, 0.4, 0.3, 0.1) ≈ 4exp(8.2 - 2.1)
    @test_throws ArgumentError BEPS.soil_vapour_resistance(0.2, 0.4, 0.1, 0.1)

    dates = collect(DateTime(2020, 1, 1, 16):Hour(1):DateTime(2020, 1, 4, 15))
    n = length(dates)
    met = MetSeries(; ntime=n, Rs=repeat(max.(0.0, 800sin.(((0:23) .- 6) .* (π / 12))), 3),
        Rln_in=fill(NaN, n), Tair=repeat([20.0, -6.0, 18.0]; inner=24),
        RH=fill(60.0, n), Prcp=ifelse.(25 .<= (1:n) .<= 30, 1.5, 0.0),
        Uz=repeat([0.0, 1.0, 2.0]; inner=24))
    ps = ParamBEPS("CRO", "loam")
    state = InitState0(ps, met)
    state.z_water = 1e-7
    run_surface(; kw...) = simulate(met, [1.0, 0.4, 1.0], dates; ps, state, lon=120.0,
        lat=32.0, canopy_air_node=:implicit, shared_heat_diagnostic=true, maxn=40,
        heat_node=:understory, leaf_heat_response=:moist, mean_fluxes=true,
        ground_skin=:coupled, conserve_shortwave=true, kw...)
    for lw in (false, true)
        records = NamedTuple[]
        f, e, _, _ = run_surface(; heat_observer=x -> push!(records, x), couple_ground_longwave=lw)
        @test any(x -> x.surface_coupled, records) && any(x -> !x.surface_coupled, records)
        @test all(x -> !x.surface_coupled ||
            abs(x.Rn_g - x.G - x.H_surface - x.LE_g) < 1e-8, records)
        @test all(x -> abs(x.H_top - x.Hg - x.Ho - x.Hu) < 1e-8, records)
        @test all(isfinite, f.SH) && all(isfinite, f.LH)
        @test all(f.z_water .>= 0) && all(f.z_snow .>= 0)
        @test sum(e.Evap_SW[1:24]) * 3600 <= state.z_water * BEPS.ρ_w + 1e-9
        @test f.SH ≈ e.Qhc_o + e.Qhc_u + e.Qhg
    end
    @test_throws ArgumentError run_surface(; canopy_air_node=true)
    @test_throws ArgumentError run_surface(; ground_skin=:unrecognised)
end

@testset "Buoyancy at low wind speed" begin
    # 同一虚温下只保留强迫对流。无风且比湿相等时，还原干热差的立方根律。
    b, p, ea, Ta = 0.0038, 60.0, 0.4, 1.0
    @test BEPS.buoyant_resistance(6000.0, b, Ta, ea, Ta, ea, p) == 6000.0
    @test BEPS.buoyant_resistance(6000.0, b, Ta - 1, ea, Ta, ea, p) == 6000.0
    @test BEPS.buoyant_resistance(20.0, b, Ta + 8, ea, Ta, ea, p) == 20.0
    @test BEPS.buoyant_resistance(6000.0, b, Ta + 8, 0.0, Ta, 0.0, p) ≈ 1 / (2b)
    @test BEPS.buoyant_resistance(6000.0, b, Ta, 0.5, Ta, ea, p) < 6000.0

    # 当雄 2004-11-17 北京时间 09–15 时的 CMFD 气象，补齐为一日，指定初始积雪。
    dates = collect(DateTime(2004, 11, 16, 16):Hour(1):DateTime(2004, 11, 17, 15))
    rs, ta, rh, pres = zeros(24), fill(-2.0, 24), fill(85.0, 24), fill(60.2, 24)
    rs[10:16] .= [0, 110.33, 220.67, 331, 681, 1031, 1381]
    ta[10:16] .= [-1.96, -1.267, -0.573, 0.120, 0.557, 0.993, 1.430]
    rh[10:16] .= [86.78, 82.54, 78.30, 74.06, 65.73, 57.41, 49.08]
    pres[10:16] .= [60.203, 60.29, 60.377, 60.464, 60.501, 60.537, 60.574]
    met = MetSeries(; ntime=24, Rs=rs, Tair=ta, RH=rh, Rln_in=fill(NaN, 24),
        Prcp=zeros(24), Uz=fill(0.05, 24))
    ps = ParamBEPS("CRO", "silty_loam")
    ps.veg.z_canopy_o = 0.3
    ps.veg.z_wind = 10.0
    @test ps.veg.b_free == b
    state = InitState0(ps, met)
    state.z_snow = 0.08
    state.m_snow.g = state.z_snow * state.ρ_snow
    function run_buoyant(air, n)
        items = NamedTuple[]
        f = first(simulate(met, [0.1], dates; ps, state, lon=91.0833, lat=30.85,
            pressure=pres, canopy_air_node=air, shared_heat_diagnostic=true,
            heat_node=:understory, leaf_heat_response=:moist, maxn=n, mean_fluxes=true,
            conserve_shortwave=true, gross_gpp=true, heat_observer=x -> push!(items, x)))
        f, items
    end
    for (method, n) in ((true, 10), (:implicit, 40), (:implicit, 100))
        f, steps = run_buoyant(method, n)
        @test all(isfinite, f.SH) && all(isfinite, f.LH)
        @test maximum(x -> x.Tcan, steps) < 50
        @test maximum(x -> x.node.Tmix, steps) < 50
        @test all(x -> 0 <= x.ecan <= min(x.pressure, BEPS.cal_es(x.Tcan)) + 1e-9, steps)
        @test all(x -> 0 <= x.node.emix <= min(x.pressure, BEPS.cal_es(x.node.Tmix)) + 1e-9, steps)
        @test any(x -> x.terms.R < x.R_diag_wind, steps)
        @test any(x -> x.R_air < x.R_wind, steps) == (method === :implicit)
        @test all(x -> abs(x.H_top - x.Ho - x.Hu - x.Hg) < 1e-8, steps)
        @test all(steps) do x
            t, u = x.terms, x.node
            r = BEPS.buoyant_resistance(x.R_diag_wind, b, u.Tmix, u.emix,
                t.Ta, t.ea, x.pressure)
            isapprox(r, t.R; rtol=1e-8) && t.rg >= t.R
        end
    end
    ps.veg.b_free = -1.0
    @test_throws ArgumentError run_buoyant(:implicit, 40)
end

@testset "Pond retention and refill" begin
    dates = collect(DateTime(2020, 7, 1, 16):Hour(1):DateTime(2020, 7, 3, 15))
    n = length(dates)
    f = MetSeries(; ntime=n, Rs=fill(120.0, n), Tair=fill(22.0, n), RH=fill(65.0, n),
        Uz=fill(2.0, n), Prcp=zeros(n), Rln_in=fill(NaN, n))
    ps = ParamBEPS("CRO", "loam")
    state = InitState0(ps, f)
    for depth in (0.0, 0.02, 0.05, 0.075), runoff in (0.0, 0.005/360)
        state.z_water, state.runoff = depth, runoff
        BEPS._retain_pond!(state, 0.05, 360.0)
        @test state.z_water + state.runoff * 360 ≈ depth + runoff * 360
        @test state.z_water == min(0.05, depth + runoff * 360)
        @test state.runoff >= 0
    end
    state.z_water, state.runoff = 0.005, 0.0
    control = (; trigger=0, target=0, capacity=0)
    managed = (; trigger=10, target=30, capacity=50)
    pond(; opts...) = simulate(f, [1.0, 1.0], dates; ps, state, SolveSM_fn=SolveSM_Bonan,
        mean_fluxes=true, VARS_STATE=Symbol[], VARS_CACHE=Symbol[], opts...)
    ref, e0, _, _ = pond()
    plain, e1, _, _ = pond(; ponding_mm=fill(control, 2))
    @test ref == plain && all(iszero, e1.pond_fill_mm)
    @test !hasproperty(e0, :pond_fill_mm)
    @test all(k -> e0[!, k] == e1[!, k], propertynames(e0))
    out, et, _, _ = pond(; ponding_mm=[managed, control])
    @test et.pond_fill_mm[1] ≈ 25 && sum(et.pond_fill_mm) ≈ 25
    @test all(0 .<= out.z_water[1:24] .<= 0.05) && all(isfinite, out.SH)
    @test state.z_water == 0.005
    state.z_snow = 0.05
    @test all(iszero, pond(; ponding_mm=[managed, control])[2].pond_fill_mm)
    state.z_snow = 0.0
    state.Tsoil_c[1] = -1.0
    @test all(iszero, pond(; ponding_mm=[managed, control])[2].pond_fill_mm)
    @test_throws DimensionMismatch pond(; ponding_mm=[managed])
    @test_throws ArgumentError pond(; ponding_mm=fill((; managed..., capacity=29.0), 2))
    @test_throws ArgumentError pond(; ponding_mm=fill((; managed..., trigger=NaN), 2))
    @test_throws ArgumentError pond(; ponding_mm=fill(managed, 2), SM_obs=zeros(ps.N, n))
    @test_throws ArgumentError simulate_irrigated(f, [1.0, 1.0], dates; ps, state,
        ponding_mm=fill(managed, 2))
end

@testset "Diffuse longwave exchange" begin
    sky, Lo, Lu, Lg = 310.0, 417.0, 380.0, 428.0
    eo, eu, eg = 0.98, 0.98, 0.96
    for to in (0.0, 0.35, 0.93, 1.0), tu in (0.0, 0.65, 1.0)
        y = BEPS.longwave_layers(sky, Lo, Lu, Lg, to, tu, eo, eu, eg)
        @test y.net_o + y.net_u + y.net_g ≈ sky - y.U0 atol=5e-12
        # 独立线性系统。依次求冠下入射、林下上行、地表入射和地表上行。
        ro, ru, rg = (1-eo)*(1-to), (1-eu)*(1-tu), 1-eg
        so, su = (1-to)*Lo, (1-tu)*Lu
        M = [1 -ro 0 0; -ru 1 0 -tu; -tu 0 1 -ru; 0 0 -rg 1]
        rhs = [to*sky + so, su, su, Lg]
        @test [y.D1,y.U1,y.D2,y.U2] ≈ M \ rhs atol=5e-12
        @test y.U0 ≈ to*y.U1 + ro*sky + so
        @test y.net_o ≈ sky - y.U0 + y.U1 - y.D1 atol=1e-12
        @test y.net_u ≈ y.D1 - y.U1 + y.U2 - y.D2 atol=1e-12
        @test y.net_g ≈ y.D2 - y.U2 atol=1e-12
        if to == 1
            @test y.net_o == 0
        end
        if tu == 1
            @test y.net_u == 0
        end
        equal = BEPS.longwave_layers(sky, eo*sky, eu*sky, eg*sky, to, tu, eo, eu, eg)
        @test maximum(abs, (equal.net_o,equal.net_u,equal.net_g)) < 5e-12
    end
    temps = BEPS.Layer3(20.0)
    L = BEPS.blackbody(20.0)
    net = BEPS.cal_Rln_Longwave(20.0, 60.0, temps, 0.0, 0.0, 0.7, 300.0; conserve=true)
    @test net[1] == net[2] == 0
    @test net[3] ≈ 0.96 * (300 - L)
    # 兼容路径仍保留原始的零叶面积极限。
    old = BEPS.cal_Rln_Longwave(20.0, 60.0, temps, 0.0, 0.0, 0.7, 300.0)
    @test old[2] ≈ 12.0
end
