# julia --project examples/diagnose_canopy_energy.jl
# 五组参数共用 p1 气象和 LAI。检验内部收支，不使用通量站观测。
using BEPS, Dates, Statistics, Printf, Serialization, DelimitedFiles

function p1_inputs()
  forcing = deserialize(path_proj("data/p1_forcing"))
  rain = readdlm(path_proj("examples/input/p1_meteo.txt"), skipstart=1)[:, 6]
  if forcing.Prcp .* 1000 ≈ rain
    forcing.Prcp .*= 1000  # [m h⁻¹] → [mm h⁻¹]
  end
  @assert forcing.Prcp ≈ rain
  lai = vec(readdlm(path_proj("examples/input/p1_lai.txt")))
  dates = DateTime(2010):Hour(1):DateTime(2010, 12, 31, 23)
  @assert length(dates) == forcing.ntime == 24 * length(lai)
  return forcing, lai, dates
end

function diagnose(veg, mode, forcing, lai, dates)
  ps = ParamBEPS(veg == "CRO" ? 25 : veg, 8)
  initial, _ = setup(ps; Ta=forcing.Tair[1], Tsoil=2.2, θ0=0.4115, z_snow=0.0)
  st = deepcopy(initial)
  leaf, surface = LeafCache(), BEPS.SurfaceCache()
  met, et, flux = Met(), ETFlux(), Flux()
  lon, lat = 120.5, 30.5
  T_bottom = mean(forcing.Tair)
  H, ET, GPP, θ1 = ntuple(_ -> zeros(length(dates)), 4)
  nday = excess = failed = 0
  abs_error = largest = 0.0
  for (i, t) in enumerate(dates)
    fill_met!(met, forcing, i)
    env = BEPS.prepare_hour!(leaf, surface, st, met, ps.veg, dayofyear(t), hour(t),
      lon, lat, lai[cld(i, 24)], ps.veg.Ω, Val(mode))
    et.Qhc_o = st.Qhc_o
    for k in 1:10
      k > 1 && (st.Tsnow_p .= st.Tsnow_c)
      flux.Net_Rad = BEPS.advance_substep!(st, et, leaf, surface, ps, env, 360.0;
        atol=0.02, maxn=10, fix_snowpack=true, T_bottom,
        fix_Tsoil=false, fix_sm=false, SolveSM_fn=SolveSM_Bonan)

      Rnc = flux.Net_Rad - leaf.Rn_g
      LEc = env.met.λ * (et.Trans_o + et.Trans_u + et.Eil_o + et.Eil_u) +
        BEPS.λ_snow * (et.EiS_o + et.EiS_u)
      err = abs(Rnc - (et.Qhc_o + et.Qhc_u) - LEc)
      @assert isfinite(err) && all(isfinite, leaf.Tc_new) && all(isfinite, st.θ)
      largest = max(largest, err)
      failed += !leaf.canopy_converged
      if mode === :conservative
        @assert isapprox(sum(leaf.Rn .* leaf.PAI), Rnc; atol=1e-8, rtol=0)
      end
      if env.CosZs > 0 && met.Rs > 100
        a = leaf.Ra
        sw = a.Rns_o_dir + a.Rns_o_df + a.Rns_u_dir + a.Rns_u_df + a.Rns_g_dir + a.Rns_g_df
        excess += sw > met.Rs + 1e-8
        abs_error += err
        nday += 1
      end
    end
    BEPS.finish_hour!(flux, et, st, leaf.GPP, surface, met.Tair)
    H[i], ET[i], GPP[i], θ1[i] = flux.SH, flux.Trans + flux.Evap, flux.GPP, st.θ[1]
  end

  # 与公开入口逐小时核对。ET 和 GPP 沿用末子步速率折算。
  f, _, states, _ = simulate(forcing, lai, dates; ps, state=initial, lon, lat,
    SolveSM_fn=SolveSM_Bonan, canopy_energy=mode)
  @assert H == f.SH && ET == f.Trans .+ f.Evap && GPP == f.GPP && θ1 == states.vectors.θ[:, 1]
  @printf("%-8s %-13s %8.3f %8.2f %8.2f %.6f %9.5f %8.3f %6d %6d %6d\n",
    veg, mode, mean(H), sum(ET), sum(GPP), mean(θ1), abs_error/nday, largest, excess, nday, failed)
end

inputs = p1_inputs()
println("veg      mode              H       ET      GPP    θ_top   day|εc|  max|εc| SW_exc  n_day n_fail")
for veg in ("CRO", "ENF", "DBF", "EBF", "Shrub-SH"), mode in (:legacy, :conservative)
  diagnose(veg, mode, inputs...)
end
