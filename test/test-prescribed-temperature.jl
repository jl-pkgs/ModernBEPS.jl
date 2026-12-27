using BEPS, Dates, Test

@testset "指定土温时保留观测，地表温度与冰比例仍更新" begin
  ps = ParamBEPS(25, 4)
  state, _ = setup(ps; Ta=25., Tsoil=25., θ0=0.30)
  dates = DateTime(2010, 6, 21, 3):Hour(1):DateTime(2010, 6, 21, 5)
  forcing = MetSeries(; ntime=3, Tair=[25., -4., 10.], RH=fill(50., 3), Rs=[650., 0., 350.],
    Uz=fill(2., 3), Prcp=zeros(3), Rln_in=fill(315., 3))
  TS_obs = repeat([25. -2. 4.], ps.N, 1)
  for canopy_energy in (:legacy, :conservative), kstep in (360.0, 3600.0)
    f, et, s, _ = simulate(forcing, [3.], dates; ps, state, lon=120., lat=30.,
      canopy_energy, kstep, TS_obs, SM_obs=fill(0.30, ps.N, 3), VARS_STATE=[:Tsoil_c, :ice_ratio, :f_soilwater])
    @test s.vectors.Tsoil_c == permutedims(TS_obs)
    @test s.scalars.f_soilwater[1] > s.scalars.f_soilwater[2] < s.scalars.f_soilwater[3]
    @test s.vectors.ice_ratio[2, 1] > s.vectors.ice_ratio[1, 1]
    @test s.vectors.ice_ratio[3, 1] < s.vectors.ice_ratio[2, 1]
    @test all(isfinite, f.SH) && !all(iszero, et.Qhg)
  end
end
