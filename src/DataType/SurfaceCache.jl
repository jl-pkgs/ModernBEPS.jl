# 每个模拟实例独享。雨雪的当前子步工作量与 StateBEPS 中的上一步存量分开。
Base.@kwdef struct SurfaceCache
  m_water::Layer2{FT} = Layer2()        # 冠层截留水 [kg m⁻²]
  m_snow::Layer3{FT} = Layer3()         # 冠层和地面积雪 [kg m⁻²]
  frac_water::Layer2{FT} = Layer2()     # 湿润比例 [-]
  frac_snow::Layer3{FT} = Layer3()      # 积雪覆盖率 [-]
  A_snow::Layer2{FT} = Layer2()         # 单位地面上的覆雪叶面积 [m² m⁻²]
  α_v::Layer3{FT} = Layer3()            # 可见光反照率 [-]
  α_n::Layer3{FT} = Layer3()            # 近红外反照率 [-]
  ρ_snow::Base.RefValue{FT} = init_dbl() # 雪密度 [kg m⁻³]
  α_v_sw::Base.RefValue{FT} = init_dbl() # 雪面可见光反照率 [-]
  α_n_sw::Base.RefValue{FT} = init_dbl() # 雪面近红外反照率 [-]
  Tc::Layer3{FT} = Layer3()             # 上下冠层与地面辐射温度 [°C]
end
