# 裸土表面水汽阻力 [s m⁻¹]。原蒸发公式与无雪地表联立解共用。
function soil_vapour_resistance(swc, porosity, field_capacity, wilting)
  if isnothing(field_capacity)
    return 4.0 * exp(8.2 - 4.2 * swc / porosity)
  end
  wilting < field_capacity <= porosity ||
    throw(ArgumentError("soil_evap_fc must be above wilting and at most saturation"))
  wet = clamp((swc - wilting) / (field_capacity - wilting), 0.0, 1.0)
  4.0 * exp(8.2 - 4.2 * wet)
end

"""
# Return
- `Ewater`: evaporation from water
- `Esoil`: evaporation from soil
- `Esoil_g`: evaporation from snow
"""
function evaporation_soil_jl(Tair::FT, Tg::FT, RH::FT, Rn_g::FT, Gheat_g::FT,
  # perc_snow_g::Ref{FT}, 
  perc_snow::Layer3{FT},
  z_water::FT, z_snow::FT,
  # z_water::Ref{FT}, z_snow::Ref{FT},
  mass_water_g::FT, mass_snow::Layer3{FT},
  ρ_snow::FT, swc_g::FT, porosity_g::FT;
  kstep=360.0, pressure::FT=FT(101.325), soil_evap_fc=nothing, wilting=zero(FT)) where {FT<:Real}

  met = meteo_pack_jl(Tg, RH; pressure)
  (; ρₐ, cp, VPD, Δ, γ) = met
  λ = cal_lambda(Tair) #

  Gwater_g = 1.0 / soil_vapour_resistance(swc_g, porosity_g, soil_evap_fc, wilting)

  perc_snow.g = z_snow > 0.02 ? 1.0 : mass_snow.g / (0.025 * ρ_snow)
  perc_snow.g = clamp(perc_snow.g, 0.0, 1.0)

  if z_water > 0.0 && z_snow == 0.0
    Ewater_g = 1.0 / λ * (Δ * (Rn_g * 0.8 - 0) + ρₐ * cp * VPD * Gheat_g) /
               (Δ + γ * (1 + (Gheat_g) / 0.01))
  else
    Ewater_g = 0.0
  end

  Ewater_g = max(-0.002 / kstep, Ewater_g)
  if Ewater_g > 0.0
    Ewater_g = min(Ewater_g, (z_water * ρ_w) / kstep)
  end

  z_water = z_water - (Ewater_g / ρ_w) * kstep
  z_water = max(0, z_water)
  mass_water_g = mass_water_g - Ewater_g * kstep

  if z_snow > 0.0
    Esoil_g = 1 / λ_snow * (Δ * (Rn_g * 0.8 - 0) + ρₐ * cp * VPD * Gheat_g) /
              (Δ + γ * (1 + (Gheat_g) / 0.01)) * perc_snow.g
  else
    Esoil_g = 0.0
  end

  Esoil_g = max(-0.002 / kstep, Esoil_g)
  if Esoil_g > 0.0
    Esoil_g = min(Esoil_g, mass_snow.g / kstep)
  end

  mass_snow.g = max(mass_snow.g - Esoil_g * kstep, 0)
  z_snow = mass_snow.g > 0.0 ? z_snow - (Esoil_g / ρ_snow) * kstep : 0.0

  if z_water > 0.0 || z_snow > 0.0
    Esoil = 0.0
  else
    Esoil = (1.0 - (perc_snow.g)) * 1 / (λ) * (Δ * (Rn_g - 0) + ρₐ * cp * VPD * Gheat_g) /
            (Δ + γ * (1 + Gheat_g / Gwater_g))
    Esoil = max(0.0, Esoil)
  end

  Esoil, Ewater_g, Esoil_g, z_water, z_snow
end
