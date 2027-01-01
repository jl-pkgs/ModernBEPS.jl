using DocStringExtensions: TYPEDFIELDS
import DataFrames: DataFrame

# include("../SPAC/SPAC.jl")

export s_coszs, lai2, VCmax
export meteo_pack_jl
export snow_density

include("Leaf.jl")
include("ultilize.jl")
include("lai2.jl")
include("VCmax.jl")
include("snow_density.jl")
include("helper.jl")
include("BEPS_helper.jl")

"""
    s_coszs(jday::Int, hour::Real, lat::Float64, lon::Float64)

UTC hour, with optional fractional hours for interval-centred radiation.

# Example
```julia
jday, hour, lat, lon = 20, 12, 20., 120.
s_coszs(jday, hour, lat, lon)
```
"""
function s_coszs(jday::Int, hour::Real, lat::Float64, lon::Float64)
  Delta = 0.006918 - 0.399912 * cos(jday * 2π / 365.0) + 0.070257 * sin(jday * 2π / 365.0) -
          0.006758 * cos(jday * 4π / 365.0) + 0.000907 * sin(jday * 4π / 365.0)
  # delta is the declination angle of sun.

  hr = hour + lon / 15.0  # UTC time
  # hr =j*24.0/RTIMES; # local time
  hr > 24 && (hr = hr - 24)
  hr < 0 && (hr = 24 + hr)

  Lat_arc = π * lat / 180.0
  Hsolar1 = (hr - 12.0) * 2.0 * π / 24.0 # local hour angle in arc.

  # sin(h)
  CosZs = cos(Delta) * cos(Lat_arc) * cos(Hsolar1) + sin(Delta) * sin(Lat_arc)
  return CosZs
end

function meteo_pack_jl(Ta::FT, RH::FT; pressure::FT=FT(101.325)) where {FT<:Real}
  es::FT = cal_es(Ta)
  ea::FT = es * RH / 100
  VPD::FT = es - ea

  # Moist-air density at the specified pressure [kg m⁻³].
  Tk::FT = Ta + FT(273.15)
  pd::FT = max(pressure - ea, zero(FT))
  ρₐ::FT = pd * FT(1000) / (FT(287.05) * Tk) +
           ea * FT(1000) / (FT(461.5) * Tk)

  q::FT = ea2q(ea, pressure)
  cp::FT = cal_cp(q)

  λ::FT = cal_lambda(Ta)
  Δ::FT = cal_slope(Ta) # slope of es
  γ::FT = FT(0.066) * pressure / FT(101.325) # [kPa K⁻¹]
  # λ = cal_lambda(Ta) # J kg-1
  # psy = cp * pressure / (0.622 * λ)
  (; ρₐ, cp, VPD, λ, Δ, γ, es, ea, q)
end
