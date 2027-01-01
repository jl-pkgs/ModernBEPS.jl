export ParamVeg
export ParamBEPS
export get_params, parameters, update!, get_opt_info
export filter_params, update_params!


using Parameters, DataFrames
import ModelParams: @metadata, @units, units, @bounds, bounds, split_bounds
import ModelParams: AbstractSoilModel, AbstractRetention, MultiLayer
import ModelParams: Campbell, CampbellLayers
import ModelParams: HydraulicProfile, ThermalProfile, ThermalBaseLayers, KvLayers
import ModelParams: get_params, parameters, update!, get_opt_info
import ModelParams: filter_params, update_params!

const DEFAULT_B_FREE = 0.0038  # [m s⁻¹ K⁻¹ᐟ³]

@bounds @with_kw mutable struct ParamVeg{FT<:AbstractFloat}
  # lc::Int = 1
  # Ω0::FT = 0.7             # // clumping_index
  has_understory::Bool = true      # 
  is_bforest::Bool = false         # broadleaf forest

  LAI_max_o::FT = 4.5 | (0.1, 7.0)      # LAI max for overstory
  LAI_max_u::FT = 2.4 | (0.1, 7.0)      # LAI max for understory

  α_canopy_vis::FT = 0.055 | (0.02, 0.15)  # canopy albedo visible
  α_canopy_nir::FT = 0.300 | (0.15, 0.50)  # canopy albedo near-infrared
  α_soil_sat::FT = 0.10 | (0.05, 0.20)     # albedo of saturated soil
  α_soil_dry::FT = 0.35 | (0.20, 0.50)     # albedo of dry soil

  # r_drainage::FT = 0.5     # ? 产流比例
  r_root_decay::FT = Cdouble(0.95) | (0.85, 0.999) # ? 根系分布衰减率, decay_rate_of_root_distribution

  Ω::FT = 0.85 | (0.3, 1.0)             # clumping_index
  z_canopy_o::FT = 1.0 | (0.1, 50.0)    # overstory canopy height [m]
  z_canopy_u::FT = 0.2 | (0.05, 5.0)    # understory canopy height [m]
  z_wind::FT = 2 | (1.0, 100.0)         # wind measurement height [m]

  kB_inv::FT = log(FT(10)) | (1.0, 5.0) # ln(z0m/z0h), heat roughness parameter [-]
  rb_scale::FT = 1.0 | (0.5, 2.0)       # leaf boundary-layer resistance multiplier [-]
  ra_g_min::FT = 120.0 | (50.0, 300.0)  # ground-air resistance lower bound [s m-1]

  g1_w::FT = 8 | (1.0, 20.0)            # Ball-Berry slope coefficient
  g0_w::FT = 0.0175 | (0.001, 0.1)      # Ball-Berry intercept for H2O

  VCmax25::FT = 89.45 | (5.0, 200.0)    # max Rubisco capacity at 25℃ [μmol m-2 s-1], global range
  # Jmax25::FT = 2.39 * 57.7 - 14.2 #

  # # coefficient reflecting the sensitivity of stomata to VPD/moderately N-stressed plants
  N_leaf::FT = 1.74 + 0.71 | (0.5, 5.0)   # leaf Nitrogen content, mean value + 1 SD [g/m2]
  slope_Vc::FT = 33.79 / 57.7 | (0.3, 1.0) # slope for Vcmax-N relationship

  # Kondo & Ishida (1997)，光滑至粗糙表面的自然对流交换速度系数 [m s⁻¹ K⁻¹ᐟ³]
  b_free::FT = DEFAULT_B_FREE | (0.0011, 0.0038)
end

# 保留新增 b_free 前的 21 个位置参数构造方式。
ParamVeg{FT}(args::Vararg{Any,21}) where {FT<:AbstractFloat} =
  ParamVeg{FT}(args..., FT(DEFAULT_B_FREE))

ParamVeg(has_understory::Bool, is_bforest::Bool, values::Vararg{FT,19}) where {FT<:AbstractFloat} =
  ParamVeg{FT}(has_understory, is_bforest, values...)


include("GlobalData.jl")
include("Param_Init.jl")

include("../BEPS_Param.jl")

include("deprecated/VegHelper.jl")
include("deprecated/ReadParamVeg.jl")
include("deprecated/Init_Soil_Parameters.jl")

include("ParamPhoto.jl")
