@testset "sensible_heat_jl" begin
  T_leaf = Leaf(20.0)
  T_ground = 15.0
  T_air = 22.0
  rh_air = 80.0
  Gheat = Leaf(0.01)
  Gheat_g = 0.008
  lai = Leaf(2.0)

  H_o, H_u, H_g = sensible_heat_jl(
    T_leaf, T_ground, T_air, rh_air, Gheat, Gheat_g, lai)
  (; ρₐ, cp) = meteo_pack_jl(T_air, rh_air)

  @test H_o ≈ (20.0 - T_air) * ρₐ * cp * 0.01 * 4
  @test H_u ≈ H_o
  @test H_g ≈ (T_ground - T_air) * ρₐ * cp * Gheat_g
end
