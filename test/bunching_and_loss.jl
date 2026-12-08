# Bunching probabilities against direct summation (issue #96), and the lossy
# interferometers (issues #94, #97).

@testset "full_bunching_probability" begin
    Random.seed!(5)
    n, m = 3, 5
    interf = RandHaar(m)
    v = [normalize(randn(ComplexF64, 3)) for _ in 1:n]
    S = [dot(v[a], v[b]) for a in 1:n, b in 1:n]          # complex Gram matrix
    inputs = [Input{Bosonic}(first_modes(n, m)),
              Input{Distinguishable}(first_modes(n, m)),
              Input{OneParameterInterpolation}(first_modes(n, m), 0.6),
              Input{UserDefinedGramMatrix}(first_modes(n, m), S),
              Input{Bosonic}(ModeOccupation([0, 1, 0, 1, 1]))]
    for i in inputs, subset in (ModeOccupation([1, 1, 0, 0, 0]), ModeOccupation([0, 1, 1, 0, 1]))
        @test full_bunching_probability(interf, i, subset) ≈ bunching_probability_brute_force(interf, i, subset) atol = 1e-12
    end
    sub = Subset([1, 1, 0, 0, 0])
    i = Input{Bosonic}(first_modes(n, m))
    @test full_bunching_probability(interf, i, sub) ≈ bunching_probability_brute_force(interf, i, sub) atol = 1e-12
    # all modes: probability 1
    @test full_bunching_probability(interf, i, ModeOccupation(ones(Int, m))) ≈ 1 atol = 1e-12
end

@testset "lossy interferometers" begin
    Random.seed!(2)
    m = 3
    V = rand_haar(m); W = rand_haar(m); η = [0.9, 0.7, 0.5]
    g = GeneralLossInterferometer(η, V, W)
    @test g.U * g.U' ≈ I atol = 1e-12
    @test g.U_physical ≈ V * Diagonal(η) * W atol = 1e-12
    @test GeneralLossInterferometer(ones(m), V, W).U_physical ≈ V * W atol = 1e-12
    @test_throws ArgumentError GeneralLossInterferometer([1.2, 1.0, 1.0], V, W)
    # the general model with V = I reduces to the uniform one
    u = UniformLossInterferometer(0.8, V)
    @test GeneralLossInterferometer(fill(0.8, m), Matrix{ComplexF64}(I, m, m), V).U ≈ u.U atol = 1e-12
    # η is an amplitude: a photon survives with probability η^2
    @test sum(abs2, u.U[1, 1:m]) ≈ 0.8^2 atol = 1e-12
    @test virtual_interferometer_uniform_loss(RandHaar(m), 0.5)[1:m, 1:m] |> opnorm ≈ 0.5 atol = 1e-12
end
