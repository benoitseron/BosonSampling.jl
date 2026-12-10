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

@testset "lossy interferometers in events" begin
    Random.seed!(5)
    m = 4
    U = rand_haar(m)
    η = 0.8
    u = UniformLossInterferometer(η, U)
    V = rand_haar(m); W = rand_haar(m); ηs = [0.9, 0.5, 0.7, 1.0]
    g = GeneralLossInterferometer(ηs, V, W)
    @test is_lossy(u) && is_lossy(g) && is_lossy(UserDefinedLossyInterferometer(u.U))
    # a single photon in mode 1 reaches the physical output mode k with probability |U_physical[1, k]|^2
    function one_photon_probabilities(interf)
        map(1:m) do k
            s = zeros(Int, 2m); s[k] = 1
            ev = Event(Input{Bosonic}(first_modes(1, m)), FockDetection(ModeOccupation(s)), interf)
            compute_probability!(ev)
        end
    end
    @test one_photon_probabilities(u) ≈ η^2 .* abs2.(U[1, :]) atol = 1e-12
    @test one_photon_probabilities(g) ≈ abs2.((V * Diagonal(ηs) * W)[1, :]) atol = 1e-12
    # sampling keeps the lost photons in the environment modes m+1, ..., 2m
    ev = Event(Input{Bosonic}(first_modes(2, m)), FockSample(), u)
    sample!(ev)
    @test length(ev.output_measurement.s.state) == 2m
    @test sum(ev.output_measurement.s.state) == 2
end

@testset "get_sample_loop" begin
    Random.seed!(6)
    n = 4
    for p in (LoopSamplingParameters(n = n, T = Distinguishable),
              LoopSamplingParameters(n = n, η_loss_bs = nothing, η_loss_lines = 0.9 .* ones(n)),
              LoopSamplingParameters(n = n, η_loss_bs = 0.9 .* ones(n - 1), η_loss_lines = nothing))
        s = get_sample_loop(p)
        @test length(s.state) == p.interferometer.m > n    # time bins, then environment modes
        @test sum(s.state) == n
    end
    # without any loss the loop is a lossless circuit
    s = get_sample_loop(LoopSamplingParameters(n = n, η_loss_bs = nothing, η_loss_lines = nothing,
                                               η_loss_source = nothing))
    @test length(s.state) == n && sum(s.state) == n
end
