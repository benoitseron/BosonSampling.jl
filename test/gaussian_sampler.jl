# Gaussian boson sampling with photon-number-resolving detectors: the sampler's output
# against the exact output distribution (gbs_probability, itself checked against a Fock-
# space simulation in gaussian_probabilities.jl), post-selected on the total photon number.

using LinearAlgebra, Random

@testset "gaussian_sampler (photon-number resolving)" begin

    # exact distribution of the patterns with N photons in m modes
    function exact_conditional(V, R, N, m)
        patterns = [collect(c) for c in Iterators.product(fill(0:N, m)...) if sum(c) == N]
        p = [gbs_probability(V, R, n) for n in patterns]
        return Dict(zip(patterns, p ./ sum(p)))
    end
    function total_variation(samples, exact)
        freq = Dict{Vector{Int},Float64}()
        for s in samples
            freq[s] = get(freq, s, 0.0) + 1 / length(samples)
        end
        outside = sum((f for (s, f) in freq if !haskey(exact, s)); init = 0.0)
        return (sum(abs(get(freq, s, 0.0) - p) for (s, p) in exact) + outside) / 2
    end

    m = 3
    Random.seed!(1)
    U = rand_haar(m)
    r = [0.6, 0.5, 0.4]
    V0 = Matrix(Diagonal(vcat(exp.(-2r), exp.(2r))))
    R0 = vcat([0.5, -0.3, 0.2], [0.1, 0.4, -0.2])

    # With 3000 samples the distance to the exact distribution is about 0.02 (sampling
    # noise); the bugs fixed in #66 gave 0.15 to 0.2.
    @testset "$name" for (name, V, R, N) in (
            ("squeezed vacuum", apply_interferometer(V0, zeros(2m), U)..., 2),
            ("displaced, lossy (mixed)", apply_interferometer(V0, R0, sqrt(0.75) * U)..., 3))
        Random.seed!(2)
        samples = gaussian_sampler_PNRD(V, R; mean_n = N, nsamples = 3000, burn_in = 100, thinning = 2)
        @test length(samples) == 3000
        @test all(s -> sum(s) == N && length(s) == m, samples)
        @test total_variation(samples, exact_conditional(V, R, N, m)) < 0.05
    end

    @testset "GaussianEvent with an interferometer" begin
        input = GaussianInput{SingleModeSqueezedVacuum}(ModeOccupation([1, 1, 1]), r)
        for interf in (UserDefinedInterferometer(U), UniformLossInterferometer(0.8, U))
            ev = GaussianEvent(input, FockSample(), interf)
            Random.seed!(3)
            samples = gaussian_sampler(ev; mean_val = 2, nsamples = 2000, burn_in = 100, thinning = 2)
            V, R = apply_interferometer(xxpp_state(input)..., BosonSampling.transfer_matrix(interf, m))
            @test total_variation(samples, exact_conditional(V, R, 2, m)) < 0.05
        end
    end

    @testset "arguments" begin
        input = GaussianInput{SingleModeSqueezedVacuum}(ModeOccupation([1, 1, 1]), r)
        V, R = xxpp_state(input)
        # squeezed vacuum without displacement or loss: only even photon numbers
        @test_throws ArgumentError gaussian_sampler_PNRD(input = input)          # mean_n = 3
        @test_throws ArgumentError gaussian_sampler_PNRD(V, R; mean_n = 1)
        @test_throws ErrorException gaussian_sampler_PNRD(V, R; mean_n = 40, max_tries = 100)
        @test_throws ArgumentError gaussian_sampler(GaussianEvent(input, ThresholdDetection(), RandHaar(m)))
        @test_throws ArgumentError BosonSampling.transfer_matrix(RandHaar(m + 1), m)
        Random.seed!(4)
        samples = @test_deprecated gaussian_sampler_PNRD(V, R; mean_n = 2, nsamples = 5, burn_in = 0, thinning_rate = 3)
        @test length(samples) == 5
    end
end
