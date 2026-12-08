# Gaussian boson sampling with threshold detectors: the sampler's output against the
# exact click distribution (gbs_click_probability, checked in gaussian_probabilities.jl),
# post-selected on the number of clicks.

using LinearAlgebra, Random

@testset "gaussian_sampler (threshold detectors)" begin

    function exact_click_conditional(V, R, k, m)
        patterns = [collect(c) for c in Iterators.product(fill(0:1, m)...) if k === nothing || sum(c) == k]
        p = [gbs_click_probability(V, R, c) for c in patterns]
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

    m = 4
    Random.seed!(1)
    U = rand_haar(m)
    r = [0.7, 0.6, 0.5, 0.4]
    V0 = Matrix(Diagonal(vcat(exp.(-2r), exp.(2r))))
    R0 = vcat([0.5, -0.3, 0.2, 0.0], [0.1, 0.4, -0.2, 0.3])

    # With 3000 samples the distance to the exact distribution is about 0.02-0.03
    # (sampling noise).
    @testset "$name, $k clicks" for (name, V, R) in (
            ("squeezed vacuum", apply_interferometer(V0, zeros(2m), U)...),
            ("displaced, lossy (mixed)", apply_interferometer(V0, R0, sqrt(0.7) * U)...)),
            k in (2, 3, nothing)
        Random.seed!(2)
        samples = gaussian_sampler_threshold(V, R; mean_click = k, nsamples = 3000, burn_in = 100, thinning = 2)
        @test length(samples) == 3000
        @test all(s -> length(s) == m && all(in((0, 1)), s) && (k === nothing || sum(s) == k), samples)
        @test total_variation(samples, exact_click_conditional(V, R, k, m)) < 0.06
    end

    @testset "GaussianEvent with an interferometer" begin
        input = GaussianInput{SingleModeSqueezedVacuum}(ModeOccupation([1, 1, 1, 0]), r)
        for interf in (UserDefinedInterferometer(U), UniformLossInterferometer(0.8, U))
            ev = GaussianEvent(input, ThresholdDetection(), interf)
            Random.seed!(3)
            samples = gaussian_sampler(ev; mean_val = 2, nsamples = 2000, burn_in = 100, thinning = 2)
            V, R = apply_interferometer(xxpp_state(input)..., BosonSampling.transfer_matrix(interf, m))
            @test total_variation(samples, exact_click_conditional(V, R, 2, m)) < 0.06
        end
    end

    @testset "arguments" begin
        input = GaussianInput{SingleModeSqueezedVacuum}(ModeOccupation([1, 1, 1, 0]), r)
        V, R = xxpp_state(input)
        @test_throws ArgumentError gaussian_sampler_threshold(V, R; mean_click = m + 1)
        @test_throws ErrorException gaussian_sampler_threshold(V, R; mean_click = m, max_tries = 10)
        Random.seed!(4)
        samples = gaussian_sampler_threshold(input = input, nsamples = 5, burn_in = 0)  # 3 clicks
        @test all(s -> sum(s) == 3, samples)
        samples = @test_deprecated gaussian_sampler_treshold(input = input, nsamples = 5, burn_in = 0)
        @test length(samples) == 5
        samples = @test_deprecated gaussian_sampler_threshold(V, R; mean_click = 2, nsamples = 5, burn_in = 0, thinning_rate = 3)
        @test length(samples) == 5
    end
end
