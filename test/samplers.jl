# Exact samplers against exact output distributions, on a random (non-symmetric)
# interferometer and with inputs that are neither in the first modes nor one photon per
# mode. Symmetric interferometers such as the Fourier matrix cannot distinguish U from
# its transpose, so they cannot test the orientation convention (rows of U are inputs).

all_outputs(m, n) = [collect(e) for e in Combinatorics.multiexponents(m, n)]

tvd(p, q) = sum(abs.(p .- q)) / 2

function empirical(sampler, outs, N)
    counts = Dict{Vector{Int}, Int}()
    for _ in 1:N
        s = sampler()
        counts[s] = get(counts, s, 0) + 1
    end
    return [get(counts, o, 0) / N for o in outs]
end

@testset "exact samplers" begin

    Random.seed!(2026)
    m, N = 4, 20_000                           # sampling noise in the TVD ≈ 0.01

    for r in ([1, 1, 1, 0], [0, 2, 1, 0])
        n = sum(r)
        interf = RandHaar(m)
        outs = all_outputs(m, n)

        bosonic = [process_probability(interf.U, r, o) for o in outs]
        transposed = [process_probability(Matrix(transpose(interf.U)), r, o) for o in outs]
        classical = [distinguishable_probability(interf.U, r, o) for o in outs]
        @test sum(bosonic) ≈ 1
        @test sum(classical) ≈ 1
        @test tvd(bosonic, transposed) > 0.1     # this interferometer can tell them apart

        input = Input{Bosonic}(ModeOccupation(r))
        p = empirical(() -> clifford_sampler_unoptimised(input, interf), outs, N)
        @test tvd(p, bosonic) < 0.035
        @test tvd(p, transposed) > 0.07
        p = empirical(() -> cliffords_sampler(input = input, interf = interf), outs, N)
        @test tvd(p, bosonic) < 0.035

        input = Input{Distinguishable}(ModeOccupation(r))
        p = empirical(() -> classical_sampler(input = input, interf = interf), outs, N)
        @test tvd(p, classical) < 0.035

        # noisy_sampler without loss, in its two limits; it returns a list of modes
        for (x, exact) in ((1.0, bosonic), (0.0, classical))
            input = Input{OneParameterInterpolation}(ModeOccupation(r), x)
            p = empirical(() -> mode_occupancy_to_occupancy_vector(
                                    Vector{Int}(noisy_sampler(input = input, loss = 1.0, interf = interf)), m),
                          outs, N)
            @test tvd(p, exact) < 0.035
        end
    end

    # With loss, sample!(ev, η) keeps each photon with probability η
    Random.seed!(2027)
    n, η, N = 3, 0.6, 5_000
    interf = RandHaar(m)
    states = map(1:N) do _
        ev = Event(Input{OneParameterInterpolation}(first_modes(n, m), 0.7), FockSample(), interf)
        sample!(ev, η)
        ev.output_measurement.s.state
    end
    @test all(length(s) == m && all(≥(0), s) for s in states)
    counts = sum.(states)
    @test all(≤(n), counts)
    @test abs(mean(counts) - n * η) < 6 * sqrt(n * η * (1 - η) / N)

end

@testset "scattershot_sampling" begin
    # Unseen (input, output) pairs must count as zero rather than throw a KeyError
    Random.seed!(1234)
    @test scattershot_sampling(2, 4; N = 50) isa Plots.Plot
end

@testset "visualize_sampling" begin
    i = Input{Bosonic}(first_modes(3, 6))
    # a ModeOccupation, such as a sample, or a list of occupied modes; drawn in memory
    for output in (ModeOccupation([0, 2, 0, 0, 1, 0]), [2, 2, 5])
        d = visualize_sampling(i, output; filename = nothing)
        @test showable(MIME"image/png"(), d)
        @test length(sprint(show, MIME"image/png"(), d)) > 1000
    end
    mktempdir() do dir
        file = joinpath(dir, "sampling.png")
        visualize_sampling(i, [2, 2, 5]; filename = file)
        @test isfile(file)
    end
end
