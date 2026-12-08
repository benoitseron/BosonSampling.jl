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
    end

end

@testset "scattershot_sampling" begin
    # Unseen (input, output) pairs must count as zero rather than throw a KeyError
    Random.seed!(1234)
    @test scattershot_sampling(2, 4; N = 50) isa Plots.Plot
end
