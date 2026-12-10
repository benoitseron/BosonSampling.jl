# Sampling primitives shared by the physical estimators: the occupation-sample
# draw `one_shot_sample`, a Haar-random unitary with an `rng` keyword, and the
# runner for independent experiments.
#
# Unitaries follow the BosonSampling.jl convention: `U[j, k]` is the amplitude
# from input mode `j` to output mode `k`. Samples are drawn with the package's
# partial-distinguishability sampler (`sample_multiple` on an
# `Input{UserDefinedGramMatrix}`), which is exact and never enumerates the
# output distribution. It draws from the global RNG; seed it with
# `Random.seed!` for reproducible results.

"""
    one_shot_sample(G, U, N; threaded=false) -> Vector{Vector{Int}}

Draw `N` independent outcomes of one boson-sampling experiment: `n = size(G, 1)`
photons whose internal states have Gram matrix `G` enter the first `n` modes of
the `m`-mode interferometer `U` (`m ≥ n`, rows are inputs). Each outcome is an
occupation vector of length `m`.

"One shot" means one experiment with `N` samples; both the correlator and the
Fourier estimators use it. `threaded = true` splits the draws across threads.
"""
function one_shot_sample(G::AbstractMatrix, U::AbstractMatrix, N::Integer;
                         threaded::Bool = false)
    n = size(G, 1)
    m = size(U, 1)
    @argcheck size(G, 2) == n "G must be square"
    @argcheck size(U, 2) == m "U must be square"
    @argcheck m ≥ n "the interferometer needs at least n = $n modes"
    @argcheck N > 0 "N must be positive"
    interf = UserDefinedInterferometer(Matrix{ComplexF64}(U))
    input  = Input{UserDefinedGramMatrix}(first_modes(n, m), Matrix{ComplexF64}(G))
    return sample_multiple(input, interf, Int(N); threaded = threaded)
end

"""
    random_haar_unitary(m; rng=Random.default_rng()) -> Matrix{ComplexF64}

Draw an `m × m` Haar-random unitary (QR of a complex Gaussian matrix with the
phases of `R` removed). Like `rand_haar`, but with an `rng` keyword.
"""
function random_haar_unitary(m::Integer; rng = Random.default_rng())
    Z = randn(rng, ComplexF64, m, m) / sqrt(2)
    Q, R = qr(Z)
    return Matrix(Q) * Diagonal(sign.(diag(R)))
end

# _run_experiments(threaded, thunks)
#
# Run zero-argument closures, each one independent experiment, and return
# their results in order. Each experiment runs in its own task, whose
# task-local RNG is seeded with a number drawn from the caller's RNG. A
# top-level `Random.seed!` therefore reproduces the run, the threaded and
# serial runs give identical results, and the caller's RNG advances by one
# draw per experiment. (Julia's own seeding of spawned tasks depends on the
# tasks spawned earlier, so it is not reproducible here.) With
# `threaded = true` the tasks run on all threads. Use it for parallelism across
# experiments; for one large batch pass `threaded = true` to `one_shot_sample`.
function _run_experiments(threaded::Bool, thunks::AbstractVector)
    seeds = rand(UInt64, length(thunks))
    seeded = [() -> (Random.seed!(s); f()) for (f, s) in zip(thunks, seeds)]
    threaded && return fetch.([Threads.@spawn g() for g in seeded])
    return [fetch(@async g()) for g in seeded]
end
