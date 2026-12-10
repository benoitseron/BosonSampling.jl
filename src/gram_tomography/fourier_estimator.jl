# Fourier estimator of Bargmann invariants (box "Measuring the Bargmann
# invariant B_π" in Sec. III of the manuscript, eqs. (7)–(10)), after
# L. Novo, M. Robbio, E. F. Galvão and N. J. Cerf, "Native linear-optical
# protocol for efficient multivariate trace estimation", arXiv:2601.14204.
#
# To measure B_π = Tr(ρ_{u₁} ⋯ ρ_{u_M}) for a cycle of M photons:
#
# 1. send one photon per mode, photon l in state ψ_{u_l} (Gram submatrix
#    G[π, π]);
# 2. evolve through the inverse Fourier interferometer F̂† and count photons;
# 3. map each outcome S to exp((2πi/M) f(S)) with f(S) = Σ_l (l−1) S_l.
#
# The mean of step 3 is an unbiased estimator of the complex B_π, at any order
# M. For M = 2 it is the Hong–Ou–Mandel estimator
# B̂ = P(2,0) + P(0,2) − P(1,1) of |⟨ψ₁|ψ₂⟩|².
#
# Sign convention: `fourier_interferometer(M)` is F̂†,
# U[a, b] = exp(−2πi (a−1)(b−1)/M)/√M, and the exponent in step 3 is
# +2πi/M. With this pair the estimator converges to `bargmann_invariant`
# (no conjugate). F̂ with the same exponent gives conj(B_π) for M ≥ 3; the
# tests lock the sign for M = 2…5. The Fourier matrix is symmetric, so it is
# the same in the package convention (rows are inputs) and the manuscript's.

"""
    fourier_interferometer(M) -> Matrix{ComplexF64}

The inverse Fourier interferometer `F̂†` of the Fourier estimator,
`U[a, b] = exp(−2πi (a−1)(b−1)/M) / √M`. It is symmetric, so rows-as-inputs and
rows-as-outputs give the same matrix. `fourier_interferometer(2)` is the 50:50
beam splitter `HOM_U`.
"""
function fourier_interferometer(M::Integer)
    @argcheck M ≥ 2 "need at least a 2-cycle"
    return ComplexF64[exp(-2π * im * (a - 1) * (b - 1) / M) / sqrt(M)
                      for a in 1:M, b in 1:M]
end

"""
    fourier_phase_factor(S, M) -> ComplexF64

The classical post-processing of one outcome `S` (occupations of the `M`
modes): `exp((2πi/M) f(S))` with `f(S) = Σ_l (l−1) S[l]`. Its mean over outcomes
is `B_π`.
"""
function fourier_phase_factor(S::AbstractVector{<:Integer}, M::Integer)
    f = sum((l - 1) * S[l] for l in 1:M)
    return exp(2π * im * f / M)
end

"""
    fourier_bargmann_population(G_cycle) -> ComplexF64

Exact (infinite-sample) value of the Fourier estimator for the cycle with Gram
submatrix `G_cycle = G[π, π]`, from the full output distribution through
`fourier_interferometer(M)`. Equals `bargmann_invariant(G_cycle, 1:M)` to machine
precision; used to check the sign convention.
"""
function fourier_bargmann_population(G_cycle::AbstractMatrix)
    M = size(G_cycle, 1)
    @argcheck size(G_cycle, 2) == M "G_cycle must be square"
    interf = UserDefinedInterferometer(fourier_interferometer(M))
    input  = Input{UserDefinedGramMatrix}(first_modes(M, M), Matrix{ComplexF64}(G_cycle))
    dist   = full_distribution(input, interf)
    acc, total = zero(ComplexF64), 0.0
    for (o, p) in zip(dist.counts, dist.proba)
        pr = real(p)
        acc += pr * fourier_phase_factor(o.state, M)
        total += pr
    end
    return acc / total          # renormalise against rounding drift
end

"""
    fourier_bargmann_estimate(G_cycle, N; threaded=false) -> ComplexF64

Finite-sample Fourier estimate of `B_π` for the cycle with Gram submatrix
`G_cycle = G[π, π]`: draw `N` outcomes through `fourier_interferometer(M)` and
average `fourier_phase_factor`. Unbiased, with `Var(B̂) = (1 − |B_π|²)/N` (each
term has modulus 1). Draws from the global RNG.
"""
function fourier_bargmann_estimate(G_cycle::AbstractMatrix, N::Integer;
                                   threaded::Bool = false)
    M = size(G_cycle, 1)
    @argcheck size(G_cycle, 2) == M "G_cycle must be square"
    samples = one_shot_sample(G_cycle, fourier_interferometer(M), N; threaded = threaded)
    return sum(fourier_phase_factor(S, M) for S in samples) / N
end

# --- Hong–Ou–Mandel: the M = 2 case ------------------------------------------
#
# At M = 2 the interferometer is the 50:50 beam splitter and B_π = |G_ij|² is
# real, so a coincidence count suffices. Kept as the simplest magnitude
# estimator and as a baseline for the general Fourier estimator.

"""
    HOM_U

The 50:50 beam splitter `[1 1; 1 −1] / √2`. Symmetric, so the same in both
unitary conventions; equal to `fourier_interferometer(2)`.
"""
const HOM_U = ComplexF64[1.0  1.0;
                         1.0 -1.0] ./ sqrt(2)

"""
    hom_probabilities(s) -> (p20, p11, p02)

Output probabilities of two photons with overlap `⟨ψ₁|ψ₂⟩ = s` on a 50:50 beam
splitter: `P(2,0) = P(0,2) = (1 + |s|²)/4` and `P(1,1) = (1 − |s|²)/2`.
"""
function hom_probabilities(s::Number)
    v = abs2(s)
    return ((1 + v) / 4, (1 - v) / 2, (1 + v) / 4)
end

"""
    hom_sample_coincidences(s, N) -> Int

Draw `N` outcomes of the Hong–Ou–Mandel experiment for two photons with overlap
`s` and return the number of coincidences (outcome `[1, 1]`).
"""
function hom_sample_coincidences(s::Number, N::Integer)
    S = ComplexF64[1.0      s;
                   conj(s)  1.0]
    samples = one_shot_sample(S, HOM_U, N)
    return count(==([1, 1]), samples)
end

"""
    estimate_B_ij(s, N) -> Float64

Unbiased Hong–Ou–Mandel estimate of `|s|²`, the order-2 Bargmann invariant:
`B̂ = 1 − 2 N_coinc / N`, with `Var(B̂) = (1 − |s|⁴)/N`.
"""
function estimate_B_ij(s::Number, N::Integer)
    return 1 - 2 * hom_sample_coincidences(s, N) / N
end

"""
    hom_tomography_magnitudes(G, N; threaded=false) -> Matrix{Float64}

Run one Hong–Ou–Mandel experiment with `N` samples for every pair of states of
the Gram matrix `G` and return the symmetric matrix of estimates of `|G[i, j]|²`
(unit diagonal). `threaded = true` runs the pairs concurrently, with the same
result as a serial run.
"""
function hom_tomography_magnitudes(G::AbstractMatrix, N::Integer;
                                   threaded::Bool = false)
    n = size(G, 1)
    @argcheck size(G, 2) == n "G must be square"
    pairs = [(i, j) for i in 1:n for j in (i + 1):n]
    vals = _run_experiments(threaded,
                            [() -> estimate_B_ij(G[i, j], N) for (i, j) in pairs])
    B̂ = Matrix{Float64}(I, n, n)
    for (p, (i, j)) in enumerate(pairs)
        B̂[i, j] = vals[p]
        B̂[j, i] = vals[p]
    end
    return B̂
end
