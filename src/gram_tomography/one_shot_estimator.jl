# Correlator ("one-shot") estimator of Bargmann invariants: box "Measuring all
# Bargmann invariants of order k ≤ 3" in Sec. III of the manuscript. One
# experiment through a single interferometer `U` with `N` samples gives, by
# linear inversion of the photon-number correlators, every pairwise
# b_kl = |G_kl|² and every triangle invariant B_rst = Tr(ρ_r ρ_s ρ_t). Higher
# orders need the Fourier estimator.
#
# - Order 2 (`one_shot_bargmann_order_2`): eq. (A9) gives the connected
#   correlators c_ij = ⟨n_i n_j⟩ − ⟨n_i⟩⟨n_j⟩ (i ≠ j) as
#   c = c_dist + A(U) b, with A(U) from eq. (C4) and the distinguishable
#   baseline c_dist_ij = −Σ_k |U_ik|²|U_jk|². Solve for b by least squares
#   (Appendix C, eqs. (C1)–(C3), after subtracting c_dist).
# - Order 3 (`one_shot_bargmann_order_3`): eq. (A10) for ⟨n_a n_b n_c⟩, on the
#   same samples. Since ⟨n_a n_b n_c⟩ is real and Tr(ρ_s ρ_t ρ_r) is the
#   conjugate of Tr(ρ_s ρ_r ρ_t), the triangle part is a real linear system in
#   (Re B_rst, Im B_rst).
#
# Unitary convention: the functions take `U` with rows as inputs, as everywhere
# in BosonSampling.jl. The manuscript's formulas index the transpose (rows are
# outputs), so each function works with `P = transpose(U)`: `P[i, k]` is the
# amplitude from input `k` to output `i`, and the formulas below read exactly
# as in the manuscript with `U` replaced by `P`.

"""
    build_A_matrix_order_2(U, n) -> (A, out_pairs, in_pairs)

The `(m² − m) × (n² − n)` matrix `A(U)` of eq. (C4),
`A[(i,j), (k,l)] = P[i,k] P[j,l] conj(P[i,l]) conj(P[j,k])` with
`P = transpose(U)`. Rows are ordered pairs `(i, j)` of distinct output modes,
columns ordered pairs `(k, l)` of distinct input photons.
"""
function build_A_matrix_order_2(U::AbstractMatrix, n::Integer)
    P = transpose(U)
    m = size(P, 1)
    out_pairs = [(i, j) for i in 1:m for j in 1:m if i != j]
    in_pairs  = [(k, l) for k in 1:n for l in 1:n if k != l]
    A = zeros(eltype(P), length(out_pairs), length(in_pairs))
    @inbounds for (a, (i, j)) in enumerate(out_pairs), (b, (k, l)) in enumerate(in_pairs)
        A[a, b] = P[i, k] * P[j, l] * conj(P[i, l]) * conj(P[j, k])
    end
    return A, out_pairs, in_pairs
end

"""
    empirical_mode_correlators(samples, m, out_pairs) -> Vector{Float64}

Empirical connected correlators `c_ij = mean(n_i n_j) − mean(n_i) mean(n_j)` of
the occupation vectors `samples`, for the output pairs `out_pairs`. One pass
over the samples, touching only occupied modes.
"""
function empirical_mode_correlators(samples::AbstractVector, m::Integer,
                                    out_pairs::AbstractVector)
    N = length(samples)
    @argcheck N > 0 "no samples"
    mean_n = zeros(Float64, m)
    moment = zeros(Float64, m, m)          # sums of n_i n_j
    occ = Vector{Int}(undef, m)            # occupied modes of one sample
    @inbounds for s in samples
        k = 0
        for i in 1:m
            si = s[i]
            if si != 0
                k += 1; occ[k] = i
                mean_n[i] += si
            end
        end
        for x in 1:k, y in 1:k
            i = occ[x]; j = occ[y]
            moment[i, j] += s[i] * s[j]
        end
    end
    mean_n ./= N
    c = Vector{Float64}(undef, length(out_pairs))
    @inbounds for (a, (i, j)) in enumerate(out_pairs)
        c[a] = moment[i, j] / N - mean_n[i] * mean_n[j]
    end
    return c
end

"""
    distinguishable_correlator_baseline(U, n, out_pairs) -> Vector{Float64}

The distinguishable-photon part of the correlators,
`c_dist_ij = −Σ_{k=1}^n |P[i,k]|² |P[j,k]|²` with `P = transpose(U)`, for the
output pairs `out_pairs`. Subtract it from the empirical correlators before
inverting `A(U)`.
"""
function distinguishable_correlator_baseline(U::AbstractMatrix, n::Integer,
                                             out_pairs::AbstractVector)
    P = transpose(U)
    c_dist = Vector{Float64}(undef, length(out_pairs))
    @inbounds for (a, (i, j)) in enumerate(out_pairs)
        c_dist[a] = -sum(abs2(P[i, k]) * abs2(P[j, k]) for k in 1:n)
    end
    return c_dist
end

"""
    one_shot_bargmann_order_2(U, samples, n) -> (b̂, A, c, c_dist)

Estimate every order-2 invariant from one experiment: `samples` are occupation
vectors from `n` photons in the first `n` modes of `U` (rows are inputs). Solves
`A(U) b = c − c_dist` by least squares and returns the `n × n` Hermitian matrix
`b̂` with `b̂[k, l] ≈ |G[k, l]|²` and unit diagonal, plus `A`, `c` and `c_dist`
for diagnostics.
"""
function one_shot_bargmann_order_2(U::AbstractMatrix, samples::AbstractVector,
                                   n::Integer)
    m = size(U, 1)
    A, out_pairs, in_pairs = build_A_matrix_order_2(U, n)
    c = empirical_mode_correlators(samples, m, out_pairs)
    c_dist = distinguishable_correlator_baseline(U, n, out_pairs)
    b_vec = A \ (c - c_dist)

    b_mat = Matrix{eltype(b_vec)}(I, n, n)
    @inbounds for (idx, (k, l)) in enumerate(in_pairs)
        b_mat[k, l] = b_vec[idx]
    end
    # The exact b is real and symmetric; symmetrise away the sampling noise.
    b_mat = (b_mat + b_mat') / 2
    return b_mat, A, c, c_dist
end

# --- Order 3: triangle invariants from ⟨n_a n_b n_c⟩, eq. (A10) -------------

# Sort three distinct integers.
function _sorted_triple(i::Integer, j::Integer, k::Integer)
    a, b = minmax(i, j)
    a, c = minmax(a, k)
    b, c = minmax(b, c)
    return (a, b, c)
end

# True when the ordered triple (i, j, k) is a cyclic rotation of its sorted
# form, that is an even permutation of it (zero or two inversions).
_is_cyclic_to_sorted(i::Integer, j::Integer, k::Integer) =
    iseven((i > j) + (j > k) + (i > k))

"""
    predicted_3mode_moment(U, G, a, b, c) -> ComplexF64

`⟨n_a n_b n_c⟩` for distinct output modes from eq. (A10), with
`P = transpose(U)`. The imaginary part is zero up to rounding. Used to check the
order-3 solver.
"""
function predicted_3mode_moment(U::AbstractMatrix, G::AbstractMatrix,
                                a::Integer, b::Integer, c::Integer)
    P = transpose(U)
    n = size(G, 1)
    total = zero(promote_type(eltype(P), eltype(G)))
    @inbounds for r in 1:n, s in 1:n, t in 1:n
        (r == s || s == t || r == t) && continue
        Pra = P[a, r];  Psa = P[a, s];  Pta = P[a, t]
        Prb = P[b, r];  Psb = P[b, s];  Ptb = P[b, t]
        Prc = P[c, r];  Psc = P[c, s];  Ptc = P[c, t]
        total += abs2(Pra) * abs2(Psb) * abs2(Ptc)
        total += abs2(Pra) * Psb * conj(Ptb) * Ptc * conj(Psc) * G[s, t] * G[t, s]
        total += Pra * conj(Psa) * Psb * conj(Prb) * abs2(Ptc) * G[r, s] * G[s, r]
        total += Pra * conj(Pta) * abs2(Psb) * Ptc * conj(Prc) * G[r, t] * G[t, r]
        total += Pra * conj(Psa) * Psb * conj(Ptb) * Ptc * conj(Prc) *
                 G[s, r] * G[r, t] * G[t, s]
        total += Pra * conj(Pta) * Psb * conj(Prb) * Ptc * conj(Psc) *
                 G[s, t] * G[t, r] * G[r, s]
    end
    return total
end

"""
    build_A_matrix_order_3(U, n) -> (A3, abc_triples, rst_triples)

Real Jacobian of `⟨n_a n_b n_c⟩` (eq. (A10)) with respect to
`(Re B_rst, Im B_rst)`, one canonical `B_rst` per input triple `r < s < t`.
`A3` is `C(m,3) × 2C(n,3)`; the triples are in lexicographic order. Summing the
six orderings of `(r, s, t)` in eq. (A10) gives `α B + conj(α B) = 2 Re(α B)`,
so the two entries per invariant are `(2 Re α, −2 Im α)`.
"""
function build_A_matrix_order_3(U::AbstractMatrix, n::Integer)
    P = transpose(U)
    m = size(P, 1)
    abc_triples = [(a, b, c) for a in 1:m for b in (a + 1):m for c in (b + 1):m]
    rst_triples = [(r, s, t) for r in 1:n for s in (r + 1):n for t in (s + 1):n]
    A3 = zeros(Float64, length(abc_triples), 2 * length(rst_triples))

    @inbounds for (row, (a, b, c)) in enumerate(abc_triples)
        for (idx, (r, s, t)) in enumerate(rst_triples)
            α = zero(eltype(P))
            # Of the six orderings, those whose trace is B_rst (a cyclic
            # rotation of the sorted triple) add to α. The others carry
            # conj(B_rst); they are the complex conjugates of the kept terms
            # and are restored by the (2 Re α, −2 Im α) packing below.
            for (rp, sp, tp) in ((r, s, t), (r, t, s), (s, r, t), (s, t, r), (t, r, s), (t, s, r))
                # Fifth term of eq. (A10): trace Tr(ρ_sp ρ_rp ρ_tp).
                coef5 = P[a, rp] * conj(P[a, sp]) * P[b, sp] * conj(P[b, tp]) *
                        P[c, tp] * conj(P[c, rp])
                _is_cyclic_to_sorted(sp, rp, tp) && (α += coef5)
                # Sixth term: trace Tr(ρ_sp ρ_tp ρ_rp).
                coef6 = P[a, rp] * conj(P[a, tp]) * P[b, sp] * conj(P[b, rp]) *
                        P[c, tp] * conj(P[c, sp])
                _is_cyclic_to_sorted(sp, tp, rp) && (α += coef6)
            end
            A3[row, 2idx - 1] = 2 * real(α)      # coefficient of Re B
            A3[row, 2idx]     = -2 * imag(α)     # coefficient of Im B
        end
    end
    return A3, abc_triples, rst_triples
end

"""
    three_mode_correlator_subtraction(U, b2, abc_triples, n) -> Vector{Float64}

The part of eq. (A10) that does not involve triangle invariants: the
distinguishable baseline and the order-2 terms, evaluated with the order-2
estimates `b2[r, s] ≈ |G[r, s]|²`, for each output triple. The triangle part of
`⟨n_a n_b n_c⟩` is the empirical value minus this.
"""
function three_mode_correlator_subtraction(U::AbstractMatrix, b2::AbstractMatrix,
                                           abc_triples::AbstractVector, n::Integer)
    P = transpose(U)
    y = zeros(Float64, length(abc_triples))
    @inbounds for (row, (a, b, c)) in enumerate(abc_triples)
        acc = 0.0
        for r in 1:n, s in 1:n, t in 1:n
            (r == s || s == t || r == t) && continue
            Pra = P[a, r];  Psa = P[a, s];  Pta = P[a, t]
            Prb = P[b, r];  Psb = P[b, s];  Ptb = P[b, t]
            Prc = P[c, r];  Psc = P[c, s];  Ptc = P[c, t]
            base = abs2(Pra) * abs2(Psb) * abs2(Ptc)
            term_st = real(abs2(Pra) * Psb * conj(Ptb) * Ptc * conj(Psc)) * real(b2[s, t])
            term_rs = real(Pra * conj(Psa) * Psb * conj(Prb) * abs2(Ptc)) * real(b2[r, s])
            term_rt = real(Pra * conj(Pta) * abs2(Psb) * Ptc * conj(Prc)) * real(b2[r, t])
            acc += base + term_st + term_rs + term_rt
        end
        y[row] = acc
    end
    return y
end

"""
    empirical_3mode_correlators(samples, abc_triples) -> Vector{Float64}

Empirical `mean(n_a n_b n_c)` for each sorted output triple in `abc_triples`
(lexicographic, as returned by `build_A_matrix_order_3`). One pass over the
samples, visiting only triples of occupied modes.
"""
function empirical_3mode_correlators(samples::AbstractVector,
                                     abc_triples::AbstractVector)
    N = length(samples)
    y = zeros(Float64, length(abc_triples))
    isempty(abc_triples) && return y
    m = abc_triples[end][3]
    idx3 = zeros(Int, m, m, m)             # (a, b, c) → row; 0 if not requested
    @inbounds for (r, (a, b, c)) in enumerate(abc_triples)
        idx3[a, b, c] = r
    end
    occ = Vector{Int}(undef, m)            # occupied modes, ascending
    @inbounds for s in samples
        k = 0
        for i in 1:m
            s[i] != 0 && (k += 1; occ[k] = i)
        end
        for x in 1:k, yy in (x + 1):k, z in (yy + 1):k
            a = occ[x]; b = occ[yy]; c = occ[z]
            r = idx3[a, b, c]
            r != 0 && (y[r] += s[a] * s[b] * s[c])
        end
    end
    y ./= N
    return y
end

"""
    one_shot_bargmann_order_3(U, samples, n, b2) -> (B3, A3, residual)

Estimate every triangle invariant `B_rst = Tr(ρ_r ρ_s ρ_t)`, `r < s < t`, from
the same `samples` as `one_shot_bargmann_order_2`, given its estimates
`b2[r, s] ≈ |G[r, s]|²` (pass the raw, unclamped values: they are unbiased).
Returns a `Dict` keyed by sorted triple, the Jacobian `A3` and the residual norm
of the least-squares fit.
"""
function one_shot_bargmann_order_3(U::AbstractMatrix, samples::AbstractVector,
                                   n::Integer, b2::AbstractMatrix)
    A3, abc_triples, rst_triples = build_A_matrix_order_3(U, n)
    rhs = empirical_3mode_correlators(samples, abc_triples) -
          three_mode_correlator_subtraction(U, b2, abc_triples, n)
    x = A3 \ rhs
    residual = norm(A3 * x - rhs)
    B3 = Dict{NTuple{3, Int}, ComplexF64}()
    for (i, triple) in enumerate(rst_triples)
        B3[triple] = x[2i - 1] + im * x[2i]
    end
    return B3, A3, residual
end

"""
    bargmann_invariant_for_triple(B3, i, mid, j) -> ComplexF64

`Tr(ρ_i ρ_mid ρ_j)` from the dictionary `B3` of `one_shot_bargmann_order_3`,
keyed by sorted triples: `B3[sorted]` if `(i, mid, j)` is a cyclic rotation of
the sorted triple, its conjugate otherwise.
"""
function bargmann_invariant_for_triple(B3::AbstractDict, i::Integer, mid::Integer,
                                       j::Integer)
    key = _sorted_triple(i, mid, j)
    haskey(B3, key) || throw(ArgumentError("triple $key missing from B3"))
    return _is_cyclic_to_sorted(i, mid, j) ? B3[key] : conj(B3[key])
end
