# Gaussian states: conventions, linear optics and exact output probabilities.
#
# Conventions, used by every function here and by the Gaussian samplers:
#
# * quadratures are ordered xxpp: (x_1, …, x_m, p_1, …, p_m);
# * ħ = 2: the vacuum has covariance matrix I, and a_j = (x_j + i p_j) / 2;
# * as everywhere in BosonSampling, rows of an interferometer matrix `U` are inputs:
#   `U[j, k]` is the amplitude from input mode j to output mode k, so the output
#   annihilation operators are b = transpose(U) a.
#
# Input types (`SingleModeSqueezedVacuum`, `CoherentState`, …) store their single-mode
# covariance matrix and displacement in xp order with ħ = 2; `GaussianInput` stacks them
# mode by mode (xpxp order). `xxpp_state` converts.

"""
    xxpp_order(m::Int)

Permutation taking xpxp-ordered quadratures `(x_1, p_1, …, x_m, p_m)` to xxpp order.
"""
xxpp_order(m::Int) = vcat(1:2:2m-1, 2:2:2m)

"""
    xxpp_state(input::GaussianInput)

Covariance matrix and displacement vector of `input` in xxpp order (ħ = 2).
"""
function xxpp_state(input::GaussianInput)
    o = xxpp_order(input.m)
    return Matrix{Float64}(input.covariance_matrix[o, o]), Vector{Float64}(input.displacement[o])
end

"""
    complex_displacement(R::AbstractVector)

Complex amplitudes ``α_j = (x_j + i p_j)/2`` of the xxpp displacement vector `R` (ħ = 2).
"""
function complex_displacement(R::AbstractVector)
    m = div(length(R), 2)
    return complex.(R[1:m], R[m+1:2m]) ./ 2
end

"""
    passive_symplectic(U::AbstractMatrix)

The xxpp symplectic (or, for a lossy `U`, contractive) matrix of the linear optical
transformation `U`, with this package's convention that rows of `U` are inputs.
"""
function passive_symplectic(U::AbstractMatrix)
    M = transpose(U)
    return [real(M) -imag(M); imag(M) real(M)]
end

"""
    apply_interferometer(V::AbstractMatrix, R::AbstractVector, U::AbstractMatrix)

Covariance matrix and displacement (xxpp, ħ = 2) of a Gaussian state after the
interferometer `U`. A sub-unitary `U` models loss: the missing norm is filled with vacuum
noise.
"""
function apply_interferometer(V::AbstractMatrix, R::AbstractVector, U::AbstractMatrix)
    m = LinearAlgebra.checksquare(U)
    @argcheck size(V) == (2m, 2m) && length(R) == 2m "V and R must describe $m modes"
    @argcheck opnorm(U) <= 1 + 1e-10 "U must be unitary, or sub-unitary for a lossy interferometer"
    S = passive_symplectic(U)
    V_out = S * V * transpose(S) + (I - S * transpose(S))
    return (V_out + transpose(V_out)) / 2, S * R
end

apply_interferometer(V::AbstractMatrix, R::AbstractVector, interf::Interferometer) =
    apply_interferometer(V, R, interf.U)

"""
    gbs_probability(V::AbstractMatrix, R::AbstractVector, pattern::AbstractVector{<:Integer})

Exact probability of the photon counts `pattern` for the Gaussian state with covariance
matrix `V` and displacement `R` (xxpp, ħ = 2), pure or mixed:

```math
p(n) = \\frac{\\exp(-\\tfrac12 β^T Q^{-1} \\bar β)}{\\sqrt{\\det Q}\\, n!}\\,
       \\operatorname{lhaf}(\\tilde A_n),
```

with ``Q`` the Husimi covariance, ``A = X (I - Q^{-1})^*``, ``β = (α, \\bar α)`` and
``\\tilde A_n`` the matrix ``A`` with rows and columns repeated according to `pattern` and
its diagonal replaced by the repeated ``γ = Q^{-1} \\bar β``. (These are the formulas of the
references with `husimiQ_matrix`'s ordering of the Husimi covariance.)
!!! note "References"
    - N. Quesada et al., *Simulating realistic non-Gaussian state preparation*, Phys. Rev.
      A 100, 022341 (2019), [doi:10.1103/PhysRevA.100.022341](https://doi.org/10.1103/PhysRevA.100.022341):
      Fock matrix elements of mixed, displaced Gaussian states as loop hafnians.
    - R. Kruse et al., *Detailed study of Gaussian boson sampling*, Phys. Rev. A 100,
      032326 (2019), [doi:10.1103/PhysRevA.100.032326](https://doi.org/10.1103/PhysRevA.100.032326),
      extending C. S. Hamilton et al., *Gaussian boson sampling*, Phys. Rev. Lett. 119,
      170501 (2017), [doi:10.1103/PhysRevLett.119.170501](https://doi.org/10.1103/PhysRevLett.119.170501).
"""
function gbs_probability(V::AbstractMatrix, R::AbstractVector, pattern::AbstractVector{<:Integer})
    m = length(pattern)
    @argcheck size(V) == (2m, 2m) && length(R) == 2m "V and R must describe $(m) modes"
    @argcheck all(>=(0), pattern) "photon counts must be nonnegative"

    Q = husimiQ_matrix(Matrix{Float64}(V))
    Qinv = inv(Q)
    A = A_mat(Matrix{Float64}(V))
    α = complex_displacement(R)
    β = vcat(α, conj(α))
    γ = Qinv * conj(β)

    rep = Vector{Int}(vcat(pattern, pattern))
    An = duplicate_row_col(A, rep)
    γn = duplicate_row_col(γ, rep)
    for i in eachindex(γn)
        An[i, i] = γn[i]
    end

    prefactor = exp(-(transpose(β) * Qinv * conj(β)) / 2) / sqrt(det(Q))
    return Float64(real(prefactor * hafnian(An; loop = true) / prod(factorial.(big.(pattern)))))
end

"""
    vacuum_probability(V::AbstractMatrix, R::AbstractVector, modes)

Probability that all of `modes` are empty, for the Gaussian state with covariance matrix
`V` and displacement `R` (xxpp, ħ = 2).
"""
function vacuum_probability(V::AbstractMatrix, R::AbstractVector, modes)
    isempty(modes) && return 1.0
    m = div(LinearAlgebra.checksquare(V), 2)
    idx = vcat(collect(modes), collect(modes) .+ m)
    Q = husimiQ_matrix(Matrix{Float64}(V[idx, idx]))
    α = complex_displacement(R[idx])
    β = vcat(α, conj(α))
    return real(exp(-(transpose(β) * (Q \ conj(β))) / 2) / sqrt(det(Q)))
end

"""
    gbs_click_probability(V::AbstractMatrix, R::AbstractVector, clicks::AbstractVector{<:Integer})

Exact probability of the threshold-detector outcome `clicks` (0 or 1 per mode) for the
Gaussian state with covariance matrix `V` and displacement `R` (xxpp, ħ = 2), by
inclusion–exclusion over vacuum probabilities (a displaced torontonian):
``p(c) = \\sum_{Z ⊆ C} (-1)^{|Z|} P(\\text{modes } \\bar C ∪ Z \\text{ empty})``,
with ``C`` the modes that click.
"""
function gbs_click_probability(V::AbstractMatrix, R::AbstractVector, clicks::AbstractVector{<:Integer})
    m = length(clicks)
    @argcheck size(V) == (2m, 2m) && length(R) == 2m "V and R must describe $(m) modes"
    @argcheck all(c -> c == 0 || c == 1, clicks) "clicks must be 0 or 1"
    on = findall(==(1), clicks)
    off = findall(==(0), clicks)
    p = 0.0
    for Z in powerset(on)
        p += (-1)^length(Z) * vacuum_probability(V, R, vcat(off, Z))
    end
    return p
end
