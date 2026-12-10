"""
    BosonSampling.GramTomography

Gram-matrix tomography: reconstruct the Gram matrix `G[i, j] = ⟨ψ_i|ψ_j⟩` of the
internal states of `n` photons, and the states themselves up to a unitary, from
estimates of Bargmann invariants

    B_π = Tr(ρ_{u₁} ρ_{u₂} ⋯ ρ_{u_k}) = G[u₁,u₂] G[u₂,u₃] ⋯ G[u_k,u₁]

along paths `π` of a spanning tree. Load it with `using BosonSampling.GramTomography`.

The protocol, its estimators and the error bound (Theorem 1) are those of the
Gram-matrix tomography manuscript (in preparation). Equation numbers in the
docstrings refer to that manuscript. The code was written by Benoît Seron and
collaborators and is distributed under the MIT licence of BosonSampling.jl.

# Workflow

1. Estimate the order-2 invariants `B2[i, j] ≈ |G[i, j]|²` for every pair.
2. `plan_required_cycles(B2; δ)` drops pairs with `|B2[i, j]| < δ`, builds the
   minimum-diameter spanning tree and lists the higher-order invariants `B_π`
   still to be measured.
3. Estimate those invariants, then `reconstruct_gram(B2, Bpath, δ)` assembles the
   Gram matrix and projects it onto valid Gram matrices (`project_gram`).
4. `reconstruct_states(Ĝ, d)` returns state vectors in `ℂ^d` with that Gram matrix.

`frobenius_mse_bound_thm1` gives the Theorem 1 bound on the mean squared Frobenius
error, for example to choose the number of samples before an experiment.

# Estimating the invariants

Two estimators from Sec. III of the manuscript are implemented, on samples drawn
with BosonSampling.jl's partial-distinguishability sampler:

- **Correlator ("one-shot")**: one experiment through any interferometer `U`
  gives all invariants of order 2 and 3 by linear inversion of the photon-number
  correlators (`one_shot_bargmann_order_2`, `one_shot_bargmann_order_3`).
- **Fourier**: one experiment per invariant, of any order, through the inverse
  Fourier interferometer (`fourier_bargmann_estimate`), after Novo, Robbio,
  Galvão and Cerf, arXiv:2601.14204. Its order-2 case is the Hong–Ou–Mandel
  experiment.

`physical_tomography_from_experiment` reconstructs the Gram matrix from measured
samples. `physical_tomography` simulates the whole experiment from a known Gram
matrix, with either estimator for the pairs; the correlator route falls back on
the Fourier estimator for tree paths longer than a triangle
(`physical_tomography_hybrid`).

# Conventions

Signs and complex conjugates are the usual source of bugs here.

- **Inner product** is conjugate-linear in the first argument: `⟨ψ|φ⟩ = ψ' * φ`.
  States are the columns of `Ψ ∈ ℂ^{d×n}`, so `G = Ψ' * Ψ`. `G` is Hermitian with
  unit diagonal, and `|G[i, j]|² = G[i, j] * G[j, i]`.
- **Bargmann products take no explicit conjugate.** Every hop reads
  `G[path[l], path[l+1]]` and the closing hop reads `G[path[end], path[1]]`
  (`bargmann_invariant`). Writing `conj(G[u_k, u_1])` computes a different object.
- **Tree-gauge phase.** With `G` real and non-negative on tree edges, the phase of
  `B_π` along the tree path from `i` to `j` is `-arg(G[i, j])`, because the closing
  factor is `G[j, i] = conj(G[i, j])`. `assemble_gram_from_bargmann` therefore uses
  `conj(B̂_π) / |B̂_π|`, so that `Ĝ → G` (not `conj(G)`) in the noiseless limit.
- **Unitary convention.** BosonSampling.jl uses rows of `U` as inputs and columns as
  outputs: `U[j, k]` is the amplitude from input mode `j` to output mode `k`. The
  manuscript, its notes and Shchesnovich's papers use the transpose (rows are
  outputs). When checking a formula against the manuscript, transpose `U`; never
  take its adjoint, which would also conjugate it.
- **Gram matrix convention is not transposed.** `Input{UserDefinedGramMatrix}`
  takes `S[i, j] = ⟨ψ_i|ψ_j⟩`, the same `G` as here.
"""
module GramTomography

using LinearAlgebra
using Random
using Statistics
using ArgCheck
using Graphs: SimpleGraph, add_edge!, add_vertex!, src, dst, is_connected,
              kruskal_mst, dijkstra_shortest_paths, enumerate_paths,
              floyd_warshall_shortest_paths
using ..BosonSampling: Input, UserDefinedGramMatrix, UserDefinedInterferometer,
                       first_modes, full_distribution, sample_multiple

include("gram_matrix.jl")
include("estimators.jl")
include("spanning_tree.jl")
include("projection.jl")
include("reconstruction.jl")
include("protocol.jl")
include("sampling.jl")
include("fourier_estimator.jl")
include("one_shot_estimator.jl")
include("physical_tomography.jl")

export bargmann_invariant, plan_required_cycles, reconstruct_gram, project_gram,
       reconstruct_states, physical_tomography, physical_tomography_from_experiment,
       physical_tomography_from_samples

end # module
