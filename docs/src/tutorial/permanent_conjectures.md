# Permanent conjectures

Conjectures on permanents and generalized matrix functions are linked to properties of
boson samplers, as emphasized by V. S. Shchesnovich in [Universality of Generalized Bunching
and Efficient Assessment of Boson Sampling](https://arxiv.org/abs/1509.01561), and by Seron,
Novo and Cerf in [Boson bunching is not maximized by indistinguishable
particles](https://arxiv.org/abs/2203.01306).

```@example conjectures
using BosonSampling, Random, LinearAlgebra
Random.seed!(31)
nothing # hide
```

## The Bapat-Sunder conjecture

The Bapat-Sunder conjecture states that for positive semidefinite matrices `A` and `B`,

```math
|\mathrm{perm}(A \circ B)| \le \mathrm{perm}(A) \prod_i B_{ii},
```

where ``\circ`` is the elementwise product. It is false, and its counterexamples give
interferometers and partially distinguishable states that bunch more than indistinguishable
photons (see the second paper above). [`violates_bapat_sunder`](@ref) checks a pair of
matrices:

```@example conjectures
n = 4
A = rand_gram_matrix(n)
B = rand_gram_matrix(n)
violates_bapat_sunder(A, B)
```

Random matrices almost never violate it.
[`random_search_counter_example_bapat_sunder`](@ref) draws `A` as the bunching matrix
[`H_matrix`](@ref) of a random interferometer and `B` as a random Gram matrix of rank `r`,
and prints any counterexample it finds. [`search_until_user_stop`](@ref) repeats such a
search until it is interrupted with `Ctrl+C`:

    search_until_user_stop(() -> random_search_counter_example_bapat_sunder(m = 8, n = 7, r = 4))

## The permanent-on-top conjecture

The permanent-on-top conjecture states that the permanent of a positive semidefinite matrix
`H` is the largest eigenvalue of its Schur power matrix, [`schur_matrix`](@ref), whose
entries are ``\prod_k H_{\sigma(k) \rho(k)}`` for permutations ``\sigma`` and ``\rho``. The
permanent is always an eigenvalue, for the all-ones eigenvector:

```@example conjectures
H = rand_gram_matrix(3)
S = schur_matrix(H)
permanent(H), maximum(real(eigvals(Hermitian(S))))
```

The conjecture holds for such small matrices, but V. S. Shchesnovich showed that it is false
in general: [The permanent-on-top conjecture is
false](https://www.sciencedirect.com/science/article/pii/S0024379515006631).

The general partial distinguishability function ``J(\sigma)`` of the first paper above is
computed by [`J_array`](@ref), and [`density_matrix_from_J`](@ref) gives the density
matrix of the internal states from it.
