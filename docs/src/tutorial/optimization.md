# Optimization

An interesting question in BosonSampling is to find interferometers that maximize certain properties.

`minimize_over_unitary_matrices` minimizes a real cost over unitary matrices with the conjugate gradient algorithm of [Conjugate gradient algorithm for optimization under unitary matrix constraint](https://doi.org/10.1016/j.sigpro.2009.03.015) by Traian Abrudan, Jan Eriksson and Visa Koivunen. You supply the Euclidean gradient of the cost; the algorithm follows geodesics of the unitary group, so every iterate is unitary.

For example, Brockett's cost `J(W) = tr(W' Σ W N)`, with `Σ` Hermitian and `N = diag(1, …, n)`, has Euclidean gradient `Σ W N` and is quadratic in `W` (`q = 2`). Its minimum makes `W' Σ W` diagonal, with the eigenvalues of `Σ` in decreasing order:

```julia
using BosonSampling, LinearAlgebra

n = 3
Σ = hermitian_test_matrix(n)
N = diagm(1:n)

W, success = minimize_over_unitary_matrices(; euclidian_gradient = w -> Σ * w * N,
                                            q = 2, n = n, tol = 1e-7, max_iter = 1000)
success                                   # true
W' * Σ * W ≈ diagm(sort(eigvals(Hermitian(Σ)), rev = true))   # true, up to tol
```

```@docs
minimize_over_unitary_matrices
```
