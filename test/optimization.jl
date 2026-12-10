# Conjugate gradient over unitary matrices (src/optimization/optimize_over_unitary.jl),
# on Brockett's cost J(W) = tr(W' Σ W N) with Σ Hermitian and N = diag(1, …, n): the
# minimum makes W' Σ W diagonal, with the eigenvalues of Σ in decreasing order.

@testset "optimization over unitary matrices: Brockett cost" begin
    Random.seed!(2026121101)
    n = 3
    N = diagm(1:n)
    for _ in 1:5
        Σ = hermitian_test_matrix(n)
        W, success = minimize_over_unitary_matrices(;
            euclidian_gradient = w -> Σ * w * N, q = 2, n = n, tol = 1e-7, max_iter = 10_000)
        @test success
        @test W' * W ≈ I atol = 1e-10
        @test W' * Σ * W ≈ diagm(sort(eigvals(Hermitian(Σ)), rev = true)) atol = 1e-3
    end
end
