# Haar-random unitaries (#40) and Gaussian input checks (#80).

using Random, Statistics

@testset "rand_haar is Haar distributed" begin
    Random.seed!(20261208)
    n, N = 4, 4000
    Us = [rand_haar(n) for _ in 1:N]

    @test all(U -> U isa Matrix{ComplexF64}, Us)
    @test all(U -> isapprox(U' * U, I, atol = 1e-12), Us)

    # Under the Haar measure every entry has a uniformly distributed phase, so its mean
    # is 0; |U[i,j]|^2 follows Beta(1, n-1), with mean 1/n and variance (n-1)/(n^2 (n+1)).
    # The tolerances are about 5 standard errors.
    for (i, j) in ((1, 1), (2, 3), (n, n))
        u = [U[i, j] for U in Us]
        @test abs(mean(u)) < 5 / sqrt(n * N)
        @test abs(mean(abs2, u) - 1 / n) < 5 * sqrt((n - 1) / (n^2 * (n + 1)) / N)
    end
    # The unphased QR factor always has Re U[1,1] < 0; Haar gives probability 1/2.
    @test abs(mean(real(U[1, 1]) < 0 for U in Us) - 0.5) < 5 * 0.5 / sqrt(N)

    @test RandHaar(n).U isa Matrix{ComplexF64}
end

@testset "GaussianInput parameter checks" begin
    r = ModeOccupation([1, 0, 1])

    g = GaussianInput{SingleModeSqueezedVacuum}(r, [0.5, 0.0, 0.3])
    @test g.m == 3
    @test size(g.covariance_matrix) == (6, 6)
    @test_throws ArgumentError GaussianInput{SingleModeSqueezedVacuum}(r, [0.5])
    @test_throws ArgumentError GaussianInput{SingleModeSqueezedVacuum}(r, [0.5, 0.0, 0.3, 0.9])

    α = ComplexF64[0.5 + 0.2im, 0, 0.3im]
    c = GaussianInput{CoherentState}(r, α)
    @test c.displacement_parameters == α
    @test size(c.covariance_matrix) == (6, 6)
    @test_throws ArgumentError GaussianInput{CoherentState}(r, α[1:2])
end
