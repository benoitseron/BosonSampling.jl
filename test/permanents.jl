# Permanents, tensor permanents and hafnians. Matrix permanents come from
# MatrixPermanents.jl; `ryser_tensor`, `naive_tensor` and `hafnian` were moved from
# Permanents.jl. They are checked against brute force and closed forms.

# Hafnian (or loop hafnian) by enumerating the perfect matchings of 1:N, where with
# `loop = true` a vertex may also be matched with itself, contributing A[i, i].
function brute_hafnian(A; loop = false)
    function rec(free)
        isempty(free) && return one(eltype(A))
        i, rest = free[1], free[2:end]
        s = loop ? A[i, i] * rec(rest) : zero(eltype(A))
        for (k, j) in enumerate(rest)
            s += A[i, j] * rec([rest[1:k-1]; rest[k+1:end]])
        end
        return s
    end
    return rec(collect(axes(A, 1)))
end

@testset "permanents" begin

    @testset "permanent is MatrixPermanents.permanent" begin
        @test permanent === BosonSampling.MatrixPermanents.permanent
        @test permanent([1 2; 3 4]) == 10                      # exact for integers
        U = fourier_matrix(3)
        @test abs(permanent(U))^2 ≈ 1 / 3 atol = 1e-12          # |per F_3|² = 1/3
    end

    @testset "tensor permanent" begin
        rng = MersenneTwister(1)
        # ryser_tensor needs the structure W[k,l,j] = M[k,j] conj(M[l,j]) S[l,k] of
        # partially distinguishable photons, with S a Gram matrix.
        for n in 1:4
            M = randn(rng, ComplexF64, n, n)
            V = randn(rng, ComplexF64, n, n)
            V ./= sqrt.(sum(abs2, V; dims = 1))              # unit vectors: S[k,k] = 1
            S = V' * V
            W = [M[k, j] * conj(M[l, j]) * S[l, k] for k in 1:n, l in 1:n, j in 1:n]
            @test ryser_tensor(W) ≈ real(naive_tensor(W)) rtol = 1e-10
        end
        # Indistinguishable photons (S = all ones) give |per M|², distinguishable ones
        # (S = I) give per(|M|²).
        for n in 2:4
            M = randn(rng, ComplexF64, n, n)
            for (S, expected) in ((ones(n, n), abs2(permanent(M))), (Matrix(1.0I, n, n), permanent(abs2.(M))))
                W = [M[k, j] * conj(M[l, j]) * S[l, k] for k in 1:n, l in 1:n, j in 1:n]
                @test ryser_tensor(W) ≈ expected rtol = 1e-10
            end
        end
        @test_throws ArgumentError ryser_tensor(ones(2, 2, 3))
    end

    @testset "hafnian" begin
        rng = MersenneTwister(2)
        for N in (2, 4, 6, 8, 10)
            B = randn(rng, N, N)
            A = B + transpose(B)
            @test hafnian(A) ≈ brute_hafnian(A) rtol = 1e-10
            @test hafnian(A; loop = true) ≈ brute_hafnian(A; loop = true) rtol = 1e-10
            # all-ones matrix: (N-1)!! perfect matchings; with loops, the number of
            # involutions of N elements (1, 2, 4, 10, 26, 76, …)
            @test hafnian(ones(N, N)) ≈ prod(1:2:N-1)
            @test hafnian(ones(N, N); loop = true) ≈ brute_hafnian(ones(Int, N, N); loop = true)
        end
        @test hafnian(ones(6, 6); loop = true) ≈ 76
        @test hafnian(ones(12, 12)) ≈ prod(1:2:11)           # partitions with repeated parts
    end

end
