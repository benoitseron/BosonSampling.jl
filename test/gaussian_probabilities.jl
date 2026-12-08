# Exact Gaussian output probabilities (gaussian_tools.jl) against a direct simulation in
# a truncated Fock space: two displaced squeezed modes on a non-symmetric interferometer.
# The Fock simulation also checks the conventions: its quadrature moments must match
# `apply_interferometer`, and a single photon in input j must reach output k with
# amplitude U[j, k].

using LinearAlgebra, Random

@testset "Gaussian output probabilities" begin

    C = 30                                   # Fock cutoff per mode
    a1 = diagm(1 => sqrt.(1.0:C-1))
    Id = Matrix{Float64}(I, C, C)
    a = [kron(a1, Id), kron(Id, a1)]
    fock_index(n) = n[1] * C + n[2] + 1

    # single-mode squeezed vacuum S(r)|0⟩ (x squeezed), then displaced by β
    function smsv(r)
        ψ = zeros(C)
        for k in 0:div(C - 1, 2)
            ψ[2k+1] = (-tanh(r))^k * sqrt(factorial(big(2k))) / (2^k * factorial(big(k))) / sqrt(cosh(r))
        end
        ψ
    end
    # displacement operator, built in a larger space so that truncation does not distort it
    function displace(β)
        b = diagm(1 => sqrt.(1.0:C+39))
        exp(β * b' - conj(β) * b)[1:C, 1:C]
    end

    r = [0.4, 0.7]
    β = [0.3 + 0.2im, -0.25im]
    Random.seed!(66)
    U = rand_haar(2)
    @test norm(U - transpose(U)) > 0.1      # the test needs a non-symmetric U

    # Fock unitary with ⟨0|a_k F a_j†|0⟩ = U[j, k]: F a_j† F† = Σ_k U[j, k] a_k†
    h = -im * log(transpose(U))
    F = exp(im * Matrix(sum(h[j, k] * a[j]' * a[k] for j in 1:2, k in 1:2)))
    one_photon = [k == 1 ? 1.0 : 0.0 for k in 1:C^2]          # |0,0⟩
    for j in 1:2, k in 1:2
        ψ1 = F * (a[j]' * one_photon)
        @test ψ1[fock_index(k == 1 ? (1, 0) : (0, 1))] ≈ U[j, k] atol = 1e-10
    end

    ψ = F * kron(displace(β[1]) * smsv(r[1]), displace(β[2]) * smsv(r[2]))
    # the Fock cutoff loses ~5e-8 of the norm; tolerances below are set accordingly, far
    # below the O(0.1) errors that a wrong convention or formula gives
    @test norm(ψ) ≈ 1 atol = 1e-6

    # the same state as a covariance matrix and displacement (xxpp, ħ = 2)
    V_in = Matrix(Diagonal(vcat(exp.(-2r), exp.(2r))))
    R_in = vcat(2real.(β), 2imag.(β))
    V, R = apply_interferometer(V_in, R_in, U)

    @testset "conventions" begin
        quad = [a[1] + a[1]', a[2] + a[2]', -im * (a[1] - a[1]'), -im * (a[2] - a[2]')]
        R_fock = [real(ψ' * q * ψ) for q in quad]
        V_fock = [real(ψ' * (q1 * q2 + q2 * q1) * ψ) / 2 - R_fock[i] * R_fock[j]
                  for (i, q1) in enumerate(quad), (j, q2) in enumerate(quad)]
        @test R ≈ R_fock atol = 5e-5
        @test V ≈ V_fock atol = 5e-5

        # input types use the same units: vacuum covariance I, displacement 2(Re α, Im α)
        @test VacuumState().covariance_matrix == I
        @test CoherentState(0.3 + 0.2im).displacement ≈ [0.6, 0.4]
        @test CoherentState(0.3 + 0.2im).covariance_matrix == I
        @test ThermalState(0.5).covariance_matrix ≈ 2I
        @test SingleModeSqueezedVacuum(0.4).covariance_matrix ≈ Diagonal([exp(-0.8), exp(0.8)])
        g = GaussianInput{CoherentState}(ModeOccupation([1, 1]), ComplexF64.(β))
        V_g, R_g = xxpp_state(g)
        @test V_g ≈ I
        @test R_g ≈ vcat(2real.(β), 2imag.(β))
    end

    @testset "photon-number probabilities" begin
        for n in ([0, 0], [1, 0], [0, 1], [1, 1], [2, 0], [0, 2], [2, 1], [1, 2], [3, 0],
                  [2, 2], [3, 1], [0, 4], [3, 2], [4, 1])
            @test gbs_probability(V, R, n) ≈ abs2(ψ[fock_index(n)]) rtol = 1e-7
        end
        # without displacement, odd totals are impossible
        @test abs(gbs_probability(V, zeros(4), [2, 1])) < 1e-14
    end

    @testset "threshold-detector probabilities" begin
        P(n) = abs2(ψ[fock_index(n)])
        K = 25                               # photon cutoff for the Fock-space sums
        exact_clicks(c) = sum(P((n1, n2)) for n1 in 0:K, n2 in 0:K
                              if (n1 > 0) == (c[1] == 1) && (n2 > 0) == (c[2] == 1))
        for c in ([0, 0], [1, 0], [0, 1], [1, 1])
            @test gbs_click_probability(V, R, c) ≈ exact_clicks(c) rtol = 1e-5
        end
        @test sum(gbs_click_probability(V, R, [c1, c2]) for c1 in 0:1, c2 in 0:1) ≈ 1
    end

    @testset "loss" begin
        # a lossy interferometer √η U against a 4-mode pure dilation: U, then a beam
        # splitter coupling each mode to an environment mode, which is traced out
        η = 0.7
        V_l, R_l = apply_interferometer(V_in, R_in, sqrt(η) * U)
        BS = [sqrt(η)*I(2) sqrt(1 - η)*I(2); sqrt(1 - η)*I(2) -sqrt(η)*I(2)]
        U4 = [U zeros(2, 2); zeros(2, 2) I(2)] * BS
        V4_in = Matrix(Diagonal(vcat(exp.(-2r), 1, 1, exp.(2r), 1, 1)))
        R4_in = vcat(2real.(β), 0, 0, 2imag.(β), 0, 0)
        V4, R4 = apply_interferometer(V4_in, R4_in, U4)
        @test V4[[1, 2, 5, 6], [1, 2, 5, 6]] ≈ V_l
        K = 8                                # environment photon cutoff; the tail is < 1e-5
        for n in ([0, 0], [1, 1], [2, 0], [1, 2])
            marginal = sum(gbs_probability(V4, R4, [n; e1; e2]) for e1 in 0:K for e2 in 0:K-e1)
            @test gbs_probability(V_l, R_l, n) ≈ marginal rtol = 1e-4
        end
        @test_throws ArgumentError apply_interferometer(V_in, R_in, 1.1 * U)
    end
end

@testset "hafnian: complex, odd and empty matrices" begin
    # brute force over perfect matchings, with self-loops when loop = true
    function bf(A; loop)
        n = size(A, 1)
        n == 0 && return one(eltype(A))
        s = loop ? A[1, 1] * bf(A[2:end, 2:end]; loop) : zero(eltype(A))
        for j in 2:n
            rest = setdiff(1:n, [1, j])
            s += A[1, j] * bf(A[rest, rest]; loop)
        end
        s
    end
    Random.seed!(1)
    for T in (Float64, ComplexF64), N in 0:7, loop in (false, true)
        M = randn(T, N, N)
        M = M + transpose(M)
        @test hafnian(M; loop) ≈ bf(M; loop) atol = 1e-10 * max(1, abs(bf(M; loop)))
    end
    M = randn(ComplexF64, 4, 4)
    M = M + transpose(M)
    M[1, 2] += 1e-15                         # symmetric up to rounding
    @test hafnian(M; loop = true) ≈ bf((M + transpose(M)) / 2; loop = true)
    @test_throws ArgumentError hafnian([1.0 2.0; 0.0 1.0])
end
