# Gram-matrix tomography (BosonSampling.GramTomography): the physical
# estimators (correlator and Fourier) and the end-to-end drivers. Ported from
# Benoît Seron's gram_tomography test suite, with unitaries in the
# BosonSampling.jl convention (rows are inputs). Every testset seeds its own
# random numbers.

using BosonSampling.GramTomography: random_gram_matrix, tree_path, regauge_to_tree,
    required_paths, frobenius_mse_bound_thm1, M_T_thm1, m_T, one_shot_sample,
    random_haar_unitary, fourier_interferometer, fourier_bargmann_population,
    fourier_bargmann_estimate, HOM_U, hom_probabilities, estimate_B_ij,
    hom_tomography_magnitudes, build_A_matrix_order_2,
    distinguishable_correlator_baseline, one_shot_bargmann_order_2,
    predicted_3mode_moment, build_A_matrix_order_3,
    three_mode_correlator_subtraction, one_shot_bargmann_order_3,
    physical_tomography_one_shot, physical_tomography_hybrid,
    physical_tomography_fourier

# Exact output distribution of n photons with Gram matrix G in the first n
# modes of U: (occupation vectors, probabilities).
function _gt_exact_distribution(G, U)
    n, m = size(G, 1), size(U, 1)
    input = Input{UserDefinedGramMatrix}(first_modes(n, m), Matrix{ComplexF64}(G))
    dist = full_distribution(input, UserDefinedInterferometer(Matrix{ComplexF64}(U)))
    probs = Float64.(real.(dist.proba))
    return [o.state for o in dist.counts], probs ./ sum(probs)
end

# Gram matrix of a "star": state 1 overlaps every other state with modulus α,
# the others overlap only through state 1 (modulus α²). Its minimum-diameter
# spanning tree is the star at 1, so every non-tree path is a triangle.
function _gt_star_gram(α)
    n = 4
    Ψ = zeros(ComplexF64, n, n)
    Ψ[1, 1] = 1.0
    θ = (0.7, -1.3, 2.1)                  # distinct phases: G is complex
    for j in 2:n
        Ψ[1, j] = α * exp(im * θ[j - 1])
        Ψ[j, j] = sqrt(1 - α^2)
    end
    return Ψ' * Ψ
end

# Gram matrix of a "chain": Gaussian profiles ψ_j[k] ∝ exp(−(k−j)²/(2s²)), so
# |G[i, j]| decays like exp(−(i−j)²/(4s²)). The minimum-diameter spanning tree is
# the path 1-2-…-n, and the edge (1, n) needs an invariant of order n. `φ`
# adds phase ramps that make G complex.
function _gt_chain_gram(n; φ = zeros(n), s2 = 1.12)
    Ψ = zeros(ComplexF64, n, n)
    for j in 1:n, k in 1:n
        Ψ[k, j] = exp(-(k - j)^2 / (2 * s2)) * exp(im * φ[j] * k)
    end
    for j in 1:n
        Ψ[:, j] ./= norm(Ψ[:, j])
    end
    return Ψ' * Ψ
end

# Worst-case noise level σ_eff of the correlator estimators, defined by
# Var(B̂) = σ_eff²/N (the variance model of Theorem 1), computed to leading
# order in 1/N (delta method) from the exact output distribution.
# - Order 2: the plug-in correlator ĉ_ij = mean(n_i n_j) − mean(n_i) mean(n_j)
#   has per-sample influence h_ij(S) = n_i n_j − ⟨n_i⟩ n_j − ⟨n_j⟩ n_i; the
#   symmetrised estimate b̂[k, l] has influence
#   ψ_kl(S) = Re[(ψ_(k,l) + conj(ψ_(l,k)))/2] with ψ = A⁺ h, and
#   N Var(b̂[k, l]) = Var_S(ψ_kl).
# - Order 3: the right-hand side depends on b̂ linearly through
#   J = ∂y_sub/∂b2, so the influence is φ(S) = A3⁺ (g(S) − J ψ(S)) with
#   g_abc(S) = n_a n_b n_c, and N Var(B̂_rst) = Var_S(φ_rst).
# Returns √(max over pair and triangle invariants of N Var).
function _gt_one_shot_sigma_eff(G, U, n)
    m = size(U, 1)
    states, probs = _gt_exact_distribution(G, U)
    nstates = length(states)
    mean_n = zeros(m)
    for (st, p) in zip(states, probs), i in 1:m
        mean_n[i] += p * st[i]
    end

    A2, out_pairs, in_pairs = build_A_matrix_order_2(U, n)
    A2p = pinv(A2)
    pairs_un = [(k, l) for k in 1:n for l in (k + 1):n]
    idx_in = Dict(p => i for (i, p) in enumerate(in_pairs))
    ψsym = zeros(nstates, length(pairs_un))
    for (si, st) in enumerate(states)
        h = [st[i] * st[j] - mean_n[i] * st[j] - mean_n[j] * st[i] for (i, j) in out_pairs]
        ψ = A2p * h
        for (pi, (k, l)) in enumerate(pairs_un)
            ψsym[si, pi] = real((ψ[idx_in[(k, l)]] + conj(ψ[idx_in[(l, k)]])) / 2)
        end
    end
    varb2 = [sum(probs .* ψsym[:, pi] .^ 2) - sum(probs .* ψsym[:, pi])^2
             for pi in eachindex(pairs_un)]

    A3, abc_triples, rst_triples = build_A_matrix_order_3(U, n)
    A3p = pinv(A3)
    y0 = three_mode_correlator_subtraction(U, zeros(n, n), abc_triples, n)
    J = zeros(length(abc_triples), length(pairs_un))
    for (pi, (k, l)) in enumerate(pairs_un)
        E = zeros(n, n); E[k, l] = 1.0; E[l, k] = 1.0
        J[:, pi] = three_mode_correlator_subtraction(U, E, abc_triples, n) - y0
    end
    ntri = length(rst_triples)
    φc = zeros(ComplexF64, nstates, ntri)
    for (si, st) in enumerate(states)
        g = [Float64(st[a] * st[b] * st[c]) for (a, b, c) in abc_triples]
        φ = A3p * (g - J * ψsym[si, :])
        for i in 1:ntri
            φc[si, i] = φ[2i - 1] + im * φ[2i]
        end
    end
    varB3 = [sum(probs .* abs2.(φc[:, i])) - abs2(sum(probs .* φc[:, i])) for i in 1:ntri]
    return sqrt(max(maximum(varb2), maximum(varB3)))
end

@testset "GramTomography: physical estimators" begin

    @testset "unitary convention: rows are inputs (cyclic-shift discriminator)" begin
        Random.seed!(2026121001)
        # U[j, k] is the amplitude from input j to output k: input 1 → output 3,
        # input 2 → output 1, input 3 → output 2. Not symmetric, so a transposed
        # convention would send input 1 to output 2 instead.
        U_shift = ComplexF64[0 0 1; 1 0 0; 0 1 0]
        one_photon = ones(ComplexF64, 1, 1)
        @test all(==([0, 0, 1]), one_shot_sample(one_photon, U_shift, 50))
        # Two photons in inputs 1 and 2 leave in outputs 3 and 1.
        G2 = ComplexF64[1 0.3; 0.3 1]
        @test all(==([1, 0, 1]), one_shot_sample(G2, U_shift, 50))

        # The order-2 correlator identity holds for U and fails for transpose(U)
        # on a random, non-symmetric interferometer.
        n, m = 3, 5
        G, _ = random_gram_matrix(n, n)
        U = random_haar_unitary(m)
        states, probs = _gt_exact_distribution(G, U)
        mean_n = sum(p * s for (s, p) in zip(states, probs))
        mean_nn = sum(p * s * s' for (s, p) in zip(states, probs))
        b_true(in_pairs) = [abs2(G[k, l]) for (k, l) in in_pairs]
        residual(V) = begin
            A, out_pairs, in_pairs = build_A_matrix_order_2(V, n)
            c = [mean_nn[i, j] - mean_n[i] * mean_n[j] for (i, j) in out_pairs]
            norm(c - distinguishable_correlator_baseline(V, n, out_pairs) - A * b_true(in_pairs))
        end
        @test residual(U) < 1e-10
        @test residual(Matrix(transpose(U))) > 1e-3
    end

    @testset "HOM: probabilities match the analytical formula" begin
        for s in (0.0 + 0im, 0.4 + 0.3im, -0.2 - 0.5im, 0.9 + 0im, 0.1 + 0.7im)
            S = ComplexF64[1.0 s; conj(s) 1.0]
            states, probs = _gt_exact_distribution(S, HOM_U)
            p = Dict(zip(states, probs))
            p20, p11, p02 = hom_probabilities(s)
            @test p[[2, 0]] ≈ p20 atol = 1e-10
            @test p[[1, 1]] ≈ p11 atol = 1e-10
            @test p[[0, 2]] ≈ p02 atol = 1e-10
        end
    end

    @testset "HOM: B̂ is unbiased with variance (1 − |s|⁴)/N" begin
        Random.seed!(2026121002)
        N, trials = 10_000, 60
        for s in (0.2 + 0.1im, -0.4 + 0.25im, 0.6 + 0.0im)
            estimates = [estimate_B_ij(s, N) for _ in 1:trials]
            v_theory = (1 - abs2(s)^2) / N
            @test abs(mean(estimates) - abs2(s)) < 6 * sqrt(v_theory / trials)
            @test 0.6 * v_theory < var(estimates) < 1.4 * v_theory
        end
    end

    @testset "HOM: tomography recovers |G|² on 4 states" begin
        Random.seed!(2026121003)
        n, N = 4, 30_000
        G, _ = random_gram_matrix(n, 3)
        B̂ = hom_tomography_magnitudes(G, N)
        for i in 1:n, j in (i + 1):n
            B = abs2(G[i, j])
            @test abs(B̂[i, j] - B) < 6 * sqrt((1 - B^2) / N) + 1e-6
        end
        @test norm(B̂ - abs2.(G)) < 0.05
    end

    @testset "Fourier: interferometer is unitary; M = 2 is the HOM beam splitter" begin
        for M in 2:6
            F = fourier_interferometer(M)
            @test norm(F * F' - I) < 1e-12
            @test norm(F - transpose(F)) < 1e-12     # same in both conventions
        end
        @test fourier_interferometer(2) ≈ HOM_U atol = 1e-14
    end

    @testset "Fourier: population estimator equals B_π, phase included" begin
        # Locks the sign convention: F̂† with exponent +2πi/M gives B_π, not
        # conj(B_π) (M = 2 is real and cannot tell them apart).
        Random.seed!(2026121004)
        for M in (2, 3, 4, 5), _ in 1:3
            n = M + 2
            G, _ = random_gram_matrix(n, n)
            cyc = randperm(n)[1:M]
            B_pop = fourier_bargmann_population(G[cyc, cyc])
            B_true = bargmann_invariant(G, cyc)
            @test abs(B_pop - B_true) < 1e-9
            if abs(imag(B_true)) > 1e-3
                @test abs(B_pop - conj(B_true)) > 1e-3
            end
        end
    end

    @testset "Fourier: finite-N RMS error is √((1 − |B_π|²)/N)" begin
        Random.seed!(2026121005)
        M, trials = 3, 24
        G, _ = random_gram_matrix(M, M)
        B_pop = fourier_bargmann_population(G)
        rms = Dict{Int, Float64}()
        for N in (2_000, 8_000)
            rms[N] = sqrt(mean(abs2(fourier_bargmann_estimate(G, N) - B_pop) for _ in 1:trials))
            rms_theory = sqrt((1 - abs2(B_pop)) / N)
            @test 0.5 * rms_theory < rms[N] < 1.8 * rms_theory
        end
        @test 0.25 * rms[2_000] < rms[8_000] < rms[2_000]
    end

    @testset "correlator: A(U) matches eq. (C4)" begin
        U = random_haar_unitary(3; rng = MersenneTwister(2026121006))
        P = transpose(U)                       # the manuscript's indexing
        A, out_pairs, in_pairs = build_A_matrix_order_2(U, 2)
        @test size(A) == (6, 2)
        @test Set(out_pairs) == Set((i, j) for i in 1:3 for j in 1:3 if i != j)
        @test Set(in_pairs) == Set([(1, 2), (2, 1)])
        for (a, (i, j)) in enumerate(out_pairs), (b, (k, l)) in enumerate(in_pairs)
            @test A[a, b] ≈ P[i, k] * P[j, l] * conj(P[i, l]) * conj(P[j, k]) atol = 1e-12
        end
    end

    @testset "correlator: order 2 recovers |G[k, l]|² from N samples" begin
        Random.seed!(2026121007)
        for (n, m, N) in [(3, 5, 40_000), (4, 7, 60_000)]
            G, _ = random_gram_matrix(n, n)
            U = random_haar_unitary(m)
            b̂, _, _, _ = one_shot_bargmann_order_2(U, one_shot_sample(G, U, N), n)
            @test all(abs(b̂[k, k] - 1) < 1e-10 for k in 1:n)
            @test norm(b̂ - transpose(b̂)) < 1e-10
            for k in 1:n, l in (k + 1):n
                @test abs(real(b̂[k, l]) - abs2(G[k, l])) < 0.07
            end
        end
    end

    @testset "correlator: eq. (A10) gives ⟨n_a n_b n_c⟩ exactly" begin
        Random.seed!(2026121008)
        n, m = 3, 5
        G, _ = random_gram_matrix(n, n)
        U = random_haar_unitary(m)
        states, probs = _gt_exact_distribution(G, U)
        for a in 1:m, b in (a + 1):m, c in (b + 1):m
            exact = sum(p * s[a] * s[b] * s[c] for (s, p) in zip(states, probs))
            @test real(predicted_3mode_moment(U, G, a, b, c)) ≈ exact atol = 1e-10
        end
    end

    @testset "correlator: order-3 inversion is exact at the population limit" begin
        Random.seed!(2026121009)
        for (n, m) in [(3, 5), (4, 7)]
            G, _ = random_gram_matrix(n, n)
            U = random_haar_unitary(m)
            states, probs = _gt_exact_distribution(G, U)
            A3, abc_triples, rst_triples = build_A_matrix_order_3(U, n)
            y_exact = [sum(p * s[a] * s[b] * s[c] for (s, p) in zip(states, probs))
                       for (a, b, c) in abc_triples]
            b2_true = [i == j ? 1.0 : abs2(G[i, j]) for i in 1:n, j in 1:n]
            x = A3 \ (y_exact - three_mode_correlator_subtraction(U, b2_true, abc_triples, n))
            for (i, (r, s, t)) in enumerate(rst_triples)
                @test abs(x[2i - 1] + im * x[2i] - G[r, s] * G[s, t] * G[t, r]) < 1e-9
            end
        end
    end

    @testset "correlator: order-3 RMS error decreases with N" begin
        n, m = 4, 7
        rms = Dict{Int, Float64}()
        for N in (40_000, 160_000)
            acc = 0.0
            for seed in 2026121010:2026121013
                Random.seed!(seed)
                G, _ = random_gram_matrix(n, n)
                U = random_haar_unitary(m)
                samples = one_shot_sample(G, U, N)
                b2, _, _, _ = one_shot_bargmann_order_2(U, samples, n)
                B3, _, _ = one_shot_bargmann_order_3(U, samples, n, real.(b2))
                acc += sqrt(mean(abs2(B3[(r, s, t)] - G[r, s] * G[s, t] * G[t, r])
                                 for r in 1:n for s in (r + 1):n for t in (s + 1):n))
            end
            rms[N] = acc / 4
        end
        @test rms[40_000] < 0.15
        @test rms[160_000] < 0.10
        @test rms[160_000] < rms[40_000]
    end

    @testset "one-shot end to end: star Gram matrix within the Theorem 1 bound" begin
        Random.seed!(2026121014)
        n, m, N = 4, 7, 300_000
        G = _gt_star_gram(0.8)
        U = random_haar_unitary(m)
        result = physical_tomography_one_shot(G, U, N)

        @test all(length(tree_path(result.T, i, j)) == 3
                  for i in 1:n for j in (i + 1):n if !result.T[i, j])
        @test norm(result.Ĝ - result.Ĝ') < 1e-10

        # Theorem 1 with σ_eff from the exact distribution, δ = δ_min (so
        # n(δ) = 0), and the covariance term K(δ) kept because the pair and
        # triangle estimates come from the same samples.
        σ_eff = _gt_one_shot_sigma_eff(G, U, n)
        B2true = [i == j ? 1.0 : abs2(G[i, j]) for i in 1:n, j in 1:n]
        δmin = minimum(B2true[i, j] for i in 1:n for j in (i + 1):n)
        bound = frobenius_mse_bound_thm1(n, 0, δmin, M_T_thm1(result.T, B2true),
                                         m_T(result.T), σ_eff, N;
                                         include_covariance = true)
        @test norm(result.Ĝ - regauge_to_tree(G, result.T))^2 ≤ bound

        for triple in ([1, 2, 3], [1, 2, 4], [1, 3, 4], [2, 3, 4])
            @test abs(bargmann_invariant(result.Ĝ, triple) - bargmann_invariant(G, triple)) < 0.18
        end
    end

    @testset "one-shot end to end: tree diameter above 2 is an error" begin
        Random.seed!(2026121015)
        G = _gt_chain_gram(5)
        U = random_haar_unitary(8)
        @test_throws ErrorException physical_tomography_one_shot(G, U, 50_000)
    end

    @testset "hybrid: correlator up to order 3, Fourier beyond" begin
        # (a) Star: no Fourier call, same Ĝ as the one-shot route.
        let m = 7, N = 50_000
            Random.seed!(2026121016)
            G = _gt_star_gram(0.55)
            U = random_haar_unitary(m)
            Random.seed!(8675); h = physical_tomography_hybrid(G, U, N)
            Random.seed!(8675); o = physical_tomography_one_shot(G, U, N)
            @test isempty(h.fourier_edges)
            @test h.Ĝ == o.Ĝ
        end

        # (b) Chain: exactly the paths longer than a triangle use Fourier.
        let n = 5, m = 7, N = 60_000
            Random.seed!(2026121017)
            G = _gt_chain_gram(n; φ = 0.6 .* (rand(n) .- 0.5))
            U = random_haar_unitary(m)
            result = physical_tomography_hybrid(G, U, N)
            reqs = required_paths(result.Γ, result.T)
            long_edges = Set(e for (e, p) in reqs if length(p) > 3)
            @test !isempty(long_edges)
            @test Set(result.fourier_edges) == long_edges
            @test norm(result.Ĝ - result.Ĝ') < 1e-10
            @test all(abs(result.Ĝ[i, i] - 1) < 1e-8 for i in 1:n)

            # Sum of per-entry variance bounds (Appendix B): correlator
            # estimates have Var ≤ σ_eff²/N, Fourier ones (1 − |B_π|²)/N. On
            # weak edges, where the Taylor bounds blow up, use
            # E|Ĝ_ij − G_ij|² ≤ 4B + 2 sd(B̂). The factor 4 covers higher-order
            # terms and this one realisation.
            σ_eff = _gt_one_shot_sigma_eff(G, U, n)
            paths = Dict(reqs)
            sq_tol = 0.0
            for i in 1:n, j in (i + 1):n
                B = abs2(G[i, j])
                varBij = σ_eff^2 / N
                taylor = if result.T[i, j]
                    varBij / (4B)
                else
                    absBπ = abs(bargmann_invariant(G, paths[(i, j)]))
                    varBπ = (i, j) in long_edges ? (1 - absBπ^2) / N : σ_eff^2 / N
                    (1 / (4B) + 1 / (2 * B^1.5)) * varBij + varBπ / (2 * absBπ^2)
                end
                sq_tol += 2 * min(taylor, 4B + 2 * sqrt(varBij))
            end
            G_gauged = regauge_to_tree(G, result.T)
            @test norm(result.Ĝ - G_gauged)^2 ≤ 4 * sq_tol
            for i in 1:(n - 1)
                se = σ_eff / (2 * sqrt(N * abs2(G[i, i + 1])))
                @test abs(result.Ĝ[i, i + 1] - G_gauged[i, i + 1]) < 6se + 1e-6
            end
        end

        # (c) Without a supplier a long path is an error; with one it is not.
        let n = 5, m = 8
            Random.seed!(2026121018)
            G = _gt_chain_gram(n)
            U = random_haar_unitary(m)
            samples = one_shot_sample(G, U, 20_000)
            @test_throws ErrorException physical_tomography_from_samples(n, U, samples)
            ok = physical_tomography_from_samples(n, U, samples;
                     long_path_supplier = (i, j, path) -> bargmann_invariant(G, path))
            @test norm(ok.Ĝ - ok.Ĝ') < 1e-10
        end
    end

    @testset "from_experiment: checks the samples" begin
        Random.seed!(2026121019)
        G = _gt_star_gram(0.8)
        U = random_haar_unitary(6)
        samples = one_shot_sample(G, U, 20_000)
        r = physical_tomography_from_experiment(U, samples, 4; ack_assumptions = true)
        @test r.Ĝ == physical_tomography_from_samples(4, U, samples).Ĝ
        @test_logs (:warn,) physical_tomography_from_experiment(U, samples, 4)
        @test_throws ArgumentError physical_tomography_from_experiment(U, [[1, 1, 1, 0, 0]], 4;
                                                                       ack_assumptions = true)
        @test_throws ArgumentError physical_tomography_from_experiment(U, [[1, 1, 1, 0, 0, 0]], 4;
                                                                       ack_assumptions = true)
        @test_throws ArgumentError physical_tomography_from_experiment(U, Vector{Int}[], 4)
    end

    @testset "Fourier end to end: chain Gram matrix, tree diameter above 2" begin
        for n in (5, 6)
            Random.seed!(2026121020 + n)
            G = _gt_chain_gram(n; φ = 0.6 .* (rand(n) .- 0.5))
            N = 20_000
            result = physical_tomography_fourier(G; N = N)
            reqs = required_paths(result.Γ, result.T)
            @test maximum(length(p) for (_, p) in reqs) > 3
            @test norm(result.Ĝ - result.Ĝ') < 1e-10
            @test all(abs(result.Ĝ[i, i] - 1) < 1e-8 for i in 1:n)

            # Order-2 estimates are real (each term is ±1) and unbiased.
            for i in 1:n, j in (i + 1):n
                @test abs(imag(result.B2[i, j])) < 1e-12
                B = abs2(G[i, j])
                @test abs(real(result.B2[i, j]) - B) < 6 * sqrt((1 - B^2) / N) + 1e-6
            end

            # Same per-entry variance bound as the hybrid test, with every
            # pair and path an independent Fourier experiment.
            paths = Dict(reqs)
            sq_tol = 0.0
            for i in 1:n, j in (i + 1):n
                B = abs2(G[i, j])
                varBij = (1 - B^2) / N
                taylor = if result.T[i, j]
                    varBij / (4B)
                else
                    absBπ = abs(bargmann_invariant(G, paths[(i, j)]))
                    (1 / (4B) + 1 / (2 * B^1.5)) * varBij + ((1 - absBπ^2) / N) / (2 * absBπ^2)
                end
                sq_tol += 2 * min(taylor, 4B + 2 * sqrt(varBij))
            end
            G_gauged = regauge_to_tree(G, result.T)
            @test norm(result.Ĝ - G_gauged)^2 ≤ 4 * sq_tol
            for i in 1:(n - 1)
                @test abs(result.Ĝ[i, i + 1] - G_gauged[i, i + 1]) < 0.05
            end
        end
    end

    @testset "physical_tomography: selectable order-2 estimator" begin
        # (a) :one_shot is the hybrid route; a star needs no Fourier call.
        let m = 7, N = 40_000
            Random.seed!(2026121027)
            G = _gt_star_gram(0.55)
            U = random_haar_unitary(m)
            Random.seed!(555); a = physical_tomography(G; low_order = :one_shot, U = U, N = N)
            Random.seed!(555); b = physical_tomography_hybrid(G, U, N)
            @test a.low_order == :one_shot
            @test a.Ĝ == b.Ĝ
            @test isempty(a.fourier_edges)
            @test all(c.order == 3 for c in a.cycles)
            @test_throws ArgumentError physical_tomography(G; low_order = :one_shot, N = N)
            @test_throws ArgumentError physical_tomography(G; low_order = :tea_leaves, U = U, N = N)
        end

        # (b) :fourier is the Fourier route; every cycle uses Fourier.
        let n = 5, N = 20_000
            Random.seed!(2026121028)
            G = _gt_chain_gram(n; φ = 0.6 .* (rand(n) .- 0.5))
            Random.seed!(707); a = physical_tomography(G; low_order = :fourier, N = N)
            Random.seed!(707); b = physical_tomography_fourier(G; N = N)
            @test a.low_order == :fourier
            @test a.Ĝ == b.Ĝ
            @test Set(a.fourier_edges) == Set(c.edge for c in a.cycles)
            @test maximum(c.order for c in a.cycles) > 3
        end
    end

    @testset "threaded experiments: reproducible and equal to serial" begin
        Random.seed!(2026121029)
        G, _ = random_gram_matrix(5, 5)
        Random.seed!(4242); rA = physical_tomography_fourier(G; N = 8_000, threaded = true)
        Random.seed!(4242); rB = physical_tomography_fourier(G; N = 8_000, threaded = true)
        @test rA.Ĝ == rB.Ĝ
        @test rA.B2 == rB.B2

        # The spawned tasks leave the caller's RNG reproducible.
        Random.seed!(99); physical_tomography_fourier(G; N = 2_000, threaded = true); a = rand()
        Random.seed!(99); physical_tomography_fourier(G; N = 2_000, threaded = true); b = rand()
        @test a == b

        # Each experiment is seeded from the caller's RNG, so threaded and
        # serial runs are identical, and both agree with the truth.
        N = 30_000
        Random.seed!(7); ser = physical_tomography_fourier(G; N = N)
        Random.seed!(7); thr = physical_tomography_fourier(G; N = N, threaded = true)
        @test ser.Ĝ == thr.Ĝ
        for i in 1:5, j in (i + 1):5
            B = abs2(G[i, j])
            @test abs(real(ser.B2[i, j]) - B) < 6 * sqrt((1 - B^2) / N) + 1e-6
        end

        Random.seed!(11); hA = hom_tomography_magnitudes(G, 5_000; threaded = true)
        Random.seed!(11); hB = hom_tomography_magnitudes(G, 5_000; threaded = true)
        Random.seed!(11); hS = hom_tomography_magnitudes(G, 5_000)
        @test hA == hB == hS
    end
end
