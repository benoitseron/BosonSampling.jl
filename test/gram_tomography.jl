# Gram-matrix tomography (BosonSampling.GramTomography): the synthetic-noise
# pipeline. Ported from Benoît Seron's gram_tomography test suite; each testset
# checks one claim of the Gram-matrix tomography manuscript. Every testset seeds
# its own random numbers, so the results do not depend on the tests before it.

using BosonSampling.GramTomography
using BosonSampling.GramTomography: random_gram_matrix, tree_path, regauge_to_tree,
    assemble_gram_from_bargmann, simulate_bargmann_estimate, bias_sqrt_B, var_sqrt_B,
    var_phase, V_delta_thm1, K_delta_thm1, frobenius_mse_bound_thm1, tree_diameter,
    max_weight_spanning_tree, min_diameter_spanning_tree,
    min_diameter_spanning_tree_bargmann, M_T_thm1, m_T, is_valid_gram,
    reconstruct_cholesky, powers_stormer_bound, align_unitary, protocol_graph,
    protocol_tree, required_paths

@testset "GramTomography" begin

    @testset "gram_matrix: random Gram matrix properties" begin
        Random.seed!(2026120801)
        for (n, d) in [(3, 2), (5, 4), (8, 6), (6, 10)]
            G, Ψ = random_gram_matrix(n, d)
            @test size(G) == (n, n)
            @test norm(G - G') < 1e-10
            @test all(abs(G[i, i] - 1) < 1e-10 for i in 1:n)
            # rank at most d
            vals = eigvals(Hermitian(Matrix(G)))
            @test minimum(vals) > -1e-10
            @test count(>(1e-8), vals) ≤ d
        end
    end

    @testset "gram_matrix: bargmann_invariant identities" begin
        Random.seed!(2026120802)
        # 2-path: B_{ij} = |G_{ij}|² (k = 2).
        for _ in 1:20
            G, _ = random_gram_matrix(5, 3)
            i, j = 1, 4
            @test isapprox(bargmann_invariant(G, [i, j]), abs2(G[i, j]); atol=1e-12)
        end

        # Cycle-closure: B_π for a closed triangle. With G = Ψ†Ψ,
        # Tr(|ψ_i⟩⟨ψ_i|·|ψ_j⟩⟨ψ_j|·|ψ_k⟩⟨ψ_k|) = ⟨ψ_i|ψ_j⟩⟨ψ_j|ψ_k⟩⟨ψ_k|ψ_i⟩
        #                                       = G_{ij} G_{jk} G_{ki}  (no conj).
        for _ in 1:20
            G, Ψ = random_gram_matrix(4, 3)
            i, j, k = 1, 2, 3
            tri = bargmann_invariant(G, [i, j, k])
            ρi = Ψ[:, i] * Ψ[:, i]'
            ρj = Ψ[:, j] * Ψ[:, j]'
            ρk = Ψ[:, k] * Ψ[:, k]'
            @test isapprox(tri, tr(ρi * ρj * ρk); atol=1e-10)
        end
    end

    @testset "gram_matrix: tree_path correctness" begin
        Random.seed!(2026120803)
        # Path graph 1-2-3-4-5.
        n = 5
        T = falses(n, n)
        for i in 1:(n-1); T[i, i+1] = true; T[i+1, i] = true; end
        @test tree_path(T, 1, 5) == [1, 2, 3, 4, 5]
        @test tree_path(T, 3, 1) == [3, 2, 1]
        # Star on 4 vertices, centre = 1.
        n = 4
        S = falses(n, n)
        for i in 2:n; S[1, i] = true; S[i, 1] = true; end
        @test tree_path(S, 2, 3) == [2, 1, 3]
    end

    @testset "gram_matrix: assemble recovers G in noiseless limit" begin
        Random.seed!(2026120804)
        # With exact Bargmann invariants (σ = 0, infinite N), Ĝ = G (up to the
        # tree-fixed gauge). We therefore pick G with real tree entries so no
        # gauge rotation is needed on tree edges.
        n, d = 5, 4
        G, Ψ = random_gram_matrix(n, d)
        # Rotate each column so G[1, j] is non-negative real (gauge on a star tree).
        for j in 2:n
            z = G[1, j]
            if z != 0
                Ψ[:, j] *= conj(z) / abs(z)
            end
        end
        G = Ψ' * Ψ  # re-gauged

        edges = [(i, j) for i in 1:n for j in (i+1):n]
        T = falses(n, n)
        for j in 2:n; T[1, j] = true; T[j, 1] = true; end  # star with centre 1

        B̂_edge = Dict((i, j) => complex(abs2(G[i, j])) for (i, j) in edges)
        B̂_path = Dict{Tuple{Int,Int}, ComplexF64}()
        for (i, j) in edges
            if !T[i, j]
                path = tree_path(T, i, j)
                B̂_path[(i, j)] = bargmann_invariant(G, path)
            end
        end
        Ĝ = assemble_gram_from_bargmann(B̂_edge, B̂_path, edges, T, n)
        @test norm(Ĝ - G) < 1e-10
    end

    @testset "estimators: simulated B̂ has σ²/N variance" begin
        Random.seed!(2026120805)
        B_true = 0.4 + 0.1im
        σ, N = 0.5, 10^4
        trials = 5000
        estimates = [simulate_bargmann_estimate(B_true, σ, N) for _ in 1:trials]
        μ = mean(estimates)
        v = var(estimates)
        @test abs(μ - B_true) < 5σ / sqrt(N * trials)
        @test isapprox(v, σ^2 / N; rtol=0.1)
    end

    @testset "estimators: √B̂ bias & variance agree with Taylor formulas" begin
        Random.seed!(2026120806)
        B, σ, N = 0.25, 0.3, 10^5
        trials = 20000
        draws = [real(simulate_bargmann_estimate(B, σ, N; complex_noise=false)) for _ in 1:trials]
        sqrt_draws = sqrt.(max.(draws, 0.0))
        empirical_bias = mean(sqrt_draws) - sqrt(B)
        empirical_var  = var(sqrt_draws)
        @test isapprox(empirical_bias, bias_sqrt_B(B, σ, N); atol=5e-4)
        @test isapprox(empirical_var,  var_sqrt_B(B, σ, N);  rtol=0.1)
    end

    @testset "estimators: phase estimator variance matches Taylor formula" begin
        Random.seed!(2026120807)
        # |B_π| held fixed; take B_π real positive to avoid wrap-around.
        Bπ = 0.3
        σ, N = 0.2, 10^5
        trials = 20000
        phases = [(z = simulate_bargmann_estimate(Bπ, σ, N); z / abs(z)) for _ in 1:trials]
        # Var of a unit-modulus complex variable: E|x|² - |Ex|² = 1 - |Ex|².
        empirical = 1 - abs(mean(phases))^2
        @test isapprox(empirical, var_phase(Bπ, σ, N); rtol=0.15)
    end

    @testset "spanning_tree: max-weight Kruskal on a known case" begin
        Random.seed!(2026120808)
        # Triangle 1-2-3 with weights 0.9, 0.5, 0.4 → MST keeps 0.9 and 0.5.
        Γ = falses(3, 3)
        W = zeros(3, 3)
        for (i, j, w) in [(1, 2, 0.9), (2, 3, 0.5), (1, 3, 0.4)]
            Γ[i, j] = true; Γ[j, i] = true
            W[i, j] = w; W[j, i] = w
        end
        T = max_weight_spanning_tree(W, Γ)
        @test sum(T) == 2 * 2  # 2 edges, each counted twice
        @test T[1, 2] && T[2, 3] && !T[1, 3]
        # Eq.-38 cost on the kept path 1-2-3: M = (√0.9 · √0.5)^{-1} = 1/√(0.9·0.5).
        @test isapprox(M_T_thm1(T, W), 1 / sqrt(0.9 * 0.5))
    end

    @testset "spanning_tree: MDST ≤ max-weight tree diameter" begin
        Random.seed!(42)
        for trial in 1:10
            n = 7
            Γ = trues(n, n); for i in 1:n; Γ[i, i] = false; end
            W = rand(n, n)
            W = (W + W') / 2
            for i in 1:n; W[i, i] = 1.0; end
            M_max  = M_T_thm1(max_weight_spanning_tree(W, Γ), W)
            M_mdst = M_T_thm1(min_diameter_spanning_tree_bargmann(W, Γ), W)
            @test M_mdst ≤ M_max + 1e-10
        end
    end

    function _test_if_graph_is_tree(T::AbstractMatrix{Bool})
        # A tree on n vertices has n - 1 edges and is connected (breadth-first search).
        n = size(T, 1)
        sum(T) == 2 * (n - 1) || return false
        seen = falses(n); seen[1] = true
        queue = [1]
        while !isempty(queue)
            v = popfirst!(queue)
            for u in 1:n
                if T[v, u] && !seen[u]
                    seen[u] = true
                    push!(queue, u)
                end
            end
        end
        return all(seen)
    end

    @testset "spanning_tree: MDST for identical particles" begin
        Random.seed!(2026120809)
        for n in 2:10
            Γ = trues(n, n); for i in 1:n; Γ[i, i] = false; end
            W = ones(n,n)
        T = min_diameter_spanning_tree_bargmann(W, Γ)
        @test _test_if_graph_is_tree(T)
            M_mdst = M_T_thm1(T, W)
            @test abs(M_mdst - 1) < 1e-10
            gamma = W .* 0.0 # -log(1) = 0
            d, _ = tree_diameter(T, gamma)
            @test abs(d) < 1e-10
        end
    end

    @testset "spanning_tree: MDST for a line" begin
        Random.seed!(123)
        for n in 2:10
            Γ = falses(n, n)
            W = zeros(n,n)
            d = 0.0
            for i in 1:(n-1)
                Γ[i, i+1] = true
                Γ[i+1, i] = true
                # we don't want exactly 0 because then our graph will become disconnected
                while W[i, i+1] == 0
                    W[i, i+1] = rand()
                end
                W[i+1, i] = W[i, i+1]
                d -= log(W[i+1, i])/2.
            end        

        T = min_diameter_spanning_tree_bargmann(W, Γ)
            #T should be exactly equal to Gamma
        @test all(T .== Γ)

            M_mdst = M_T_thm1(T, W)
            @test abs(M_mdst - exp(d)) < 1e-10
        end
    end

    @testset "spanning_tree: MDST for a line with random noise" begin
        Random.seed!(123)
        for n in 3:10
            W = rand(n,n)*0.1
            W = (W + W')/2.
            d = 0.0
            W_line = zeros(Float64, n,n)

            for i in 1:(n-1)
                W_line[i, i+1] = 0.9
                W_line[i+1, i] = W_line[i, i+1]
                d += -log(0.9 + W[i, i+1])/2.
            end
            W = W .+ W_line
            Γ = (W .!= 0.)
        T = min_diameter_spanning_tree_bargmann(W, Γ)
            #T should be exactly given by the line v <-> v+1
            Γ_line = .!(W_line .== 0.)

            @test all(Γ_line .== T)
            M_mdst = M_T_thm1(T, W)
            @test abs(M_mdst - exp(d)) < 1e-10
        end
    end

    @testset "spanning_tree: MDST API split + input guards (issue #14)" begin
        # (a) The generic min_diameter_spanning_tree(γ, Γ) on distance weights must
        # agree with the Bargmann wrapper that builds γ = -log|W| internally.
        Random.seed!(7)
        for _ in 1:10
            n = rand(4:7)
            Γ = trues(n, n); for i in 1:n; Γ[i, i] = false; end
            W = rand(n, n) .* 0.8 .+ 0.1
            W = (W + W') / 2
            for i in 1:n; W[i, i] = 1.0; end
            γ = fill(Inf, n, n)
            for i in 1:n, j in 1:n
                i != j && (γ[i, j] = -log(abs(W[i, j])))
            end
            T_generic  = min_diameter_spanning_tree(γ, Γ)
            T_bargmann = min_diameter_spanning_tree_bargmann(W, Γ)
            @test all(T_generic .== T_bargmann)
        end

        # (b) A disconnected Γ is an error (the protocol assumes Γ connected),
        # for both the generic routine and the Bargmann wrapper.
        Γ = falses(4, 4)
        Γ[1, 2] = Γ[2, 1] = true               # component {1,2} …
        Γ[3, 4] = Γ[4, 3] = true               # … disconnected from {3,4}
        W = fill(0.5, 4, 4); for i in 1:4; W[i, i] = 1.0; end
        @test_throws ErrorException min_diameter_spanning_tree_bargmann(W, Γ)
        γ = fill(Inf, 4, 4)
        for i in 1:4, j in 1:4; i != j && (γ[i, j] = 1.0); end
        @test_throws ErrorException min_diameter_spanning_tree(γ, Γ)

        # (c) A present edge with zero Bargmann weight is an input clash → error
        # (would silently look like an absent edge via γ = -log 0 = ∞).
        Γ = trues(3, 3); for i in 1:3; Γ[i, i] = false; end
        W = fill(0.5, 3, 3); for i in 1:3; W[i, i] = 1.0; end
        W[1, 2] = W[2, 1] = 0.0
        @test_throws ErrorException min_diameter_spanning_tree_bargmann(W, Γ)
    end

    # --- Brute-force MDST validation ------------------------------------------

    # Decode a Prüfer sequence (length n−2, entries in 1:n) into the adjacency
    # matrix of the corresponding labeled tree on n vertices (standard bijection;
    # Cayley's formula: there are n^(n−2) labeled trees on n vertices).
    function _prufer_to_tree(seq::AbstractVector{<:Integer}, n::Int)
        degree = ones(Int, n)
        for v in seq
            degree[v] += 1
        end
        T = falses(n, n)
        avail = trues(n)
        for s in seq
            l = findfirst(v -> avail[v] && degree[v] == 1, 1:n)
            T[l, s] = true; T[s, l] = true
            avail[l] = false
            degree[l] -= 1; degree[s] -= 1
        end
        u, v = [z for z in 1:n if avail[z]]   # exactly two vertices remain
        T[u, v] = true; T[v, u] = true
        return T
    end

    # Brute-force minimum tree diameter over ALL n^(n−2) labeled spanning trees
    # of the complete graph on n vertices (Prüfer enumeration), under edge weights
    # γ — the exact optimum of the MDST objective `min_T max_{π∈T} γ(π)` of
    # Sec. IV C (eqs. 47–49 of the manuscript).
    function _brute_force_min_diameter(γ::AbstractMatrix, n::Int)
        best = Inf
        for idx in Iterators.product(ntuple(_ -> 1:n, n - 2)...)
            T = _prufer_to_tree(collect(idx), n)
            d, _ = tree_diameter(T, γ)
            d < best && (best = d)
        end
        return best
    end

    @testset "spanning_tree: MDST is optimal (brute force, n ≤ 7)" begin
        # Validates that `min_diameter_spanning_tree` attains the TRUE minimum
        # diameter (sec:tree, eq. 43–46: minimise max_{π∈T} Σ γ(u_l,u_{l+1}) with
        # γ = −log W) by enumerating every labeled spanning tree of K_n via
        # Prüfer sequences (n = 7 → 16807 trees per instance).
        #
        # Historical note (2026-06-11): the previous implementation — a
        # vertex-rooted Dijkstra sweep, the classic 2-approximation — FAILED this
        # exact test on 2 of the 20 seeded n ∈ {5, 6} instances below (both n = 6,
        # diameters 1.0197× and 1.0049× the optimum): the absolute 1-center lay
        # strictly inside an edge. The routine now implements the exact
        # Hassin–Tamir absolute-1-center reduction (the manuscript's [mdst]
        # reference) and must match the brute force to round-off.
        Random.seed!(123)
        for n in (5, 6, 7)
            for trial in 1:(n == 7 ? 3 : 10)
                W = rand(n, n)
                W = (W + W') / 2
                for i in 1:n; W[i, i] = 1.0; end
                Γ = trues(n, n); for i in 1:n; Γ[i, i] = false; end
                γ = [-log(W[i, j]) for i in 1:n, j in 1:n]
                T_alg = min_diameter_spanning_tree_bargmann(W, Γ)
                @test sum(T_alg) == 2 * (n - 1)            # n−1 undirected edges
                d_alg, _ = tree_diameter(T_alg, γ)
                @test d_alg ≤ _brute_force_min_diameter(γ, n) + 1e-9
            end
        end
    end

    # --- Theorem 1 primitives (manuscript eqs. 41–46) --------------------------

    @testset "spanning_tree: M_T_thm1 == sqrt of the no-sqrt cost" begin
        # Eq. 38 sqrt-inside-product means
        #   M_thm1(T) = (min_π ∏ √|W|)^{-1} = √[(min_π ∏ |W|)^{-1}].
        # The no-sqrt cost is exp(diameter) under γ = -log W; check the identity
        # against an independent inline computation of that diameter.
        Random.seed!(2026)
        for trial in 1:20
            n = rand(4:8)
            Γ = trues(n, n); for i in 1:n; Γ[i, i] = false; end
            W = rand(n, n) .* 0.8 .+ 0.05  # ensure positive
            W = (W + W') / 2
            for i in 1:n; W[i, i] = 1.0; end
            T = min_diameter_spanning_tree_bargmann(W, Γ)
            γ = [-log(W[i, j]) for i in 1:n, j in 1:n]
            diam, _ = tree_diameter(T, γ)
            M_nosqrt = exp(diam)
            @test isapprox(M_T_thm1(T, W), sqrt(M_nosqrt); atol=1e-10, rtol=1e-10)
        end
    end

    @testset "spanning_tree: m_T returns hop-count diameter + 1" begin
        Random.seed!(2026120812)
        # Star tree on n vertices: diameter (in hops) = 2, so m(T) = 3.
        for n in 4:8
            T_star = falses(n, n)
            for v in 2:n
                T_star[1, v] = true; T_star[v, 1] = true
            end
            @test m_T(T_star) == 3
        end
        # Path tree on n vertices: diameter = n-1, so m(T) = n.
        for n in 3:7
            T_path = falses(n, n)
            for v in 1:n-1
                T_path[v, v+1] = true; T_path[v+1, v] = true
            end
            @test m_T(T_path) == n
        end
    end

    @testset "estimators: V_delta_thm1 term-by-term (pure-state, indep. noise)" begin
        Random.seed!(2026120813)
        # Sanity check: at ε=0, K=0, V(δ) = (1/(2δ^{3/2}) + 1/(4δ) + (M²/(2δ))) σ²/N
        # (since (M/√δ)² = M²/δ, and the (1/2) coefficient gives M²/(2δ)).
        δ = 0.05; M = 12.0; m = 3; σ = 0.2; N = 10_000
        V_actual = V_delta_thm1(δ, M, m, σ, N)
        V_expected = (1/(2 * δ^1.5) + 1/(4δ) + M^2 / (2δ)) * (σ^2 / N)
        @test isapprox(V_actual, V_expected; rtol=1e-12)

        # ε > 0 piece adds (4/√δ + 4m·M/√δ)·ε.
        ε = 0.01
        V_eps_actual = V_delta_thm1(δ, M, m, σ, N; ε=ε)
        V_eps_expected = V_expected + (4/sqrt(δ) + 4m * M/sqrt(δ)) * ε
        @test isapprox(V_eps_actual, V_eps_expected; rtol=1e-12)
    end

    @testset "estimators: K_delta_thm1 matches eq. 42 literally" begin
        Random.seed!(2026120814)
        # K(δ) = √( ((M/√δ)·4m·ε + (1/2)(M/√δ)²·σ²/N) · (1/(4δ)·σ²/N) )
        δ = 0.05; M = 12.0; m = 3; σ = 0.2; N = 10_000
        for ε in [0.0, 0.005, 0.02]
            MoS = M / sqrt(δ)
            inner_a = MoS * 4 * m * ε + 0.5 * MoS^2 * (σ^2 / N)
            inner_b = (1 / (4δ)) * (σ^2 / N)
            K_expected = sqrt(inner_a * inner_b)
            @test isapprox(K_delta_thm1(δ, M, m, σ, N; ε=ε), K_expected; rtol=1e-12)
        end
    end

    @testset "estimators: frobenius_mse_bound_thm1 (eq. 40) structure" begin
        Random.seed!(2026120815)
        # At δ = δ_min the truncation term n(δ)·δ vanishes (n_δ = 0), so the
        # bound collapses to n² · V(δ) with V from V_delta_thm1.
        n = 5; M = 12.0; m_t = 3; σ = 0.2; N = 10_000; δ = 0.05
        b = frobenius_mse_bound_thm1(n, 0, δ, M, m_t, σ, N)
        @test isapprox(b, n^2 * V_delta_thm1(δ, M, m_t, σ, N); rtol=1e-12)
        @test b > 0 && isfinite(b)

        # The truncation term adds exactly n_δ·δ on top of n²·V(δ).
        n_δ = 3
        b_trunc = frobenius_mse_bound_thm1(n, n_δ, δ, M, m_t, σ, N)
        @test isapprox(b_trunc, b + n_δ * δ; rtol=1e-12)

        # ε > 0 (pseudopurity) can only inflate the bound.
        @test frobenius_mse_bound_thm1(n, 0, δ, M, m_t, σ, N; ε=0.05) > b
    end

    @testset "projection: project_gram produces a valid Gram matrix" begin
        Random.seed!(7)
        for _ in 1:10
            n = 6
            # Perturb a real Gram matrix with noise, then project.
            G, _ = random_gram_matrix(n, 4)
            Ĝ = G + 0.1 * randn(ComplexF64, n, n)
            Ĝ = 0.5 * (Ĝ + Ĝ')
            G_proj, iters, conv = project_gram(Ĝ; maxiter=500, tol=1e-12)
            @test conv
            @test is_valid_gram(G_proj; tol=1e-7)
            # Contraction: projection does not increase distance to true G.
            @test norm(G_proj - G) ≤ norm(Ĝ - G) + 1e-8
        end
    end

    @testset "reconstruction: B† B = Ĝ after eigendecomposition" begin
        Random.seed!(11)
        for _ in 1:10
            n, d = 6, 4
            G, _ = random_gram_matrix(n, d)
            B = reconstruct_states(G, d)
            @test size(B) == (d, n)
            @test norm(B' * B - G) < 1e-8
        end
    end

    @testset "reconstruction: Cholesky reproduces G" begin
        Random.seed!(13)
        for _ in 1:5
            n = 5
            # Full-rank Gram: use n states in ℂ^n.
            G, _ = random_gram_matrix(n, n)
            # Add a tiny ridge to guarantee positive definiteness.
            Gp = G + 1e-8 * I
            U = reconstruct_cholesky(Gp)
            @test norm(U' * U - Gp) < 1e-6
        end
    end

    @testset "reconstruction: Powers–Størmer inequality holds" begin
        Random.seed!(17)
        for _ in 1:20
            n = 5
            G1, _ = random_gram_matrix(n, 4)
            G2 = G1 + 0.05 * (randn(ComplexF64, n, n) |> x -> (x + x') / 2)
            G2, _, _ = project_gram(G2; maxiter=500, tol=1e-12)
            sqrtG1 = sqrt(Hermitian(Matrix(G1)))
            sqrtG2 = sqrt(Hermitian(Matrix(G2)))
            lhs = opnorm(sqrtG1 - sqrtG2, 2)
            rhs = powers_stormer_bound(G1, G2)
            @test lhs ≤ rhs + 1e-8
        end
    end

    @testset "reconstruction: align_unitary achieves equality up to R" begin
        Random.seed!(19)
        for _ in 1:10
            n, d = 6, 4
            G, _ = random_gram_matrix(n, d)
            B = reconstruct_states(G, d)
            R = qr(randn(ComplexF64, d, d)).Q |> Matrix
            B2 = R * B
            R̂, Baligned = align_unitary(B, B2)
            @test norm(Baligned - B2) < 1e-8
        end
    end

    @testset "Phase-1 plan: plan_required_cycles + decoupled reconstruct_gram" begin
        Random.seed!(2026120816)
        # The two-phase boundary made explicit: phase 1 (plan_required_cycles)
        # turns pairwise estimates into the spanning tree + the exact list of
        # cycles to measure; phase 2 (reconstruct_gram) consumes those cycle
        # measurements. Chain Gram ⇒ MDST is the path ⇒ cycles up to order n.
        n = 5; s2 = 1.12
        Ψ = zeros(ComplexF64, n, n)
        for j in 1:n, k in 1:n; Ψ[k, j] = exp(-(k - j)^2 / (2 * s2)); end
        for j in 1:n; Ψ[:, j] ./= norm(Ψ[:, j]); end
        G = Ψ' * Ψ
        B2 = [abs2(G[i, j]) for i in 1:n, j in 1:n]          # exact order-2

        plan = plan_required_cycles(B2; δ=0.0)
        # The plan's cycles == required_paths on the same (Γ,T), each tagged with
        # its true order = tree-path length.
        @test Set(c.edge for c in plan.cycles) ==
              Set(e for (e, _) in required_paths(plan.Γ, plan.T))
        for c in plan.cycles
            @test c.order == length(c.path)
            @test c.order == length(tree_path(plan.T, c.edge[1], c.edge[2]))
        end
        @test maximum(c.order for c in plan.cycles) > 3      # chain ⇒ high-order cycle

        # Decoupled flow: measure each planned B_π (exactly here = noiseless limit),
        # then reconstruct. The plan's (Γ,T) and reconstruct_gram's (recomputed
        # from B2,δ) coincide, so the Bpath keyed by the plan is exactly what
        # reconstruct_gram needs — Ĝ recovers G up to the tree gauge.
        Bpath = Dict(c.edge => bargmann_invariant(G, c.path) for c in plan.cycles)
        rec = reconstruct_gram(B2, Bpath, 0.0)
        @test rec.T == plan.T
        @test norm(rec.Ĝ - regauge_to_tree(G, rec.T)) < 1e-8
    end

    @testset "protocol: δ-cutoff + exact reconstruction" begin
        # Supplier-agnostic protocol (protocol.jl) on EXACT Bargmann inputs —
        # no sampling. (a) δ = 0 keeps the complete graph and reproduces G in
        # the tree gauge to machine precision; (b) a threshold strictly between
        # the two smallest |B_{ij}| removes exactly the weakest edge, which
        # stays 0 in Ĝ.
        Random.seed!(515)
        n, d = 5, 25              # d ≫ n → weak overlaps, comfortably PSD after
                                  # zeroing the weakest edge (projection ≈ identity)
        G, _ = random_gram_matrix(n, d)
        B2 = Float64[abs2(G[i, j]) for i in 1:n, j in 1:n]    # exact B_{ij}

        # (a) δ = 0: complete graph, n(δ) = 0, exact reconstruction.
        Γ, n_removed = protocol_graph(B2, 0.0)
        @test n_removed == 0
        @test all(Γ[i, j] == (i != j) for i in 1:n, j in 1:n)
        T = protocol_tree(Γ, B2)
        Bpath = Dict{Tuple{Int, Int}, ComplexF64}()
        for ((i, j), path) in required_paths(Γ, T)
            @test path[1] == i && path[end] == j
            Bpath[(i, j)] = bargmann_invariant(G, path)        # exact B_{π(i,j)}
        end
        res = reconstruct_gram(B2, Bpath, 0.0)
        @test res.T == T && res.Γ == Γ && res.n_removed == 0
        @test norm(res.Ĝ - regauge_to_tree(G, res.T)) < 1e-8

        # (b) δ strictly between the two smallest |B_{ij}|: exactly one edge
        # removed; Γ loses it; the assembled entry is 0 (the projection leaves
        # the exactly-PSD assembled matrix unchanged up to round-off).
        offdiag = sort([(B2[i, j], (i, j)) for i in 1:n for j in (i+1):n])
        Bmin, (imin, jmin) = offdiag[1]
        δ = 0.5 * (Bmin + offdiag[2][1])
        Γδ, nremδ = protocol_graph(B2, δ)
        @test nremδ == 1
        @test !Γδ[imin, jmin] && !Γδ[jmin, imin]
        Tδ = protocol_tree(Γδ, B2)
        Bpathδ = Dict{Tuple{Int, Int}, ComplexF64}(
            (i, j) => bargmann_invariant(G, path)
            for ((i, j), path) in required_paths(Γδ, Tδ))
        resδ = reconstruct_gram(B2, Bpathδ, δ)
        @test resδ.n_removed == 1
        @test abs(resδ.Ĝ[imin, jmin]) < 1e-8
        # All surviving entries still match the (re-gauged) truth.
        Gδ_gauged = regauge_to_tree(G, resδ.T)
        @test all(abs(resδ.Ĝ[i, j] - Gδ_gauged[i, j]) < 1e-8
                  for i in 1:n for j in (i+1):n if Γδ[i, j])
    end

    @testset "protocol: synthetic MSE obeys Theorem 1 bound (eq. 40–42)" begin
        # ONE-DIRECTIONAL validation of Theorem 1 (`th:main-MSE` of
        # eqs. 44–46 of the manuscript): under the
        # manuscript's own estimator model — an unbiased B̂_π per invariant with
        # Var(B̂_π) = σ²/N ("We assume the variance is bounded by σ²/N",
        # the manuscript) — the Monte-Carlo mean squared FROBENIUS error of
        # the supplier-agnostic protocol must lie below the Theorem-1 RHS
        #
        #     E‖G − Ĝ‖²₂ ≤ n(δ)·δ + n²·V(δ),
        #
        # where ‖·‖₂ is Frobenius (E‖G−Ĝ‖²₂ = Σ_ij E|G_ij−Ĝ_ij|², the
        # bias-variance display of the manuscript). Pure states → ε = 0
        # (ε-pieces of eq. 41 drop); fresh independent noise per path → the
        # Cauchy–Schwarz covariance term K(δ) (eq. 42) drops. THIS testset is
        # where the suite's error tolerances are anchored to the manuscript.
        Random.seed!(20260611)
        n, d = 5, 3
        G, _ = random_gram_matrix(n, d)
        σ, N = 0.5, 10^4              # explicit estimator-model parameters

        # Noiseless protocol quantities entering the bound: δ_min (eq:deltamin,
        # eq. 37), the MDST T₀, M(T₀) (eq. 38, sqrt-inside-product), m(T₀)
        # (hop diameter + 1, eq. 41). We run the protocol at threshold δ = 0;
        # since every true B_ij ≥ δ_min, the surviving edge set is the same as at
        # δ = δ_min, where n(δ) = 0 — so the bound n²·V(δ_min) applies.
        B2x = Float64[i == j ? 1.0 : abs2(G[i, j]) for i in 1:n, j in 1:n]
        δmin = minimum(B2x[i, j] for i in 1:n for j in (i+1):n)
        @test δmin > 0.01             # instance is well-conditioned (seeded)
        Γ0, nrem0 = protocol_graph(B2x, 0.0)
        @test nrem0 == 0
        T0 = protocol_tree(Γ0, B2x)
        M0 = M_T_thm1(T0, B2x)
        m0 = m_T(T0)
        bound = frobenius_mse_bound_thm1(n, 0, δmin, M0, m0, σ, N)   # eq. 40

        # Monte-Carlo: B̂_ij = B_ij + (σ/√N)·Z with real Z (B_ij = |G_ij|² ∈ ℝ),
        # B̂_π = B_π + (σ/√N)·Z with Z ∼ CN(0,1) — exactly the Theorem-1 model.
        # Each trial's error is taken against the tree-gauge-matched truth
        # `regauge_to_tree(G, result.T)` of that trial's own tree, which is the
        # quantity the protocol estimates; the tree is empirically stable at this
        # N (counted below), so M(T₀), m(T₀) parametrise the bound.
        trials = 2000
        acc = 0.0
        same_tree = 0
        for _ in 1:trials
            B̂2 = Matrix{Float64}(I, n, n)
            for i in 1:n, j in (i+1):n
                b = real(simulate_bargmann_estimate(B2x[i, j], σ, N;
                                                    complex_noise=false))
                B̂2[i, j] = b; B̂2[j, i] = b
            end
            Γt, _ = protocol_graph(B̂2, 0.0)
            Tt = protocol_tree(Γt, abs.(B̂2))
            Bpath = Dict{Tuple{Int, Int}, ComplexF64}()
            for ((i, j), path) in required_paths(Γt, Tt)
                Bpath[(i, j)] = simulate_bargmann_estimate(
                    bargmann_invariant(G, path), σ, N)
            end
            res = reconstruct_gram(B̂2, Bpath, 0.0)
            acc += norm(res.Ĝ - regauge_to_tree(G, res.T))^2
            same_tree += (res.T == T0)
        end
        mse = acc / trials
        @test same_tree ≥ 0.95 * trials      # noisy MDST ≈ noiseless MDST T₀
        # The Theorem-1 assertion (one-directional; observed mse ≈ bound/54 —
        # the bound's worst-case per-entry substitutions B_ij → δ, |B_π| → √δ/M
        # make it loose on typical Gram matrices):
        @test mse ≤ bound
        # Non-vacuity guard: the bound is finite and within 3 orders of magnitude
        # of the empirical MSE for this well-conditioned instance.
        @test bound < 1e3 * mse
    end

end
