# End-to-end physical Gram-matrix tomography: drivers that connect an
# estimator of Bargmann invariants (correlator or Fourier) to the protocol of
# protocol.jl (δ cutoff → minimum-diameter spanning tree → assembly →
# projection).
#
# - `physical_tomography_from_samples`: correlator route on given samples.
# - `physical_tomography_from_experiment`: the same on measured samples, with
#   input checks.
# - `physical_tomography_one_shot`: simulate one correlator experiment, then
#   reconstruct (orders ≤ 3 only).
# - `physical_tomography_hybrid`: one correlator experiment, plus one Fourier
#   experiment per tree path of order > 3.
# - `physical_tomography_fourier`: one Fourier experiment per pair and per
#   required path, any order.
# - `physical_tomography`: front door that selects the order-2 estimator.
#
# The simulating drivers use the true Gram matrix only to draw samples; the
# reconstruction never reads it. The result matches the truth up to the
# diagonal gauge of the spanning tree: compare with
# `regauge_to_tree(G, result.T)`.
#
# On real hardware the reconstruction assumes that the interferometer is
# exactly the `U` passed in and that the Gram matrix does not drift during the
# acquisition. Neither is checked, and the Theorem 1 bound covers only the
# statistical (finite-sample) error. Loss, multiphoton emission and dark
# counts also fall outside the pure-state model.

"""
    physical_tomography_from_samples(n, U, samples; δ=0.0, long_path_supplier=nothing)
        -> (; Ĝ, b2_clamped, B3_hat, T, Γ, n_removed)

Reconstruct the Gram matrix of `n` photons from `samples` (occupation vectors of
length `m`) of one experiment through the interferometer `U` (rows are inputs),
with the photons in the first `n` modes. Drawing samples once and passing
`samples[1:N]` for several `N` is a cheap way to study the scaling with `N`.

1. Order-2 inversion (`one_shot_bargmann_order_2`) gives `|G[k, l]|²` for every
   pair.
2. The δ cutoff and the minimum-diameter spanning tree `T` (`protocol_graph`,
   `protocol_tree`).
3. Each remaining non-tree edge needs the invariant along its tree path. A
   triangle comes from the order-3 inversion on the same samples. A longer path
   is passed to `long_path_supplier(i, j, path)`, which must return the complex
   `B_π`; without a supplier, a path of more than 3 vertices is an error, so the
   correlator route alone handles only trees of hop diameter at most 2.
4. Assembly and projection (`reconstruct_gram`).

`b2_clamped` holds the order-2 magnitudes used downstream, clamped to
`[1e-8, 1]`; `B3_hat` is empty when no triangle is needed.

!!! warning "Measured samples"
    For samples from a real device, see `physical_tomography_from_experiment`:
    the reconstruction assumes `U` is exactly the implemented interferometer and
    the Gram matrix does not drift during the acquisition.
"""
function physical_tomography_from_samples(n::Integer, U::AbstractMatrix,
                                          samples::AbstractVector;
                                          δ::Real = 0.0,
                                          long_path_supplier = nothing)
    # Keep the raw order-2 estimate (unbiased, possibly negative) for the
    # order-3 subtraction; clamp a copy where a positive magnitude is needed
    # (graph weights, square roots). The 1e-8 floor keeps the tree weights
    # -log B finite when a noisy estimate undershoots.
    b2_hat, _, _, _ = one_shot_bargmann_order_2(U, samples, n)
    b2_raw = real.(b2_hat)
    b2_pos = clamp.(b2_raw, 1e-8, 1.0)
    for k in 1:n
        b2_pos[k, k] = 1.0
        b2_raw[k, k] = 1.0
    end

    Γ, _ = protocol_graph(b2_pos, δ)
    T = protocol_tree(Γ, b2_pos)

    reqs = required_paths(Γ, T)
    B3_hat = Dict{NTuple{3, Int}, ComplexF64}()
    if any(r -> length(r[2]) == 3, reqs)
        B3_hat, _, _ = one_shot_bargmann_order_3(U, samples, n, b2_raw)
    end
    Bpath = Dict{Tuple{Int, Int}, ComplexF64}()
    for ((i, j), path) in reqs
        # A non-tree edge never has a 2-vertex tree path.
        if length(path) == 3
            Bpath[(i, j)] = bargmann_invariant_for_triple(B3_hat, path...)
        elseif long_path_supplier !== nothing
            Bpath[(i, j)] = long_path_supplier(i, j, path)
        else
            error("the correlator estimator gives Bargmann invariants of order " *
                  "at most 3, but edge ($i, $j) needs the tree path $path of " *
                  "order $(length(path)). Use the Fourier estimator " *
                  "(physical_tomography_hybrid or physical_tomography_fourier), " *
                  "or pass long_path_supplier.")
        end
    end

    result = reconstruct_gram(b2_pos, Bpath, δ)
    return (; Ĝ = result.Ĝ, b2_clamped = b2_pos, B3_hat = B3_hat,
            T = result.T, Γ = result.Γ, n_removed = result.n_removed)
end

"""
    physical_tomography_from_experiment(U, samples, n; δ=0.0,
                                        long_path_supplier=nothing,
                                        ack_assumptions=false)
        -> (; Ĝ, b2_clamped, B3_hat, T, Γ, n_removed)

Reconstruct the Gram matrix of `n` photons from samples measured on a device.
Checks the inputs, then calls `physical_tomography_from_samples` (correlator
route: hop diameter at most 2 unless `long_path_supplier` is given).

- `U`: the `m × m` interferometer, `m ≥ n`, in the BosonSampling.jl convention:
  `U[j, k]` is the amplitude from input mode `j` to output mode `k`. The
  manuscript writes the transpose.
- `samples`: the `N` outcomes, each an occupation vector of length `m`
  (`samples[t][k]` photons detected in output mode `k` on shot `t`), with one
  photon in each of the first `n` input modes. Every shot must hold exactly `n`
  photons: drop or post-select shots with loss or dark counts first.
- `n`: the number of photons.

!!! warning "Assumptions"
    The reconstruction assumes that `U` is exactly the implemented
    interferometer and that the photons' Gram matrix does not drift during the
    acquisition. Neither is checked, and the Theorem 1 bound covers only the
    statistical error. Pass `ack_assumptions = true` to silence the warning.
"""
function physical_tomography_from_experiment(U::AbstractMatrix,
                                             samples::AbstractVector, n::Integer;
                                             δ::Real = 0.0,
                                             long_path_supplier = nothing,
                                             ack_assumptions::Bool = false)
    m = size(U, 1)
    @argcheck size(U, 2) == m "U must be square"
    @argcheck m ≥ n "the interferometer needs at least n = $n modes"
    @argcheck !isempty(samples) "no samples"
    for (t, s) in enumerate(samples)
        length(s) == m || throw(ArgumentError(
            "sample $t has length $(length(s)), expected m = $m"))
        all(x -> x ≥ 0 && isinteger(x), s) || throw(ArgumentError(
            "sample $t has negative or non-integer occupations"))
        sum(s) == n || throw(ArgumentError(
            "sample $t has $(sum(s)) photons, expected n = $n (drop or " *
            "post-select shots with loss or dark counts first)"))
    end
    ack_assumptions || @warn "physical_tomography_from_experiment assumes that U " *
        "is exactly the implemented interferometer and that the Gram matrix did " *
        "not drift during the acquisition; neither is checked. Pass " *
        "ack_assumptions = true to silence this warning." maxlog = 1
    return physical_tomography_from_samples(n, U, samples; δ = δ,
                                            long_path_supplier = long_path_supplier)
end

"""
    physical_tomography_one_shot(G, U, N; δ=0.0, threaded=false)
        -> (; Ĝ, b2_clamped, B3_hat, T, Γ, n_removed, samples)

Simulate one correlator experiment, `N` samples of the photons with Gram matrix
`G` through `U` (rows are inputs), and reconstruct with
`physical_tomography_from_samples`. Only invariants of order at most 3 are
available, so this errors when the spanning tree has hop diameter above 2.
`threaded = true` splits the draws across threads.
"""
function physical_tomography_one_shot(G::AbstractMatrix, U::AbstractMatrix,
                                      N::Integer; δ::Real = 0.0,
                                      threaded::Bool = false)
    samples = one_shot_sample(G, U, N; threaded = threaded)
    result = physical_tomography_from_samples(size(G, 1), U, samples; δ = δ)
    return (; result..., samples = samples)
end

"""
    physical_tomography_hybrid(G, U, N; δ=0.0, N_fourier=N, threaded=false)
        -> (; Ĝ, b2_clamped, B3_hat, T, Γ, n_removed, samples, fourier_edges)

The cheapest strategy: one correlator experiment (`N` samples through `U`)
gives all order-2 and triangle invariants, and the Fourier estimator
(`N_fourier` samples each) is used only for tree paths of order above 3. On a
tree of hop diameter at most 2 it makes no Fourier call and returns the same
`Ĝ` as `physical_tomography_one_shot`.

`fourier_edges` lists the non-tree edges whose invariant came from the Fourier
estimator; when it is not empty an `@info` message reports them. `threaded`
applies to the correlator draws.
"""
function physical_tomography_hybrid(G::AbstractMatrix, U::AbstractMatrix,
                                    N::Integer; δ::Real = 0.0,
                                    N_fourier::Integer = N,
                                    threaded::Bool = false)
    samples = one_shot_sample(G, U, N; threaded = threaded)

    # One Fourier experiment per long path, on the true states of that path.
    fourier_edges  = Tuple{Int, Int}[]
    fourier_orders = Int[]
    supplier = function (i, j, path)
        push!(fourier_edges, (i, j))
        push!(fourier_orders, length(path))
        return fourier_bargmann_estimate(G[path, path], N_fourier)
    end
    result = physical_tomography_from_samples(size(G, 1), U, samples; δ = δ,
                                              long_path_supplier = supplier)
    if !isempty(fourier_edges)
        @info "physical_tomography_hybrid: $(length(fourier_edges)) tree path(s) " *
              "of order $(sort(unique(fourier_orders))) used the Fourier estimator " *
              "with $N_fourier samples each." fourier_edges
    end
    return (; result..., samples = samples, fourier_edges = fourier_edges)
end

"""
    physical_tomography_fourier(G; N, δ=0.0, threaded=false)
        -> (; Ĝ, T, Γ, n_removed, B2, Bpath)

Simulate Gram-matrix tomography with the Fourier estimator only:

1. one experiment per pair, `B2[i, j] = fourier_bargmann_estimate(G[[i, j], [i, j]], N)`
   (the Hong–Ou–Mandel case, `≈ |G[i, j]|²`);
2. the δ cutoff, spanning tree and required paths;
3. one experiment per required path `π`, `fourier_bargmann_estimate(G[π, π], N)`;
4. assembly and projection (`reconstruct_gram`).

Works for any tree diameter, at the cost of one experiment per pair and per
path. `threaded = true` runs the independent experiments concurrently. Each
experiment is seeded from the global RNG, so a run is reproducible under
`Random.seed!` and gives the same result with and without threads.
"""
function physical_tomography_fourier(G::AbstractMatrix; N::Integer, δ::Real = 0.0,
                                     threaded::Bool = false)
    n = size(G, 1)
    @argcheck size(G, 2) == n "G must be square"

    # Parallelism is across experiments, so each experiment draws serially.
    pairs = [(i, j) for i in 1:n for j in (i + 1):n]
    pair_vals = _run_experiments(threaded,
        [() -> fourier_bargmann_estimate(G[[i, j], [i, j]], N) for (i, j) in pairs])
    B2 = Matrix{ComplexF64}(I, n, n)
    for (p, (i, j)) in enumerate(pairs)
        B2[i, j] = pair_vals[p]
        B2[j, i] = pair_vals[p]
    end
    # |B̂| keeps the tree weights finite when a weak pair undershoots 0.
    B2mag = abs.(B2)
    for i in 1:n
        B2mag[i, i] = 1.0
    end

    Γ, _ = protocol_graph(B2mag, δ)
    T = protocol_tree(Γ, B2mag)
    reqs = required_paths(Γ, T)
    path_vals = _run_experiments(threaded,
        [() -> fourier_bargmann_estimate(G[path, path], N) for (_, path) in reqs])
    Bpath = Dict{Tuple{Int, Int}, ComplexF64}()
    for (p, (edge, _)) in enumerate(reqs)
        Bpath[edge] = path_vals[p]
    end

    # reconstruct_gram recomputes Γ and T from (B2mag, δ); they are
    # deterministic, so Bpath covers exactly its required edges.
    result = reconstruct_gram(B2mag, Bpath, δ)
    return (; Ĝ = result.Ĝ, T = result.T, Γ = result.Γ,
            n_removed = result.n_removed, B2 = B2, Bpath = Bpath)
end

"""
    physical_tomography(G; low_order, N, U=nothing, N_fourier=N, δ=0.0,
                        threaded=false)
        -> (; Ĝ, T, Γ, n_removed, cycles, fourier_edges, low_order)

Simulate physical Gram-matrix tomography of photons with Gram matrix `G`,
choosing how the order-2 invariants (which build the graph and the tree) are
measured:

- `low_order = :one_shot` (needs `U`, rows are inputs): one correlator
  experiment gives every pair and every triangle; the Fourier estimator is used
  only for longer paths (`physical_tomography_hybrid`). The recommended choice.
- `low_order = :fourier`: one Fourier experiment per pair and per path
  (`physical_tomography_fourier`); no `U` needed.

Returns the same named tuple for both: `Ĝ`, the tree `T`, the graph `Γ`,
`n_removed`, the list of `cycles` (`(; edge, path, order)`, as in
`plan_required_cycles`), the edges whose invariant came from the Fourier
estimator, and `low_order`. Call the two drivers directly for their
method-specific outputs.

For an experiment run in two phases (measure the pairs, then the cycles the plan
asks for), use `plan_required_cycles` and `reconstruct_gram` instead.
"""
function physical_tomography(G::AbstractMatrix; low_order::Symbol, N::Integer,
                             U = nothing, N_fourier::Integer = N, δ::Real = 0.0,
                             threaded::Bool = false)
    if low_order === :one_shot
        U === nothing && throw(ArgumentError(
            "physical_tomography(low_order = :one_shot) needs the interferometer U"))
        r = physical_tomography_hybrid(G, U, N; δ = δ, N_fourier = N_fourier,
                                       threaded = threaded)
        cycles = [(; edge = e, path = p, order = length(p))
                  for (e, p) in required_paths(r.Γ, r.T)]
        return (; r.Ĝ, r.T, r.Γ, r.n_removed, cycles,
                fourier_edges = r.fourier_edges, low_order)
    elseif low_order === :fourier
        r = physical_tomography_fourier(G; N = N, δ = δ, threaded = threaded)
        reqs = required_paths(r.Γ, r.T)
        cycles = [(; edge = e, path = p, order = length(p)) for (e, p) in reqs]
        return (; r.Ĝ, r.T, r.Γ, r.n_removed, cycles,
                fourier_edges = [e for (e, _) in reqs], low_order)
    else
        throw(ArgumentError(
            "low_order must be :one_shot or :fourier, got :$low_order"))
    end
end
