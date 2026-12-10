# Gram-matrix tomography

Partially distinguishable photons are described by the Gram matrix of their internal states,
`G[i, j] = ⟨ψ_i|ψ_j⟩`. The submodule `BosonSampling.GramTomography` reconstructs `G` from
boson-sampling data, following the Gram-matrix tomography protocol of Benoît Seron and
collaborators (manuscript in preparation). The protocol and its conventions are described in
the [API page](../functions/gram_tomography.md); this tutorial walks through it.

The data are Bargmann invariants, products of Gram-matrix entries around a cycle of photons:

    B_π = G[u₁,u₂] G[u₂,u₃] ⋯ G[u_k,u₁]

The order-2 invariants `|G[i, j]|²` give the moduli of the entries, and higher-order invariants
along the paths of a spanning tree give their phases.

```julia
using BosonSampling, LinearAlgebra, Random
using BosonSampling.GramTomography
const GT = BosonSampling.GramTomography
```

The outputs below are from Julia 1.13; random draws can differ on other versions.

## The protocol on exact invariants

Draw four photons whose internal states live in `ℂ²`:

```julia
julia> Random.seed!(1234);

julia> n = 4;

julia> G, Ψ = GT.random_gram_matrix(n, 2);

julia> round.(G, digits = 3)
4×4 Matrix{ComplexF64}:
    1.0+0.0im    -0.483-0.578im   0.843+0.211im  -0.127+0.5im
 -0.483+0.578im     1.0+0.0im    -0.631+0.694im  -0.712-0.603im
  0.843-0.211im  -0.631-0.694im     1.0+0.0im    -0.093+0.863im
 -0.127-0.5im    -0.712+0.603im  -0.093-0.863im     1.0+0.0im
```

The first phase of an experiment measures the order-2 invariants. From them,
`plan_required_cycles` builds the spanning tree of smallest diameter and lists the
higher-order invariants still to measure, one per edge outside the tree:

```julia
julia> B2 = abs2.(G);

julia> plan = plan_required_cycles(B2);

julia> plan.cycles
3-element Vector{@NamedTuple{edge::Tuple{Int64, Int64}, path::Vector{Int64}, order::Int64}}:
 (edge = (1, 2), path = [1, 3, 2], order = 3)
 (edge = (1, 4), path = [1, 3, 2, 4], order = 4)
 (edge = (3, 4), path = [3, 2, 4], order = 3)
```

The second phase measures those invariants. With exact values, `reconstruct_gram` recovers
`G`. Phases can only be fixed relative to the tree, so the result is the Gram matrix of
the same states with one phase per state chosen to make the tree edges real and positive.
`regauge_to_tree` applies the same choice to `G`, and Bargmann invariants are unaffected:

```julia
julia> Bpath = Dict(c.edge => bargmann_invariant(G, c.path) for c in plan.cycles);

julia> rec = reconstruct_gram(B2, Bpath, 0.0);

julia> norm(rec.Ĝ - GT.regauge_to_tree(G, rec.T)) < 1e-12
true

julia> bargmann_invariant(rec.Ĝ, [1, 2, 3]) ≈ bargmann_invariant(G, [1, 2, 3])
true
```

## A simulated experiment

In an experiment the invariants are estimated from samples. Two estimators are available:

- the **correlator** estimator: one experiment through any interferometer gives every
  invariant of order 2 and 3, by linear inversion of the photon-number correlators;
- the **Fourier** estimator: one experiment per invariant, of any order, through the inverse
  Fourier interferometer.

`physical_tomography` simulates the whole procedure. With `low_order = :one_shot` it runs one
correlator experiment through `U` and uses the Fourier estimator only for tree paths longer
than a triangle. Interferometers follow the package convention: rows are inputs.

```julia
julia> U = rand_haar(7);

julia> r = physical_tomography(G; low_order = :one_shot, U = U, N = 200_000);

julia> [c.order for c in r.cycles]
3-element Vector{Int64}:
 3
 3
 3

julia> norm(r.Ĝ - GT.regauge_to_tree(G, r.T))
0.1109686334412834
```

The tree is built from the estimated order-2 invariants, so it can differ from the one of
the exact plan. Here the noisy estimates gave a star, and every invariant came from the single
correlator experiment.

## Measured samples

`physical_tomography_from_experiment` takes the samples of a correlator experiment: one
occupation vector of length `m` per shot, with one photon in each of the first `n` input
modes. Here they are simulated:

```julia
julia> samples = GT.one_shot_sample(G, U, 200_000);

julia> samples[1]
7-element Vector{Int64}:
 0
 1
 1
 0
 1
 1
 0
```

This time the tree needs an invariant of order 4, which the correlator estimator cannot
provide:

```julia
julia> physical_tomography_from_experiment(U, samples, n; ack_assumptions = true)
ERROR: the correlator estimator gives Bargmann invariants of order at most 3, but edge (1, 4) needs the tree path [1, 3, 2, 4] of order 4. Use the Fourier estimator (physical_tomography_hybrid or physical_tomography_fourier), or pass long_path_supplier.
```

Measure it separately and pass it as `long_path_supplier(i, j, path)`, which returns the
invariant along `path`. Here a simulated Fourier experiment stands in for the measurement:

```julia
julia> long = (i, j, path) -> GT.fourier_bargmann_estimate(G[path, path], 200_000);

julia> e = physical_tomography_from_experiment(U, samples, n; long_path_supplier = long,
                                               ack_assumptions = true);

julia> norm(e.Ĝ - GT.regauge_to_tree(G, e.T))
0.02945427374528587
```

The reconstruction assumes that `U` is exactly the implemented interferometer and that the
photons' states do not drift during the acquisition. Neither is checked; without
`ack_assumptions = true` the function warns about it.

Finally, `reconstruct_states` returns state vectors with the reconstructed Gram matrix, up to
a unitary on `ℂ^d`:

```julia
julia> Φ = reconstruct_states(e.Ĝ, 2);

julia> size(Φ)
(2, 4)
```

## Error and number of samples

Theorem 1 of the manuscript bounds the mean squared error `E‖Ĝ − G‖²` (Frobenius norm,
after matching the tree gauge) in terms of the number of samples `N`, the smallest order-2
invariant and the spanning tree; `GramTomography.frobenius_mse_bound_thm1` evaluates it, for
example to choose `N` before an experiment. The figure compares it with the error of the
Fourier route on a random Gram matrix of four photons, averaged over 20 simulated runs for
each `N`:

![Mean squared error of the Fourier route and the Theorem 1 bound](gram_tomography_mse.png)

Both fall as `1/N`. The bound is about 80 times the measured error here: it uses worst-case
estimates of every entry, so it is safe but loose on typical Gram matrices. The script
`docs/publication/gram_tomography/mse_vs_N.jl` reproduces the figure in about half a minute
with several threads.
