"""
    gaussian_sampler_PNRD(; input::GaussianInput, interferometer = nothing, mean_n = input.n,
                          nsamples = 1000, burn_in = 200, thinning = 10, max_tries = 10^6,
                          progress = false)
    gaussian_sampler_PNRD(V::AbstractMatrix, R::AbstractVector; mean_n = nothing, kwargs...)

Sample Gaussian boson sampling with photon-number-resolving detectors, with the
Metropolis independence sampler of Bulmer et al.

The state is `input`, sent through `interferometer` (an [`Interferometer`](@ref) or a
matrix, unitary or lossy) if one is given; or directly the covariance matrix `V` and
displacement `R` (xxpp order, ħ = 2; see the "Gaussian states" docs page). If `mean_n` is
an integer, the samples are post-selected on that total photon number; with `nothing`,
they are not.

The state is split into a pure part and classical noise, ``V = T + W`` (Williamson
decomposition). Each proposal draws a displacement from the noise, then a photon pattern
from independent Poisson pairs and singles, and is accepted or rejected against the exact
pure-state probability. The chain runs `burn_in + nsamples * thinning` steps; after the
burn-in, every `thinning`-th state is returned, repeats included, so the result is a
vector of `nsamples` photon-count patterns.

Proposals are drawn until one has `mean_n` photons, at most `max_tries` times per step.
A pure state without displacement only gives even photon numbers, so an odd `mean_n` is
an error.

!!! compat "Deprecated keyword"
    `thinning_rate` is deprecated: use `thinning`. Before version 1.2 the sampler returned
    the chain states from `burn_in` to `burn_in + thinning_rate`, without thinning.

!!! note "Reference"
    [The Boundary for Quantum Advantage in Gaussian Boson Sampling](https://arxiv.org/abs/2108.01622)
"""
function gaussian_sampler_PNRD(; input::GaussianInput, interferometer = nothing,
                               mean_n = input.n, kwargs...)
    V, R = xxpp_state(input)
    if interferometer !== nothing
        V, R = apply_interferometer(V, R, transfer_matrix(interferometer, input.m))
    end
    return gaussian_sampler_PNRD(V, R; mean_n, kwargs...)
end

function gaussian_sampler_PNRD(V::AbstractMatrix, R::AbstractVector; mean_n = nothing,
                               nsamples::Integer = 1000, burn_in::Integer = 200,
                               thinning::Integer = 10, thinning_rate = nothing,
                               max_tries::Integer = 10^6, progress::Bool = false)
    if thinning_rate !== nothing
        Base.depwarn("`thinning_rate` is deprecated, use `thinning`: every `thinning`-th " *
                     "state of the chain is returned", :gaussian_sampler_PNRD)
        thinning = thinning_rate
    end
    @argcheck nsamples >= 1 && burn_in >= 0 && thinning >= 1 && max_tries >= 1
    m = div(LinearAlgebra.checksquare(V), 2)
    @argcheck length(R) == 2m "V and R must describe the same number of modes"
    # V = T + W: pure part T and classical noise W = sqrtW sqrtWᵀ
    T, sqrtW, B, Qinv, noise = pure_part_and_noise(V)
    R = Vector{Float64}(R)
    if mean_n !== nothing
        @argcheck mean_n >= 0 "mean_n must be a nonnegative integer or nothing"
        if isodd(mean_n) && all(<(1e-12), noise) && all(iszero, R)
            throw(ArgumentError("a pure Gaussian state without displacement only gives even " *
                                "photon numbers, so mean_n = $mean_n can never be observed"))
        end
    end

    # pure part: p(n | α) = exp(-βᵀQ⁻¹β̄/2) |lhaf(B_n with diagonal γ_n)|² / (n! √det Q),
    # with B the upper-left block of A, β = (α, ᾱ) and γ the first half of Q⁻¹β̄
    Q = husimiQ_matrix(T)
    B2 = abs2.(B)
    sqrt_detQ = sqrt(real(det(Q)))

    with_diagonal(M, counts, d) = begin
        Mn = duplicate_row_col(M, counts)
        dn = duplicate_row_col(d, counts)
        for i in eachindex(dn)
            Mn[i, i] = dn[i]
        end
        Mn
    end

    # One proposal, with the ratio (target / proposal) used by the Metropolis step.
    # The proposal is q(n | α) ∝ exp(-Σ|γ|²) lhaf(|B|²_n with diagonal |γ|²_n) / n!:
    # independent Poisson numbers of pairs (rates |B_jk|², |B_jj|²/2) and of singles
    # (rates |γ_j|²). Constant factors cancel in the acceptance ratio.
    # (no variable of the enclosing function is assigned in here: Julia closures would
    # share it)
    function propose()
        for _ in 1:max_tries
            α = complex_displacement(R + sqrtW * randn(2m))
            β = vcat(α, conj(α))
            γ = (Qinv * conj(β))[1:m]
            G = abs2.(γ)
            local n = [rand(Poisson(g)) for g in G]
            for j in 1:m
                n[j] += 2 * rand(Poisson(B2[j, j] / 2))
                for k in j+1:m
                    c = rand(Poisson(B2[j, k]))
                    n[j] += c
                    n[k] += c
                end
            end
            mean_n === nothing || sum(n) == mean_n || continue

            prefactor = real(exp(-(transpose(β) * Qinv * conj(β)) / 2)) / sqrt_detQ
            target = prefactor * abs2(hafnian(with_diagonal(B, n, γ); loop = true))
            proposal = exp(-sum(G)) * real(hafnian(with_diagonal(B2, n, G); loop = true))
            return n, target / proposal
        end
        error("no proposal with $mean_n photons in $max_tries draws; " *
              "is mean_n far from the state's mean photon number?")
    end

    return independence_chain(propose, nsamples, burn_in, thinning, progress)
end

"""
    transfer_matrix(interferometer, m::Int)

The ``m × m`` matrix taking the `m` input modes of a Gaussian state to its `m` output
modes: the interferometer matrix itself, or for a lossy interferometer described by a
``2m × 2m`` virtual unitary (physical modes first), its upper-left block.
"""
function transfer_matrix(interf::Interferometer, m::Int)
    U = interf.U
    size(U) == (m, m) && return U
    size(U) == (2m, 2m) && return U[1:m, 1:m]
    throw(ArgumentError("the interferometer acts on $(size(U, 1)) modes, the state has $m"))
end

transfer_matrix(U::AbstractMatrix, m::Int) = (@argcheck size(U) == (m, m); U)

"""
    gaussian_sampler_threshold(; input::GaussianInput, interferometer = nothing,
                               mean_click = input.n, nsamples = 1000, burn_in = 200,
                               thinning = 10, max_tries = 10^6, progress = false)
    gaussian_sampler_threshold(V::AbstractMatrix, R::AbstractVector; mean_click = nothing,
                               kwargs...)

Sample Gaussian boson sampling with threshold (click) detectors, with a Metropolis
independence sampler built like [`gaussian_sampler_PNRD`](@ref).

The state is `input`, sent through `interferometer` (an [`Interferometer`](@ref) or a
matrix, unitary or lossy) if one is given; or directly the covariance matrix `V` and
displacement `R` (xxpp order, ħ = 2; see the "Gaussian states" docs page). If
`mean_click` is an integer, the samples are post-selected on that number of clicks; with
`nothing`, they are not. Each sample is a vector of 0s and 1s, one per mode.

The state is split into a pure part and classical noise, ``V = T + W``. Each proposal
draws a displacement ``R_ξ`` from the noise, then photons from independent Poisson pairs
and singles, and records which modes received any. The proposal's click probability is
known exactly (the probability that a set of modes stays dark is an exponential of the
Poisson rates); the target is the exact click probability of the pure state displaced by
``R_ξ`` ([`gbs_click_probability`](@ref)). The chain runs `burn_in + nsamples * thinning`
steps and returns every `thinning`-th state after the burn-in, repeats included.

Both probabilities are sums over the subsets of the clicked modes, so a step costs
``O(2^k)`` determinants for ``k`` clicks.

!!! compat "Version 1.2"
    This sampler replaces `gaussian_sampler_treshold`, now deprecated, which ignored the
    interferometer, returned only the accepted moves of a window of the chain, and
    default-selected one click.

!!! note "Reference"
    [The Boundary for Quantum Advantage in Gaussian Boson Sampling](https://arxiv.org/abs/2108.01622)
"""
function gaussian_sampler_threshold(; input::GaussianInput, interferometer = nothing,
                                    mean_click = input.n, kwargs...)
    V, R = xxpp_state(input)
    if interferometer !== nothing
        V, R = apply_interferometer(V, R, transfer_matrix(interferometer, input.m))
    end
    return gaussian_sampler_threshold(V, R; mean_click, kwargs...)
end

function gaussian_sampler_threshold(V::AbstractMatrix, R::AbstractVector; mean_click = nothing,
                                    nsamples::Integer = 1000, burn_in::Integer = 200,
                                    thinning::Integer = 10, thinning_rate = nothing,
                                    max_tries::Integer = 10^6, progress::Bool = false)
    if thinning_rate !== nothing
        Base.depwarn("`thinning_rate` is deprecated, use `thinning`: every `thinning`-th " *
                     "state of the chain is returned", :gaussian_sampler_threshold)
        thinning = thinning_rate
    end
    @argcheck nsamples >= 1 && burn_in >= 0 && thinning >= 1 && max_tries >= 1
    m = div(LinearAlgebra.checksquare(V), 2)
    @argcheck length(R) == 2m "V and R must describe the same number of modes"
    mean_click === nothing || @argcheck 0 <= mean_click <= m "mean_click must be between 0 and the number of modes ($m), or nothing"
    T, sqrtW, B, Qinv, _ = pure_part_and_noise(V)
    R = Vector{Float64}(R)
    B2 = abs2.(B)
    pair_rates = [B2[j, k] for j in 1:m for k in j+1:m]
    total_pair_rate = sum(pair_rates; init = 0.0)

    # Proposal at fixed displacement: the probability that the modes Z all stay dark is
    # exp(-(rates of the singles and pairs touching Z)).
    function dark_rate(Z, G)
        r = sum(G[j] + B2[j, j] / 2 for j in Z; init = 0.0)
        untouched = sum(B2[j, k] for j in 1:m for k in j+1:m if !(j in Z) && !(k in Z); init = 0.0)
        return r + total_pair_rate - untouched
    end
    function proposal_click_probability(c, G)
        on = findall(==(1), c)
        off = findall(==(0), c)
        return sum((-1)^length(S) * exp(-dark_rate(vcat(off, S), G)) for S in powerset(on))
    end

    function propose()
        for _ in 1:max_tries
            Rξ = R + sqrtW * randn(2m)
            α = complex_displacement(Rξ)
            γ = (Qinv * conj(vcat(α, conj(α))))[1:m]
            G = abs2.(γ)
            local lit = [rand(Poisson(g)) > 0 for g in G]
            for j in 1:m
                lit[j] |= rand(Poisson(B2[j, j] / 2)) > 0
                for k in j+1:m
                    if rand(Poisson(B2[j, k])) > 0
                        lit[j] = lit[k] = true
                    end
                end
            end
            mean_click === nothing || count(lit) == mean_click || continue
            c = Int.(lit)
            target = max(gbs_click_probability(T, Rξ, c), 0.0)
            return c, target / proposal_click_probability(c, G)
        end
        error("no proposal with $mean_click clicks in $max_tries draws; " *
              "is mean_click far from the state's mean number of clicks?")
    end

    return independence_chain(propose, nsamples, burn_in, thinning, progress)
end

@deprecate gaussian_sampler_treshold(args...; kwargs...) gaussian_sampler_threshold(args...; kwargs...)

"""
    pure_part_and_noise(V)

For the covariance matrix `V` (xxpp, ħ = 2), the pure part `T` and a square root
`sqrtW` of the classical noise in ``V = T + W`` (Williamson decomposition; ``V`` is the
pure state ``T`` with a random displacement of covariance ``W = sqrtW sqrtW^T``), the
upper-left block `B` of `A_mat(T)`, symmetrised, the inverse Husimi covariance of `T` and
the noise per symplectic mode.
"""
function pure_part_and_noise(V::AbstractMatrix)
    V = Matrix{Float64}((V + transpose(V)) / 2)
    m = div(LinearAlgebra.checksquare(V), 2)
    D, S = williamson_decomp(V)
    noise = max.(diag(D) .- 1, 0)
    T = S * transpose(S)
    sqrtW = S * Diagonal(sqrt.(noise))
    A = A_mat(T)
    B = (A[1:m, 1:m] + transpose(A[1:m, 1:m])) / 2
    return T, sqrtW, B, inv(husimiQ_matrix(T)), noise
end

"""
    independence_chain(propose, nsamples, burn_in, thinning, progress)

Metropolis independence chain: `propose()` returns a state and its weight (target over
proposal probability, up to constants); a new state is accepted with probability
``\\min(1, w_\\text{new} / w)``. Runs `burn_in + nsamples * thinning` steps and returns every
`thinning`-th state after the burn-in.
"""
function independence_chain(propose, nsamples, burn_in, thinning, progress)
    state, weight = propose()
    samples = Vector{typeof(state)}(undef, nsamples)
    steps = burn_in + nsamples * thinning
    for step in (progress ? ProgressBar(1:steps) : 1:steps)
        new_state, new_weight = propose()
        if weight <= 0 || rand() * weight <= new_weight
            state, weight = new_state, new_weight
        end
        if step > burn_in && (step - burn_in) % thinning == 0
            samples[(step - burn_in) ÷ thinning] = copy(state)
        end
    end
    return samples
end

"""
    gaussian_sampler(ev::GaussianEvent; nsamples = 1000, burn_in = 200, thinning = nothing,
                     mean_val = nothing, kwargs...)

Sample the Gaussian boson sampling experiment `ev`: its input state, sent through its
interferometer, measured with photon-number-resolving detectors (`FockSample`, see
[`gaussian_sampler_PNRD`](@ref), post-selected on `mean_val` photons, by default the
number of input modes holding a Gaussian state) or threshold detectors
(`ThresholdDetection`, see [`gaussian_sampler_threshold`](@ref), post-selected on
`mean_val` clicks, by default the same number). `mean_val = nothing` turns the
post-selection off. `thinning` defaults to 10.
"""
function gaussian_sampler(ev::GaussianEvent{TIn,TOut}; nsamples=Int(1e3), burn_in=200, thinning=nothing, thinning_rate=nothing, mean_val=nothing, kwargs...) where {TIn<:Gaussian, TOut<:Union{FockSample,ThresholdDetection}}

    if TOut == FockSample
        mean_n = mean_val === nothing ? ev.input_state.n : mean_val
        return gaussian_sampler_PNRD(input=ev.input_state, interferometer=ev.interferometer, nsamples=nsamples, burn_in=burn_in, thinning=something(thinning, 10), thinning_rate=thinning_rate, mean_n=mean_n, kwargs...)
    elseif TOut == ThresholdDetection
        mean_click = mean_val === nothing ? ev.input_state.n : mean_val
        return gaussian_sampler_threshold(input=ev.input_state, interferometer=ev.interferometer, nsamples=nsamples, burn_in=burn_in, thinning=something(thinning, 10), thinning_rate=thinning_rate, mean_click=mean_click, kwargs...)
    else
        error("Measurement ", TOut, " not implemented")
    end

end
