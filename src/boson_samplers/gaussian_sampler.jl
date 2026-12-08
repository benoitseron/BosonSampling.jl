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
    V = Matrix{Float64}((V + transpose(V)) / 2)
    R = Vector{Float64}(R)

    # V = T + W: pure part T = S Sᵀ and classical noise W = S (D - I) Sᵀ ≥ 0
    D, S = williamson_decomp(V)
    noise = max.(diag(D) .- 1, 0)
    T = S * transpose(S)
    sqrtW = S * Diagonal(sqrt.(noise))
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
    Qinv = inv(Q)
    A = A_mat(T)
    B = (A[1:m, 1:m] + transpose(A[1:m, 1:m])) / 2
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

    pattern, weight = propose()
    samples = Vector{Vector{Int}}(undef, nsamples)
    steps = burn_in + nsamples * thinning
    for step in (progress ? ProgressBar(1:steps) : 1:steps)
        new_pattern, new_weight = propose()
        # accept with probability min(1, new_weight / weight)
        if weight <= 0 || rand() * weight <= new_weight
            pattern, weight = new_pattern, new_weight
        end
        if step > burn_in && (step - burn_in) % thinning == 0
            samples[(step - burn_in) ÷ thinning] = copy(pattern)
        end
    end
    return samples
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

function gaussian_sampler_treshold(;input::GaussianInput{T}, nsamples=Int(1e3), burn_in=200, thinning_rate=100, mean_click=nothing) where {T<:Gaussian}

    Ri = input.displacement
    V = input.covariance_matrix
    n = div(LinearAlgebra.checksquare(V), 2)
    xx_pp_ordering = vcat([i for i in 1:2:2n-1], [i for i in 2:2:2n])
    V = V[xx_pp_ordering, xx_pp_ordering]
    Ri = Ri[xx_pp_ordering]

    D, S = williamson_decomp(V)
    id = Matrix{eltype(V)}(I, size(V))
    Did = D - id
    for i in 1:size(Did)[1]
        for j in 1:size(Did)[2]
            Did[i,j] < 0 ? Did[i,j] = 0 : nothing
        end
    end

    Tv = S * transpose(S)
    W = S * Did * transpose(S)
    sqrtW = real.(S * sqrt.(Did))

    A = A_mat(Tv)
    Q = husimiQ_matrix(Tv)
    detQ = det(Q)
    B = A[1:n, 1:n]
    B2 = abs.(B).^2

    function sample_R(cov::AbstractMatrix)
        R = cov * rand(MvNormal(Ri, id))
        return R[xx_pp_ordering]
    end

    compute_displacement(R::AbstractVector) = [(R[i]+im*R[i+n])/sqrt(2) for i in 1:n]
    sample_displacement() = compute_displacement(sample_R())

    function sample_pattern()

        R = sample_R(sqrtW)
        displacement = compute_displacement(R)
        G = abs.(displacement).^2
        pattern = [rand(Poisson(g)) for g in G]

        for j in 1:length(displacement)
            pattern[j] += 2 * rand(Poisson(0.5 * B2[j,j]))
            for k in j+1:length(displacement)
                m = rand(Poisson(B2[j,k]))
                pattern[j] += m
                pattern[k] += m
            end
        end

        return pattern, R

    end

    function valid_sampling()

        count = nothing
        photon_pattern = []
        click_modes = []
        R = []
        while count != mean_click
            photon_pattern, R = sample_pattern()
            click_modes = findall(el -> el!=0, photon_pattern)
            count = length(click_modes)
        end

        click_pattern = zeros(Int64, n)
        click_pattern[click_modes] .= 1

        x = zeros(Float64, n)
        for i in click_modes
            d = Pareto(photon_pattern[i], 1)
            x[i] = 1/rand(Pareto(photon_pattern[i],1))
        end
        η = 1 .- x

        Rx = copy(R)
        Vx = copy(V)
        for i in 1:n
            Vx[i,:] *= sqrt(η[i])
            Vx[i+n,:] *= sqrt(η[i])
            Vx[:,i] *= sqrt(η[i])
            Vx[:,i+n] *= sqrt(η[i])
            Vx[i,i] += (1-η[i])
            Vx[i+n,i+n] += (1-η[i])
            Rx[i] *= sqrt(η[i])
            Rx[i+n] *= sqrt(η[i])
        end

        Dx, Sx = williamson_decomp(Vx)
        Tx = Sx * transpose(Sx)

        Didx = Dx - id
        for i in 1:size(Didx)[1]
            for j in 1:size(Didx)[2]
                Didx[i,j] < 0 ? Didx[i,j] = 0 : nothing
            end
        end

        sqrtWx = real.(Sx * sqrt.(Didx))
        Rx .+= sample_R(sqrtWx)

        return click_pattern, R, x, Rx, Tx

    end

    function sampled_probability(pattern, dx, Cx)

        dxn = duplicate_row_col(dx, pattern)
        Cxn = duplicate_row_col(Cx, pattern)
        for i in 1:length(dxn)
            Cxn[i,i] = dxn[i]
        end

        lhaf = hafnian(Cxn, loop=true)
        factor = real.(exp(-0.5 * sum(Cx[:]) - sum(dx)))
        return lhaf * factor

    end

    function target_probability(pattern, displacement, Tx)

        Qx = husimiQ_matrix(Tx)
        Ax = A_mat(Tx)
        Bx = conj(Ax[1:n, n+1:2n])
        γ = displacement - Bx * conj(displacement)

        γn = duplicate_row_col(γ, pattern)
        Bn = duplicate_row_col(Bx, pattern)
        for i in 1:length(γn)
            Bn[i,i] = γn[i]
        end

        lhaf = hafnian(Bn, loop=true)
        arg_exp = -1/2 * (norm(displacement)^2 - dot(conj(displacement), Bx*conj(displacement)))
        factor = abs(exp(arg_exp))^2
        rescale = real(sqrt(det(Qx)))

        return real(factor * lhaf * conj(lhaf) / rescale)

    end

    function apply_loss(x, displacement)

        Cx = copy(B2)
        Gxi = abs.(displacement).^2
        Gx = copy(Gxi)
        η = 1 .- x

        for i in 1:n
            for j in 1:n
                Cx[i,j] *= η[i] * η[j]
                Gx[i] += x[j] * B2[i,j]
            end
            Gx[i] *= η[i]
        end

        return Cx, Gx

    end

    click_pattern, R, x, Rx, Tx = valid_sampling()
    displacement = compute_displacement(R)
    displacement_x = compute_displacement(Rx)
    Cx, dx = apply_loss(x, displacement)
    p_proposal_chain = sampled_probability(click_pattern, dx, Cx)
    p_target_chain = target_probability(click_pattern, displacement_x, Tx)

    chain_pattern_ = [click_pattern]
    pattern_chain = click_pattern
    proposal_ = [p_proposal_chain]
    target_ = [p_target_chain]
    outcomes = Vector{Int8}(undef, nsamples)

    for i in ProgressBar(1:nsamples)

        click_pattern, R, x, Rx, Tx = valid_sampling()
        displacement = compute_displacement(R)
        displacement_x = compute_displacement(Rx)
        Cx, dx = apply_loss(x, displacement)

        p_proposal = sampled_probability(click_pattern, dx, Cx)
        p_target = target_probability(click_pattern, displacement_x, Tx)
        p_accept = min(1, (p_proposal_chain*p_target)/(p_target_chain*p_proposal))

        if rand() <= p_accept
            push!(chain_pattern_, click_pattern)
            p_proposal_chain = p_proposal
            p_target_chain = p_target
            pattern_chain = click_pattern
            outcomes[i] = 1
        else
            push!(chain_pattern_, pattern_chain)
            outcomes[i] = 0
        end

        push!(proposal_, p_proposal)
        push!(target_, p_target)

    end

    res = chain_pattern_[burn_in:burn_in+thinning_rate]
    outcomes = outcomes[burn_in:burn_in+thinning_rate]
    idx = findall(el -> el!=0, outcomes)

    return res[idx]

end

"""
    gaussian_sampler(ev::GaussianEvent; nsamples = 1000, burn_in = 200, thinning = nothing,
                     mean_val = nothing, kwargs...)

Sample the Gaussian boson sampling experiment `ev`: its input state, sent through its
interferometer, measured with photon-number-resolving detectors (`FockSample`, see
[`gaussian_sampler_PNRD`](@ref), post-selected on `mean_val` photons, by default the
number of input modes holding a Gaussian state) or threshold detectors
(`ThresholdDetection`, post-selected on `mean_val` clicks, by default 1).

`thinning` defaults to 10 for photon-number-resolving detectors. The threshold-detector
sampler does not support an interferometer yet, and still returns a window of
`thinning` (default 100) consecutive chain states; see issue #66.
"""
function gaussian_sampler(ev::GaussianEvent{TIn,TOut}; nsamples=Int(1e3), burn_in=200, thinning=nothing, thinning_rate=nothing, mean_val=nothing, kwargs...) where {TIn<:Gaussian, TOut<:Union{FockSample,ThresholdDetection}}

    if TOut == FockSample
        mean_n = mean_val === nothing ? ev.input_state.n : mean_val
        return gaussian_sampler_PNRD(input=ev.input_state, interferometer=ev.interferometer, nsamples=nsamples, burn_in=burn_in, thinning=something(thinning, 10), thinning_rate=thinning_rate, mean_n=mean_n, kwargs...)
    elseif TOut == ThresholdDetection
        ev.interferometer === nothing || throw(ArgumentError("the threshold-detector sampler does not support interferometers yet; see BosonSampling issue #66"))
        if thinning_rate !== nothing
            Base.depwarn("`thinning_rate` is deprecated, use `thinning`", :gaussian_sampler)
            thinning = thinning_rate
        end
        mean_val == nothing ? mean_val = 1 : nothing
        return gaussian_sampler_treshold(input=ev.input_state, nsamples=nsamples, burn_in=burn_in, thinning_rate=something(thinning, 100), mean_click=mean_val)
    else
        error("Measurement ", TOut, " not implemented")
    end

end
