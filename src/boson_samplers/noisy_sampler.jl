"""
    noisy_sampler(;input::Input, loss::Real, interf::Interferometer)

Sample partially-distinguishable photons through a lossy interferometer, which
runs (at most) in ``O(n2^m + Poly(n,m))`` time.

Returns the sorted list of the modes where photons are detected, one entry per photon
(the [`Event`](@ref) method returns an occupation vector instead).

Despite its name, `loss` is the probability that each photon is **not** lost (the
transmission): `loss = 1` means no loss. The input must have a one-parameter model of
partial distinguishability, such as [`OneParameterInterpolation`](@ref).

!!! note "Reference"
    [https://arxiv.org/pdf/1907.00022.pdf](https://arxiv.org/pdf/1907.00022.pdf)
"""
function noisy_sampler(;input::Input, loss::Real, interf::Interferometer)

    # Each photon survives with probability `loss`, and each survivor is
    # indistinguishable with probability `distinguishability_param`. Shuffling the
    # photons and taking the first l (then the first i of those) draws both subsets
    # uniformly, also when several photons share an input mode.
    photons = shuffle(fill_arrangement(input.r.state))
    l = rand(Binomial(input.n, loss))
    i = rand(Binomial(l, input.distinguishability_param))
    bosonic_input = mode_occupancy_to_occupancy_vector(photons[1:i], input.m)
    classical_input = mode_occupancy_to_occupancy_vector(photons[(i + 1):l], input.m)

    classical_input = Input{Distinguishable}(ModeOccupation(classical_input))
    bosonic_input = Input{Bosonic}(ModeOccupation(bosonic_input))

    if classical_input.r.state != zeros(input.m)
        classical_output = fill_arrangement(classical_sampler(input=classical_input, interf=interf))
    else
        classical_output = Int[]
    end

    if bosonic_input.r.state != zeros(input.m)
        # cliffords_sampler returns an occupation vector; convert it to a mode list
        bosonic_output = fill_arrangement(cliffords_sampler(input=bosonic_input, interf=interf))
    else
        bosonic_output = Int[]
    end

    return sort(append!(classical_output, bosonic_output))

end

"""
    noisy_sampler(ev::Event{TIn,TOut}, loss::Real; occupancy_vector=true) where {TIn<:InputType, TOut<:FockSample}

Noisy sampler for en [`Event`](@ref).
"""
function noisy_sampler(ev::Event{TIn,TOut}, loss::Real; occupancy_vector=true) where {TIn<:InputType, TOut<:FockSample}
    s = noisy_sampler(input=ev.input_state, loss=loss, interf=ev.interferometer)
    occupancy_vector ? mode_occupancy_to_occupancy_vector(Vector{Int64}(s), ev.input_state.m) : s
end
