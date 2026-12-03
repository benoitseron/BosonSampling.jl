"""
    classical_sampler(U, n, m)
    classical_sampler(;input::Input, interf::Interferometer)

Sample photons according to the [`Distinguishable`](@ref) case, and return the output
occupation vector. Each photon leaves its input mode `j` independently, to output `k`
with probability ``|U_{jk}|^2`` (rows of `U` are inputs). `classical_sampler(U, n, m)`
sends one photon from each of the first `n` modes; the keyword form uses the input
modes of `input`.
"""
classical_sampler(U, n, m) = _classical_sample(U, 1:n, m)

classical_sampler(;input::Input, interf::Interferometer) =
    _classical_sample(interf.U, fill_arrangement(input.r.state), input.m)

function _classical_sample(U, input_modes, m)

    output_state = zeros(Int,m)
    output_modes = collect(1:m)

    for j in input_modes
        this_output_mode = wsample(output_modes, abs.(U[j,:]) .^2)
        output_state[this_output_mode] += 1
    end

    output_state

end

"""
    classical_sampler(ev::Event{TIn, TOut}; occupancy_vector = true) where {TIn<:InputType, TOut <: FockSample}

Sampler for an `Event`. Note the difference of behaviour if `occupancy_vector = true`.
"""
function classical_sampler(ev::Event{TIn, TOut}; occupancy_vector = true) where {TIn<:InputType, TOut <: FockSample}
    classical_sampler(input = ev.input_state, interf = ev.interferometer)

    
end
