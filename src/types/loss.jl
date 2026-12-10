loss_amplitude_to_transmission_amplitude(loss::Real) = sqrt(1-loss^2)

"""
    virtual_interferometer_uniform_loss(real_interf::Matrix, η)
    virtual_interferometer_uniform_loss(real_interf::Interferometer, η)

The ``2m × 2m`` virtual interferometer of a uniformly lossy `m`-mode interferometer: a
beam splitter in front of each physical mode ``i`` sends photons to the environment mode
``m + i``, then the physical interferometer acts on modes ``1, …, m``.

`η` is the transmission **amplitude** of the loss beam splitters, as for the circuit
elements: a photon survives with probability ``η^2``.
"""
function virtual_interferometer_uniform_loss(U::Matrix, η)

    # define a (2m) * (2m) virtual interferometer V

    # connect the remaining branches of the input beam splitters
    # (of course this could be made different but this is the simplest,
    # no thought case)

    m = size(U,1)
    V = Matrix{eltype(U)}(I, (2m, 2m))

    # loss beam splitters
    for i in 1:m
        V *= beam_splitter_modes(in_up = i, in_down = i+m, out_up = i, out_down = m+i, transmission_amplitude = η, n = 2m)
    end

    U_large = Matrix{eltype(U)}(I, (2m, 2m))
    U_large[1:m,1:m] = U
    V *= U_large

    #V = V[1:2m, 1:2m] # disregard virtual mode to connect second input branch of beam splitters
    ############ this must clearly not be good for unitarity

    #V = copy(transpose(V))

    V

end

function virtual_interferometer_uniform_loss(real_interf::Interferometer, η)
    virtual_interferometer_uniform_loss(real_interf.U, η)
end


"""
    virtual_interferometer_general_loss(V::Matrix, W::Matrix, η::AbstractVector{<:Real})

The ``2m × 2m`` virtual interferometer of [`GeneralLossInterferometer`](@ref): the
photons go through `V`, then through one loss beam splitter per mode (mode ``i`` losing
photons to the environment mode ``m + i``, with transmission amplitude `η[i]`), then
through `W`. Its upper-left ``m × m`` block, the physical matrix, is
``V \\operatorname{diag}(η) W``.
"""
function virtual_interferometer_general_loss(V::Matrix, W::Matrix, η::AbstractVector{<:Real})

    m = size(V,1)
    @argcheck size(V) == size(W) == (m, m) && length(η) == m

    T = promote_type(eltype(V), eltype(W), ComplexF64)
    V_large = Matrix{T}(I, 2m, 2m); V_large[1:m, 1:m] = V
    W_large = Matrix{T}(I, 2m, 2m); W_large[1:m, 1:m] = W

    # rows are inputs: the elements apply from left to right
    U_virtual = V_large
    for i in 1:m
        U_virtual *= beam_splitter_modes(in_up = i, in_down = i+m, out_up = i, out_down = m+i, transmission_amplitude = η[i], n = 2m)
    end
    U_virtual *= W_large

    U_virtual

end


"""
    to_lossy(s::Subset)
    to_lossy(s::Subset, m::Int)

Extends a subset of the `m_real` physical modes to `m` modes (by default `2 m_real`), the
extra modes being the environment modes, outside the subset.
"""
function to_lossy(s::Subset, m::Int = 2 * length(s.subset))
    subset = s.subset
    new_subset = zeros(Int, m)
    new_subset[1:length(subset)] .= subset
    Subset(new_subset)
end

"""
    to_lossy(part::Partition)
    to_lossy(part::Partition, m::Int)

Extends a partition of the `m_real` physical modes to `m` modes (by default `2 m_real`):
the environment modes `m_real + 1, …, m` form an extra subset, the last one.
"""
function to_lossy(part::Partition, m::Int = 2 * part.subsets[1].m)

    m_real = part.subsets[1].m

    environment = Subset(last_modes(m - m_real, m))

    new_subsets =  Vector{Subset}()

    for subset in part.subsets
        push!(new_subsets, to_lossy(subset, m))
    end

    push!(new_subsets, environment)

    Partition(new_subsets)

end

"""
    to_lossy(mo::ModeOccupation)
    to_lossy(mo::ModeOccupation, m::Int)

Pads a `ModeOccupation` with empty environment modes, to `m` modes (by default twice as
many).
"""
to_lossy(mo::ModeOccupation, m::Int = 2 * mo.m) = ModeOccupation(to_lossy(mo.state, m))

to_lossy(t::ThresholdModeOccupation, m::Int = 2 * length(t.state)) =
    ThresholdModeOccupation(to_lossy(t.state, m))

function to_lossy(state::Vector{Int}, m::Int = 2 * length(state))

    m >= length(state) || throw(ArgumentError("cannot pad $(length(state)) modes to $m"))
    vcat(state, zeros(eltype(state), m - length(state)))

end

function to_lossy(interf::Interferometer)

    if (LossParameters(typeof(interf)) == IsLossy())
        error("$interf is already a LossyInterferometer")
    else

        U = interf.U
        m = interf.m
        U_lossy = Matrix{eltype(U)}(I, 2 .* size(U))
        U_lossy[1:m,1:m] = U

        return UserDefinedLossyInterferometer(U_lossy)
    end

end

function to_lossy(i::Input{T}, m::Int = 2 * i.m) where {T<:InputType}

    Input{T}(to_lossy(i.r, m), i.n, m, i.G, i.distinguishability_param)

end

function to_lossy!(o::OutputMeasurementType, m::Int = 2 * o.s.m)

    # if StateMeasurement(typeof(output_measurement)) == FockStateMeasurement
    if StateMeasurement(typeof(o)) == FockStateMeasurement()
        o.s = to_lossy(o.s, m)
    else

        error("not implemented")

    end

end

"""
    lossy_target_modes(target_modes::Vector{Int})

Converts a vector of mode occupation into the same concatenated twice. This allows for modes occupied by circuit elements to have their loss mode attributed. For instance, a LossyLine targeting mode 1 with m=2 has

    target_modes = [1,0]
    lossy_target_modes(target_modes) = [1,0,1,0]

"""
function lossy_target_modes(target_modes::Vector{Int})::Vector{Int}

    vcat(target_modes, target_modes)

end

function lossy_target_modes(target_modes::ModeList)

    new_modes = vcat(target_modes.modes, target_modes.modes .+ target_modes.m)
    ModeList(new_modes, 2*target_modes.m)

end


"""
    isa_transmissitivity(η::Real)
    isa_transmissitivity(η::Vector{Real})

Asserts that η is a valid transmissivity.
"""
function isa_transmissitivity(η::Real)
    (0<= η && η <= 1)
end

isa_transmissitivity(η::AbstractVector{<:Real}) = all(isa_transmissitivity, η)

"""
    UniformLossInterferometer <: Interferometer
    UniformLossInterferometer(η::Real, U_physical::Matrix)
    UniformLossInterferometer(η::Real, U_physical::Interferometer)
    UniformLossInterferometer(η::Real, m::Int)

A uniformly lossy interferometer: a loss beam splitter in front of each mode, then the
physical interferometer `U_physical`. The field `U` is the ``2m × 2m`` virtual
interferometer (see [`virtual_interferometer_uniform_loss`](@ref)).

`η` is the transmission **amplitude** of the loss beam splitters, as for the circuit
elements ([`LossyBeamSplitter`](@ref), [`LossyLine`](@ref)): each photon survives with
probability ``η^2``. For a survival probability `p`, use `η = sqrt(p)`.

The last form, `UniformLossInterferometer(η::Real, m::Int)`, samples the physical `m`-mode interferometer from the Haar measure ([`RandHaar`](@ref)).
"""
struct UniformLossInterferometer <: Interferometer
    m_real::Int
    m::Int
    η::Real # transmission amplitude of the loss beam splitters
    U_physical::Union{Matrix{Complex},Nothing} # physical matrix
    U::Union{Matrix{Complex},Nothing} # virtual 2m*2m interferometer

    function UniformLossInterferometer(η::Real, U_physical::Matrix)
        if isa_transmissitivity(η)
            U_virtual = virtual_interferometer_uniform_loss(U_physical, η)
            new(size(U_physical,1), size(U_virtual,1), η, U_physical, U_virtual)
        else
            error("incorrect η")
        end
    end

    UniformLossInterferometer(η::Real, U_physical::Interferometer) = UniformLossInterferometer(η, U_physical.U)

    UniformLossInterferometer(η::Real, m::Int) = UniformLossInterferometer(η, RandHaar(m))

end

LossParameters(::Type{UniformLossInterferometer}) = IsLossy()

"""
    GeneralLossInterferometer <: Interferometer

    GeneralLossInterferometer(η::AbstractVector{<:Real}, V::Matrix, W::Matrix)

Lossy interferometer made of two unitary matrices: the photons go through `V`, then
through one loss beam splitter per mode, then through `W`, so that the physical matrix is
``V \\operatorname{diag}(η) W``. `η[i]` is the transmission **amplitude** of mode `i`: a
photon in that mode survives with probability `η[i]^2`, as for
[`UniformLossInterferometer`](@ref).

The field `U` is the ``2m × 2m`` virtual interferometer (see
[`virtual_interferometer_general_loss`](@ref)) and `U_physical` its upper-left
``m × m`` block.
"""
struct GeneralLossInterferometer <: Interferometer
    m_real::Int
    m::Int
    η::Vector{Real} # transmission amplitudes of the loss beam splitters
    U_physical::Union{Matrix{Complex},Nothing} # physical matrix
    V::Union{Matrix{Complex},Nothing}
    W::Union{Matrix{Complex},Nothing}
    U::Union{Matrix{Complex},Nothing} # virtual 2m*2m interferometer

    function GeneralLossInterferometer(η::AbstractVector{<:Real}, V::Matrix, W::Matrix)
        isa_transmissitivity(η) || throw(ArgumentError("each η[i] must be in [0, 1]"))
        U_virtual = virtual_interferometer_general_loss(V, W, η)
        m = size(V, 1)
        new(m, 2m, Vector{Real}(η), U_virtual[1:m, 1:m], V, W, U_virtual)
    end

end

LossParameters(::Type{GeneralLossInterferometer}) = IsLossy()


struct UserDefinedLossyInterferometer <: Interferometer
    m_real::Int
    m::Int
    η::Union{Real, Vector{Real}, Nothing} #transmissivity of the upfront beamsplitters
    U_physical::Union{Matrix{Complex},Nothing} # physical matrix
    U::Union{Matrix{Complex},Nothing} # virtual 2m*2m interferometer

    function UserDefinedLossyInterferometer(U::Matrix)

        m_real = Int(size(U,1)/2)
        new(m_real, 2*m_real, nothing, U[1:m_real,1:m_real], U)

    end

end

LossParameters(::Type{UserDefinedLossyInterferometer}) = IsLossy()


"""
    sort_by_lost_photons(pb::MultipleCounts)

Outputs a (n+1) sized array of MultipleCounts containing 0,...,n lost photons.

Use `lossy_partition_mc = true` if the counts are from a lossy partition. There it will assume that the number of lost photons is the number of photons in the last subset.
"""
function sort_by_lost_photons(pb::MultipleCounts; lossy_partition_mc = true)

    if lossy_partition_mc
        # number of lost photons is the number of photons in the last subset

        n = pb.counts[1].n
        sorted_array = [MultipleCounts() for i in 0:n]
        initialise_to_empty_vectors!.(sorted_array, Real, PartitionOccupancy)

        for (p, count) in zip(pb.proba, pb.counts)

            n_lost = count.counts.state[end]
            push!(sorted_array[n_lost+1].proba, p)
            push!(sorted_array[n_lost+1].counts, count)

        end

        return sorted_array
    else

        n = pb.counts[1].n
        sorted_array = [MultipleCounts() for i in 0:n]
        initialise_to_empty_vectors!.(sorted_array, Real, ModeOccupation)

        for (p, count) in zip(pb.proba, pb.counts)

            n_lost = n - sum(count.state)
            push!(sorted_array[n_lost+1].proba, p)
            push!(sorted_array[n_lost+1].counts, count)

        end

        return sorted_array

    end
        

end

function lossless_part(mc::MultipleCounts)
    sort_by_lost_photons(mc, lossy_partition_mc = false)[1]
end

function keep_lossless_part!(mc::MultipleCounts, renormalize = true)

    lossless_mc = lossless_part(mc)
    mc.proba = renormalize ? lossless_mc.proba / sum(lossless_mc.proba) : lossless_mc.proba
    mc.counts = lossless_mc.counts
    mc
end


"""
    tvd_k_lost_photons(k, pb_sorted, pd_sorted)

Gives the tvd between `pb_sorted` and `pd_sorted`, which should be an output of `sort_by_lost_photons(pb::MultipleCounts)`, for exactly `k` lost photons. Note that if you want the info regarding data considering up to `k` lost photons, you need to use [`tvd_less_than_k_lost_photons(k, pb_sorted, pd_sorted)`](@ref).
"""
function tvd_k_lost_photons(k, pb_sorted, pd_sorted)

    tvd(pb_sorted[k].proba,pd_sorted[k].proba)

end

"""
    tvd_less_than_k_lost_photons(k, pb_sorted, pd_sorted)

Gives the TVD obtained by considering 0,...,k photons lost. The tvd for each number of photons lost is summed using [`tvd_k_lost_photons(k, pb_sorted, pd_sorted)`](@ref).
"""
function tvd_less_than_k_lost_photons(k, pb_sorted, pd_sorted)

    sum(tvd(pb_sorted[j].proba,pd_sorted[j].proba) for j in 1:k)

end


is_lossy(interf::Interferometer) = LossParameters(typeof(interf)) == IsLossy()
is_lossy(ev::Event) = LossParameters(typeof(ev.interferometer)) == IsLossy()

is_lossless(interf::Interferometer) = LossParameters(typeof(interf)) == IsLossless()
is_lossless(ev::Event) = LossParameters(typeof(ev.interferometer)) == IsLossless()

"""

    lossless_state(state::Vector{Int}, ev::Event)

Return the lossless state of the event `ev` given the state `state` of the input. If the event is lossy, the state is the first half of the state vector, otherwise it is the whole state vector.
"""
function lossless_state(state::Vector{Int}, ev::Event)

    if StateMeasurement(ev) == FockStateMeasurement()

        is_lossy(ev) ? state[1:ev.interferometer.m_real] : state

    else
        error("lossless_state is not implemented for this type of measurement")
    end

end

"""

    lossless_output_detection_state(ev::Event)

Return the lossless state of the output of the event `ev`. If the event is lossy, the state is the first half of the state vector, otherwise it is the whole state vector.
"""
function lossless_output_detection_state(ev::Event)

    
    lossless_state(ev.output_measurement.s.state, ev)

end


"""

    lossless_output_detection_state(ev::Event)

Return the lossless state of the input of the event `ev`. If the event is lossy, the state is the first half of the state vector, otherwise it is the whole state vector.
"""
function lossless_input_state(ev::Event)

    lossless_state(ev.input_state.r.state, ev)

end