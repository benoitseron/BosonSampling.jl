abstract type Circuit <: Interferometer end
abstract type CircuitElement <: Interferometer end
abstract type LossyCircuitElement <: Interferometer end

"""
    LosslessCircuit(m::Int)

Creates an empty circuit with `m` input modes. The unitary representing the circuit
is accessed via the field `.U`.

    Fields:
        - m::Int
        - circuit_elements::Vector{Interferometer}
        - U::Union{Matrix{ComplexF64}, Nothing}
"""
mutable struct LosslessCircuit <: Circuit

    m::Int
    m_real::Int
    circuit_elements::Vector{Interferometer}
    U::Union{Matrix, Nothing}

    function LosslessCircuit(m::Int)
        new(m, m, [], nothing)
    end

end

LossParameters(::Type{LosslessCircuit}) = IsLossless()

"""
    LossyCircuit(m_real::Int)

Lossy `Interferometer` on `m_real` physical modes, built from `circuit_elements` with
[`add_element_lossy!`](@ref) (lossless elements can be added with it too).

Each loss element (a [`LossyLine`](@ref), each arm of a [`LossyBeamSplitter`](@ref), …)
sends its lost photons to an environment mode of its own, so that a lost photon can never
re-enter the circuit. The circuit has `m = m_real + k` modes: the physical modes
`1, …, m_real`, then the `k` environment modes in the order the elements were added. A loss
element adds its environment modes even when it loses nothing (`η_loss = 1`), so that the
size of the circuit depends only on its elements. `environment_modes[j]` is the physical mode whose loss is recorded in mode `m_real + j`.

    Fields:
        - m_real::Int: number of physical modes
        - m::Int: number of modes, environment included
        - circuit_elements::Vector{Interferometer}
        - environment_modes::Vector{Int}
        - U_physical: the `m_real × m_real` physical block of `U`
        - U: the `m × m` matrix of the circuit
"""
mutable struct LossyCircuit <: Circuit

    m_real::Int
    m::Int
    circuit_elements::Vector{Interferometer}
    U_physical::Union{Matrix{Complex}, Nothing} # physical matrix
    U::Union{Matrix{Complex}, Nothing} # m × m matrix, environment modes included
    environment_modes::Vector{Int} # physical mode whose loss each environment mode records

    function LossyCircuit(m_real::Int)
        new(m_real, m_real, [], nothing, nothing, Int[])
    end

end

LossParameters(::Type{LossyCircuit}) = IsLossy()

"""
    BeamSplitter(transmission_amplitude::Float64)

Creates a beam-splitter with tunable transmissivity.

    Fields:
        - transmission_amplitude::Float
        - U::Matrix{Complex}
        - m::Int
"""
struct BeamSplitter <: CircuitElement
    transmission_amplitude::Real
    U::Matrix
    m::Int
    BeamSplitter(transmission_amplitude::Real) = new(transmission_amplitude, beam_splitter(transmission_amplitude), 2)
end

LossParameters(::Type{BeamSplitter}) = IsLossless()

"""
    PhaseShift(phase)

Creates a phase-shifter with parameter `phase`.

    Fields:
        - phase::Float64
        - m::Int
        - U::Matrix{ComplexF64}
"""
struct PhaseShift <: CircuitElement
    phase::Real
    U::Matrix
    m::Int

    PhaseShift(phase) = new(phase, exp(1im * phase) * ones((1,1)), 1)

end

LossParameters(::Type{PhaseShift}) = IsLossless()

#
# """
#     Rotation(angle::Float64)
#
# Creates a Rotation matrix with tunable angle.
#
#     Fields:
#         - angle::Float64
#         - U::Matrix{ComplexF64}
#         - m::Int
# """
# struct Rotation <: Interferometer
#     angle::Real
#     U::Matrix
#     m::Int
#     Rotation(angle::Real) = new(angle, rotation_matrix(angle),2)
# end
#
# """
#     PhaseShift(phase::Float64)
#
# Creates a phase-shifter with parameter `phase`.
#
#     Fields:
#         - phase::Float64
#         - m::Int
#         - U::Matrix{ComplexF64}
# """
# struct PhaseShift <: Interferometer
#     phase::Real
#     U::Matrix
#     m::Int
#     PhaseShift(phase::Real) = new(phase, phase_shift(phase), 2)
# end


"""
    LossyBeamSplitter(transmission_amplitude, η_loss)

Creates a beam-splitter with tunable transmissivity and loss. Uniform model of loss: each input line i1,i2 has a beam splitter in front with transmission amplitude of `transmission_amplitude_loss` into an environment mode.
"""
struct LossyBeamSplitter <: LossyCircuitElement
    transmission_amplitude::Real
    η_loss::Real
    U::Matrix
    m::Int
    m_real::Int
    function LossyBeamSplitter(transmission_amplitude::Real, η_loss::Real)
        @argcheck between_one_and_zero(transmission_amplitude)
        @argcheck between_one_and_zero(η_loss)

        new(transmission_amplitude, η_loss, virtual_interferometer_uniform_loss(beam_splitter(transmission_amplitude),η_loss), 4,2)
    end
end

LossParameters(::Type{LossyBeamSplitter}) = IsLossy()

"""
    LossyLine(η_loss)

Optical line with some loss: represented by a `BeamSplitter` with a transmission amplitude of `transmission_amplitude_loss` into an environment mode.
"""
struct LossyLine <: LossyCircuitElement

    η_loss::Real
    U::Matrix
    m::Int
    m_real::Int

    function LossyLine(η_loss::Real)

        @argcheck between_one_and_zero(η_loss)

        new(η_loss, virtual_interferometer_uniform_loss(ones((1,1)), η_loss), 2,1)
    end
end

LossParameters(::Type{LossyLine}) = IsLossy()

"""
    RandomPhaseShifter <: CircuitElement

Applies a RandomPhase shift to a single optical line according to a distribution `d`. For a uniform phase shift for instance

    d = Uniform(0, 2pi)

"""
struct RandomPhaseShifter <: CircuitElement

    U::Matrix
    m::Int
    d::Union{Distribution, Nothing}

    function RandomPhaseShifter(d::Distribution)

        new(exp(1im * rand(d)) * ones((1,1)), 1, d)

    end

    function RandomPhaseShifter(ϕ::Real)

        new(exp(1im * ϕ) * ones((1,1)), 1, nothing)

    end
end

LossParameters(::Type{RandomPhaseShifter}) = IsLossless()

struct LossyLineWithRandomPhase <: LossyCircuitElement

    η_loss::Real
    U::Matrix
    m::Int
    m_real::Int
    d::Union{Distribution, Real, Nothing}

    function LossyLineWithRandomPhase(η_loss::Real, ϕ::Union{Real, Distribution})
        m = 1
        circuit = LossyCircuit(m)
        target_modes_in = ModeList([1], circuit.m_real)
        target_modes_out = target_modes_in

        interf = LossyLine(η_loss)
        add_element_lossy!(circuit, interf, target_modes_in, target_modes_out)

        interf = RandomPhaseShifter(ϕ)
        add_element_lossy!(circuit, interf, target_modes_in, target_modes_out)

        new(η_loss, circuit.U, circuit.m, circuit.m_real, ϕ)
    end
end

LossParameters(::Type{LossyLineWithRandomPhase}) = IsLossy()

"""
    is_compatible(target_modes_in::ModeList, circuit::Circuit)

Checks compatibility of `target_modes_in` and `circuit`.
"""
function is_compatible(target_modes_in::ModeList, circuit::Circuit)
    if circuit.m != target_modes_in.m
        if circuit.m == 2*target_modes_in.m
            error("use add_element_lossy! instead")
        else
            @show circuit.m
            @show target_modes_in.m
            error("target_modes_in.m")
        end
    end
    true
end

"""
    add_element!(circuit::Circuit, interf::Interferometer, target_modes_in::ModeList, target_modes_out::ModeList = target_modes_in)
    add_element!(; circuit::Circuit, interf::Interferometer, target_modes)
    add_element!(; circuit::Circuit, interf::Interferometer, target_modes_in, target_modes_out)

Adds the circuit element `interf` that will be applied on `target_modes` to the `circuit`.
Will automatically update the unitary representing the circuit.

If giving a single target modes, assumes that they are the same for out and in. In the
keyword form the target modes may be a `Vector{Int}` of distinct modes or a [`ModeList`](@ref).
"""
function add_element!(circuit::Circuit, interf::Interferometer, target_modes_in::ModeList, target_modes_out::ModeList = target_modes_in)

    @argcheck is_compatible(target_modes_in, target_modes_out)
    @argcheck is_compatible(target_modes_in, circuit)

    push!(circuit.circuit_elements, interf)
    circuit.U == nothing ? circuit.U = Matrix{ComplexF64}(I, circuit.m, circuit.m) : nothing

    # the element acts after the ones already in the circuit: rows of U are inputs, so
    # elements compose left to right
    u = Matrix{ComplexF64}(I, circuit.m, circuit.m)
    for i in 1:size(interf.U)[1]
        for j in 1:size(interf.U)[2]
            u[target_modes_in.modes[i], target_modes_out.modes[j]] = interf.U[i,j]
        end
    end
    circuit.U *= u

end

function add_element!(; circuit::Circuit, interf::Interferometer, target_modes = nothing,
                      target_modes_in = target_modes, target_modes_out = target_modes_in)

    target_modes_in === nothing && throw(ArgumentError("give `target_modes` or `target_modes_in`"))
    as_mode_list(modes::ModeList) = modes
    as_mode_list(modes::AbstractVector{<:Integer}) = ModeList(collect(Int, modes), circuit.m)
    add_element!(circuit, interf, as_mode_list(target_modes_in), as_mode_list(target_modes_out))

end

# # if giving a single target modes, assumes that they are the same for out and in
# function add_element!(circuit::Circuit, interf::Interferometer; target_modes::Vector{Int})
#     println("temporarily disabled")
#     # add_element!(circuit, interf; target_modes_in = target_modes, target_modes_out = target_modes)
#
# end
#
# add_element!(circuit::Circuit, interf::Interferometer; target_modes::ModeOccupation) = add_element!(circuit=circuit, interf=interf, target_modes=target_modes.state)
#
# add_element!(circuit::Circuit, interf::Interferometer; target_modes::Vector{Int}) = add_element!(circuit=circuit, interf=interf, target_modes=target_modes)
#

# bug:

# WARNING: Method definition add_element!(BosonSampling.Circuit, BosonSampling.Interferometer) in module BosonSampling at /home/benoitseron/.julia/dev/BosonSampling/src/types/circuits.jl:73 overwritten at /home/benoitseron/.julia/dev/BosonSampling/src/types/circuits.jl:75.
#   ** incremental compilation may be fatally broken for this module **
#
# WARNING: Method definition add_element!##kw(Any, typeof(BosonSampling.add_element!), BosonSampling.Circuit, BosonSampling.Interferometer) in module BosonSampling at /home/benoitseron/.julia/dev/BosonSampling/src/types/circuits.jl:73 overwritten at /home/benoitseron/.julia/dev/BosonSampling/src/types/circuits.jl:75.
#   ** incremental compilation may be fatally broken for this module **

# add_element!(circuit::Circuit, interf::Interferometer; target_modes::ModeList) = begin
#
#     mo = convert(ModeOccupation, target_modes)
#     add_element!(circuit=circuit, interf=interf, target_modes=mo)
#
# end

"""
    add_element_lossy!(circuit::LossyCircuit, interf::Interferometer, target_modes_in::ModeList, target_modes_out::ModeList = target_modes_in)

Adds the element `interf` to `circuit`, acting on the physical modes `target_modes_in`
(a [`ModeList`](@ref) over the `circuit.m_real` physical modes). The element acts after the
ones already in the circuit.

If `interf` is lossy, each of its environment modes becomes a new environment mode of the
circuit, appended after the existing ones, and the matrix of the circuit grows accordingly.
Lossless elements add no mode.
"""
function add_element_lossy!(circuit::LossyCircuit, interf::Interferometer, target_modes_in::ModeList, target_modes_out::ModeList = target_modes_in)

    target_modes_in.m == circuit.m_real && target_modes_out.m == circuit.m_real ||
        throw(ArgumentError("target modes must be given over the $(circuit.m_real) physical modes"))

    U_el = interf.U
    if is_lossy(interf)
        k_real = interf.m_real
        env_el = collect((k_real + 1):interf.m)
        env_of = hasproperty(interf, :environment_modes) && interf.environment_modes isa Vector{Int} ?
                 e -> interf.environment_modes[e - k_real] : e -> e - k_real
    else
        k_real = interf.m
        env_el = Int[]
        env_of = identity
    end

    length(target_modes_in.modes) == k_real && length(target_modes_out.modes) == k_real ||
        throw(ArgumentError("the element acts on $k_real physical modes"))

    n_new = length(env_el)
    m_new = circuit.m + n_new
    new_modes = (circuit.m + 1):m_new

    # the existing circuit leaves the new environment modes untouched
    U = Matrix{ComplexF64}(I, m_new, m_new)
    circuit.U === nothing || (U[1:circuit.m, 1:circuit.m] = circuit.U)

    sel = vcat(1:k_real, env_el)
    rows = vcat(target_modes_in.modes, new_modes)
    cols = vcat(target_modes_out.modes, new_modes)
    u = Matrix{ComplexF64}(I, m_new, m_new)
    for (a, i) in enumerate(rows), (b, j) in enumerate(cols)
        u[i, j] = U_el[sel[a], sel[b]]
    end

    circuit.U = U * u
    circuit.m = m_new
    append!(circuit.environment_modes, [target_modes_in.modes[env_of(e)] for e in env_el])
    circuit.U_physical = circuit.U[1:circuit.m_real, 1:circuit.m_real]
    push!(circuit.circuit_elements, interf)

    circuit.U
end
#
# function add_element_lossy!(circuit::LossyCircuit, interf::Interferometer, target_modes_in::ModeOccupation, target_modes_out::ModeOccupation = target_modes_in)
#
#     target_modes_in = target_modes_in.state
#     target_modes_out = target_modes_out.state
#
#     @show target_modes_in
#
#     add_element_lossy!(circuit, interf, target_modes_in, target_modes_out)
#
# end
#
#
# function add_element_lossy!(circuit::LossyCircuit, interf::Interferometer, target_modes_in::ModeList, target_modes_out::ModeList = target_modes_in)
#
#     target_modes_in = convert(ModeOccupation, target_modes_in)
#     target_modes_out = convert(ModeOccupation, target_modes_out)
#
#     @show target_modes_in
#
#     add_element_lossy!(circuit, interf, target_modes_in, target_modes_out)
#
# end


Base.show(io::IO, interf::Interferometer) = begin
    print(io, "Interferometer :\n\n", "Type : ", typeof(interf), "\n", "m : ", interf.m, "\n", "U : ", "\n", interf.U)
end

Base.show(io::IO, interf::UserDefinedInterferometer) = begin
     print(io, "Interferometer :\n\n", "Type : ", typeof(interf), "\n", "m : ", interf.m, "\nUnitary : \n")
     pretty_table(io, interf.U)
end
