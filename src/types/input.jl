"""
Supertype to any concrete input type such as [`Bosonic`](@ref), [`PartDist`](@ref), [`Distinguishable`](@ref)
and [`Undef`](@ref).
"""
abstract type InputType end

"""
Type used to express that we don't know what partial distinguishability experimental samples have.
"""
struct UnknownInput <: InputType
end

"""
Type used to notify that the input is made of FockState indistiguishable photons.
"""
struct Bosonic <: InputType
end

"""
Type used to notify that the input is made of FockState partially distinguishable
photons.
"""
abstract type PartDist <: InputType
end

"""
One parameter model of partial distinguishability interpolating between indistinguishable
and fully distinguishable photons FockState.

!!! note "Reference"
    [Sampling of partially distinguishable bosons and the relation to the
    multidimensional permanent](https://arxiv.org/pdf/1410.7687.pdf)
"""
struct OneParameterInterpolation <: PartDist
end

"""
Model of partially distinguishable photons FockState described by a randomly generated [`GramMatrix`](@ref).
"""
struct RandomGramMatrix <: PartDist
end

"""
Model of partially distinguishable photons FockState described by a provided [`GramMatrix`](@ref).
"""
struct UserDefinedGramMatrix <: PartDist
end

"""
Model of partially distinguishable photons whose internal (distinguishability)
degrees of freedom are *mixed* states, described by one density matrix ``ρ_i``
per photon (all expressed in a shared internal basis). Sampled exactly as a
convex mixture of pure partially distinguishable configurations; see
[`mixed_partial_distinguishability_sampler`](@ref).

The per-photon density matrices are stored in the [`GramMatrix`](@ref)'s
`density_matrices` field; the `S` field is a placeholder (a fresh Gram matrix
is drawn from the mixture on every sample).
"""
struct MixedDensityMatrices <: PartDist
end

"""
Model of distinguishable photons FockState.
"""
struct Distinguishable <: InputType
end

"""
Model of photons FockState with undefined [`GramMatrix`](@ref).
"""
struct Undef <: InputType
end

"""
Supertype to any concrete input type of Gaussian state.
"""
abstract type Gaussian end

"""
    VacuumState()

The vacuum state: zero displacement and covariance matrix ``I`` (ħ = 2).

    Fields:
        displacement::Vector{Float64}
        covariance_matrix::Matrix{Float64}
"""
struct VacuumState <: Gaussian

    displacement::Vector{Float64}
    covariance_matrix::Matrix{Float64}

    function VacuumState()
        new(zeros(2), [1.0 0.0; 0.0 1.0])
    end

end

"""
    CoherentState(displacement_parameter::Complex)

A coherent state ``|α⟩`` with `displacement_parameter` ``α``: displacement
``2(\\operatorname{Re} α, \\operatorname{Im} α)`` and covariance matrix ``I`` (ħ = 2). Its
mean photon number is ``|α|^2``.

    Fields:
        - displacement_parameter::Complex
        - displacement::Vector{Float64}
        - covariance_matrix::Matrix{Float64}
"""
struct CoherentState <: Gaussian

    displacement_parameter::Complex
    displacement::Vector{Float64}
    covariance_matrix::Matrix{Float64}

    function CoherentState(displacement_parameter::Complex)
        new(displacement_parameter,
            2 * [real(displacement_parameter); imag(displacement_parameter)],
            [1.0 0.0; 0.0 1.0])
    end

end

"""
    ThermalState(mean_photon_number::Real)

A thermal state with `mean_photon_number` ``\\bar n``: zero displacement and covariance
matrix ``(2\\bar n + 1) I`` (ħ = 2).

    Fields:
        mean_photon_number::Real
        displacement::Vector{Float64}
        covariance_matrix::Matrix{Float64}
"""
struct ThermalState <: Gaussian

    mean_photon_number::Real
    displacement::Vector{Float64}
    covariance_matrix::Matrix{Float64}

    function ThermalState(mean_photon_number::Real)
        new(mean_photon_number,
            zeros(2),
            [2mean_photon_number+1 0; 0 2mean_photon_number+1])
    end

end

"""
    SingleModeSqueezedVacuum(squeezing_parameter::Real)

A single-mode squeezed vacuum with `squeezing_parameter` ``r``: zero displacement and
covariance matrix ``\\operatorname{diag}(e^{-2r}, e^{2r})`` in ``(x, p)`` order (ħ = 2),
squeezed in ``x`` for ``r > 0``. Its mean photon number is ``\\sinh^2 r``.

    Fields:
        - squeezing_parameter::Real
        - displacement::Vector{Float64}
        - covariance_matrix::Matrix{Float64}
"""
struct SingleModeSqueezedVacuum <: Gaussian

    squeezing_parameter::Real
    displacement::Vector{Float64}
    covariance_matrix::Matrix{Float64}

    function SingleModeSqueezedVacuum(squeezing_parameter::Real)

        new(squeezing_parameter,
            zeros(2),
            [exp(-2*squeezing_parameter) 0;
            0 exp(2*squeezing_parameter)])
    end

end

"""
    OrthonormalBasis(vector_matrix::Union{Matrix, Nothing})

Basis of vectors ``v_1,...,v_n`` stored as columns in a ``n``-by-``r`` matrix
possibly empty.

    Fields:
        vectors_matrix::Union{Matrix,Nothing}
"""
mutable struct OrthonormalBasis

    vectors_matrix::Union{Matrix,Nothing}
    function OrthonormalBasis(vectors_matrix = nothing)
        if vectors_matrix == nothing
            new(nothing)
        else
            is_orthonormal(vectors_matrix, atol = ATOL) ? new(vectors_matrix) : error("invalid orthonormal basis")
        end
    end

end

"""
    GramMatrix{T}(n::Int) where {T<:InputType}
    GramMatrix{T}(n::Int, distinguishability_param::Real) where {T<:InputType}
    GramMatrix{T}(n::Int, S::Matrix) where {T<:InputType}

Matrix of partial distinguishability. Will automatically generate the proper
matrix related to the provided [`InputType`](@ref).

    Fields:
        - n::Int: photons number
        - S::Matrix: Gram matrix
        - rank::Union{Int, Nothing}
        - distinguishability_param::Union{Real, Nothing}
        - generating_vectors::OrthonormalBasis
"""
struct GramMatrix{T<:InputType}

    n::Int
    S::Matrix
    rank::Union{Int,Nothing}
    distinguishability_param::Union{Real,Nothing}
    generating_vectors::OrthonormalBasis
    density_matrices::Union{Nothing, Vector{Matrix{ComplexF64}}}

    function GramMatrix{T}(n::Int) where {T<:InputType}
        if T == Bosonic
            return new{T}(n, ones(ComplexF64,n,n), nothing, nothing, OrthonormalBasis(), nothing)
        elseif T == Distinguishable
            return new{T}(n, Matrix{ComplexF64}(I,n,n), nothing, nothing, OrthonormalBasis(), nothing)
        elseif T == RandomGramMatrix
            return new{T}(n, rand_gram_matrix(n), nothing, nothing, OrthonormalBasis(), nothing)
        elseif T == Undef
            return new{T}(n, Matrix{ComplexF64}(undef,n,n), nothing, nothing, OrthonormalBasis(), nothing)
        else
            error("type ", T, " not implemented")
        end
    end

    function GramMatrix{T}(n::Int, distinguishability_param::Real) where {T<:InputType}
        if T == OneParameterInterpolation
            return new{T}(n, gram_matrix_one_param(n,distinguishability_param), nothing, distinguishability_param, OrthonormalBasis(), nothing)
        else
            T in [Bosonic,Distinguishable,RandomGramMatrix,Undef] ? error("S matrix should not be specified for type ", T) : error("type ", T, " not implemented")
        end
    end

    function GramMatrix{T}(n::Int, S::Matrix) where {T<:InputType}
        if T == UserDefinedGramMatrix
            return new{T}(n, S, nothing, nothing, OrthonormalBasis(), nothing)
        else
            T in [Bosonic,Distinguishable,RandomGramMatrix,Undef] ? error("S matrix should not be specified for type ", T) : error("type ", T, " not implemented")
        end
    end

    function GramMatrix{T}(n::Int, density_matrices::Vector{<:AbstractMatrix}) where {T<:InputType}
        if T == MixedDensityMatrices
            length(density_matrices) == n || error("expected ", n, " density matrices, got ", length(density_matrices))
            ρs = [Matrix{ComplexF64}(ρ) for ρ in density_matrices]
            # S is a placeholder: a fresh Gram matrix is drawn from the mixture
            # on every sample (see mixed_partial_distinguishability_sampler).
            S = Matrix{ComplexF64}(I, n, n)
            return new{T}(n, S, nothing, nothing, OrthonormalBasis(), ρs)
        else
            error("density matrices should not be specified for type ", T)
        end
    end

end

"""

    Input{T<:InputType}
    Input{T}(r::ModeOccupation) where {T<:InputType}
    Input{T}(r::ModeOccupation, G::GramMatrix) where {T<:InputType}

Input state at the entrance of the interferometer.

    Fields:
        - r::ModeOccupation
        - n::Int
        - m::Int: modes numbers
        - G::GramMatrix
        - distinguishability_param::Union{Real, Nothing}
"""
struct Input{T<:InputType}

    r::ModeOccupation
    n::Int
    m::Int
    G::GramMatrix
    distinguishability_param::Union{Real,Nothing}

    function Input{T}(r::ModeOccupation, n::Int, m::Int, G::GramMatrix, distinguishability_param::Union{Real,Nothing}) where {T<:InputType}
        new{T}(r,n,m,G, distinguishability_param)
    end

    function Input{T}(r::ModeOccupation) where {T<:InputType}
        if T in [Bosonic, Distinguishable, Undef, RandomGramMatrix]
            return new{T}(r, r.n, r.m, GramMatrix{T}(r.n), nothing)
        else
            error("type ", T, " not implemented")
        end
    end

    function Input{T}(r::ModeOccupation, distinguishability_param::Real) where {T<:InputType}
        if T == OneParameterInterpolation
            return new{T}(r, r.n, r.m, GramMatrix{T}(r.n,distinguishability_param), distinguishability_param)
        else
            error("type ", T, " not implemented")
        end
    end

    function Input{T}(r::ModeOccupation, S::Matrix) where {T<:InputType}
        if T == UserDefinedGramMatrix
            return new{T}(r, r.n, r.m, GramMatrix{T}(r.n,S), nothing)
        else
            error("type ", T, " not implemented")
        end
    end

    function Input{T}(r::ModeOccupation, density_matrices::Vector{<:AbstractMatrix}) where {T<:InputType}
        if T == MixedDensityMatrices
            return new{T}(r, r.n, r.m, GramMatrix{T}(r.n, density_matrices), nothing)
        else
            error("type ", T, " not implemented")
        end
    end

end

at_most_one_photon_per_bin(input::Input) = at_most_one_photon_per_bin(input.r)

"""
    GaussianInput{T<:Gaussian}
    GaussianInput{SingleModeSqueezedVacuum}(r::ModeOccupation, squeezing_parameters::Vector)
    GaussianInput{CoherentState}(r::ModeOccupation, displacement_parameters::Vector)

Input state made of Gaussian states at the entrance of the interferometer.
Models of partial distinguishability for Gausian states being of different nature than those for Fock states,
we distinct input of [`Bosonic`](@ref) Fock states with indistinguishable Gaussian states.

!!! note
    The notion of [`ModeOccupation`](@ref) here is also different. Even though
    the object is the same, the mode occuputation here as to be understood as a "boolean"
    where the value `0` tells us that the mode is fed with the vacuum while `1`
    states that the mode contains a Gaussian state of type `T`.

The parameter vector has one entry per mode (`r.m` entries);
entries for vacuum modes are ignored.

The fields `displacement` and `covariance_matrix` hold the state of all `m` modes in
xpxp order ``(x_1, p_1, …, x_m, p_m)``, with ħ = 2; [`xxpp_state`](@ref) returns them in
the xxpp order used by [`gbs_probability`](@ref) and [`gaussian_sampler_PNRD`](@ref).
See the "Gaussian states" page for the conventions.
"""
struct GaussianInput{T<:Gaussian}

    r::ModeOccupation
    n::Int
    m::Int
    displacement::Vector{Float64}
    covariance_matrix::Matrix{Float64}

    displacement_parameters::Union{Vector, Nothing}
    mean_photon_numbers::Union{Vector, Nothing}
    squeezing_parameters::Union{Vector, Nothing}

    function GaussianInput{T}() where {T<:Gaussian}
        if T == VacuumState
            return Input{Bosonic}(first_modes(0,r.m))
        else
            error("type ", T, " not implemented")
        end
    end

    function GaussianInput{CoherentState}(r::ModeOccupation, displacement_parameters::Vector)

        @argcheck length(displacement_parameters) == r.m "one displacement parameter per mode is needed: got $(length(displacement_parameters)) for $(r.m) modes"
        r.state[1] == 1 ? sq = CoherentState(displacement_parameters[1]) : sq = VacuumState()
        cov = sq.covariance_matrix
        R = sq.displacement

        for i in 2:r.m
            if r.state[i] == 1
                sq = CoherentState(displacement_parameters[i])
                R = [R;sq.displacement]
                    sigma = sq.covariance_matrix
            else
                vacc = VacuumState()
                R = [R;vacc.displacement]
                sigma = vacc.covariance_matrix
            end
            cov = direct_sum(cov, sigma)
        end

        return new{CoherentState}(r, r.n, r.m, R, cov, displacement_parameters, nothing, nothing)

    end


    # function GaussianInput{T}(r::ModeOccupation, mean_photon_numbers::Vector) where {T<:Gaussian}
    #
    #     if T == ThermalState
    #         r.state[1] == 1 ? sq = ThermalState(mean_photon_numbers[1]) : sq = VacuumState()
    #         cov = sq.covariance_matrix
    #         R = sq.displacement
    #
    #         for i in 2:r.m
    #             if r.state[i] == 1
    #                 sq = ThermalState[mean_photon_numbers[i]]
    #                 R = [R;sq.displacement]
    #                 sigma = sq.covariance_matrix
    #             else
    #                 vacc = VacuumState()
    #                 R = [R;vacc.displacement]
    #                 sigma = vacc.covariance_matrix
    #             end
    #             cov = direct_sum(cov, sigma)
    #         end
    #         return new{T}(r, r.n, r.m, R, cov, nothing, displacement_parameters, nothing, nothing)
    #     else
    #         error("type ", T, " not implemented")
    #     end
    #
    # end


    function GaussianInput{SingleModeSqueezedVacuum}(r::ModeOccupation, squeezing_parameters::Vector)

        @argcheck length(squeezing_parameters) == r.m "one squeezing parameter per mode is needed: got $(length(squeezing_parameters)) for $(r.m) modes"
        r.state[1] == 1 ? sq = SingleModeSqueezedVacuum(squeezing_parameters[1]) : sq = VacuumState()
        cov = sq.covariance_matrix
        R = sq.displacement

        for i in 2:r.m
            if r.state[i] == 1
                sq = SingleModeSqueezedVacuum(squeezing_parameters[i])
                R = [R;sq.displacement]
                sigma = sq.covariance_matrix
            else
                vacc = VacuumState()
                R = [R;vacc.displacement]
                sigma = vacc.covariance_matrix
            end
            cov = direct_sum(cov, sigma)
        end
        return new{SingleModeSqueezedVacuum}(r, r.n, r.m, R, cov, nothing, nothing, squeezing_parameters)
    end

end

"""
    get_spectrum(state::Gaussian, k::Int)

Get the spectrum in the Fock basis of a `state` up to `k` photons.
"""
function get_spectrum(state::Gaussian, k::Int)

    if typeof(state) == VacuumState
        return 1

    elseif typeof(state) == CoherentState
        α = state.displacement_parameter
        return [exp(-0.5*abs(α)^2) * (α^n)/sqrt(factorial(n)) for n in 0:k]

    elseif typeof(state) == ThermalState
        μ = state.mean_photon_number
        return [μ^j / (1+μ)^(j+1) for j in 0:k]

    elseif typeof(state) == SingleModeSqueezedVacuum
        r = state.squeezing_parameter
        res = Vector{Float64}(undef, k)
        for i in 0:k
            if iseven(i)
                res[i] = sqrt(sech(r)) * sqrt(factorial(2n))/factorial(n) * (-0.5*tanh(r))^n
            else
                res[i] = 0
            end
        end
        return res
    end

end

function remove_lossy_part(i::Input)

    i_ = deepcopy(i)

    remove_lossy_part!(i_.r)

    i_

end