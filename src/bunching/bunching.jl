"""
	H_matrix(U, input_state, partition_occupancy_vector)
	H_matrix(interf::Interferometer, i::Input, o::FockDetection)
	H_matrix(interf::Interferometer, i::Input, subset_modes::ModeOccupation)

H matrix of the output modes ``K`` selected by `partition_occupancy_vector` (a vector of
0s and 1s over the output modes), for the photons in the input modes ``r_1, …, r_n`` of
`input_state`:

```math
H_{ab} = \\sum_{l \\in K} \\overline{U_{r_a l}}\\, U_{r_b l},
```

with the rows of ``U`` as inputs, as everywhere in this package. The probability that
all photons end in ``K`` is ``\\operatorname{perm}(H \\circ S)``, where ``S`` is the Gram
matrix of the photons; see [`full_bunching_probability`](@ref) and
[Boson bunching is not maximized by indistinguishable particles](https://arxiv.org/abs/2203.01306).
"""
function H_matrix(U, input_state::Vector, partition_occupancy_vector::Vector)

	part = occupancy_vector_to_partition(partition_occupancy_vector)
	input_modes = occupancy_vector_to_mode_occupancy(input_state)

	number_photons = sum(input_state)
	if number_photons == 0
		error("no input photons")
	end

	if size(U,1) < number_photons
		@warn "more photons than modes (trivially gives the identity as photons are conserved)"
	end

	H = Matrix{ComplexF64}(undef,number_photons,number_photons)

	for i in 1: number_photons
		for j in 1:number_photons
			H[i,j] = sum(conj(U[input_modes[i], l]) * U[input_modes[j], l] for l in part)
		end
	end

	H

end

H_matrix(interf::Interferometer, i::Input, o::FockDetection) = H_matrix(interf.U, i.r.state, o.s)

H_matrix(interf::Interferometer, i::Input, subset_modes::ModeOccupation) = isa_subset(subset_modes) ? H_matrix(interf.U, i.r.state, subset_modes.state) : error("invalid subset")

H_matrix(interf::Interferometer, i::Input, subset::Subset) = H_matrix(interf::Interferometer, i::Input, ModeOccupation(subset.subset))

"""

	full_bunching_probability(interf::Interferometer, i::Input, subset_modes::Subset)
	full_bunching_probability(interf::Interferometer, i::Input, mo::ModeOccupation)

Probability that all `n` photons of `i` end in the chosen subset of output modes,
``\\operatorname{perm}(H \\circ S)`` with ``H`` the [`H_matrix`](@ref) and ``S`` the Gram
matrix of `i`. This holds for any model of partial distinguishability.

!!! note "Reference"
	[Universality of Generalized Bunching and Efficient Assessment of Boson Sampling](https://arxiv.org/abs/1509.01561)
"""
function full_bunching_probability(interf::Interferometer, i::Input, subset_modes::Subset)

	return clean_proba(permanent(H_matrix(interf,i,subset_modes) .* i.G.S))

end

function full_bunching_probability(interf::Interferometer, i::Input, mo::ModeOccupation)

	return clean_proba(permanent(H_matrix(interf,i,mo) .* i.G.S))

end

#
# """
#
# 	bunching_events(input_state::Input, sub::Subset)
#
# generates the output configurations corresponding to a full
# bunching in the subset_modes
# """
# function bunching_events(input_state::Input, sub::Subset)
#
# 	#photon_distribution_in_subset_modes =
# 	all_mode_configurations(input_state, sub, only_photon_number_conserving = false)
#
# 	######### convert to output ModeOccupations
#
# end

"""
	bunching_probability_brute_force(interf::Interferometer, i::Input, subset_modes::ModeOccupation)
	bunching_probability_brute_force(interf::Interferometer, i::Input, subset::Subset)

Probability that all photons of `i` end in the given output modes, by summing the
probabilities of every output pattern with all photons there. Its cost grows quickly with
the number of photons and modes: it is meant to check [`full_bunching_probability`](@ref).
"""
function bunching_probability_brute_force(interf::Interferometer, i::Input, subset_modes::ModeOccupation)

	isa_subset(subset_modes) || throw(ArgumentError("invalid subset"))
	modes = findall(==(1), subset_modes.state)
	n, m = i.n, i.m
	p = 0.0
	for counts in Iterators.product(fill(0:n, length(modes))...)
		sum(counts) == n || continue
		s = zeros(Int, m)
		s[modes] .= counts
		ev = Event(i, FockDetection(ModeOccupation(s)), interf)
		compute_probability!(ev)
		p += ev.proba_params.probability
	end
	return p

end

bunching_probability_brute_force(interf::Interferometer, i::Input, subset::Subset) = bunching_probability_brute_force(interf, i, ModeOccupation(subset.subset))

"""
	bunching_probability_brute_force_bosonic(interf::Interferometer, i::Input, subset_modes::ModeOccupation)

Deprecated: use [`bunching_probability_brute_force`](@ref), which also handles partial
distinguishability.
"""
function bunching_probability_brute_force_bosonic(interf::Interferometer, i::Input, subset_modes::ModeOccupation)
	Base.depwarn("`bunching_probability_brute_force_bosonic` is deprecated, use `bunching_probability_brute_force`", :bunching_probability_brute_force_bosonic)
	return bunching_probability_brute_force(interf, i, subset_modes)
end

"""
	is_fully_bunched(ev::Event, subset::Subset)

Tells if all photons end up in the subset.
"""
is_fully_bunched(ev::Event, subset::Subset) = sum(ev.output_measurement.s.state .* subset.subset) == ev.input_state.n

"""
	n_bunched_events(events::Vector{Event}, subset::Subset)

Gives the number of fully bunched events in subset.
"""
function n_bunched_events(events::Vector{Event}, subset::Subset)

    n_bunched = 0
    for ev in events
        is_fully_bunched(ev, subset) ? n_bunched+= 1 : nothing
    end
    n_bunched
end
