# Bunching

Boson bunching is at the heart of many quantum phenomena, and this package has multiple functions related to it in the context of linear optics.

Given an interferometer `interf`, the probability to find all photons of a given input `i` (with a general state of distinguishability) in a subset `subset` of the output modes is given by

    full_bunching_probability(interf::Interferometer, i::Input, subset_modes::Subset)

(see [`full_bunching_probability`](@ref)). At the heart of this formula lies the matrix [`H_matrix`](@ref), describing the bunching properties of an interferometer and subset (see [Boson bunching is not
maximized by indistinguishable particles](https://arxiv.org/abs/2203.01306)).

Although inefficient, we also provide a check function to evaluate the bunching probability by direct summation over the output patterns, for any input

    bunching_probability_brute_force(interf::Interferometer, i::Input, subset_modes::ModeOccupation)

(see [`bunching_probability_brute_force`](@ref)) in order to check the implementation of the above functions.

For example:

    julia> n, m = 3, 5;

    julia> interf = RandHaar(m);

    julia> i = Input{OneParameterInterpolation}(first_modes(n, m), 0.6);

    julia> subset = ModeOccupation([1, 1, 0, 0, 0]);

    julia> full_bunching_probability(interf, i, subset) ≈ bunching_probability_brute_force(interf, i, subset)
    true
