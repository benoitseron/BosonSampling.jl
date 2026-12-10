# Bunching

Boson bunching is at the heart of many quantum phenomena, and the package has several
functions for it in linear optics.

Given an interferometer `interf`, the probability that all the photons of an input `i`, in
any state of distinguishability, end up in a subset `subset` of the output modes is

    full_bunching_probability(interf::Interferometer, i::Input, subset_modes::ModeOccupation)

(see [`full_bunching_probability`](@ref)). At the heart of this formula is the matrix
[`H_matrix`](@ref), which describes the bunching properties of an interferometer and a
subset (see [Boson bunching is not maximized by indistinguishable
particles](https://arxiv.org/abs/2203.01306)).

```@example bunching
using BosonSampling, Random
Random.seed!(5)

n, m = 3, 5
interf = RandHaar(m)
subset = ModeOccupation([1, 1, 0, 0, 0])
i = Input{OneParameterInterpolation}(first_modes(n, m), 0.6)
full_bunching_probability(interf, i, subset)
```

[`bunching_probability_brute_force`](@ref) sums the probabilities of all the output patterns
with every photon in the subset instead. It is slow but checks the formula:

```@example bunching
bunching_probability_brute_force(interf, i, subset)
```

The bunching probability changes with the distinguishability of the photons, here from
distinguishable (`x = 0`) to indistinguishable (`x = 1`) photons:

```@example bunching
using Plots
xs = 0:0.05:1
p = [full_bunching_probability(interf, Input{OneParameterInterpolation}(first_modes(n, m), x), subset) for x in xs]
plot(xs, p; xlabel = "overlap x", ylabel = "bunching probability", legend = false, marker = :circle)
```

The paper above shows that indistinguishable photons do not always bunch the most: some
partially distinguishable states, not of this one-parameter form, bunch more.
