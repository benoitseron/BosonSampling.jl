# Samplers

This tutorial gives some examples of the usage for the samplers, a classical simulation/approximation of genuine boson samplers. That is, from an
[`Input`](@ref) configuration and an [`Interferometer`](@ref) we provide tools to sample for the classically hard to simulate boson sampling distribution.

## Bosonic sampler

This model is an exact sampler based on the famous algorithm of [Clifford-Clifford](https://arxiv.org/abs/1706.01260). (Note that we did not yet implement the [faster version](https://arxiv.org/abs/2005.04214) for non vanishing boson density.)

We present here the general syntax through an example. We simulate `n=4` indistinguishable photons among
`m=16` modes. To do so, we first need to define our [`Bosonic`](@ref) input with
randomly placed photons

    julia> n = 4;

    julia> m = n^2;

    julia> my_input = Input{Bosonic}(ModeOccupation(random_occupancy(n,m)))
     Type:Input{Bosonic}
     r:state = [0, 0, 0, 1, 0, 0, 1, 0, 0, 0, 0, 0, 0, 1, 0, 1]
     n:4
     m:16
     G:GramMatrix{Bosonic}(4, ComplexF64[1.0 + 0.0im 1.0 + 0.0im 1.0 + 0.0im 1.0 + 0.0im; 1.0 + 0.0im 1.0 + 0.0im 1.0 + 0.0im 1.0 + 0.0im; 1.0 + 0.0im 1.0 + 0.0im 1.0 + 0.0im 1.0 + 0.0im; 1.0 + 0.0im 1.0 + 0.0im 1.0 + 0.0im 1.0 + 0.0im], nothing, nothing, OrthonormalBasis(nothing))
     distinguishability_param:nothing

and we use a random interferometer

    julia> my_interf = RandHaar(m)
    Interferometer :

     Type : RandHaar
     m : 16

and then call [`cliffords_sampler`](@ref) to run the simulation

    julia> res = cliffords_sampler(input=my_input, interf=my_interf)
    4-element Vector{Int64}:
     2
     8
     15
     16

The output vector of length `n` tells us which of the output modes contain a photon. One can have a schematic look at the input/output configurations:

    julia> visualize_sampling(my_input, res)

![samp](boson_samp.png)    


## Noisy sampler

We present here the current best known approximate sampler, based on truncating probabilities in `k` perfectly interfering bosons and `n-k` perfectly distinguishable ones, an algorithm from [https://arxiv.org/pdf/1907.00022.pdf](https://arxiv.org/pdf/1907.00022.pdf). This decomposition is successful when some partial distinguishability is present. By simplicity, we restrict to the colloquial model of a one parameter `x` describing the overlap between two different photons (assumed to be equal for all pairs), which is implemented with [`OneParameterInterpolation`](@ref). Similarly, loss is also accounted for: despite its name, the `loss` keyword is the probability that a photon is **not** lost.

Let us now explain the usage of this algorithm. As before, one creates an input of particles that are not completely indistinguishable from [`OneParameterInterpolation`](@ref)

    julia> my_distinguishability_param = 0.7;

    julia> my_mode_occupation = ModeOccupation(random_occupancy(n,m));

    julia> my_input = Input{OneParameterInterpolation}(my_mode_occupation, my_distinguishability_param);

and still using `my_interf`, with each photon surviving with probability `0.7`, one
simulates our noisy boson sampling experiment with

    julia> res = noisy_sampler(input=my_input, loss=0.7, interf=my_interf)
    3-element Vector{Int64}:
     5
     7
     11

where we have lost one particle as `length(res)=3`, meaning that only three output modes
are populated by one photon.

## Classical sampler

Finally, we repeat the steps to simulate fully distinguishable particles by using
[`classical_sampler`](@ref)

    julia> my_mode_occupation = ModeOccupation(random_occupancy(n,m));

    julia> my_input = Input{Distinguishable}(my_mode_occupation);

    julia> my_interf = RandHaar(m);

    julia> res = classical_sampler(input=my_input, interf=my_interf)
     16-element Vector{Int64}:
     0
     0
     0
     1
     ⋮
     0
     1
     0

## Gaussian boson sampler

Gaussian inputs, such as squeezed vacuum, are sampled with [`gaussian_sampler`](@ref), which implements the Metropolis independence sampler of [Bulmer et al.](https://doi.org/10.1126/sciadv.abl9236) An experiment is a [`GaussianEvent`](@ref): an input state, a measurement and, optionally, an interferometer, which may be lossy.

    julia> m = 4;

    julia> input = GaussianInput{SingleModeSqueezedVacuum}(first_modes(4, m), fill(0.6, m));

    julia> interf = RandHaar(m);

    julia> ev = GaussianEvent(input, FockSample(), interf);

    julia> samples = gaussian_sampler(ev; nsamples = 5, burn_in = 100, thinning = 10, mean_val = 4)
    5-element Vector{Vector{Int64}}:
     [0, 0, 0, 4]
     [0, 0, 0, 4]
     [0, 0, 2, 2]
     [2, 2, 0, 0]
     [2, 1, 1, 0]

With photon-number-resolving detectors (`FockSample`) the samples are post-selected on `mean_val` photons in total; `mean_val = nothing` keeps every photon number. The chain is thinned: after `burn_in` steps, every `thinning`-th state is returned, so neighbouring samples can repeat. A squeezed vacuum without displacement only produces even photon numbers, so an odd `mean_val` is an error.

The exact probability of a pattern is given by [`gbs_probability`](@ref), from the covariance matrix and displacement of the output state (see the [Gaussian states](../functions/gaussian.md) page for the conventions):

    julia> V, R = apply_interferometer(xxpp_state(input)..., interf.U);

    julia> gbs_probability(V, R, [2, 2, 0, 0])
    0.009897372419736861

With threshold detectors (`ThresholdDetection`), each sample records which modes clicked, and `mean_val` is the number of clicks ([`gaussian_sampler_threshold`](@ref)). Their exact probabilities are given by [`gbs_click_probability`](@ref):

    julia> ev = GaussianEvent(input, ThresholdDetection(), interf);

    julia> samples = gaussian_sampler(ev; nsamples = 3, mean_val = 2);

    julia> all(s -> sum(s) == 2, samples)
    true

    julia> gbs_click_probability(V, R, [1, 1, 0, 0]) > 0
    true
