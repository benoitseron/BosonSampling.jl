# Samplers

The samplers draw outputs of a boson sampling experiment: from an [`Input`](@ref) and an
[`Interferometer`](@ref), they return the number of photons found in each output mode. The
type of the input chooses the algorithm.

All the examples use `n = 4` photons in the first modes of `m = 16` modes and a
Haar-random interferometer:

```@example samplers
using BosonSampling, Random
Random.seed!(1234)

n, m = 4, 16
interf = RandHaar(m)
nothing # hide
```

## Sampling an event

A sample is the outcome of an [`Event`](@ref) whose output measurement is a
[`FockSample`](@ref), an output not yet known. [`sample!`](@ref) fills it in:

```@example samplers
input = Input{Bosonic}(first_modes(n, m))
ev = Event(input, FockSample(), interf)
sample!(ev)
```

The result is a [`ModeOccupation`](@ref): the number of photons in each output mode. The same
event can be sampled again:

```@example samplers
samples = [sample!(Event(input, FockSample(), interf)) for _ in 1:5]
```

[`visualize_sampling`](@ref) draws the input photons on the left and the output ones on the
right (a number marks a mode with several photons):

```@example samplers
visualize_sampling(input, samples[1]; filename = nothing)
```

## Indistinguishable photons

For an `Input{Bosonic}`, `sample!` calls [`cliffords_sampler`](@ref), the exact algorithm of
[Clifford & Clifford](https://arxiv.org/abs/1706.01260). Its cost grows as ``n 2^n`` from
the permanents it computes. It can also be called directly, and returns the occupation
vector:

```@example samplers
cliffords_sampler(input = input, interf = interf)
```

The faster version of the algorithm for a high density of photons,
[Clifford & Clifford (2020)](https://arxiv.org/abs/2005.04214), is not implemented.

## Distinguishable photons

Fully distinguishable photons each go through the interferometer independently, so their
output is sampled exactly and quickly ([`classical_sampler`](@ref)):

```@example samplers
input_d = Input{Distinguishable}(first_modes(n, m))
sample!(Event(input_d, FockSample(), interf))
```

## Partially distinguishable photons

Inputs of partially distinguishable photons, such as
[`OneParameterInterpolation`](@ref) (pairwise overlap `x` between all photons) or a
[`UserDefinedGramMatrix`](@ref), are sampled exactly by embedding the internal states into
extra modes: `n` photons in `m` modes become indistinguishable photons in `n m` modes. This
is the Householder sampler ([`householder_sampler`](@ref)).

```@example samplers
input_x = Input{OneParameterInterpolation}(first_modes(n, m), 0.9)
sample!(Event(input_x, FockSample(), interf))
```

The embedding is the expensive part, so [`sample_multiple`](@ref) prepares it once and draws
a batch of samples. It returns occupation vectors:

```@example samplers
batch = sample_multiple(input_x, interf, 3)
```

## Lossy sampling

`sample!(ev, η)` samples partially distinguishable photons with loss, using the
approximate algorithm of [Renema et al.](https://arxiv.org/abs/1907.00022): each photon is
kept with probability `η`, and each kept photon is indistinguishable from the others with
probability `x`. The bosonic part then goes through the Clifford sampler and the rest through
the classical one. Only `OneParameterInterpolation` inputs are supported.

```@example samplers
η = 0.6
lossy_samples = [sample!(Event(input_x, FockSample(), interf), η) for _ in 1:1000]
mean_photons = sum(s -> sum(s.state), lossy_samples) / length(lossy_samples)
```

On average `n η = 2.4` photons are detected. The keyword form
[`noisy_sampler`](@ref)`(input = ..., loss = η, interf = ...)` returns the sorted list of
occupied modes instead. A lossy interferometer, with its lost photons kept in extra modes,
can also be sampled exactly: see the [Loss](loss.md) tutorial.

## Imperfect detectors

Detector imperfections are output measurements of their own, sampled with the same
`sample!`. With [`DarkCountFockSample`](@ref), each mode also registers a dark count with
probability `p`:

```@example samplers
sample!(Event(input, DarkCountFockSample(0.05), interf))
```

[`RealisticDetectorsFockSample`](@ref) adds a probability that a mode registers nothing,
photon or not:

```@example samplers
sample!(Event(input, RealisticDetectorsFockSample(0.05, 0.1), interf))
```

The [Implementing new models](user_defined_models.md) tutorial shows how such a detector is
written.

## Checking a sampler

For a small system, a histogram of samples can be compared with the exact distribution.
[`full_distribution`](@ref) computes the probability of every output pattern:

```@example samplers
n_small, m_small = 2, 3
input_small = Input{Bosonic}(first_modes(n_small, m_small))
interf_small = RandHaar(m_small)

dist = full_distribution(input_small, interf_small)
```

```@example samplers
patterns = [o.state for o in dist.counts]
N = 10_000
frequencies = zeros(length(patterns))
for _ in 1:N
    s = sample!(Event(input_small, FockSample(), interf_small))
    frequencies[findfirst(==(s.state), patterns)] += 1 / N
end
tvd(frequencies, dist.proba)
```

[`tvd`](@ref) is the total variation distance, without the factor ``1/2``. A value of a
few percent is the statistical error for `N = 10 000` samples.

## Gaussian boson sampler

Gaussian inputs, such as squeezed vacuum, are sampled with [`gaussian_sampler`](@ref), which
implements the Metropolis independence sampler of
[Bulmer et al.](https://doi.org/10.1126/sciadv.abl9236) An experiment is a
[`GaussianEvent`](@ref): an input state, a measurement and, optionally, an interferometer,
which may be lossy.

```@example gbs
using BosonSampling, Random
Random.seed!(1)

m = 4
input = GaussianInput{SingleModeSqueezedVacuum}(first_modes(4, m), fill(0.6, m))
interf = RandHaar(m)
ev = GaussianEvent(input, FockSample(), interf)
samples = gaussian_sampler(ev; nsamples = 5, burn_in = 100, thinning = 10, mean_val = 4)
```

With photon-number-resolving detectors (`FockSample`) the samples are post-selected on
`mean_val` photons in total; `mean_val = nothing` keeps every photon number. The chain is
thinned: after `burn_in` steps, every `thinning`-th state is returned, so neighbouring
samples can repeat. A squeezed vacuum without displacement only produces even photon
numbers, so an odd `mean_val` is an error.

The exact probability of a pattern is given by [`gbs_probability`](@ref), from the
covariance matrix and displacement of the output state (see the
[Gaussian states](../functions/gaussian.md) page for the conventions):

```@example gbs
V, R = apply_interferometer(xxpp_state(input)..., interf.U)
gbs_probability(V, R, [2, 2, 0, 0])
```

With threshold detectors (`ThresholdDetection`), each sample records which modes clicked,
and `mean_val` is the number of clicks ([`gaussian_sampler_threshold`](@ref)). Their exact
probabilities are given by [`gbs_click_probability`](@ref):

```@example gbs
ev = GaussianEvent(input, ThresholdDetection(), interf)
samples = gaussian_sampler(ev; nsamples = 3, mean_val = 2)
```

```@example gbs
gbs_click_probability(V, R, [1, 1, 0, 0])
```
