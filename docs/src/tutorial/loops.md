# Loops

In a time-bin loop architecture
([Motes, Gilchrist, Dowling & Rohde](https://arxiv.org/abs/1403.4007)), photons travel in a
single spatial mode, in `m` time bins. A variable beam splitter sends each bin either on, or
into a delay loop whose length is one time bin, where it meets the next bin. With
transmissivities `η[1], …, η[m-1]` and a phase in the loop at each pass, this is an
`m`-mode interferometer, built by [`build_loop`](@ref):

```@example loops
using BosonSampling, Random
Random.seed!(11)

m = 4
η = fill(1 / sqrt(2), m - 1)     # transmission amplitudes of the variable beam splitter
loop = build_loop(m, η)
nothing # hide
```

It is a [`LosslessCircuit`](@ref), used like any interferometer:

```@example loops
input = Input{Bosonic}(first_modes(2, m))
compute_probability!(Event(input, FockDetection(ModeOccupation([0, 1, 1, 0])), loop))
```

## Sampling

[`LoopSamplingParameters`](@ref) gathers everything about a loop experiment: the photons
(`n`, the input type `T`, and `x` for [`OneParameterInterpolation`](@ref)), the
transmissivities, the losses, the phases `ϕ` and the detectors. Every field has a default, so
only the ones that change are given. By default the phases are drawn uniformly at random when
the parameters are created, and nothing is lost:

```@example loops
params = LoopSamplingParameters(n = 3, m = 4, T = OneParameterInterpolation, x = 0.9)
params.ϕ
```

[`get_sample_loop`](@ref) draws a sample with the detectors of the parameters
([`RealisticDetectorsFockSample`](@ref), with dark counts `p_dark` and missed counts
`p_no_count`):

```@example loops
params = LoopSamplingParameters(n = 3, m = 4, p_dark = 0.05, p_no_count = 0.05)
get_sample_loop(params)
```

The sample lists the time bins, then the environment modes that hold the lost photons, one
for each loss element of the loop (see the [Loss](loss.md) tutorial), here empty.

## Loss in the delay line

`η_loss_lines` gives the transmission amplitude of the delay line at each pass, so that a
photon going once around the loop survives with probability `η_loss_lines[i]^2`:

```@example loops
params = LoopSamplingParameters(n = 3, m = 4, η_loss_bs = nothing,
                                η_loss_lines = fill(0.9, 4), η_loss_source = nothing)
samples = [get_sample_loop(params) for _ in 1:500]
lost = [sum(s.state[5:end]) for s in samples]   # the modes after the 4 time bins
sum(lost) / length(lost)     # mean number of lost photons
```

## Photon counts in a time bin

Experiments with loops often look at the number of photons in some of the time bins, a
[partition](partitions.md) of the output modes. [`η_thermalization`](@ref) gives the
transmissivities of the thermalization scheme, and [`partition_thermalization`](@ref)
separates the last bin from the others. The photon-count distribution in the last bin
differs between indistinguishable and distinguishable photons:

```@example loops
n = 4
for T in (Bosonic, Distinguishable)
    p = LoopSamplingParameters(n = n, m = n, T = T, η = η_thermalization(n),
                               η_loss_bs = nothing, η_loss_lines = nothing, η_loss_source = nothing)
    ev = Event(p.i, PartitionCountsAll(partition_thermalization(n)), build_loop(p))
    compute_probability!(ev)
    counts = ev.proba_params.probability
    println(rpad(string(T), 16), [round(pr, digits = 3) for pr in counts.proba])
end
```

Each line lists the probabilities of `0, 1, …, n` photons in the last bin. The phases are
random here, so each run of the parameters gives a different distribution.
