# Implementing new models

New models, such as new detectors (noisy, threshold, inefficient…), can be added without
changing the package: a new type and a method for it are enough, and every function that
uses [`sample!`](@ref) or [`compute_probability!`](@ref) works with the new model. Julia
compiles the new code like the package's own, so it runs as fast.

## Example: inefficient detectors

Suppose the detectors see each photon only with probability `η`. This is a new
[`OutputMeasurementType`](@ref). Like [`FockSample`](@ref), it holds the observed
[`ModeOccupation`](@ref) `s`, unknown until sampled, and its own parameter:

```@example models
using BosonSampling, Random
Random.seed!(29)

mutable struct InefficientFockSample <: OutputMeasurementType
    s::Union{ModeOccupation, Nothing}   # observed output, unknown until sampled
    η::Real                             # probability that a photon is detected

    InefficientFockSample(η::Real) = new(nothing, η)
end
```

Sampling it means sampling the ideal output, then keeping each photon with probability `η`.
A method of `sample!` for events with this measurement does it, reusing the package's
samplers for the first step:

```@example models
function BosonSampling.sample!(ev::Event{TIn, InefficientFockSample}) where {TIn <: InputType}
    ideal = sample!(Event(ev.input_state, FockSample(), ev.interferometer))
    η = ev.output_measurement.η
    detected = [count(_ -> rand() < η, 1:k) for k in ideal.state]
    ev.output_measurement.s = ModeOccupation(detected)
end
```

The new detector is now used like the others, for any input type:

```@example models
n, m = 4, 8
interf = RandHaar(m)
input = Input{Bosonic}(first_modes(n, m))
sample!(Event(input, InefficientFockSample(0.5), interf))
```

On average `n η = 2` photons are detected:

```@example models
samples = [sample!(Event(input, InefficientFockSample(0.5), interf)) for _ in 1:2000]
sum(s -> sum(s.state), samples) / length(samples)
```

Partially distinguishable photons go through the same code:

```@example models
sample!(Event(Input{OneParameterInterpolation}(first_modes(n, m), 0.8), InefficientFockSample(0.5), interf))
```

The package's [`DarkCountFockSample`](@ref) and [`RealisticDetectorsFockSample`](@ref) are
written in the same way (see `src/boson_samplers/sample.jl`). A new model of probabilities
adds a method of [`compute_probability!`](@ref) instead.

## Why Julia

A package that links fast code in a compiled language (C, Fortran) with an easy interface in
a slow one (Python) makes such extensions hard: a new model must be written in the fast
language to run fast. In Julia the new model is as fast as the package, which suits
experimentalists who need the details of their own setup as well as theorists who want to
try new models, such as nonlinear boson sampling. The package can still be called from
Python; see the [Python API](python_API.md) tutorial.
