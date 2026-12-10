# Basic usage

This tutorial introduces the building blocks of a boson sampling experiment. An
[`Input`](@ref) enters an [`Interferometer`](@ref), and we ask for the probability of an
output measurement ([`OutputMeasurementType`](@ref)). The three are linked by an
[`Event`](@ref), which also holds the probability. Computing probabilities is often the
most expensive step, so it is done only on request, by [`compute_probability!`](@ref), which
fills the [`EventProbability`](@ref) of the event.

```@example basic
using BosonSampling, Random
Random.seed!(42)
nothing # hide
```

## Input

There are three kinds of input, by the distinguishability of the photons:
[`Bosonic`](@ref) (indistinguishable), [`Distinguishable`](@ref), and [`PartDist`](@ref)
(partially distinguishable). `PartDist` holds several models of partial distinguishability:

* [`OneParameterInterpolation`](@ref): every pair of photons has the same overlap `x`;
* [`RandomGramMatrix`](@ref): a random Gram matrix;
* [`UserDefinedGramMatrix`](@ref): a Gram matrix of your choice;
* [`Undef`](@ref): no model given.

An input starts from a [`ModeOccupation`](@ref), the number of photons in each mode.
[`random_occupancy`](@ref) places `n` photons at random in `m` modes:

```@example basic
n = 3   # photons
m = 6   # modes
my_mode_occupation = ModeOccupation(random_occupancy(n, m))
```

An input of indistinguishable photons in these modes is

```@example basic
my_input = Input{Bosonic}(my_mode_occupation)
nothing # hide
```

Besides the modes, it holds the [`GramMatrix`](@ref) of the photons, which describes their
distinguishability. The matrix itself is the field `S`; for indistinguishable photons every
entry is 1:

```@example basic
my_input.G.S
```

For [`Distinguishable`](@ref) photons, here in the [`first_modes`](@ref), it is the identity:

```@example basic
Input{Distinguishable}(first_modes(n, m)).G.S
```

A [`RandomGramMatrix`](@ref) input draws its Gram matrix at random:

```@example basic
Input{RandomGramMatrix}(first_modes(n, m)).G.S
```

and a [`OneParameterInterpolation`](@ref) input takes the overlap `x` as an extra argument:

```@example basic
my_input = Input{OneParameterInterpolation}(first_modes(n, m), 0.7)
my_input.G.S
```

`x = 1` gives indistinguishable photons and `x = 0` distinguishable ones.

## Interferometer

The second building block is the interferometer. Boson sampling commonly uses a
Haar-random unitary matrix ([`RandHaar`](@ref)); its matrix is the field `U`:

```@example basic
my_random_interf = RandHaar(m)
my_random_interf.U
```

Rows are inputs and columns outputs: a single photon entering mode `j` leaves in mode `k`
with probability `abs2(U[j, k])` (see the [Conventions](../conventions.md)). Other
interferometers include the [discrete Fourier
transform](https://en.wikipedia.org/wiki/Discrete_Fourier_transform) ([`Fourier`](@ref)) and
the [Hadamard transform](https://en.wikipedia.org/wiki/Hadamard_transform)
([`Hadamard`](@ref), for a power of 2 modes). `is_unitary` checks a matrix:

```@example basic
is_unitary(Fourier(m).U), is_unitary(Hadamard(8).U)
```

Any unitary matrix can be used through [`UserDefinedInterferometer`](@ref):

```@example basic
sigma_y = [0 -1im; 1im 0]
my_interf = UserDefinedInterferometer(sigma_y)
```

Interferometers can also be assembled from optical elements; see the
[Circuits](circuits.md) tutorial.

## Output measurements

The output measurement says what is observed. For the photon count in every mode, it is a
[`FockDetection`](@ref), built from a [`ModeOccupation`](@ref). Other types include
[`PartitionCount`](@ref), the photon counts in groups of output modes (see the
[Partitions](partitions.md) tutorial), and [`FockSample`](@ref), an output still to be
sampled (see the [Samplers](boson_samplers.md) tutorial).

Here three photons enter the first three of nine modes of a Fourier interferometer, and we
ask for the probability that they leave in the same three modes:

```@example basic
n = 3
m = n^2
my_input = Input{Bosonic}(first_modes(n, m))
out = FockDetection(first_modes(n, m))
ev = Event(my_input, out, Fourier(m))
compute_probability!(ev)
```

The probability is also stored in the event:

```@example basic
ev.proba_params.probability
```

The same steps work for any input. The probability that partially distinguishable photons,
with a random Gram matrix, leave in the last three modes of a random interferometer is

```@example basic
my_input = Input{RandomGramMatrix}(first_modes(n, m))
out = FockDetection(ModeOccupation([0, 0, 0, 0, 0, 0, 1, 1, 1]))
ev = Event(my_input, out, RandHaar(m))
compute_probability!(ev)
```

Threshold detectors only tell whether a mode received photons.
[`ThresholdFockDetection`](@ref) gives the probability of a click pattern, summed over the
photon numbers that produce it:

```@example basic
ev = Event(Input{Bosonic}(first_modes(3, 4)), ThresholdFockDetection(ThresholdModeOccupation([1, 1, 0, 0])), RandHaar(4))
compute_probability!(ev)
```

## Working with the types

Julia lets packages define operations on their own types. For instance, two
[`ModeOccupation`](@ref)s add mode by mode:

```@example basic
s1 = ModeOccupation([1, 2, 3, 4])
s2 = ModeOccupation([1, 0, 1, 0])
s1 + s2
```

Other such functions include [`zeros`](@ref Base.zeros(::ModeOccupation)) and
[`cat`](@ref Base.cat(::ModeOccupation, ::ModeOccupation)). A [`ModeList`](@ref) gives the
mode of each photon instead, and [`fill_arrangement`](@ref) converts an occupation to that
list:

```@example basic
fill_arrangement(s1)
```
