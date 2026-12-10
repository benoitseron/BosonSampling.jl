# Loss

Loss is modelled with beam splitters that send photons to extra environment modes. If a
physical [`Interferometer`](@ref) has `m` modes, `m` extra modes hold the lost photons: the
loss channel of mode `i` is mode `m + i`. In an experiment these modes are not accessible,
but the simulation keeps them, so that events can be post-selected on a loss pattern, such
as finding `l` photons in the environment modes.

For lossy partially distinguishable photons, the faster approximate sampler
`sample!(ev, η)` is described in the [Samplers](boson_samplers.md) tutorial.

## Conventions

The loss of each element is given by `η`, the transmission **amplitude** of the beam
splitter that models it: a photon survives with probability ``η^2``. (The `η` of
`sample!(ev, η)` and the `loss` keyword of [`noisy_sampler`](@ref) are, instead, survival
probabilities.)

## Lossy interferometers

The simplest model is [`UniformLossInterferometer`](@ref): every photon has the same chance
of being lost, in front of a physical interferometer.

```@example loss
using BosonSampling, Random
Random.seed!(7)

m = 4
η = sqrt(0.8)          # each photon survives with probability 0.8
U = RandHaar(m)
interf = UniformLossInterferometer(η, U)
size(interf.U)
```

A lossy interferometer carries its `2m × 2m` virtual matrix in the field `U`, used for all
computations, and the physical `m × m` one in `U_physical`; `m_real` is the number of
physical modes. It is used like a lossless one: an [`Event`](@ref) extends `m`-mode inputs to
`2m` modes by itself.

```@example loss
n = 2
input = Input{Bosonic}(first_modes(n, m))
ev = Event(input, FockSample(), interf)
sample!(ev)
```

The first `m` entries are the detected photons and the last `m` the lost ones. Sampling many
events gives the distribution of the number of lost photons, binomial with survival
probability `0.8`:

```@example loss
lost = [sum(sample!(Event(input, FockSample(), interf)).state[m+1:end]) for _ in 1:2000]
[count(==(l), lost) / length(lost) for l in 0:n]
```

```@example loss
[binomial(n, l) * 0.2^l * 0.8^(n - l) for l in 0:n]
```

The probability of a given pattern, here both photons detected in modes 1 and 2, is computed
with a [`FockDetection`](@ref) on `2m` modes:

```@example loss
detected = ModeOccupation([1, 1, 0, 0, 0, 0, 0, 0])
compute_probability!(Event(input, FockDetection(detected), interf))
```

which is the lossless probability times ``0.8^2``:

```@example loss
0.8^2 * compute_probability!(Event(input, FockDetection(ModeOccupation([1, 1, 0, 0])), U))
```

[`GeneralLossInterferometer`](@ref) puts a layer of mode-dependent loss between two
interferometers `V` and `W`:

```@example loss
V, W = RandHaar(m).U, RandHaar(m).U
g = GeneralLossInterferometer([1.0, 0.9, 0.8, 0.5], V, W)
compute_probability!(Event(input, FockDetection(detected), g))
```

[`to_lossy`](@ref) converts `m`-mode objects to their `2m`-mode counterparts by hand:

```@example loss
to_lossy(first_modes(3, m))
```

## Lossy circuits

When a circuit is built from elements, each element can carry its own loss. A
[`LossyCircuit`](@ref) is filled with `add_element_lossy!`; here a balanced
[`LossyBeamSplitter`](@ref) whose two input arms transmit with amplitude `0.9`:

```@example loss
circuit = LossyCircuit(2)
add_element_lossy!(circuit, LossyBeamSplitter(1 / sqrt(2), 0.9), ModeList([1, 2], 2))
nothing # hide
```

The Hong-Ou-Mandel effect survives the loss: two photons never leave in different modes,

```@example loss
hom_input = Input{Bosonic}(first_modes(2, 2))
compute_probability!(Event(hom_input, FockDetection(ModeOccupation([1, 1, 0, 0])), circuit))
```

while both are detected in mode 2 with probability ``\frac{1}{2} \cdot 0.9^4``:

```@example loss
compute_probability!(Event(hom_input, FockDetection(ModeOccupation([0, 2, 0, 0])), circuit))
```

The time-bin loops of the [Loops](loops.md) tutorial are lossy circuits built this way.
