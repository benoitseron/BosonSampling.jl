# Loss

Loss is modelled with beam splitters that send photons to extra environment modes. In an
experiment these modes are not accessible, but the simulation keeps them, so that events
can be post-selected on a loss pattern, such as finding `l` photons in the environment
modes. A lossy interferometer has `m_real` physical modes, followed by its environment
modes: `m_real` of them for the lossy interferometers below, where the loss channel of mode
`i` is mode `m_real + i`, and one per loss element in a [lossy circuit](#Lossy-circuits).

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

A lossy interferometer carries its matrix on all its modes, environment included, in the
field `U`, used for all computations, and the physical `m_real × m_real` block in
`U_physical`; `m` is the total number of modes. It is used like a lossless one: an
[`Event`](@ref) extends inputs and outputs given on the physical modes with empty
environment modes.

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
with a [`FockDetection`](@ref) on all `2m` modes:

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

[`to_lossy`](@ref) extends `m`-mode objects with empty environment modes by hand (to `2m`
modes by default):

```@example loss
to_lossy(first_modes(3, m))
```

## Lossy circuits

When a circuit is built from elements, each element can carry its own loss. A
[`LossyCircuit`](@ref) is filled with [`add_element_lossy!`](@ref), and each loss element
sends its lost photons to environment modes of its own, appended after the existing ones.
A lost photon therefore never re-enters the circuit. Here a balanced
[`LossyBeamSplitter`](@ref) whose two input arms transmit with amplitude `0.9`:

```@example loss
circuit = LossyCircuit(2)
add_element_lossy!(circuit, LossyBeamSplitter(1 / sqrt(2), 0.9), ModeList([1, 2], 2))
circuit.m, circuit.environment_modes
```

The circuit has 4 modes: the two physical modes, then the environment modes of the two
arms. `environment_modes` gives the physical mode whose loss each environment mode
records. Outputs can be given on the physical modes only, meaning that no photon is lost.
The Hong-Ou-Mandel effect survives the loss: two photons never leave in different modes,

```@example loss
hom_input = Input{Bosonic}(first_modes(2, 2))
compute_probability!(Event(hom_input, FockDetection(ModeOccupation([1, 1])), circuit))
```

while both are detected in mode 2 with probability ``\frac{1}{2} \cdot 0.9^4``:

```@example loss
compute_probability!(Event(hom_input, FockDetection(ModeOccupation([0, 2])), circuit))
```

Losses in series multiply. A photon going through three lossy lines, each transmitting with
amplitude `0.8`, survives with probability ``0.64^3``:

```@example loss
line = LossyCircuit(1)
for _ in 1:3
    add_element_lossy!(line, LossyLine(0.8), ModeList([1], 1))
end
compute_probability!(Event(Input{Bosonic}(first_modes(1, 1)), FockDetection(ModeOccupation([1])), line)), 0.64^3
```

A loss element adds its environment modes even when it loses nothing (`η_loss = 1`), so the
size of a circuit depends only on its elements.

The time-bin loops of the [Loops](loops.md) tutorial are lossy circuits built this way.
