# Loss

Loss can be incorporated through [`BeamSplitter`](@ref)'s sending photons with some probability to extra environment modes. If a physical [`Interferometer`](@ref) has `m` modes, we create extra `m` modes representing lost photons. In reality, these would not be accessible, but we may still keep this information if necessary. This allows to post-select events upon a certain loss pattern, such as finding `l` (lost) photons in the environment modes.

## Conversions

In general, the function [`to_lossy`](@ref) converts physical `m`-mode objects into their `2m`-modes counterpart fitting the above model. For instance

    julia> n = 3; m = 4;

    julia> first_modes(n,m)
    state = [1, 1, 1, 0]

    julia> to_lossy(first_modes(n,m))
    state = [1, 1, 1, 0, 0, 0, 0, 0]

    julia> Subset(first_modes(n,m))   # creating a Subset
    subset = [1, 2, 3]

    julia> to_lossy(Subset(first_modes(n,m)))   # expanding it doesn't change the Subset
    subset = [1, 2, 3]

    julia> to_lossy(Subset(first_modes(n,m))).m   # but it is now of the correct size
    8

## Conventions

Each circuit element, such as [`BeamSplitter`](@ref) and [`PhaseShift`](@ref) can bear a certain amount of loss. We write it `η_loss`. It is the transmission amplitude of the beam splitter representing the loss process. Therefore the probability that a photon is not lost is `η_loss^2`.

## Lossy interferometers

The inclusion of loss creates bigger [`Interferometer`](@ref)'s, but half of their modes are not physical. Lossy interferometers, such as [`UniformLossInterferometer`](@ref), therefore carry both their physical `m`-mode matrix and the virtual `2m`-mode one.

The fields are named in such a way that all computations can be done without changes, as if we now used a `2m*2m` lossless interferometer. The physical quantities are labelled accordingly such as `m_real` and `U_physical`.

## Models implemented

Let us now discuss the various lossy elements available.
* [`UniformLossInterferometer`](@ref) : This simplest model is one where photons have an identical chance of being lost.
* [`GeneralLossInterferometer`](@ref): two unitaries `V` and `W` with a layer of mode-dependent loss between them.
* Lossy circuit elements : When constructing a [`LossyCircuit`](@ref) from elements, each element has its own loss characteristics. We also introduce lines, representing for instance optical fibers that have no interaction but can still be lossy.

## Circuits

When using `circuit_elements` to construct a lossy interferometer, the loss channel associated with mode `i` is always mode `m+i`. The `2m`-mode matrix of the circuit can therefore be used directly, as for a lossless interferometer, and the photons found in modes `m+1` to `2m` are those that were lost.
