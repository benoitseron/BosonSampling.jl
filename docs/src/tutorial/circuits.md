# Circuits

Interferometers can be built from smaller ones, including
[`UserDefinedInterferometer`](@ref)s and optical elements such as [`BeamSplitter`](@ref)
and [`PhaseShift`](@ref).

The first step is an empty circuit on `m = 6` modes, a [`LosslessCircuit`](@ref) (see the
[Loss](loss.md) tutorial for [`LossyCircuit`](@ref)):

```@example circuits
using BosonSampling, Random
Random.seed!(23)

my_circuit = LosslessCircuit(6)
nothing # hide
```

Its matrix is `nothing` until a first element is added. [`add_element!`](@ref) adds the
elements one by one, with the modes they act on. A 4-mode [`Fourier`](@ref) interferometer
on the first four modes:

```@example circuits
add_element!(circuit = my_circuit, interf = Fourier(4), target_modes = [1, 2, 3, 4])
```

`add_element!` returns the matrix of the circuit so far, updated at each call. Then a
balanced beam splitter on modes 5 and 6, and a random interferometer on all modes:

```@example circuits
add_element!(circuit = my_circuit, interf = BeamSplitter(1 / sqrt(2)), target_modes = [5, 6])
add_element!(circuit = my_circuit, interf = RandHaar(6), target_modes = [1, 2, 3, 4, 5, 6])
nothing # hide
```

The elements compose left to right in the order they are added, as rows of `U` are inputs:
the matrix of the circuit is the product of the matrices of the elements, each extended to
all six modes.

```@example circuits
my_circuit.U
```

The elements are kept in the field `circuit_elements`:

```@example circuits
typeof.(my_circuit.circuit_elements)
```

A circuit is an [`Interferometer`](@ref), used in events like any other:

```@example circuits
input = Input{Bosonic}(first_modes(3, 6))
compute_probability!(Event(input, FockDetection(ModeOccupation([1, 0, 1, 0, 1, 0])), my_circuit))
```

## A Mach-Zehnder interferometer

Two balanced beam splitters with a phase shift between them make a Mach-Zehnder
interferometer. A photon entering mode 1 leaves in mode 1 with probability
``\sin^2(\phi/2)``:

```@example circuits
function mach_zehnder(ϕ)
    c = LosslessCircuit(2)
    add_element!(circuit = c, interf = BeamSplitter(1 / sqrt(2)), target_modes = [1, 2])
    add_element!(circuit = c, interf = PhaseShift(ϕ), target_modes = [1])
    add_element!(circuit = c, interf = BeamSplitter(1 / sqrt(2)), target_modes = [1, 2])
    c
end

ϕ = π / 3
one_photon = Input{Bosonic}(first_modes(1, 2))
compute_probability!(Event(one_photon, FockDetection(ModeOccupation([1, 0])), mach_zehnder(ϕ))), sin(ϕ / 2)^2
```
