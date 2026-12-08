# BosonSampling

[![](https://img.shields.io/badge/docs-stable-blue.svg)](https://benoitseron.github.io/BosonSampling.jl/stable/)
[![](https://img.shields.io/badge/docs-dev-blue.svg)](https://benoitseron.github.io/BosonSampling.jl/dev/)

BosonSampling.jl simulates multi-photon interferometry in Julia: standard, scattershot and
Gaussian boson sampling, with samplers, exact output probabilities, and tools for
certification and optimization.

## Functionalities

* Boson samplers for indistinguishable, distinguishable and partially distinguishable
  photons, with loss
* Gaussian boson sampling: squeezed, coherent and thermal inputs, photon-number-resolving
  and threshold detectors, with exact output probabilities and Metropolis samplers
* Bunching tools and functions
* Tools to validate experimental boson samplers (Bayesian tests and other certification
  methods)
* User-defined optical circuits built from optical elements, including lossy elements and
  time-bin loops
* Optimization over unitary matrices (in `src/optimization`, loaded separately; see the
  Optimization tutorial)
* Photon counting statistics in subsets and partitions of the output modes
* Tools to study permanent and generalized matrix function conjectures

Permanents are computed with [MatrixPermanents.jl](https://github.com/randsley/MatrixPermanents.jl).
The package can also be called from Python, see the
[Python API tutorial](tutorial/python_API.md).

## Installation

To install the package, launch a Julia REPL session and type

    julia> using Pkg; Pkg.add("BosonSampling")

Alternatively type on the `]` key. Then enter

    add BosonSampling

To use the package, write

    using BosonSampling

in your file.

## Example

```julia
using BosonSampling

n, m = 3, 6
input = Input{Bosonic}(first_modes(n, m))     # 3 indistinguishable photons in 6 modes
interf = RandHaar(m)                          # Haar-random interferometer

# probability of an output pattern
ev = Event(input, FockDetection(ModeOccupation([0, 1, 0, 1, 1, 0])), interf)
compute_probability!(ev)

# a sample from the output distribution
ev = Event(input, FockSample(), interf)
sample!(ev)

# partially distinguishable photons
input = Input{OneParameterInterpolation}(first_modes(n, m), 0.8)

# Gaussian boson sampling: squeezed vacuum in 4 modes, threshold detectors, 2 clicks
g = GaussianInput{SingleModeSqueezedVacuum}(first_modes(4, m), fill(0.5, m))
gaussian_sampler(GaussianEvent(g, ThresholdDetection(), interf); nsamples = 3, mean_val = 2)
```

## Citation

If you use this package, please cite

```bibtex
@misc{seron2022bosonsampling,
  title         = {BosonSampling.jl: A Julia package for quantum multi-photon interferometry},
  author        = {Seron, Benoit and Restivo, Antoine},
  year          = {2022},
  eprint        = {2212.09537},
  archivePrefix = {arXiv},
  doi           = {10.48550/arXiv.2212.09537}
}
```

## Authors & License

  - [Benoît Seron](mailto:benoitseron@gmail.com)
  - [Antoine Restivo](mailto:antoinerestivo@hotmail.fr)

Contact can be made by clicking on our names.

The original research presented in the package is done in collaboration with Dr. Leonardo Novo, Prof. Nicolas Cerf.

BosonSampling.jl is licensed under the [MIT license](https://github.com/benoitseron/BosonSampling.jl/blob/main/LICENSE).
