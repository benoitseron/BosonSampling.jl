# Changelog

All notable changes to BosonSampling.jl are listed here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the package uses
[semantic versioning](https://semver.org/).

## [Unreleased]

### Fixed

- `rand_haar`, and so `RandHaar`, did not sample from the Haar measure: the QR factor `Q`
  was used without correcting its column phases, so for example `Re U[1,1]` was always
  negative. Results averaged over `RandHaar` interferometers were biased. (#40)
- `GaussianInput{CoherentState}` could not be constructed.
- `GaussianInput` checks that it gets one parameter per mode, instead of failing with a
  `BoundsError` or silently ignoring extra parameters. (#80)
- The docstrings of `UniformLossInterferometer` and `GaussianInput` list the constructors
  that exist. (#79)

### Changed

- `cliffords_sampler` sorts its sample in place. (#74)

## [1.1.0] - 2026-12-08

### Changed

- Permanents are computed with [MatrixPermanents.jl](https://github.com/randsley/MatrixPermanents.jl)
  instead of Permanents.jl. `permanent` is `MatrixPermanents.permanent`, re-exported.
  `hafnian` (including `loop = true`) and `ryser_tensor` now live in this package (`src/permanents/`).
- The Clifford & Clifford sampler uses the package's convention that rows of `U` are
  inputs, so its samples match `compute_probability!`.
- Julia 1.10 or later is required. Stdlib compat is relaxed to `1`; CSV 0.10 is allowed.
- Removed dependencies that the package does not use: DataStructures, Dierckx, EpollShim_jll,
  FileIO, Interpolations, ITensors, KeywordDispatch, LaTeXStrings, Profile, ProfileView,
  Revise and TimerOutputs.

### Added

- Partial-distinguishability sampler based on Householder reflections, used by `sample!`
  for every `PartDist` input (arXiv:2406.17682).
- `MixedDensityMatrices` input type and a sampler for mixed internal states.
- `sample_multiple`, which draws many samples at once, optionally on several threads.
- One-way-function boson sampling: the CDF estimator `estimate_S` and its timing helpers.
- Gram matrix generation and decomposition functions, with validation.
- Gaussian boson sampling validation tools, threshold-detection distributions with loss,
  and loop-architecture functions.

### Fixed

- `hafnian` and the loop hafnian (`hafnian(A; loop = true)`) were wrong for most matrix sizes: the trace formula lacked
  its sign and the division by multiplicity factorials.
- `classical_sampler` always sent the photons from the first `n` modes, whatever the input.
- `distinguishable_probability` did not sum to 1 when an input mode held several photons.
- The Householder sampler and its complex Gram matrix convention.
- `LossyLoop`'s constructor referred to an undefined variable.
- The keyword form of `add_element!` is restored.
- `scattershot_sampling` called `counter`, which the package never loaded, and failed on
  input/output pairs that were not sampled.
- `possible_threshold_detections` was defined twice, and handled no-click events wrongly.

### Tests and CI

- New tests for permanents, tensor permanents and hafnians against brute force, and for
  the samplers against exact distributions on random interferometers.
- The test suite runs again in CI, on Julia 1.10 and the current release, on Ubuntu and
  macOS. Documentation is deployed with `GITHUB_TOKEN`.

## [1.0.2] - 2022-11-15

Earlier releases have no changelog; see the
[GitHub releases](https://github.com/benoitseron/BosonSampling.jl/releases).
