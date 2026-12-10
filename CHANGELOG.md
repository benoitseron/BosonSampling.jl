# Changelog

All notable changes to BosonSampling.jl are listed here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the package uses
[semantic versioning](https://semver.org/).

## [Unreleased]

### Added

- `BosonSampling.GramTomography`, a submodule for Gram-matrix tomography by Benoît Seron
  and collaborators: reconstruct the Gram matrix of the photons' internal states, and the
  states up to a unitary, from estimates of Bargmann invariants. This first part is the
  protocol on given invariant estimates: `plan_required_cycles`, `reconstruct_gram`,
  `bargmann_invariant`, `project_gram` and `reconstruct_states`, the exact
  minimum-diameter spanning tree, and the Theorem 1 error bound
  (`GramTomography.frobenius_mse_bound_thm1`). Load it with
  `using BosonSampling.GramTomography`.
- `GramTomography` estimates the invariants from boson-sampling samples: the
  correlator estimator (orders 2 and 3 from one experiment through any
  interferometer) and the Fourier estimator (any order, one experiment per
  invariant, with the Hong–Ou–Mandel experiment as its order-2 case). New exports:
  `physical_tomography_from_experiment` and `physical_tomography_from_samples`
  reconstruct the Gram matrix from samples, and `physical_tomography` simulates the
  whole experiment, with either estimator for the pairs. Interferometers follow the
  package convention: rows are inputs.
- A Gram-matrix tomography tutorial, with a figure of the error against the number of
  samples and the Theorem 1 bound (script in `docs/publication/gram_tomography/`).
- Graphs.jl is a new dependency.
- `minimize_over_unitary_matrices` (conjugate gradient over unitary matrices) is
  now loaded by `using BosonSampling`; before, its file had to be included by hand.

### Changed

- **Loss in circuits.** In a `LossyCircuit` each loss element now sends its lost photons
  to environment modes of its own, appended after the physical modes in the order the
  elements are added, and recorded in the new field `environment_modes`. Before, every
  mode had a single environment mode, shared by all the loss elements on it, so a
  photon lost at one element could re-enter the circuit at the next: two `LossyLine(0.8)`
  in series transmitted 0.078 instead of 0.64² ≈ 0.41. This changed the results of lossy
  loops with beam-splitter or source loss. A lossy circuit now has `m_real` physical
  modes plus one environment mode per loss channel (`m` in total) instead of `2 m_real`;
  inputs and outputs given on the physical modes are extended by the events, and
  `to_lossy` takes the total number of modes as an optional argument.
- The tutorials run their examples when the documentation is built, so their output is
  that of the current version. The Samplers and Loss tutorials are rewritten around
  `Event` and `sample!`, with the partially distinguishable, lossy and detector models;
  there are new examples in the other tutorials, a new Loops tutorial, and a worked
  example of a new detector model in Implementing new models.
- The Benchmarks page of the documentation now times the current samplers, with a
  script to reproduce it (`benchmarks/samplers_docs.jl`); permanent benchmarks are in
  MatrixPermanents.jl's documentation.
- PrettyTables 3 replaces PrettyTables 1, which depended on the deprecated Formatting.jl.
  Tables print as before.

### Fixed

- `noisy_sampler`, and so `sample!(ev, η)` for lossy partially distinguishable photons,
  mixed the occupation vector returned by `cliffords_sampler` (since the Clifford
  sampler fix of June 2025) into a list of modes: `sample!(ev, η)` threw a `BoundsError` and
  the keyword method returned wrong outcomes. It also merged photons that share an input
  mode. Both are fixed and tested against the exact distributions.
- `UniformLossInterferometer`, `GeneralLossInterferometer` and
  `UserDefinedLossyInterferometer` could not be used in an `Event`: they lacked the
  `LossParameters` trait. They are now lossy interferometers like `LossyCircuit`.
- `get_sample_loop` failed on a field that `LoopSamplingParameters` does not have.
- `visualize_sampling` accepts a `ModeOccupation`, such as the result of `sample!`, and
  takes a `filename` keyword (`nothing` draws in memory).
- Loading the package no longer prints a banner, and `certify!` no longer prints a debug
  line for each event.
- `add_element!` put an element acting on all the modes of a circuit before the elements
  already added, instead of after them as for smaller elements. A Mach-Zehnder
  interferometer built from two beam splitters and a phase shift therefore showed no
  interference. Elements now always compose in the order they are added.
- `minimize_over_unitary_matrices` passed the line-search polynomial to
  `PolynomialRoots.roots` in reverse order, so the step sizes were wrong and the
  optimization rarely converged. When the line search found no root it returned a
  zero step, which stalled the optimization for good; it now steps to the end of
  its search window. The conjugate gradient also kept the first gradient of each
  restart cycle instead of updating it every step.

## [1.2.0] - 2026-12-08

### Added

- Exact output probabilities of Gaussian states, pure or mixed and displaced or not:
  `gbs_probability` for photon-number-resolving detectors and `gbs_click_probability`
  for threshold detectors, with `vacuum_probability`. They are checked against a direct
  simulation in Fock space. (#66)
- `apply_interferometer` applies a unitary or lossy interferometer to a covariance matrix
  and displacement; `xxpp_state`, `xxpp_order`, `complex_displacement` and
  `passive_symplectic` convert between conventions. The conventions are listed in
  `src/boson_samplers/gaussian_tools.jl` and on the new "Gaussian states" docs page.

### Changed

- `gaussian_sampler` (photon-number-resolving detectors) is rewritten (#66):
  - it applies the event's interferometer, unitary or lossy; before, the interferometer
    was ignored and the samples were those of the input state;
  - displaced and mixed states are sampled correctly: the displacement drawn from the
    classical noise had the wrong mean, and its quadratures were reordered twice;
  - it returns `nsamples` samples: after `burn_in` steps, every `thinning`-th state of the
    chain, repeats included. Before, it returned the chain states from `burn_in` to
    `burn_in + thinning_rate`, without thinning;
  - an odd `mean_n` that a pure, undisplaced state can never produce is an error, instead
    of an endless loop; `max_tries` bounds the search for a proposal with `mean_n`
    photons;
  - it also accepts a covariance matrix and displacement directly:
    `gaussian_sampler_PNRD(V, R; mean_n, …)`.
- The `thinning_rate` keyword of `gaussian_sampler` is deprecated in favour of `thinning`.
- `gaussian_sampler_threshold` replaces `gaussian_sampler_treshold` (deprecated). It
  applies the interferometer, handles displaced and mixed (lossy) states, and returns
  `nsamples` properly thinned chain states; its click distributions match the exact ones
  (`gbs_click_probability`) within sampling noise. The old sampler ignored the
  interferometer and returned only the accepted moves of a window of the chain. (#66)
- `gaussian_sampler` with `ThresholdDetection` now post-selects by default on as many
  clicks as there are input modes holding a Gaussian state (it was 1), like the
  photon-number-resolving case, and `thinning` defaults to 10 (it was 100).
- `cliffords_sampler` sorts its sample in place. (#74)
- README and docs home page: Gaussian boson sampling listed, a quick-start example, the
  citation as a corrected BibTeX entry with its DOI, and a CI badge.

### Fixed

- `H_matrix`, and so `full_bunching_probability`, used the columns of the interferometer
  matrix as inputs, while the rest of the package uses rows: for a given interferometer,
  the bunching probability was that of the transposed interferometer (averages over
  Haar-random interferometers were right). With a complex Gram matrix, the Gram factor
  was also transposed. Both are checked against direct summation. (#96)
- `bunching_probability_brute_force_bosonic` could not run (it used an undefined
  variable and a missing field). It is replaced by `bunching_probability_brute_force`,
  which sums the output probabilities for any input; the old name is deprecated.
- `GeneralLossInterferometer` could not be constructed, and its matrix was the transpose
  of the documented `V * Diagonal(η) * W`. It now accepts any real vector
  `η`. (#97)
- `virtual_interferometer_uniform_loss(interf::Interferometer, η)` ignored `η`.
- The docstrings of `UniformLossInterferometer` and `GeneralLossInterferometer` called
  `η` a transmissivity; it is a transmission amplitude (survival probability `η^2`), as
  for the circuit elements. (#94)
- `hafnian(A; loop = true)` was wrong for complex matrices with a nonzero diagonal (its
  loop terms were complex-conjugated), failed for odd sizes and for the empty matrix,
  and rejected matrices that are symmetric only up to rounding errors. (#66)
- `CoherentState` and `ThermalState` used ħ = 1 (vacuum covariance I/2) while
  `VacuumState` and `SingleModeSqueezedVacuum` use ħ = 2 (vacuum covariance I), so inputs
  mixing them had a wrong covariance matrix. All now use ħ = 2.
- `rand_haar`, and so `RandHaar`, did not sample from the Haar measure: the QR factor `Q`
  was used without correcting its column phases, so for example `Re U[1,1]` was always
  negative. Results averaged over `RandHaar` interferometers were biased. (#40)
- `GaussianInput{CoherentState}` could not be constructed.
- `GaussianInput` checks that it gets one parameter per mode, instead of failing with a
  `BoundsError` or silently ignoring extra parameters. (#80)
- The docstrings of `UniformLossInterferometer` and `GaussianInput` list the constructors
  that exist. (#79)
- The docstrings of the Gaussian state types state their conventions (ħ = 2, xpxp order)
  and field types, and `GaussianEvent` has a docstring.
- Documentation cleanup:
  - every documented function and type now appears in the manual (83 were missing), on
    new pages for mode occupations, sources, circuits and loss, loops, and experimental
    data; the build has no warnings and uses Documenter 1;
  - the conventions page and the loss tutorial are now in the navigation, and the
    conventions page is rewritten (its interferometer formula had the wrong summation
    index);
  - all tutorial examples run: the circuit tutorial uses `LosslessCircuit`, the noisy
    sampler and distribution use their `loss` keyword, the certification tutorial is
    completed, and the Python page uses JuliaCall;
  - `noisy_sampler` and `noisy_distribution` document that `loss` is the probability
    that a photon is *not* lost;
  - the docstrings of `PartitionCount` and `mean_number_modes_occupied` were detached
    from their definitions, and `OutputMeasurementType`, `ThresholdDetection` and
    `generate_experimental_data` had none.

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
