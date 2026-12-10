# Gram-matrix tomography

```@docs
BosonSampling.GramTomography
```

## Exported functions

`using BosonSampling.GramTomography` brings these into scope.

```@docs
BosonSampling.GramTomography.plan_required_cycles
BosonSampling.GramTomography.reconstruct_gram
BosonSampling.GramTomography.bargmann_invariant
BosonSampling.GramTomography.project_gram
BosonSampling.GramTomography.reconstruct_states
BosonSampling.GramTomography.physical_tomography
BosonSampling.GramTomography.physical_tomography_from_experiment
BosonSampling.GramTomography.physical_tomography_from_samples
```

## Simulated experiments

Not exported. `physical_tomography` calls the hybrid and Fourier routes; call
them directly for their method-specific outputs.

```@docs
BosonSampling.GramTomography.physical_tomography_hybrid
BosonSampling.GramTomography.physical_tomography_one_shot
BosonSampling.GramTomography.physical_tomography_fourier
BosonSampling.GramTomography.one_shot_sample
BosonSampling.GramTomography.random_haar_unitary
```

## Correlator estimator

Invariants of order 2 and 3 from one experiment. The functions take `U` with rows
as inputs and work internally with its transpose, the manuscript's indexing.

```@docs
BosonSampling.GramTomography.one_shot_bargmann_order_2
BosonSampling.GramTomography.one_shot_bargmann_order_3
BosonSampling.GramTomography.bargmann_invariant_for_triple
BosonSampling.GramTomography.build_A_matrix_order_2
BosonSampling.GramTomography.empirical_mode_correlators
BosonSampling.GramTomography.distinguishable_correlator_baseline
BosonSampling.GramTomography.build_A_matrix_order_3
BosonSampling.GramTomography.empirical_3mode_correlators
BosonSampling.GramTomography.three_mode_correlator_subtraction
BosonSampling.GramTomography.predicted_3mode_moment
```

## Fourier and Hong–Ou–Mandel estimators

```@docs
BosonSampling.GramTomography.fourier_bargmann_estimate
BosonSampling.GramTomography.fourier_bargmann_population
BosonSampling.GramTomography.fourier_interferometer
BosonSampling.GramTomography.fourier_phase_factor
BosonSampling.GramTomography.hom_tomography_magnitudes
BosonSampling.GramTomography.estimate_B_ij
BosonSampling.GramTomography.hom_sample_coincidences
BosonSampling.GramTomography.hom_probabilities
BosonSampling.GramTomography.HOM_U
```

## Error bound

Not exported; call them as `GramTomography.frobenius_mse_bound_thm1` and so on.
`frobenius_mse_bound_thm1` is the one to use when choosing the number of samples
before an experiment. `V_delta_thm1` and `K_delta_thm1` are its building blocks.

```@docs
BosonSampling.GramTomography.frobenius_mse_bound_thm1
BosonSampling.GramTomography.V_delta_thm1
BosonSampling.GramTomography.K_delta_thm1
BosonSampling.GramTomography.M_T_thm1
BosonSampling.GramTomography.m_T
```

## Protocol steps

```@docs
BosonSampling.GramTomography.protocol_graph
BosonSampling.GramTomography.protocol_tree
BosonSampling.GramTomography.required_paths
BosonSampling.GramTomography.assemble_gram_from_bargmann
BosonSampling.GramTomography.tree_path
BosonSampling.GramTomography.regauge_to_tree
```

## Spanning trees

```@docs
BosonSampling.GramTomography.min_diameter_spanning_tree
BosonSampling.GramTomography.min_diameter_spanning_tree_bargmann
BosonSampling.GramTomography.max_weight_spanning_tree
BosonSampling.GramTomography.tree_diameter
```

## Estimators

```@docs
BosonSampling.GramTomography.simulate_bargmann_estimate
BosonSampling.GramTomography.bias_sqrt_B
BosonSampling.GramTomography.var_sqrt_B
BosonSampling.GramTomography.var_phase
```

## Gram matrices and state vectors

```@docs
BosonSampling.GramTomography.random_gram_matrix
BosonSampling.GramTomography.is_valid_gram
BosonSampling.GramTomography.project_psd
BosonSampling.GramTomography.project_unit_diag
BosonSampling.GramTomography.reconstruct_cholesky
BosonSampling.GramTomography.align_unitary
BosonSampling.GramTomography.powers_stormer_bound
```
