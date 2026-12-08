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
