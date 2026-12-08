# Conventions

## Interferometers

An interferometer ``U`` maps the input creation operators to the output ones as

```math
\hat a_j^\dagger \rightarrow \sum_{k=1}^{m} U_{jk}\, \hat b_k^\dagger ,
```

so **rows correspond to inputs and columns to outputs**: a single photon entering mode
``j`` leaves in mode ``k`` with probability ``|U_{jk}|^2``.

These are the conventions of [Tichy](https://arxiv.org/abs/1312.4266), used by most
authors. [Shchesnovich](https://arxiv.org/abs/1410.1506) writes
``\hat a_k^\dagger = \sum_l U_{kl} \hat b_l^\dagger`` with the roles of the matrices
exchanged: his ``U`` is our ``U^\dagger``, and his Gram matrix is the transpose of ours
(see below).

For ``n`` photons in input modes ``\vec r`` detected in output modes ``\vec s``, the
scattering matrix is ``M = U_{\vec d(\vec r), \vec d(\vec s)}``, where the mode assignment
list ``\vec d`` gives the mode of each photon (Tichy; Shchesnovich uses the same).

## Names

* input state: `r` or `input_state`;
* output state: `s` or `output_state`; a more general detection is an `output_measurement`;
* interferometer matrix: `U`; Tichy's scattering matrix ``M``: `scattering_matrix`;
* number of modes: `m`;
* number of photons: `n` or `number_photons`.

## Gram matrices

The Gram matrix of partially distinguishable photons is
``S_{ij} = \langle \phi_i | \phi_j \rangle``, ``i, j = 1, …, n``, where ``\phi_i`` is the
internal state of photon ``i``. Swapping the labels of two photons swaps the
corresponding rows and columns of ``S``. See [`GramMatrix`](@ref).

## Gaussian-state conventions

Gaussian states use quadratures with ħ = 2 (the vacuum has covariance matrix ``I``) and
``\hat a = (\hat x + i \hat p)/2``. Inputs store their quadratures mode by mode, in xpxp
order; the exact probabilities and the samplers use xxpp order. The interferometer
convention is the same as above. See the [Gaussian states](functions/gaussian.md) page for details.

## Total variation distance

[`tvd`](@ref) returns ``\sum_i |p_i - q_i|``, **without** the factor ``1/2`` that some
authors include.

## Precision of probabilities

The `precision` stored with an [`EventProbability`](@ref) is set to `eps()` by the exact
methods. It is not a rigorous error bound: rounding errors in the permanents can be
larger.

## Indexing

Modes and photons are counted from 1, as everywhere in Julia.
