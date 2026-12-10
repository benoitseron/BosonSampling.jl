# Benchmarks

## Permanents

Output probabilities of indistinguishable photons are permanents of submatrices of the
interferometer:

```math
|\langle l_1,…,l_m|\hat{U}|k_1,…,k_m\rangle|^2 = \frac{|\mathrm{Perm}(U_{k,l})|^2}{k_1!… k_m!\, l_1! … l_m!}.
```

The package computes them with
[MatrixPermanents.jl](https://github.com/randsley/MatrixPermanents.jl), which chooses the
algorithm (Ryser, Glynn, or methods that exploit structure such as repeated rows or
sparsity) and uses several threads for large matrices. Its
[benchmarks](https://randsley.github.io/MatrixPermanents.jl/stable/benchmarks/) compare it
with other implementations.

## Samplers

Mean time to draw one sample for `n` photons in the first `n` of `m = n²` modes of a
Haar-random interferometer:

- **Bosonic**: indistinguishable photons, `sample!` on an `Input{Bosonic}`, with the
  algorithm of Clifford & Clifford. The cost is dominated by permanents of growing
  submatrices, `O(n 2ⁿ + m n²)`.
- **Distinguishable**: `sample!` on an `Input{Distinguishable}`; each photon is sampled
  independently, `O(n m)`.
- **Partially distinguishable**: `Input{OneParameterInterpolation}` with `x = 0.9`, through
  the exact Householder sampler. It embeds the problem into `n m` modes, so a single
  `sample!` call is slow; `sample_multiple` prepares the embedding once per batch, and the
  times are per sample in batches of 20.
- **Lossy**: `sample!(ev, η)` with `x = 0.9` and transmission `η = 0.5`, with the
  algorithm of [Renema et al.](https://arxiv.org/abs/1907.00022): each photon is lost with
  probability `1 − η`, and each survivor is indistinguishable with probability `x`. Only
  about `x η n` photons go through the bosonic sampler.

![Mean time per sample of the samplers](samplers.png)

| n | m | Bosonic | Distinguishable | Partially distinguishable, x = 0.9 | Lossy, x = 0.9, η = 0.5 |
|---|---|---|---|---|---|
| 2 | 4 | 0.9 µs | 0.4 µs | 4.8 µs | 1.2 µs |
| 4 | 16 | 3.0 µs | 0.9 µs | 11.0 µs | 1.9 µs |
| 6 | 36 | 14.5 µs | 2.1 µs | 129.7 µs | 4.4 µs |
| 8 | 64 | 35.3 µs | 4.4 µs | 832.9 µs | 9.1 µs |
| 10 | 100 | 86.8 µs | 8.7 µs | 5.2 ms | 14.9 µs |
| 12 | 144 | 277.7 µs | 14.5 µs | 25.3 ms | 23.9 µs |
| 14 | 196 | 1.0 ms | 20.0 µs | 108.6 ms | 40.4 µs |
| 16 | 256 | 6.2 ms | 33.8 µs | 322.0 ms | 64.7 µs |
| 18 | 324 | 23.7 ms | 38.4 µs | – | 107.3 µs |
| 20 | 400 | 123.5 ms | 55.2 µs | – | 172.2 µs |

Measured with BosonSampling.jl 1.2 (development version), Julia 1.13.3, on an Apple M1 with
one thread. With more threads the permanents run in parallel: on eight threads the bosonic
sampler takes about 45 ms per sample at `n = 20`. To reproduce, run from the repository
root

    julia --project=. -t 1 benchmarks/samplers_docs.jl
