# Computing the photon counting statistics

The functions of this tutorial compute whole output distributions, for small numbers of
photons. They index the outputs by mode assignment lists: the mode of each photon, in every
order. [`output_mode_occupation`](@ref) lists them:

```@example distr
using BosonSampling, Random, Plots
Random.seed!(19)

n = 2   # photons
m = 2   # modes
output_mode_occupation(n, m)
```

A distribution `p` is indexed the same way: `p[i]` is the probability of the outcome
`output_mode_occupation(n, m)[i]`. (To index by occupations instead, with one entry per
pattern, use [`full_distribution`](@ref).)

## Theoretical distribution

The Hong-Ou-Mandel effect shows the effect of partial distinguishability. In experiments, a
time delay ``\Delta \tau`` between the two photons makes them partially distinguishable: for
Gaussian wave packets of spectral width ``\Delta \omega``, their overlap is
``e^{-(\Delta \omega \Delta \tau)^2/2}``. We use it as the parameter `x` of
[`OneParameterInterpolation`](@ref), so that the photons are indistinguishable at zero delay
and become distinguishable at long delays.

Two photons enter the two modes of a balanced [`BeamSplitter`](@ref), and
[`theoretical_distribution`](@ref) gives the probability of each output. The coincidence
probability, one photon in each mode, is that of the outputs `[1, 2]` and `[2, 1]`:

```@example distr
B = BeamSplitter(1 / sqrt(2))
delays = -3:0.05:3                 # Δω Δτ
p_coinc = map(delays) do d
    input = Input{OneParameterInterpolation}(first_modes(n, m), exp(-d^2 / 2))
    p = theoretical_distribution(input = input, interf = B)
    p[2] + p[3]
end
plot(delays, p_coinc; xlabel = "Δω Δτ", ylabel = "coincidence probability", legend = false)
```

The dip to 0 at zero delay is the Hong-Ou-Mandel effect; for distinguishable photons the
coincidence probability is ``1/2``.

## Noisy distribution

[`noisy_distribution`](@ref) computes the distribution of partially distinguishable photons
on a lossy interferometer, the model of [`noisy_sampler`](@ref). Despite its name, the `loss`
keyword is the probability that a photon is **not** lost.

```@example distr
n = 3
m = 5
input = Input{OneParameterInterpolation}(first_modes(n, m), 0.7)
interf = RandHaar(m)
res = noisy_distribution(input = input, interf = interf, loss = 0.7)
length(res)
```

`res` holds three distributions, chosen by the keywords `exact`, `approx` and `samp`, all
`true` by default:

* `res[1]` is the exact distribution, the noisy version of [`theoretical_distribution`](@ref);
* `res[2]` truncates the probabilities by neglecting the highest orders of interference;
* `res[3]` is estimated from samples of a Metropolis sampler of the exact distribution.

```@example distr
p_exact, p_approx, p_samp = res
k = 1:length(p_exact)
plot(k, [p_exact p_approx p_samp]; label = ["exact" "approximate" "sampled"],
     xlabel = "output index", ylabel = "probability", marker = [:none :circle :x], size = (700, 350))
```

With `exact = false, approx = false`, only the sampled distribution is computed.
