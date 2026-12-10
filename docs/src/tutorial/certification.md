# Validation

How can we tell that a boson sampler works, from its samples? This tutorial shows two
tools of the package: a Bayesian test between two hypotheses, and the comparison of
photon-count distributions in partitions of the output modes.

## Bayesian test

The Bayesian test compares two hypotheses about the samples, for instance indistinguishable
against distinguishable photons. It works directly on the output patterns of the
experiment.

As an example, we generate 50 events from indistinguishable photons with
[`generate_experimental_data`](@ref):

```@example certification
using BosonSampling, Random
Random.seed!(17)

n, m = 4, 6
interf = RandHaar(m)
events = generate_experimental_data(n_events = 50, n = n, m = m, interf = interf, TIn = Bosonic)
nothing # hide
```

The two hypotheses are the probabilities of each event for indistinguishable photons
([`p_B`](@ref)) and for distinguishable ones ([`p_D`](@ref)):

```@example certification
p_q = HypothesisFunction(p_B)
p_a = HypothesisFunction(p_D)
certif = Bayesian(events, p_q, p_a)
certify!(certif)
certif.confidence
```

`certif.confidence` is the probability that the events come from the first hypothesis, here
indistinguishable photons, starting from equal odds. `certif.probabilities` holds its value
before the first event and after each one. The test stops early once the odds pass 1000 to
1 either way (the keywords `max_χ` and `min_χ` of [`certify!`](@ref)), so it shows how
quickly the test decides:

```@example certification
using Plots
plot(0:length(certif.probabilities)-1, certif.probabilities; xlabel = "number of events",
     ylabel = "confidence in p_B", legend = false, marker = :circle)
```

With events from distinguishable photons the test goes the other way:

```@example certification
events_d = generate_experimental_data(n_events = 50, n = n, m = m, interf = interf, TIn = Distinguishable)
certif_d = Bayesian(events_d, p_q, p_a)
certify!(certif_d)
certif_d.confidence
```

## Distance between distributions

For small systems, the samples can also be compared with the exact output distributions.
[`full_distribution`](@ref) computes them, and [`tvd`](@ref) gives the total variation
distance (without the factor ``1/2``):

```@example certification
dist_b = full_distribution(Input{Bosonic}(first_modes(n, m)), interf)
dist_d = full_distribution(Input{Distinguishable}(first_modes(n, m)), interf)
tvd(dist_b.proba, dist_d.proba)
```

The empirical distribution of the 50 bosonic events is closer to the bosonic distribution
than to the distinguishable one, although 50 events are far too few for an accurate
histogram over all the patterns:

```@example certification
patterns = [o.state for o in dist_b.counts]
frequencies = zeros(length(patterns))
for ev in events
    frequencies[findfirst(==(ev.output_measurement.s.state), patterns)] += 1 / length(events)
end
tvd(frequencies, dist_b.proba), tvd(frequencies, dist_d.proba)
```

For larger systems, the photon counts in a [partition](partitions.md) of the output modes
take the place of the full distribution: their distribution is computed efficiently, and
needs far fewer samples to estimate.
