# Validation

Let's now see how we can use the tools of this package to validate boson samplers. Suppose we are given experimental results, how do we know that the boson sampler works?

Multiple methods exist to achieve this. We will focus here on a more general scheme as developed by the authors, which encompasses the majority of the methods used in the literature.

To do this, we look at photon counting in partition of the output modes of the interferometer. Generating this distribution is efficient and described in an other section of this tutorial. Through this, we can for instance try to see if the experimental dataset is more coherent with the hypothesis of indistinguishable particles, versus that of distinguishable ones.

We use a Bayesian test to do this. It can be used directly on the output patterns of the experiment, without grouping the modes into partitions.

As an example, we generate 50 events from indistinguishable photons with [`generate_experimental_data`](@ref):

    julia> n = 4; m = 6;

    julia> interf = RandHaar(m);

    julia> events = generate_experimental_data(n_events = 50, n = n, m = m, interf = interf, TIn = Bosonic);

The two hypotheses are the probabilities of each event for indistinguishable photons ([`p_B`](@ref)) and for distinguishable ones ([`p_D`](@ref)):

    julia> p_q = HypothesisFunction(p_B);

    julia> p_a = HypothesisFunction(p_D);

    julia> certif = Bayesian(events, p_q, p_a);

    julia> certify!(certif);

    julia> certif.confidence
    0.9992760049346276

`certif.confidence` is the probability that the events come from the first hypothesis (here, indistinguishable photons), and `certif.probabilities` holds its value after each event. Your value will differ, since the interferometer and the events are random.
