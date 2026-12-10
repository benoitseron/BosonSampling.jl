# Partitions of the output modes

The package computes the photon counts in groups of output modes, called bins, efficiently.
The simplest case is a single subset `K` of the output modes, as below. More generally the
output modes are split into several bins `K_1, K_2, …`, a partition.

![interf](interferometer.png)

The subset `K` can hold from 0 to `n` photons. The methods of the package compute this
distribution, and the joint distribution over the bins of a partition, without summing over
all the output patterns.

```@example partitions
using BosonSampling, Random
Random.seed!(3)
nothing # hide
```

## Subsets

A [`Subset`](@ref) is given by its indicator vector:

```@example partitions
s1 = Subset([1, 1, 0, 0, 0])
```

Subsets in a partition must not overlap (there is no theoretical obstacle, but it is
inefficient and complicates photon conservation). `check_subset_overlap` throws an
error if they do:

```@example partitions
s2 = Subset([0, 0, 1, 1, 0])
s3 = Subset([1, 0, 1, 0, 0])
try
    check_subset_overlap([s1, s2, s3])
catch err
    err
end
```

## Partitions

### The Hong-Ou-Mandel effect

A [`Partition`](@ref) is made of subsets. For the Hong-Ou-Mandel effect, two photons on a
balanced beam splitter, take each output mode as a bin (in general a bin spans several
modes):

```@example partitions
n = 2
m = 2
input_state = Input{Bosonic}(first_modes(n, m))
physical_interferometer = Fourier(m)
part = Partition([Subset([1, 0]), Subset([0, 1])])
```

A partition may cover all the modes or not; [`occupies_all_modes`](@ref) tells which:

```@example partitions
occupies_all_modes(part)
```

[`compute_probabilities_partition`](@ref) gives the probability of every photon count in the
bins:

```@example partitions
(physical_indexes, pdf) = compute_probabilities_partition(physical_interferometer, part, input_state)
```

and `print_pdfs` prints them:

```@example partitions
print_pdfs(physical_indexes, pdf, n; partition_spans_all_modes = true, physical_events_only = true)
```

The two photons always leave together: one photon in each bin has probability 0.

### One count pattern, through an event

The same computations are done through an [`Event`](@ref). Here the bins span several modes,
and the partition leaves mode 5 out:

```@example partitions
n = 2
m = 5
part = Partition([Subset([1, 1, 0, 0, 0]), Subset([0, 0, 1, 1, 0])])
nothing # hide
```

A [`PartitionOccupancy`](@ref) is one pattern of counts in the bins, here both photons in the
first bin and none in the second; [`PartitionCount`](@ref) is the measurement of that
pattern:

```@example partitions
part_occ = PartitionOccupancy(ModeOccupation([2, 0]), n, part)
i = Input{Bosonic}(first_modes(n, m))
interf = RandHaar(m)
ev = Event(i, PartitionCount(part_occ), interf)
compute_probability!(ev)
```

### All count patterns

[`PartitionCountsAll`](@ref) asks for every pattern at once:

```@example partitions
ev = Event(i, PartitionCountsAll(part), interf)
compute_probability!(ev)
```

The result is a [`MultipleCounts`](@ref): the patterns in `counts` and their probabilities in
`proba`. As mode 5 is outside the partition, the counts in the two bins add up to at most `n`,
and the probabilities sum to 1:

```@example partitions
mc = ev.proba_params.probability
sum(mc.proba)
```

### Comparing bosons with distinguishable particles

Partition distributions separate indistinguishable photons from distinguishable ones
already for large systems, where the full output distribution is out of reach. Here the
probability of finding `k` of `n = 6` photons in the first half of `m = 12` modes:

```@example partitions
n, m = 6, 12
interf = RandHaar(m)
half = Partition([Subset(first_modes(m ÷ 2, m))])
for T in (Bosonic, Distinguishable)
    ev_half = Event(Input{T}(first_modes(n, m)), PartitionCountsAll(half), interf)
    compute_probability!(ev_half)
    println(rpad(string(T), 16), round.(ev_half.proba_params.probability.proba, digits = 3))
end
```

The [Certification](certification.md) tutorial uses such distributions to test samples.
