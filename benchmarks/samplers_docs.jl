# Sampler benchmarks for the documentation (docs/src/benchmarks/bench.md). Run from the
# repository root, with one thread:
#
#     julia --project=. -t 1 benchmarks/samplers_docs.jl
#
# It prints a Markdown table of the mean time per sample and writes
# docs/src/benchmarks/samplers.png. n photons enter the first n of m = n² modes of a
# Haar-random interferometer.

using BosonSampling, BenchmarkTools, Random, Statistics, Plots, Printf

Random.seed!(20261211)
x, η = 0.9, 0.5               # indistinguishability and transmission
ns = 2:2:20
n_max_partial = 16            # the partially distinguishable sampler gets slow beyond this
batch = 20                    # samples per batch for the partially distinguishable sampler

# Mean time of one call: the cost of the lossy sampler depends on how many photons
# survive, so the minimum would be misleading.
mean_time(b) = mean(run(b; seconds = 1)).time / 1e9

times = Dict(k => fill(NaN, length(ns)) for k in (:bosonic, :distinguishable, :partial, :lossy))
for (k, n) in enumerate(ns)
    m = n^2
    interf = RandHaar(m)
    event(TIn, args...) = Event(Input{TIn}(first_modes(n, m), args...), FockSample(), interf)

    times[:bosonic][k] = mean_time(@benchmarkable sample!(ev) setup = (ev = $event(Bosonic)) evals = 1)
    times[:distinguishable][k] =
        mean_time(@benchmarkable sample!(ev) setup = (ev = $event(Distinguishable)) evals = 1)
    times[:lossy][k] = mean_time(@benchmarkable sample!(ev, $η) setup =
                                     (ev = $event(OneParameterInterpolation, $x)) evals = 1)
    if n ≤ n_max_partial
        # sample_multiple prepares the Householder expansion once per batch.
        input = Input{OneParameterInterpolation}(first_modes(n, m), x)
        sample_multiple(input, interf, 2)                     # compile
        times[:partial][k] = (@elapsed sample_multiple(input, interf, batch)) / batch
    end
    @info "n = $n done"
end

fmt(t) = isnan(t) ? "–" : t < 1e-3 ? @sprintf("%.1f µs", 1e6t) : t < 1 ? @sprintf("%.1f ms", 1e3t) :
                                     @sprintf("%.2f s", t)
println("| n | m | Bosonic | Distinguishable | Partially distinguishable, x = $x | Lossy, x = $x, η = $η |")
println("|---|---|---|---|---|---|")
for (k, n) in enumerate(ns)
    println("| $n | $(n^2) | ", join(fmt.((times[:bosonic][k], times[:distinguishable][k],
                                            times[:partial][k], times[:lossy][k])), " | "), " |")
end
println()
println("Julia ", VERSION, ", ", Sys.cpu_info()[1].model, ", ", Threads.nthreads(), " thread(s)")

plt = plot(; yscale = :log10, xlabel = "number of photons n (m = n² modes)",
           ylabel = "mean time per sample (s)", legend = :bottomright, size = (650, 420))
for (key, label) in ((:bosonic, "Bosonic (Clifford & Clifford)"),
                     (:partial, "partially distinguishable, x = $x (batches of $batch)"),
                     (:lossy, "lossy, x = $x, η = $η"),
                     (:distinguishable, "distinguishable"))
    keep = .!isnan.(times[key])
    plot!(plt, ns[keep], times[key][keep]; marker = :circle, label = label)
end
savefig(plt, joinpath(@__DIR__, "..", "docs", "src", "benchmarks", "samplers.png"))
