# Figure for the Gram-matrix tomography tutorial (docs/src/tutorial/gram_tomography.md):
# mean squared Frobenius error of the Fourier route against the number of samples per
# experiment, with the Theorem 1 bound. Run from the repository root:
#
#     julia --project=. -t auto docs/publication/gram_tomography/mse_vs_N.jl
#
# It writes docs/src/tutorial/gram_tomography_mse.png and prints the table.

using BosonSampling, LinearAlgebra, Random, Statistics, Plots
using BosonSampling.GramTomography
const GT = BosonSampling.GramTomography

Random.seed!(20261211)
n = 4
G, _ = GT.random_gram_matrix(n, n)

# Spanning tree and bound parameters from the true order-2 invariants.
B2 = abs2.(G)
plan = plan_required_cycles(B2)
δ_min = minimum(B2[i, j] for i in 1:n for j in (i + 1):n)
M, m = GT.M_T_thm1(plan.T, B2), GT.m_T(plan.T)

Ns = [1_000, 3_000, 10_000, 30_000, 100_000]
trials = 20
mse = Float64[]
for N in Ns
    errors = map(1:trials) do _
        r = GT.physical_tomography_fourier(G; N = N, threaded = Threads.nthreads() > 1)
        norm(r.Ĝ - GT.regauge_to_tree(G, r.T))^2
    end
    push!(mse, mean(errors))
end
# Each Fourier estimate has Var ≤ 1/N (σ = 1), and the experiments are independent,
# so the covariance term K(δ) is dropped.
bound = [GT.frobenius_mse_bound_thm1(n, 0, δ_min, M, m, 1.0, N) for N in Ns]

println("N        MSE          bound        bound/MSE")
for (N, e, b) in zip(Ns, mse, bound)
    println(rpad(N, 9), rpad(round(e, sigdigits = 3), 13), rpad(round(b, sigdigits = 3), 13),
            round(b / e, sigdigits = 3))
end

plt = plot(Ns, mse; xscale = :log10, yscale = :log10, marker = :circle,
           label = "Fourier route, mean of $trials runs",
           xlabel = "samples per experiment N", ylabel = "E‖Ĝ − G‖²",
           legend = :topright, size = (600, 400))
plot!(plt, Ns, bound; linestyle = :dash, label = "Theorem 1 bound")
savefig(plt, joinpath(@__DIR__, "..", "..", "src", "tutorial", "gram_tomography_mse.png"))
