# Conjugate gradient optimization over unitary matrices, after T. Abrudan,
# J. Eriksson and V. Koivunen, "Conjugate gradient algorithm for optimization
# under unitary matrix constraint", Signal Processing 89, 1704–1714 (2009),
# doi:10.1016/j.sigpro.2009.03.015.

# _geodesic_step_size(w_k, h_k; q, euclidian_gradient, p = 5)
#
# Geodesic line search of Table 1 in Abrudan, Eriksson and Koivunen (2009): fit a
# polynomial of order p to the derivative of the cost along the geodesic
# exp(-μ h_k) w_k and return its smallest positive root, or the end of the window
# T_μ = 2π/(q ω_max) if there is none.
function _geodesic_step_size(w_k, h_k; q, euclidian_gradient, p = 5)
    n = size(w_k)[1]

    omega_max = maximum(abs.(eigvals(h_k)))

    t_mu = 2pi/(q*omega_max)

    mu = [i * t_mu/p for i in 0:p]

    r = Matrix{ComplexF64}[]

    push!(r, Matrix{ComplexF64}(I,n,n))
    push!(r, exp(-t_mu/p * h_k))
    for i in 2:p
        push!(r, r[2]*r[end])
    end

    derivatives = zeros(ComplexF64, p+1)

    for i = 0:p
        derivatives[i+1] = -2 * real(tr(euclidian_gradient(r[i+1]*w_k) * w_k'*r[i+1]'*h_k'))
    end

    a = zeros(ComplexF64, p+1)

    a[1] = derivatives[1]

    mat_mu = zeros(ComplexF64, p,p)

    for i = 1:p
        mat_mu[:, i] = mu[2:end].^i
    end

    a[2:end] = inv(mat_mu) * (derivatives[2:end].-a[1])

    positive_roots = []

    for root in roots(a)              # coefficients in ascending order
        if imag(root) ≈ 0. atol = 1e-7
            if real(root) > 0.
                push!(positive_roots, real(root))
            end
        end
    end

    if positive_roots == []
        # The fitted derivative has no positive root: the cost still decreases at
        # the end of the window, so step to its end. (A zero step would stall.)
        return t_mu
    else
        return minimum(positive_roots)
    end

end

"""
    minimize_over_unitary_matrices(; euclidian_gradient, q, n, p=5, tol=1e-6, max_iter=100)
        -> (W, optimization_success)

Minimize a real cost `J(W)` over `n × n` unitary matrices `W` with the conjugate
gradient algorithm of Table 3 in Abrudan, Eriksson and Koivunen,
[Signal Processing 89, 1704 (2009)](https://doi.org/10.1016/j.sigpro.2009.03.015),
starting from the identity.

- `euclidian_gradient(W)`: the Euclidean gradient `∂J/∂W*` of the cost at `W`.
- `q`: the order of the cost in the coefficients of `W` (2 for a quadratic cost
  such as `tr(W' Σ W N)`), used by the geodesic line search.
- `p`: the order of the polynomial fitted in the line search.
- `tol`: stop when `⟨G, G⟩ < tol` for the Riemannian gradient `G`.

Returns the last iterate and whether the tolerance was reached within `max_iter`
iterations.
"""
function minimize_over_unitary_matrices(;euclidian_gradient, q, n, p=5, tol = 1e-6, max_iter = 100)



    optimization_success = false

    function inner_product(a,b)
        0.5 * real(tr(a'*b))
    end

    k = 0
    w_k = Matrix{ComplexF64}(I,n,n)
    g_k = similar(w_k)
    h_k = similar(w_k)

    while k < max_iter

        if k % n^2 == 0
            # Riemannian gradient, and a reset of the search direction every n² steps
            gamma_k = euclidian_gradient(w_k)
            g_k = gamma_k * w_k' - w_k * gamma_k'
            h_k = g_k
        end

        if inner_product(g_k,g_k) < tol
            optimization_success = true
            break

        end

        w_k_plus_1 = exp(-_geodesic_step_size(w_k, h_k; q = q, euclidian_gradient = euclidian_gradient, p = p) * h_k)*w_k

        gamma_k_plus_1 = euclidian_gradient(w_k_plus_1)

        g_k_plus_1 = gamma_k_plus_1 * w_k_plus_1' - w_k_plus_1*gamma_k_plus_1'
        gamma_small_k = inner_product((g_k_plus_1 - g_k) , g_k_plus_1) / inner_product(g_k , g_k)

        h_k_plus_1 = g_k_plus_1 + gamma_small_k * h_k

        if inner_product(h_k_plus_1, g_k_plus_1) < 0.
            h_k_plus_1 = g_k_plus_1
        end

        k+=1
        w_k = w_k_plus_1
        g_k = g_k_plus_1
        h_k = h_k_plus_1

    end


    return (w_k, optimization_success)

end
