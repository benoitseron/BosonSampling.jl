# Permanents of square 3-tensors (multidimensional permanents), for partially
# distinguishable photons.
#
# Moved from Permanents.jl v0.2.0 (https://github.com/benoitseron/Permanents.jl), by
# Benoît Seron and Antoine Restivo, MIT licence, when BosonSampling.jl switched to
# MatrixPermanents.jl for matrix permanents. MatrixPermanents.jl provides neither
# tensor permanents nor hafnians.

function is_a_square_three_tensor(W::Array)

    length(size(W)) == 3 && all(size(W) .== size(W)[1])

end

"""
    naive_tensor(W::Array)

Compute the permanent of a square 3-tensor ``W`` of size ``n × n × n`` from its
definition,
```math
\\operatorname{perm}(W) = \\sum_{σ, ρ ∈ S_n} \\prod_{i=1}^n W_{i,σ(i),ρ(i)},
```
in ``(n!)^2`` terms. A reference for [`ryser_tensor`](@ref) on small tensors.
"""
function naive_tensor(W::Array)

    if is_a_square_three_tensor(W)
        n = size(W)[1]

        sum_tensor_diag(sigma,rho, W) = prod(W[i,sigma[i],rho[i]] for i = 1:n)
        return sum(sum_tensor_diag(sigma,rho, W) for sigma in permutations(collect(1:n)) for rho in permutations(collect(1:n)))
    else
        error("tensor permanent implemented only for square 3-indices tensors")
    end

end

"""
Compute the permanent the permanent of a ``n^3``-dimensional 3-tensor of the form
```math
W_{k,l,j} = M_{k,j} M_{l,j}^* S_{l,k}
```
following Ryser's algorithm in approximatively ``2^{2n-1}`` iterations following
[Sampling of partially distinguishable bosons and the relation to the multidimensional permanent](https://arxiv.org/pdf/1410.7687.pdf).
!!! warning
    The current implementation uses Gray code.
"""
function ryser_tensor(W::Array)

    @argcheck is_a_square_three_tensor(W) "tensor permanent implemented only for square 3-indices tensors"

    n = size(W)[1]
    m1_r = 0
    m2_r = 0
    res = 0

    function add_term(R, S)
        R == S ? delta = 1 : delta = 0
        t = prod(sum(W[rr,ss,j] for rr in R for ss in S) for j in 1:n)
        res += (2-delta) * (-1)^(length(S)+length(R)) * real(t)
    end

    function next_subset(n::Int, k::Int, a::AbstractVector, repeat::Bool, m1, m2)

        if !repeat
            m2 = 0
            m1 = k
        else
            m2 < n-m1 ? m1 = 0 : nothing
            m1 += 1
            m2 = a[k+1-m1]
        end

        for j in 1:m1
            a[k+j-m1] = m2+j
        end

        repeat = Bool(a[1] != n-k+1)
        return a, repeat, m1, m2

    end

    for r in 1:n

        repeat_r_i = false
        repeat_r = true
        R = collect(1:r)

        while repeat_r
            repeat_r = repeat_r_i
            R, repeat_r, m1_r, m2_r = next_subset(n, r, R, repeat_r, m1_r, m2_r)
            add_term(R, R)
            repeat_r_i = repeat_r

            m1_s = m1_r
            m2_s = m2_r

            for s in r:n

                repeat_s = true

                if s == r
                    if repeat_r
                        S = copy(R)
                        repeat_s_i = copy(repeat_r_i)
                    else
                        continue
                    end
                else
                    S = collect(1:s)
                    repeat_s_i = false
                end

                while repeat_s
                    repeat_s = repeat_s_i
                    S, repeat_s, m1_s, m2_s = next_subset(n, s, S, repeat_s, m1_s, m2_s)
                    repeat_s_i = repeat_s
                    add_term(R, S)
                end

            end
        end

    end

    return res

end
