# Hafnian and loop hafnian, for Gaussian boson sampling.
#
# Moved from Permanents.jl v0.2.0 (https://github.com/benoitseron/Permanents.jl), by
# Benoît Seron and Antoine Restivo, MIT licence, when BosonSampling.jl switched to
# MatrixPermanents.jl for matrix permanents. MatrixPermanents.jl provides neither
# tensor permanents nor hafnians.

"""
    hafnian(A::AbstractMatrix; loop=false)

Compute the hafnian or the loop-hafnian of a symmetric matrix using the trace algorithm.
source: Marek Cygan and Marcin Pilipczuk. Faster exponential-time algorithms in
graphs of bounded average degree. Information and Computation, 243:75–85, 2015.

`A` may be real or complex, of any size: the hafnian of an empty matrix is 1, and that of
an odd-sized matrix is 0 (no perfect matching), while its loop hafnian is computed by
adding a vertex that can only be matched with itself. A matrix that is symmetric up to
rounding errors is accepted and symmetrized.
"""
function hafnian(A::AbstractMatrix; loop=false)

    N = LinearAlgebra.checksquare(A)
    tol = sqrt(eps(real(float(eltype(A)))))
    @argcheck isapprox(A, transpose(A); rtol = tol, atol = tol) "A must be symmetric"
    A = (A + transpose(A)) / 2

    N == 0 && return one(eltype(A))
    if isodd(N)
        loop || return zero(eltype(A))
        # the extra vertex has no edges and a self-loop of weight 1
        A = [A zeros(eltype(A), N, 1); zeros(eltype(A), 1, N) one(eltype(A))]
        N += 1
    end

    haf = 0
    n = div(N,2)
    v = diag(A)

    x = [0 1; 1 0]
    X = x
    for i in 1:n-1
        X = direct_sum(X,x)
    end
    A *= X
    vx = X * v

    Pn = powerset(1:2:N-1, 1)
    part = partitions(n)

    function select_row_col(z::Vector{Int})
        idx = Vector{Int}(undef,0)
        for i in z
            push!(idx,i)
            push!(idx,i+1)
        end
        return idx
    end

    function compute_matching(idx::Vector{Int})

        B = A[idx,idx]
        v_b = v[idx]
        G = transpose(vx[idx])
        e_ = eigvals(B)

        function f(l::Int)

            if loop
                Gl = G
                for i in 1:l-1
                    Gl *= B
                end
                # vxᵀ B^(l-1) v, without complex conjugation
                return sum(e_.^l)/(2l) + (Gl * v_b)/2
            else
                return sum(e_.^l)/(2l)
            end

        end

        res = 0
        for i in part
            # coefficient of x^n in exp(Σ_l f(l) x^l): a partition with part
            # multiplicities c_k contributes Π f(l) / Π c_k!
            counter = values(countmap(i))
            factor = prod(map(f,i)) / prod(factorial.(counter))
            res += factor
        end

        return res

    end

    for z in Pn
        index = select_row_col(z)
        coeff = compute_matching(index)
        # inclusion–exclusion sign (-1)^(n - |z|)
        iseven(n - length(z)) ? haf += coeff : haf -= coeff
    end

    return haf

end
