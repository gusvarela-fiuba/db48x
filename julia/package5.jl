# Exact reference values for KER, IMAGE, PMINI, SYLVESTER and LDUP
# Everything is exact (Rational{BigInt}). Bases of kernels and images are not
# unique: compare the spaces they span, not the individual vectors.
#
# How to use: run `julia package5.jl` and compare each printed value with the result
# of the same command in DB48X at the default 24-digit precision. The expected
# output is in package5-results.txt. Values are printed with 30 significant digits.
#
# The reference is computed with an independent method (Julia library routines
# in 256-bit BigFloat, or exact rational arithmetic), not with the algorithms
# of DB48X, which are described in the "Matrix algorithms" section of
# doc/commands/matrix.md.

using LinearAlgebra
R = Rational{BigInt}

# Reduced row echelon form with row exchanges
function rref(A)
    M = R.(A); m, n = size(M); r = 1; piv = Int[]
    for c in 1:n
        r > m && break
        p = findfirst(i -> M[i, c] != 0, r:m)
        p === nothing && continue
        p += r - 1
        M[[r, p], :] = M[[p, r], :]
        M[r, :] //= M[r, c]
        for i in 1:m
            i != r && (M[i, :] -= M[i, c] * M[r, :])
        end
        push!(piv, c); r += 1
    end
    M, piv
end

function kernel(A)
    M, piv = rref(A); n = size(M, 2); vs = []
    for f in setdiff(1:n, piv)
        v = zeros(R, n); v[f] = -1
        for (r, c) in enumerate(piv); v[c] = M[r, f]; end
        push!(vs, v)
    end
    vs
end
image(A) = (M = rref(permutedims(A)); [M[1][r, :] for r in 1:length(M[2])])

# Minimal polynomial: first power of A that depends on the previous ones
function pmini(A)
    n = size(A, 1); P = [vec(R.(A)^k) for k in 0:n]
    K = kernel(hcat(P...))[1]
    reverse(-K[1:findlast(!=(0), K)])   # highest degree first
end

# Fraction-free Bareiss elimination: P·A = L·D⁻¹·U
function ldup(A)
    W = R.(A); n = size(W, 1); perm = collect(1:n); prev = R(1)
    for k in 1:n
        p = findfirst(i -> W[i, k] != 0, k:n) + k - 1
        W[[k, p], :] = W[[p, k], :]; perm[[k, p]] = perm[[p, k]]
        for i in k+1:n, j in k+1:n
            W[i, j] = (W[k, k] * W[i, j] - W[i, k] * W[k, j]) // prev
        end
        prev = W[k, k]
    end
    L = tril(W); U = triu(W)
    D = diagm([k == 1 ? W[1, 1] : W[k-1, k-1] * W[k, k] for k in 1:n])
    L, D, U, perm
end

show1(name, x) = println(name, " = ", x)

A = [1 1 2; 2 1 3; 3 1 4]
show1("KER [[1 1 2][2 1 3][3 1 4]]", kernel(A))
show1("IMAGE [[1 1 2][2 1 3][3 1 4]]", image(A))
show1("KER [[1 2 3][2 4 6][1 1 1]]", kernel([1 2 3; 2 4 6; 1 1 1]))
show1("KER [[0 1 2][0 2 4]]", kernel([0 1 2; 0 2 4]))
B = [2 4 6 8; 1 3 0 5; 1 1 6 3; 3 7 6 13]
show1("KER 4x4", kernel(B)); show1("rank 4x4", rank(B)); show1("IMAGE 4x4", image(B))
show1("PMINI [[1 1 0][0 1 0][0 0 2]]", pmini([1 1 0; 0 1 0; 0 0 2]))
show1("PMINI [[2 0 0][0 2 0][0 0 3]]", pmini([2 0 0; 0 2 0; 0 0 3]))
show1("PMINI diag blocks 4x4", pmini([4 1 0 0; 0 4 0 0; 0 0 4 0; 0 0 0 7]))
show1("PMINI [[1/2 0][0 1/3]]", pmini(R[1//2 0; 0 1//3]))
C = [3 1 4 1; 5 9 2 6; 5 3 5 8; 9 7 9 3]
L, D, U, p = ldup(C)
show1("LDUP L", L); show1("LDUP D", D); show1("LDUP U", U); show1("LDUP perm", p)
show1("L·D⁻¹·U == P·A", L * inv(D) * U == C[p, :])
show1("det", det(R.(C)))
L, D, U, p = ldup([0 2; 3 4])
show1("LDUP [[0 2][3 4]] L", L); show1("D", D); show1("U", U); show1("perm", p)
# SYLVESTER: check that the DB48X results satisfy A = Pᵀ·diag(D)·P
S = R[2 1 0; 1 3 1; 0 1 4]; P = R[2 1 0; 0 5//2 1; 0 0 1]; Dv = R[1//2, 2//5, 18//5]
show1("SYLVESTER [[2 1 0][1 3 1][0 1 4]]: Pᵀ·D·P == A", P' * diagm(Dv) * P == S)
S = R[0 1; 1 0]; P = R[1 1; -1//2 1//2]; Dv = R[1//2, -2]
show1("SYLVESTER [[0 1][1 0]]: Pᵀ·D·P == A", P' * diagm(Dv) * P == S)
show1("eigenvalues [[1 2 3][2 1 4][3 4 1]] (signs)", sign.(eigvals(Float64[1 2 3; 2 1 4; 3 4 1])))
