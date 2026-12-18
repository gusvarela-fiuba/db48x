# Reference values for LSQ, RSD, RANK, TRACE and SNRM
# LSQ is checked against the pseudo-inverse built from Julia's BigFloat SVD.
#
# How to use: run `julia adjustment.jl` and compare each printed value with the result
# of the same command in DB48X at the default 24-digit precision. The expected
# output is in adjustment-results.txt. Values are printed with 30 significant digits.
#
# The reference is computed with an independent method (Julia library routines
# in 256-bit BigFloat, or exact rational arithmetic), not with the algorithms
# of DB48X, which are described in the "Matrix algorithms" section of
# doc/commands/matrix.md.

using LinearAlgebra, GenericLinearAlgebra, Printf
setprecision(BigFloat, 256)
f(x::Real) = @sprintf("%.30e", x)
big_(M) = BigFloat.(M)
line(name, v) = (println(name); foreach(x -> println("  ", f(x)), v))
# Pseudo-inverse from the SVD, dropping singular values below 1e-60 relative
function pinv_big(A)
    F = svd(A); tol = maximum(F.S) * big"1e-60"
    Sinv = [s > tol ? 1/s : zero(s) for s in F.S]
    F.V * Diagonal(Sinv) * F.U'
end
A1 = big_([1 1; 1 2; 1 3; 1 4]); b1 = big_([6, 5, 7, 10])
x1 = pinv_big(A1) * b1
line("C1 LSQ [6 5 7 10] [[1 1][1 2][1 3][1 4]]", x1)
line("C3 RSD", b1 - A1 * x1)
A4 = big_([1 2 3; 4 5 6]); line("C4 LSQ [1 2] [[1 2 3][4 5 6]] (minimum norm)", pinv_big(A4) * big_([1, 2]))
A5 = big_([1 2; 2 4; 3 6]); line("C5 LSQ [1 2 3] [[1 2][2 4][3 6]] (rank 1)", pinv_big(A5) * big_([1, 2, 3]))
A6 = big_([2 1 0; 1 3 1; 0 1 4; 1 1 1]); line("LSQ [1 2 3 4] [[2 1 0][1 3 1][0 1 4][1 1 1]]", pinv_big(A6) * big_([1, 2, 3, 4]))
println("C12 SNRM [[1 2][3 4][5 6]] = ", f(maximum(svdvals(big_([1 2; 3 4; 5 6])))))
println("C13 SNRM [[1 2 3][4 5 6][7 8 10]] = ", f(maximum(svdvals(big_([1 2 3; 4 5 6; 7 8 10])))))
println("C14 SNRM [1 2 3] = ", f(norm(big_([1, 2, 3]))))
for M in ([1 2 3; 4 5 6; 7 8 9], [1 2; 3 4], [1 2; 2 4; 3 6])
    println("RANK ", M, " = ", rank(Float64.(M)))
end
println("C10 TRACE = ", tr([1 2 3; 4 5 6; 7 8 10]))
