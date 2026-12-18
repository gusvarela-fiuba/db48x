# Reference values for complex matrices: SVL, SNRM, RANK, LSQ and QR
# For QR with column pivoting, only |diag(R)| is compared, since the phases of
# the columns of Q are a matter of convention.
#
# How to use: run `julia complex.jl` and compare each printed value with the result
# of the same command in DB48X at the default 24-digit precision. The expected
# output is in complex-results.txt. Values are printed with 30 significant digits.
#
# The reference is computed with an independent method (Julia library routines
# in 256-bit BigFloat, or exact rational arithmetic), not with the algorithms
# of DB48X, which are described in the "Matrix algorithms" section of
# doc/commands/matrix.md.

using LinearAlgebra, GenericLinearAlgebra
setprecision(BigFloat, 256)
C = Complex{BigFloat}
sh(x) = string(round(x, sigdigits=30))
function rep(name, A)
    A = C.(A)
    println("== ", name)
    println("SVL  = ", join(sh.(svdvals(A)), "  "))
    F = qr(A, ColumnNorm())
    println("|diag R| (pivoted QR) = ", join(sh.(abs.(diag(F.R))), "  "))
end
rep("[[1 i][2 3]]", [1 im; 2 3])
rep("[[1+i 2][3 i][1 1]]", [1+im 2; 3 im; 1 1])
rep("[[1.5+2i 2 -i][3 i 4][1 1 1-i]]", [big"1.5"+2im 2 -im; 3 im 4; 1 1 1-im])
rep("[[i 2 3 4][1 -i 0 2]]", [im 2 3 4; 1 -im 0 2])
rep("[[1 i 0][i -1 0][2 2i 0]]", [1 im 0; im -1 0; 2 2im 0])
A = C[1 im; 2 3; im 1]; b = C[1+im, 2, 3]
x = A \ b
println("LSQ [1+i 2 3] [[1 i][2 3][i 1]] = ", join([sh(real(v)) * " + " * sh(imag(v)) * "i" for v in x], "  ;  "))
A = C[1 im 2; 0 1 im]; b = C[1, im]
x = pinv(A) * b
println("LSQ minimum norm [1 i] [[1 i 2][0 1 i]] = ", join([sh(real(v)) * " + " * sh(imag(v)) * "i" for v in x], "  ;  "))
