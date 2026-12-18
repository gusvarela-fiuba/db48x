# Reference values for the larger test cases (Hilbert and fixed matrices up to 10×10)
# Covers COND, Cholesky, SVL, SNRM, SRAD, TRACE, DET and LSQ on ill-conditioned
# and larger matrices. COND, DET and TRACE are exact (Rational{BigInt}).
#
# How to use: run `julia coverage.jl` and compare each printed value with the result
# of the same command in DB48X at the default 24-digit precision. The expected
# output is in coverage-results.txt. Values are printed with 30 significant digits.
#
# The reference is computed with an independent method (Julia library routines
# in 256-bit BigFloat, or exact rational arithmetic), not with the algorithms
# of DB48X, which are described in the "Matrix algorithms" section of
# doc/commands/matrix.md.

using LinearAlgebra, GenericLinearAlgebra, Printf
setprecision(BigFloat, 256)
f(x::Real) = @sprintf("%.30e", x)
f(z::Complex) = "(" * f(real(z)) * " ; " * f(imag(z)) * ")"
hilb(n) = [BigFloat(1) / (i + j - 1) for i in 1:n, j in 1:n]
hilbq(n) = [1 // big(i + j - 1) for i in 1:n, j in 1:n]
# Fixed matrix M(n): integer elements ((7i + 13j + i·j) mod 11) − 5, plus 20 on the diagonal
fixed(n) = [BigFloat(mod(7i + 13j + i * j, 11) - 5 + (i == j ? 20 : 0)) for i in 1:n, j in 1:n]
fixedq(n) = [big(mod(7i + 13j + i * j, 11) - 5 + (i == j ? 20 : 0)) // 1 for i in 1:n, j in 1:n]
for n in (6, 8, 10)
    H = hilb(n); Hq = hilbq(n)
    c1 = opnorm(Hq, 1) * opnorm(inv(Hq), 1)
    println("Hilbert $n: COND (1-norm, exact) = ", c1)
    U = cholesky(Symmetric(H)).U
    println("  Cholesky U[$n,$n] = ", f(U[n, n]))
    S = svdvals(H)
    println("  SVL max = ", f(S[1]), "  min = ", f(S[end]))
    println("  TRACE = ", tr(Hq))
end
for n in (8, 10)
    A = fixed(n); Aq = fixedq(n)
    println("Fixed $n: COND = ", opnorm(Aq, 1) * opnorm(inv(Aq), 1))
    println("  DET = ", det(Aq), "  TRACE = ", tr(Aq))
    S = svdvals(A); println("  SNRM = ", f(S[1]), "  SVL min = ", f(S[end]))
    ev = eigvals(Complex{BigFloat}.(A)); println("  SRAD = ", f(maximum(abs.(ev))))
    x = [BigFloat(k) for k in 1:n]
    println("  sum of eigenvalues = ", f(real(sum(ev))))
end
# LSQ 10×8 with the fixed matrix (first 8 columns) and b = 1..10
A = fixed(10)[:, 1:8]; b = [BigFloat(k) for k in 1:10]
x = A \ b
println("LSQ 10×8: x = "); foreach(v -> println("  ", f(v)), x)
println("  ‖b − A·x‖ = ", f(norm(b - A * x)))
