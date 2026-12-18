# Reference values for Cholesky, QR, LQ and COND
# QR and LQ use Julia's column-pivoted QR, with signs adjusted to the HP50G
# convention. The residuals ‖A·P−Q·R‖ and ‖QᵀQ−I‖ are printed as a sanity check.
#
# How to use: run `julia factorizations.jl` and compare each printed value with the result
# of the same command in DB48X at the default 24-digit precision. The expected
# output is in factorizations-results.txt. Values are printed with 30 significant digits.
#
# The reference is computed with an independent method (Julia library routines
# in 256-bit BigFloat, or exact rational arithmetic), not with the algorithms
# of DB48X, which are described in the "Matrix algorithms" section of
# doc/commands/matrix.md.

using LinearAlgebra, Printf
setprecision(BigFloat, 256)
f(x) = @sprintf("%.30e", x)
show30(name, M) = (println(name); for i in axes(M,1); println("  ", join(f.(M[i,:]), "  ")); end)
big_(M) = BigFloat.(M)
A = big_([4 12 -16; 12 37 -43; -16 -43 98])
U = cholesky(Symmetric(A)).U; show30("Cholesky U", U); println("  ‖UᵀU−A‖ = ", f(norm(U'U - A)))
B = big_([12 -51 4; 6 167 -68; -4 24 -41])
F = qr(B, ColumnNorm()); Q = Matrix(F.Q); R = F.R
# HP50G convention: positive diagonal for R
D = Diagonal(sign.(diag(R))); Q = Q*D; R = D*R
show30("Pivoted QR (HP50G convention) Q", Q); show30("R", R); println("  p = ", F.p)
P = Matrix{BigFloat}(I,3,3)[:, F.p]; println("  ‖AP−QR‖ = ", f(norm(B*P - Q*R)), "  ‖QᵀQ−I‖ = ", f(norm(Q'Q - I)))
F0 = qr(B); R0 = F0.R; show30("QR without pivoting R", R0)
for M in (big_([1 2;3 4]), big_([1.5 2;2 4.25]), big_(Matrix(1I,3,3)))
  println("cond1 ", Float64.(M), " = ", f(cond(M,1)))
end
G = qr(big_([1 2;3 4;5 6]), ColumnNorm()); show30("QR [[1 2][3 4][5 6]] R", G.R); println("  p = ", G.p)
H = qr(big_([1 2 3;4 5 6])', ColumnNorm()); show30("LQ [[1 2 3][4 5 6]] L (=Rᵀ of the pivoted QR of Aᵀ)", Matrix(H.R'));  println("  p = ", H.p)
