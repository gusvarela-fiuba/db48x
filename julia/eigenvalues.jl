# Reference values for EGVL, SVL, SRAD and Schur
# Eigenvalues are printed sorted, because DB48X and the HP50G return them in
# the order of the diagonal of the Schur form: compare them as sets.
# Requires the GenericLinearAlgebra package (eigenvalues and SVD for BigFloat).
#
# How to use: run `julia eigenvalues.jl` and compare each printed value with the result
# of the same command in DB48X at the default 24-digit precision. The expected
# output is in eigenvalues-results.txt. Values are printed with 30 significant digits.
#
# The reference is computed with an independent method (Julia library routines
# in 256-bit BigFloat, or exact rational arithmetic), not with the algorithms
# of DB48X, which are described in the "Matrix algorithms" section of
# doc/commands/matrix.md.

using LinearAlgebra, GenericLinearAlgebra, Printf
setprecision(BigFloat, 256)
f(x::Real) = @sprintf("%.30e", x)
f(z::Complex) = "(" * f(real(z)) * " ; " * f(imag(z)) * ")"
big_(M) = BigFloat.(M)
cbig(M) = Complex{BigFloat}.(M)
line(name, v) = (println(name); foreach(x -> println("  ", f(x)), v))

line("EGVL symmetric [[4 1 2][1 3 0][2 0 5]] (decreasing)",
     sort(eigvals(Symmetric(big_([4 1 2; 1 3 0; 2 0 5]))), rev=true))
line("EGVL symmetric [[2 1][1 2]]", sort(eigvals(Symmetric(big_([2 1; 1 2]))), rev=true))
line("SVL [[1 2][3 4][5 6]]", svdvals(big_([1 2; 3 4; 5 6])))
line("SVL [[1 2][3 4]]", svdvals(big_([1 2; 3 4])))
line("SVL [[1 2 3][4 5 6]]", svdvals(big_([1 2 3; 4 5 6])))
for M in ([1 2; 3 4], [1 2 3; 4 5 6; 7 8 10],
          [1 2 3 4; 5 6 7 8; 9 10 11 12; 13 14 15 17], [0 1 0; 0 0 1; 1 0 0])
    ev = eigvals(cbig(M))
    ev = sort(ev, by = z -> (-abs(z), -real(z), -imag(z)))
    line("EGVL general $(M) (by decreasing magnitude)", ev)
    println("  SRAD = ", f(maximum(abs.(ev))))
end
ev = eigvals(Complex{BigFloat}[1 im; 2 3])
line("EGVL complex [[1 ⅈ][2 3]]", sort(ev, by = z -> -abs(z)))
