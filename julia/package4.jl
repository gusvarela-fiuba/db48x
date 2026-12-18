# Exact reference values for HILBERT, VANDERMONDE and MAD
# Everything is exact (Rational{BigInt}). The characteristic polynomial is also
# cross-checked against the eigenvalues computed in 256-bit BigFloat.
#
# How to use: run `julia package4.jl` and compare each printed value with the result
# of the same command in DB48X at the default 24-digit precision. The expected
# output is in package4-results.txt. Values are printed with 30 significant digits.
#
# The reference is computed with an independent method (Julia library routines
# in 256-bit BigFloat, or exact rational arithmetic), not with the algorithms
# of DB48X, which are described in the "Matrix algorithms" section of
# doc/commands/matrix.md.

using LinearAlgebra, GenericLinearAlgebra
setprecision(BigFloat, 256)
R = Rational{BigInt}

hilbert(n) = [R(1, i + j - 1) for i in 1:n, j in 1:n]
vandermonde(x) = [R(x[i])^(j - 1) for i in eachindex(x), j in eachindex(x)]

# Characteristic polynomial by exact interpolation of det(x·I - A)
# (independent of the Faddeev-LeVerrier algorithm used by DB48X)
function charpoly(A)
    n = size(A, 1)
    xs = R.(0:n)
    ys = [det(x * I - A) for x in xs]
    V = [x^j for x in xs, j in 0:n]
    c = V \ ys                    # coefficients from degree 0 to n
    reverse(c)                    # from highest to lowest degree
end

function report(name, A)
    println("== ", name)
    println("det  = ", det(A))
    println("poly = ", charpoly(A), "   (highest degree first)")
    if det(A) != 0
        println("inv  = ", inv(A))
    end
    ev = eigvals(BigFloat.(A) .+ zero(Complex{BigFloat}))
    c = charpoly(A)
    n = size(A, 1)
    # coefficients from the eigenvalues: prod (x - λ)
    p = Complex{BigFloat}[1]
    for λ in ev
        p = vcat(p, 0) .- vcat(0, λ .* p)
    end
    err = maximum(abs.(p .- BigFloat.(c)))
    println("max |coef(BigFloat eigenvalues) - exact coef| = ", Float64(err))
end

println("HILBERT 3 = ", hilbert(3))
println("det HILBERT 4 = ", det(hilbert(4)))
println("inv HILBERT 3 = ", inv(hilbert(3)))
println("VANDERMONDE [1 2 3 4] = ", vandermonde([1, 2, 3, 4]))
println("det VANDERMONDE [2 3 5 7] = ", det(vandermonde([2, 3, 5, 7])))
println("VANDERMONDE [1 2 3 4] \\ [6 11 18 27] = ", vandermonde([1, 2, 3, 4]) \ R[6, 11, 18, 27])

report("[[1 2][3 4]]", R[1 2; 3 4])
report("[[2 1 0][1 3 1][0 1 4]]", R[2 1 0; 1 3 1; 0 1 4])
report("[[1 2][2 4]] (singular)", R[1 2; 2 4])
report("HILBERT 4", hilbert(4))
report("5x5 integer", R[4 -2 1 0 3; 1 5 -1 2 0; 0 3 6 -2 1; 2 0 1 7 -3; -1 2 0 4 8])
