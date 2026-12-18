# Validation of the DB48X matrix commands

This branch holds the reference computations used to check the matrix
commands proposed in c3d/db48x#1949 and c3d/db48x#1956. It contains no
firmware code and is not meant to be merged.

## Julia reference values (`julia/`)

Each script computes reference results for one group of commands, and the
matching `-results.txt` file holds its output. Numerical references use
`BigFloat` with 256 bits (about 77 decimal digits), so that the 24-digit results
of DB48X can be checked digit by digit. Exact references (characteristic and
minimal polynomials, kernels, LDUP, SYLVESTER) use `Rational{BigInt}`.

| Script               | Commands                                        |
|----------------------|-------------------------------------------------|
| `factorizations.jl`  | Cholesky, QR, LQ, COND                          |
| `eigenvalues.jl`     | EGVL, SVL, SRAD, Schur                          |
| `adjustment.jl`      | LSQ, RSD, RANK, TRACE, SNRM                     |
| `coverage.jl`        | Extra cases of the coverage tests               |
| `package4.jl`        | HILBERT, VANDERMONDE, MAD                       |
| `package5.jl`        | KER, IMAGE, PMINI, SYLVESTER, LDUP (exact)      |
| `complex.jl`         | Complex SVL, SNRM, RANK, LSQ, QR                |

To run them, install Julia 1.10 or later, then:

```
julia -e 'using Pkg; Pkg.add("GenericLinearAlgebra")'
julia julia/eigenvalues.jl
```

`GenericLinearAlgebra` provides eigenvalues and SVD for `BigFloat` matrices.
Each script starts with a header saying which commands it checks and how the
reference is computed. The references use independent methods (Julia library
routines, exact rational arithmetic, interpolation of the characteristic
polynomial), not the algorithms of DB48X. Those are described in the "Matrix
algorithms" section of `doc/commands/matrix.md` in the `matrix-eigen` branch.
With the default 24-digit precision, the DB48X results agree with these
references to 20 to 23 significant digits.

## HP50G reference values (`hp50g/`)

Results obtained on an HP50G with ROM 2.15 (x50ng emulator), in seven batches,
for about 100 cases. They were used to follow the HP50G conventions: argument
and result order, pivoting in QR and LQ, scaling of eigenvectors, real Schur
form, and the results of RCI, RCIJ, RDM, MAD, SYLVESTER, ISOM and others.
The differences that remain are documented in `doc/commands/matrix.md`.

The HP50G notes are in Spanish.
