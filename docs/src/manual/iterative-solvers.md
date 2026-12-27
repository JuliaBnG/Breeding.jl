# Iterative Solvers & Iteration-on-Data

When genetic evaluations scale to hundreds of thousands or millions of animals, forming and factoring
the mixed model coefficient matrix $\mathbf{C}$ becomes computationally infeasible due to fill-in
and memory constraints.

`Breeding.jl` provides standard stationary iterative solvers, preconditioned Krylov subspace solvers,
and matrix-free **Iteration-on-Data** (IOD) operators that read pedigree and record streams directly.

---

## Stationary Iterative Solvers

### Jacobi Iteration

The Jacobi method updates each equation using the solutions from the previous iteration:

```math
\mathbf{x}^{(r+1)} = \omega \mathbf{M}^{-1}(\mathbf{b} - \mathbf{A}\mathbf{x}^{(r)}) + \mathbf{x}^{(r)}
```

where $\mathbf{M} = \operatorname{diag}(\mathbf{A})$. For a symmetric
positive definite $\mathbf{A}$, damped Jacobi converges when
$0 < \omega < 2/\rho(\mathbf{M}^{-1}\mathbf{A})$; plain Jacobi
($\omega = 1$) can diverge on animal-model equations, which is why
Mrode uses $\omega = 0.8$ for the animal equations (`ω` may be a vector
of per-equation factors). Second-order Jacobi adds a momentum term
$\omega(\mathbf{x}^{(r)} - \mathbf{x}^{(r-1)})$.

```julia
x, iters, conv = jacobi(A, b; ω = 0.8, tol = 1e-8)
```

### Gauss–Seidel and SOR

Gauss–Seidel immediately incorporates updated solutions into subsequent equations within the same round. For symmetric sparse systems stored in compressed sparse column (CSC) format, row $i$ is accessed directly from column $i$:

```julia
x, iters, conv = gauss_seidel(A, b; tol = 1e-9)

# Successive Over-Relaxation (SOR with ω = 1.2):
x, iters, conv = gauss_seidel(A, b; ω = 1.2, tol = 1e-9)
```

---

## Preconditioned Conjugate Gradient (PCG)

For symmetric positive definite mixed-model systems, the
preconditioned conjugate gradient (PCG; Lidauer et al., 1999; Mrode
Section 19.6) usually converges in fewer rounds than stationary methods:

```julia
# PCG on sparse matrix with diagonal preconditioner:
x, iters, conv = pcg(A, b; M = diag(A), tol = 1e-12)

# Warm start from previous round's solutions:
x, iters, conv = pcg(A, b; x0 = x_prev)
```

The operator `A` in [`pcg`](@ref) can be an explicit matrix or an
in-place linear mapping function `A(v, d)` evaluating
$\mathbf{v} \leftarrow \mathbf{A}\mathbf{d}$.

For dense BLAS matrices, `pcg` evaluates products via `Symmetric(A,
uplo)` (BLAS `symv`), reading only one triangle (`uplo = :L` by default)
and halving memory bandwidth for large SNP-BLUP systems.

## Matrix-free relationship matrices

When ``\mathbf{K}^{-1}`` is too large to store, as with the APY
``H^{-1}`` of single-step GBLUP for many genotyped animals, a
[`RandomEffect`](@ref) can take an operator instead of a matrix. The
operator only needs `size`, `mul!` and `diag`; an example is
`RelationshipMatrices.HinvAPYOperator`, which holds the factors of
``H^{-1}`` but not the matrix itself. [`mme`](@ref) then returns an
[`MMEOperator`](@ref). It stores the data part and applies
``\mathbf{G}_0^{-1} \otimes \mathbf{K}^{-1}`` in each product, with one
operator call per iteration for all components (for example, direct
and maternal effects).

```julia
op = RelationshipMatrices.hinv_apy_operator(ped, gt, p, genotyped, core; delta = 0.05)
m = mme(y, X, [RandomEffect(Z, op, σ²a)]; σ²e = σ²e)
r = solve_mme(m; x0 = previous, tol = 1e-8, info = true)   # (x, iterations, conv, converged)
```

[`solve_mme`](@ref) uses PCG with a block-Jacobi preconditioner
(`precond = :block`, [`Breeding.BlockJacobi`](@ref)), which has one
`m × m` block per level of each random effect. A solve that stops at
`maxiter` without converging gives a warning.

For single-step equations, `precond = :cholesky`
([`Breeding.CholeskyPrecond`](@ref)) usually needs far fewer iterations.
It factors, once, the same equations with ``A^{-1}`` in place of
``H^{-1}``. These equations are sparse, so their exact Cholesky factor is
cheap. Each iteration then applies the factor, and PCG only has to
resolve the genomic part of ``H^{-1}``. For an operator other than
`HinvAPYOperator`, pass `precond_kinv`, a function that returns a sparse
stand-in for it:

```julia
r = solve_mme(m; precond = :cholesky, x0 = previous, tol = 1e-8, info = true)
```

Several evaluations that share one operator, such as the single-trait
and direct–maternal evaluations of a breeding programme with the same
``H^{-1}``, can be solved together. Pass a vector of
[`MMEOperator`](@ref)s:

```julia
ms = [mme(y1, X1, [RandomEffect(Z1, op, σ²a1)]; σ²e = σ²e1),
      mme(y2, X2, [RandomEffect([Z2, Zm2], op, G0)]; σ²e = σ²e2)]
rs = solve_mme(ms; x0 = [prev1, prev2], tol = 1e-8, info = true)
```

Each system keeps its own PCG iteration and convergence test. The
product is shared: in every iteration, `op` is applied once to the
columns of all systems still iterating. A product that is limited by
memory bandwidth, as that of `HinvAPYOperator` is, costs little more
for several columns than for one. The solutions equal those of
separate solves to rounding.

---

## Iteration-on-Data (IOD)

The Iteration-on-Data algorithm (Schaeffer and Kennedy, 1986) evaluates mixed model equations
without ever forming or storing non-zero elements of $\mathbf{C}$.

### `AnimalModelIOD`

[`AnimalModelIOD`](@ref) stores only:
1. Phenotypic records and fixed factor levels;
2. Animal indices, sire and dam pointers;
3. Mendelian sampling precision factors $\delta_i = \alpha / (1 - \tfrac14 \sum_{\text{known } p} (1 + F_p))$;
4. Progeny and mate lists (CSR format).

It supports:
- any number of fixed factors;
- inbreeding coefficients $F_i$ (computed from the pedigree by the
  `DataFrame` constructor);
- unknown parent groups (phantom parents; Westell et al., 1988),
  appended after the animal equations. Groups are coded `N + g` in the
  `sire`/`dam` vectors of the vector constructor; the `DataFrame`
  constructor does not handle groups.

```julia
# Construct IOD model from DataFrame pedigree
iod = AnimalModelIOD(y, [fixed_factor_1, fixed_factor_2], animal_idx, ped, α)

# Compute right-hand side directly:
r = rhs(iod)

# Extract diagonal preconditioner:
M = diag(iod)

# Solve via matrix-free PCG:
x, iters, conv = pcg(iod, r; M = M, tol = 1e-10)

# Or solve via Gauss-Seidel iteration on data:
x_gs, iters, conv = gauss_seidel(iod; tol = 1e-10)
```
