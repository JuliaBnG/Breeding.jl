# Breeding.jl release notes

## v0.8.9 (2026-12-27)

### Added

- `reml`: factor-analytic covariance matrices of random effects,
  `structure = [FactorAnalytic(k)]` (one element per random effect,
  `nothing` for unstructured), G₀ = ΛΛ′ + diag(ψ) with lower-trapezoidal
  loadings (TODO-B3, first part).
  - Fitted by AI on the Cholesky scale: the gradient and AI matrix of
    G₀ are transformed by ∂G₀/∂(Λ, log ψ). The log ψ are scaled and
    clamped as single variance components (v0.8.7), and each ψ is kept
    at least 1e-8 times the largest variance of its G₀ (Heywood cases
    end at that floor).
  - Starting values from the effect's `G0` (leading eigenvectors), or
    `FactorAnalytic(Λ, ψ)`.
  - `REMLResult` has new fields `Λ` and `ψ`; `AIinv` and `history`
    hold the free loadings and ψ of such effects.
  - Needs `method = :ai`, `param = :cholesky`, no `fix`/`equal`; no EM
    fall-back.
  - Simulated multi-environment trials (15 environments, 800
    genotypes): log L of FA1 and FA2 equal to Echidna's (−24401.591,
    −24214.331), 26–34 iterations, 2–3 s.
- `reml`: reduced-rank covariance matrices, `structure =
  [ReducedRank(k)]` (G₀ = ΛΛ′ of rank k, WOMBAT's PC models), and
  factor-analytic matrices with specific variances fixed at 0,
  `FactorAnalytic(k; zero = [j, …])` (TODO-B3, second part).
  - Fitted through the extended mixed-model equations (Thompson et al.,
    2003; Meyer, 2009): u = (Λ ⊗ I)f + δ, common factors f ~ N(0, I ⊗ K)
    and specific effects δ_j ~ N(0, ψ_j K) for the estimated ψ, so G₀⁻¹
    is never formed. Gradient for Λ_jc: −tr(K Z*_c′PZ_j) + s_j′f̂_c, the
    trace from C⁻¹ on the pattern of C; working variates
    Z_j f̂_c + Z*_c K s_j. `FactorAnalytic(k; extended = true)` uses them
    with every ψ.
  - The setup of the extended equations is kept across evaluations: their
    pattern does not depend on Λ, and the products W_a′W_b of their design
    are formed from those of the original equations (W_ext = W T(Λ)) by a
    term list made once, with the symbolic factorisation, the
    selected-inversion plan and the positions of the loading traces kept.
    S4 (10 traits, 2004 animals): PC2 0.19 s per iterate instead of
    about 1.05; extended FA2 1.0 s (24 558 equations; FA2 through G₀⁻¹
    0.7 s). S5B (15 environments): extended FA2 1.6 s instead of 5.0,
    PC1/PC2 0.8 s instead of 1.4. Log-likelihoods unchanged.
  - Not supported: an `AR1xAR1` `Kinv` for the structured effect.
    Multi-trait models (`MultiTrait` residuals, one component per trait)
    work: on a simulated 5-trait model with missing records, FA2 through
    the extended equations equals FA2 through G₀⁻¹ and `ReducedRank(5)`
    equals the unstructured fit.
  - Simulated multi-environment trials: PC1 and PC2 log L equal to
    WOMBAT's (5 environments −7060.945, −6990.344; 15 environments
    −24607.513, −24282.018), in 17–38 iterations (WOMBAT stopped at
    its 520-round limit for three of them); FA2 with the floored ψ fixed
    at 0 reaches the same log L in 8–12 iterations instead of 17–30.
- `reml`: a specific variance of a `FactorAnalytic` matrix that stays at
  its floor is fixed at 0 automatically (`autozero = true`, default;
  TODO-B3).
  - Switched after two iterates at the floor with ∂log L/∂ψ_j ≤ 0; the
    fit continues in the extended equations. At convergence each such
    ψ_j is evaluated at the floor again and released (once) if
    ½g²/H > 1e-6.
  - `AIinv` and `history` now hold every ψ of a factor-analytic matrix,
    with zero rows for those fixed at 0 (by `zero` or `autozero`).
  - With `autozero = false` a ψ at its floor can stop the iteration
    before the maximum (curvature of order 1/ψ along a curved ridge, so
    the steps become tiny although the gradient is not): 0.36 below it
    for FA1 in a simulated 4-trait model.
  - Simulated trials (FA2, 5 and 15 environments, 3 replicates; FA3):
    the same log L as with ψ left at the floor, in 13–23 iterations
    instead of 17–30 where a ψ is at the boundary, and 131 instead of
    483 for an FA3 fit whose ψ crept at the floor.

## v0.8.8 (2026-12-27)

### Added

- `solve_mme(...; precond = :cholesky)` for matrix-free mixed-model
  equations, for one system and for several solved together.
  - The preconditioner is a sparse Cholesky factor (CHOLMOD) of the
    data part of the equations plus Gi ⊗ S for each operator, where S
    is a sparse stand-in for the operator K⁻¹. For
    `RelationshipMatrices.HinvAPYOperator` the default stand-in is its
    pedigree A⁻¹; PCG resolves the genomic part.
  - For other operators, pass `precond_kinv`, a function from an
    operator to its q × q sparse stand-in. A missing stand-in, a wrong
    size or a stand-in that makes the equations not positive definite
    gives an `ArgumentError`.
  - Constrained equations (`zero`) get identity rows in the factor.
  - Solving together, the triangular solves of the systems still
    iterating run on separate threads.
  - On ten single-trait and maternal systems of one simulated year
    (ssGBLUP with an APY H⁻¹, solved together from zero), the slowest
    system took 230 instead of 722 iterations and the solve 67.2
    instead of 145.2 s (8 threads). Each iteration costs about a
    third more than with `:block`.
  - `:block` stays the default.
- `Breeding.CholeskyPrecond` in the API reference.

## v0.8.7 (2026-12-25)

### Fixed

- `reml` (AI, `param = :cholesky`): a single variance component whose
  estimate is 0 no longer creeps towards the boundary for tens or
  hundreds of iterations.
  - The AI element of its log Cholesky pivot is 4σ⁴AI_σσ. Near 0 it
    was swamped by the modification τI of the AI matrix, so each step
    shrank in proportion to σ². In the benchmark's genomic
    G + D + G#G model, with σ²(G#G) at 0, 0.8.5 and 0.8.6 took 29–201
    iterations; 0.8.4 took 11–201.
  - The rows of single variance components are now scaled by
    √H_ii before τ is added (τ is applied to D^-½HD^-½ on them, then
    scaled back).
  - Their step elements are clamped to ±`maxstep` before the whole
    step is scaled down. Before, one variance heading for 0 scaled down
    the step of every other parameter, which then stopped moving, and
    the convergence test on the change in θ could stop early.
  - With the fix, the same fits take 9–12 iterations, with the same or
    a slightly higher log-likelihood (≤ 3e-6). Models without single
    variance components (unstructured G, residual variances) are
    unchanged.
- Not fixed: a residual variance going to 0 (e.g. one record per
  animal and a kernel with an identity part) still converges slowly.

## v0.8.6 (2026-12-25)

### Added

- `solve_mme(ms::AbstractVector{<:MMEOperator})` solves several
  matrix-free mixed-model equations together.
  - Each system has its own PCG iteration and convergence test.
  - In every iteration, each operator K⁻¹ (the same object) is applied
    once, to the columns of all systems still iterating. For an
    operator limited by memory bandwidth, such as
    `RelationshipMatrices.HinvAPYOperator`, several columns cost little
    more than one.
  - Keywords as for one system; `zero` and `x0` take one entry per
    system. Results equal separate solves to rounding.
  - `solve_mme(m::MMEOperator)` is unchanged.

## v0.8.5 (2026-12-24)

### Fixed

- `reml` (AI) near the boundary of the parameter space:
  - The EM fall-back step was taken unchecked. On the boundary,
    rounding could leave it indefinite, and the next AI step then failed
    with a `PosDefException` (an unstructured 15 × 15 G across
    environments in the benchmark's Scenario 5). It is now shortened
    towards the current point until it is positive definite and does
    not decrease the log-likelihood. With `param = :cholesky` it also
    keeps the pivot floor.
  - Every covariance matrix of order > 1 is kept at a condition number
    of at most 10¹⁰ (eigenvalues floored). Close to a singular matrix,
    rounding in log|C| made the log-likelihood appear to increase
    without bound.
  - A step that fails at full and half length is now Marquardt-damped,
    (H + μ diag H)⁻¹g with μ = 10⁻³, 10⁻², …, instead of halved
    further. Near-null directions of the AI matrix no longer shrink
    the whole step to a few thousandths. On the 5-environment case
    with a boundary estimate, 31 iterations instead of 500.
  - If no AI or EM step keeps the log-likelihood, the iteration stops
    (the maximum within rounding) instead of repeating the same point.
  - A fit that ends on the boundary no longer fails while computing
    `AIinv`: when the AI matrix is singular, its Moore–Penrose
    pseudo-inverse is returned (zero sampling variance along the null
    directions).

### New

- `reml(...; backend = :vspace)` (roadmap TODO-B2): REML in V-space,
  V = Σ σ²_c D_c + Σ σ²_k Z_k K_k Z_k′ (n × n), as GCTA, HIBLUP and
  LDAK do, for models whose random effects all have one component and
  a dense K⁻¹ (genomic relationship matrices), with a `Homogeneous` or
  `HetClasses` residual. `backend = :auto` now chooses it for such
  models when n is at most twice the number of random levels and the
  matrices take less than half the free memory. Each evaluation factors
  and inverts V once (about n³ flops), whatever the number of kernels,
  instead of a dense coefficient matrix of order p + Σ q_k. On the
  benchmark's genomic cells (4 threads), at equal estimates and
  log-likelihood, against `:sparse`, which `:auto` chose before:
  - 5000 animals, one kernel: REML 3.8× faster (11 s), 2.6× less peak
    memory;
  - 5000 animals, three kernels (additive, dominance, epistatic): 15×
    faster (25 s), 4.3× less memory;
  - 10 000 animals, one kernel: 2.0× faster, 3.3× less memory.
- Precompile workload (PrecompileTools). The first `reml` and `blup` in
  a fresh process no longer compile for ~30 s: on a 2000-animal
  pedigree, 3–4 s to the first fitted model instead of 35–40 s, and a
  third less peak memory.

## v0.8.4 (2026-12-22)

### New

- 2D P-spline spatial trends (roadmap TODO-B4, second part):
  `bspline_basis(x; nseg, degree)` and
  `pspline_2d(x1, x2; nseg, degree, pord, nest_div)`, which returns the
  fixed polynomial terms and five `RandomEffect`s of SpATS's PS-ANOVA
  decomposition (diagonal penalties, one variance each), fitted by
  `reml` as they are. Basis, reparametrisation and scaling follow SpATS,
  and on a 20 × 25 field trial the variance components agree with
  SpATS 1.0.20 to 4e-6, with equal log-likelihoods. SpATS's
  single-term `SAP()` form, with two overlapping variances, is not
  supported.

## v0.8.3 (2026-12-22)

### New

- Spatial AR1 × AR1 models for field trials (roadmap TODO-B4):
  - `AR1xAR1(nrow, ncol, ρrow, ρcol)`, the sparse inverse correlation
    matrix of a field of cells, usable as `Kinv` of a `RandomEffect`;
    `ar1_inv(n, ρ)`; and `grid_incidence(row, col)`.
  - `reml` estimates the row and column correlations together with the
    variances, by AI-REML with exact derivatives (`atanh ρ` with
    `param = :cholesky`); they are returned in the new field
    `REMLResult.ρ` and follow the covariances in `AIinv` and `history`.
    `fix` can hold either correlation, and `method = :em` keeps them at
    their starting values.
  - Tested against the dense likelihood, gradient and average
    information. On the 20 × 25 field trial of the benchmark project
    the estimates agree with sommer 4.5.32 to 1e-9 and with Echidna 2.17
    to 2e-6.

## v0.8.2 (2026-12-21)

### New

- `gibbs_threshold(y, X, effects; …)`: Gibbs sampler for the probit
  threshold model of a binary or ordered categorical trait.
  - It uses data augmentation (Albert and Chib 1993; Sorensen et al. 1995):
    liabilities are drawn from truncated normals. `(b, u)` are drawn
    jointly by a sparse Cholesky factor whose symbolic analysis is done
    once, and each `G0k` from its inverse Wishart.
  - For three or more categories the thresholds are updated by the
    Metropolis–Hastings step of Cowles (1996), with the liabilities integrated out.
    The proposal sd is tuned during burn-in, and the acceptance rate after
    burn-in is reported. `t[1] = 0` and the residual variance is 1.
  - `νu` has no default and must be given with random effects; `Vu`
    defaults to `νu·I`. With a flat prior on the fixed effects, the
    posterior of a one-component σ²u is proper only if
    νu > rank(X) + (categories − 2). The docstring and the manual explain
    why; a one-component effect below the bound gets a warning.
  - `nchains`, `keep`, `save_loglik` and `rng` work as in `gibbs`. A
    multi-chain run is bitwise reproducible regardless of the number of
    threads.
  - Returns a `ThresholdGibbsResult`.
- Tested against the exact posteriors of intercept-only binary and
  three-category models, computed by quadrature. On a 550-record binary
  animal model (prior ν = 12, S = 1, which gives a proper posterior there)
  it agrees with MCMCglmm and an independent reference sampler. With σ²u
  fixed, it agrees with MCMCglmm and GIBBSF90+ 3.27 on the fixed and
  animal effects.

### Fixed

- `gibbs_mt` with missing records and `nchains > 1`: all chains imputed
  into one shared matrix of records. On threads, a chain's residuals then
  drifted from its own imputed records, so the draws were wrong, not just
  irreproducible. In one test with 8 chains on 8 threads and 40% of trait
  2 missing, R[2,2] was 1.2% high (z ≈ 2.3). Without threads, each chain
  started from the previous chain's imputations. Each chain now imputes
  into its own copy. A test checks that every chain of a multi-chain run
  equals a single-chain run from its seed.
- Checked: `gibbs` (all priors, `block_mean`, `save_loglik`, `ppc`),
  `gibbs_mt`, `bayes_snp` (all methods) and `gibbs_threshold` give
  bit-identical multi-chain output on 1, 4 and 8 threads.

## v0.8.1 (2026-12-15)

### New

- `ocs(…; age)`: overlapping generations (Meuwissen and Sonesson 1998).
  - `age` gives the age class of each candidate (1 the youngest). `A`
    covers the animals of all age classes; with `avail`, only some of
    them can be selected.
  - The constraint is on the average relationship of the population
    after selection, r′Ār (their Eq. 7B), with age × group classes.
  - `r = :avail` (default) is GENCONT-2's `overlap yes`: the long-term
    contributions r of the age classes are fixed by availability, each
    available candidate used equally. The solution is the exact optimum.
  - `r = :iterate` is Meuwissen and Sonesson's iteration of r from the
    contributions, with a relaxation factor; `rtol` and `maxouter` control
    it. A matrix of age classes × groups can also be given.
  - These conventions of GENCONT-2 were inferred from its output: the
    classes, the current average relationship, K and r. Its current
    average relationship and K are reproduced exactly.
- `OCSResult` has a new field `r`, the long-term contributions used, which
  is empty without `age`.
- Validated against GENCONT-2 with 3 age classes of 200 candidates: where
  it converges, contributions agree to within 9e-3 and gains to within
  0.0008. `ocs` meets K exactly and satisfies the KKT conditions of
  Eq. 7B; GENCONT-2 ends slightly below K, with sums slightly above ½.
  GENCONT-2's `minim` with overlap selected no animals.
  `validation/gencont2/validate.jl overlap NPER Q` runs the comparison.

### Breaking changes

None.

## v0.8.0 (2026-12-15)

### New

- `ocs(u, group, A; …)` and `OCSResult`: large-scale optimum contribution
  selection with the options of GENCONT-2 (Dagnachew and Meuwissen 2016),
  reimplemented in Julia.
  - Constraints: `(:deltaF, ΔF)`, `(:relat, K)` or `:minim`.
  - Any number of groups (sexes, breeds, lines), each with its own share.
  - Maximum and minimum contributions, a fixed number selected per group
    (`nsel`), previous contributions (`cprev`) and availability (`avail`).
  - Exact active-set solution of Meuwissen's (1997) closed form when there
    are no minimum contributions; minimum contributions and `nsel` are met
    heuristically, as in GENCONT-2.
  - A `K` below the minimum attainable gives the minimum-relationship
    contributions with `feasible = false`.
- Validated against GENCONT-2 with 400, 2000 and 5000 candidates
  (`validation/gencont2/validate.jl`): contributions agree to within 8e-4
  (2e-4 with 2000 or more candidates) where GENCONT-2 converges; `ocs`
  takes seconds where GENCONT-2 takes minutes to hours.

### Breaking changes

None.

## v0.7.8 (2026-12-08)

### New

- Random effects on some traits only: a random term of `animal_model`
  takes the traits it covers as a third element, `term => (K, G0,
  traits)`.
  - For example, `:dam => (:A, 5.0, :ww)` is a maternal effect on
    weaning weight only.
  - Records of other traits get no contribution from the term, and `G0`
    covers only the listed traits.
  - BLUP, PEV and REML all work, and so do unknown parent groups.
- Validated:
  - against the same model built by hand with `RandomEffect` (solutions,
    PEV, REML log-likelihood and estimates);
  - against separate single-trait analyses when traits are uncorrelated,
    with and without unknown parent groups.
  - Models without `traits` give bitwise the same results as 0.7.7.

### Changed

- The levels of a `K = :I` term are those found in the records of its
  traits; for terms that cover every trait, nothing changes.

### Breaking changes

None.

## v0.7.7 (2026-12-07)

### New

- `animal_model(…; groups)`: unknown parent groups (Quaas and Pollak
  1981; Westell et al. 1988).
  - A sire or dam whose label is in `groups` is that group.
  - Every term with `K = :A` uses the QP-transformed A⁻¹ of
    `RelationshipMatrices.ainv_upg`, so its animal solutions are total
    breeding values Qĝ + â*. This covers direct and maternal effects and
    several traits.
  - The groups are fixed effects. A group without records among its
    descendants is an error. Groups confounded with the fixed effects
    and the later groups are set to zero as reference levels; when every
    unknown parent is grouped, that is the first group (Mrode's Example
    4.4).
  - `group_variance = γ` makes them random, var(g) = γ G0.
  - Not with `K = :H` (use metafounders), `reml` or `pev = true`; each
    throws an `ArgumentError`.
- `blup(m)` returns `groups` as a last field: per random effect, a table
  of the group solutions (0 for reference groups).
- Validated on Mrode's Example 4.4 (to the published decimals). On
  simulated data with one trait, and with two traits and direct and
  maternal effects, the solutions equal those of the explicit model
  y = Xb + ZQg + Za + e to 1e-8. They also satisfy the equations of
  `AnimalModelIOD` with groups as phantom parents, and random groups
  approach fixed groups as γ → ∞.

### Breaking changes

None. `AnimalModel` gains the fields `ngroups` and `grouplevels`.

## v0.7.6 (2026-12-07)

### Changed

- BnGStructs is a weak dependency. The methods for its types
  (`zpz_hap!` on a `Haplotype` or `Genotype`, `bayes_snp` on a phased
  `Genotype`) are in the package extension `BreedingBnGStructsExt`,
  loaded when BnGStructs is. `using Breeding` no longer loads
  BnGStructs; code that passes BnGStructs types has it loaded already,
  so nothing changes for it. `mtpblup` names its record columns as
  `BnGStructs.trait_columns` does, without calling it.

### Breaking changes

None.

## v0.7.5 (2026-12-07)

### New

- `animal_model` builds matrix-free single-step models:
  `genomic = (ids, gt, p, core, …, operator = true)` keeps H⁻¹ as
  `RelationshipMatrices.hinv_apy_operator` (option `diag`), so no part
  of the APY block is stored. `mme(m)` then returns an `MMEOperator`,
  and `blup(m)` solves it by block-Jacobi PCG. The estimates equal those
  of the explicit APY H⁻¹ (one trait, and two traits with direct and
  maternal effects).
- `blup(m; pev = true)` and `reml(m)` reject such a model with an
  `ArgumentError`, since both need the explicit matrix.

### Breaking changes

None.

### Compat

- RelationshipMatrices 0.7.13 (for `hinv_apy_operator`).

## v0.7.4 (2026-12-06)

### New

- Matrix-free relationship matrices in the mixed-model equations
  (roadmap Decision 14, step 2):
  - `RandomEffect(Z, Kinv, σ²)` (and the multi-component form) accepts
    any operator with `size`, `mul!` and `diag` as `Kinv`, e.g.
    `RelationshipMatrices.HinvAPYOperator` (RelationshipMatrices ≥ 0.7.13).
  - `mme` then returns an `MMEOperator`. It stores the data part and
    the penalties of matrix effects, and applies `G₀⁻¹ ⊗ K⁻¹` in each
    product, with one operator call per iteration for all components.
    The stored part is multiplied with threads.
  - `solve_mme(::MMEOperator)` solves by PCG with a block-Jacobi
    preconditioner (`Breeding.BlockJacobi`: one `m × m` block per
    level, e.g. direct and maternal effects of an animal; or
    `precond = :jacobi`).
  - Keywords are `zero` (constraints, by masking), `x0` (warm start),
    `tol = 1e-8` and `maxiter = 10_000`. With `info = true` it returns
    `(x, iterations, conv, converged)`. Stopping at `maxiter` gives a
    warning.
- `pcg(A, b; M)` accepts a callable preconditioner `M(z, r)` as well as
  a diagonal.

### Changed

- `reml` and `gibbs` throw an `ArgumentError` for an operator `Kinv`,
  because they need the matrix.

### Validation

- Operator and explicit equations give the same solutions, to 1e-8
  (single trait), 1e-7 relative (direct–maternal with weights and a
  zero constraint), and with an operator effect next to a matrix
  effect. ssGBLUP with `HinvAPYOperator` equals ssGBLUP with
  `hinv_apy`.
- Block Jacobi takes no more iterations than Jacobi on the
  direct–maternal model.

## v0.7.3 (2026-12-06)

### New

- Packed genotypes in `bayes_snp`: `PackedGenotypes(M)` stores dosages at
  2 bits per genotype (SNP-major), and a phased `BnGStructs.Genotype` is
  read as dosages per locus (alleles 2i − 1 and 2i). Columns are unpacked
  one at a time into an `n`-vector, with no dense copy; results equal the
  dense path bit for bit (all methods; `g0 = 0`). At n = 5000, m = 500 000
  (BayesC, one thread): 0.06 GiB allocated and 0.74 s per round, against
  18.7 GiB and 0.79 s for a dense `Int8` input.

### Fixed

- `bayes_snp` allocated about 600 bytes per SNP update for every method:
  the BayesB likelihood closure captured σ²e, which boxed it for the whole
  chain. Now a function; 32 % faster per round at m = 500 000, results
  unchanged bit for bit.

### Changed

- A `BnGStructs.Genotype` passed to `bayes_snp` is now read as `n × m`
  dosages; before, as an `n × 2m` matrix of 0/1 alleles, each allele a
  "SNP". `bayes_snp` now checks that `y`, `X` and `Z` have the same
  number of rows.

## v0.7.2 (2026-12-06)

### New

- BayesR (Erbe et al., 2012), `bayes_snp(…; method = :R)`: classes `γ`
  (default 0, 10⁻⁴, 10⁻³, 10⁻²) with `g_j | δ_j = k ~ N(0, γ_k σ²A /
  (2p_jq_j))`, so a SNP of class k explains γ_k of σ²A under
  Hardy–Weinberg; class probabilities with a Dirichlet prior
  (`dirichlet`, default all ones); σ²A with the scaled-inverse-χ² or the
  half-t prior. Monomorphic SNPs are left out. The chains hold `π[k]`.
- `freq`: allele frequencies for the BayesR scaling, for centred `Z` or
  known base frequencies (default: column means of `Z` over 2).
- `estimate_variances = false` in `bayes_snp` (BayesC, Cπ, R): σ²e, σ²g
  and π stay at their starting values, and chains are not overdispersed.
  For BayesR, `π` may be a vector of class probabilities.

### Validation

- With σ²A, σ²e and π fixed, posterior inclusion probabilities and SNP
  effects agree with exact enumeration of all 4⁵ class configurations
  (inclusion within 0.001, |z| ≤ 1.6), with uncentred and with centred
  genotypes (`freq`).
- Simulation-based calibration, 1000 replicates, half-t priors and
  estimated π: uniform ranks for σ²A, σ²e, π[1], π[4] and two SNP effects
  (p from 0.10 to 0.83).

### Unchanged

- Default calls of methods :A, :B, :C and :Cpi, seeded, give bit-for-bit
  the results of 0.7.1.

## v0.7.1 (2026-12-06)

### New

- Half-t priors on standard deviations, `prior = :half_t` with `νt`
  (default 1, half-Cauchy) and required scales: `gibbs` (residual and
  single-component effects, `Ae`, `Au`) and `bayes_snp` BayesC/Cπ
  (`Ae`, `Ag`). Random-effect variances by parameter expansion (Gelman,
  2006), residual variances by the auxiliary variable of Huang and Wand
  (2013).
- `block_mean = true` in `gibbs`: an exact Gibbs draw along the direction
  in which fixed effects and the mean of each random effect trade off.
  Without it, when σ²u ≫ σ²e, the intercept hardly moves (ESS 2 in
  20 000 rounds in a test case) and σ²u is under-estimated by about
  (q − 1)/q.
- `save_loglik = true` in `gibbs`, `gibbs_mt` and `bayes_snp` stores the
  pointwise log-likelihood in `SamplerChains.loglik`; `waic`, `psis_loo`
  (Pareto-smoothed importance sampling with Pareto k̂, as in the R
  package loo) and `elpd_compare`.
- `ppc` (a `NamedTuple` of statistics) in `gibbs` and `bayes_snp` saves
  statistics of replicated data; `ppc_pvalues` gives posterior predictive
  p-values. Neither `save_loglik` nor `ppc` changes the posterior draws.
- `SamplerChains` has a third field, `loglik`; the two-argument
  constructor is kept.

### Validation

- Posterior means of σ²u and σ²e against 2-D quadrature of the exact
  posterior (uniform, half-Cauchy, half-t(3) and scaled-inverse-χ²
  priors; moderate and near-zero σ²u; `gibbs` and `bayes_snp` :C):
  |z| ≤ 1.6 in all eight cases.
- `psis_loo` reproduces PSIS.jl (k̂ and pointwise elpd to 1e-10) and the
  closed-form exact LOO of a Gaussian model with known variances (within
  0.1 of elpd).
- Simulation-based calibration, 1000 replicates: uniform ranks for
  σ²g, σ²e, π and SNP effects in `bayes_snp` :C and :Cπ with half-t
  priors, and for σ²u and σ²e in `gibbs` with half-Cauchy priors and
  `block_mean = true`.

### Unchanged

- Default calls, seeded, give bit-for-bit the results of 0.7.0 (and of
  0.6.0 for one chain).

## v0.7.0 (2026-12-06)

### New

- Several chains for `bayes_snp`, `gibbs` and `gibbs_mt`: `nchains`
  (default 1) chains on separate threads, each with its own `Xoshiro`
  stream seeded from `rng`, chains after the first from overdispersed
  starting variances. `keep` selects location parameters (SNP effects,
  or indices into the location vector) whose draws are saved.
- `SamplerChains` holds the post-burn-in draws (`ndraws × nchains ×
  nparams`, named); `chain_summary` tabulates posterior mean, sd and
  quantiles, MCSE, bulk and tail ESS and R̂ with a flag.
- Diagnostics of Vehtari et al. (2021), as in Stan: `rhat`
  (rank-normalized split-R̂, bulk and folded), `ess_bulk`, `ess_tail`,
  `mcse_mean`, `mcse_quantile`. They reproduce MCMCDiagnosticTools.jl to
  rounding, except that, like Stan, the autocorrelation sum is not cut at
  a maximum lag. No new dependency.

### Breaking changes

- `BayesResult` and `GibbsResult` have a new last field, `chains`; code
  that calls their constructors positionally must add it.
- `bayes_snp` throws an `ArgumentError` when `niter ≤ burnin` (it returned
  `NaN` means before).
- Seeded results with one chain are unchanged (bit-for-bit, checked
  against 0.6.0 for the four `bayes_snp` methods, `gibbs` and `gibbs_mt`).

## v0.6.0 (2026-12-06)

### Fixed

- `TM1997` now returns the optimum of its quadratic programme. Candidates
  dropped for a negative contribution are re-admitted when their
  Karush–Kuhn–Tucker condition fails, and when the free set becomes too
  small to reach `K` the exact problem is solved with `rocs` (κ = 0, the
  coancestry penalty bisected to meet `K`) and polished with the closed
  form. The minimum-coancestry fallback re-admits in the same way.
  Earlier versions never re-admitted. On random pedigree problems with
  few sires that fell short of the exact optimum in 10% to 22% of cases
  (more often for `K` near its minimum), by up to 28% of `c'u`. On the rumigen S1 runs it cost
  0.00–1.13% of ΔG per generation, with 0.4–7.0 fewer sires.
- `OC_fixsex2` is fixed the same way, with the exact fallback solved by
  `rocs` over the males and the fixed females (`lb = ub`). The old
  version fell short of the optimum, or reported `K` unreachable when it
  was not, in 22 of 240 random problems, by up to 54% of the merit.

### Deprecated

- `mtpblup` (deprecation warning with `--depwarn=yes`, removal in 1.0).
  Use `animal_model`.

### Breaking changes

- Results of `TM1997` and `OC_fixsex2` change wherever the old result was not optimal, so
  seeded breeding-programme simulations that use it give different
  results.

## v0.5.1 (2026-11-29)

### New

- Single-step GBLUP in `animal_model`: the random term
  `col => (:H, G0)` uses ``H^{-1}`` over the animals of the pedigree,
  with the genotyped animals given by the keyword `genomic = (ids, G)` or
  `(ids, gt, p)` and the options `delta`, `tau`, `omega`, `tune`, `core`
  (labels of the core animals; APY) and, for genotypes, `method`, `maf`
  and `loci`. ``H^{-1}`` comes from `RelationshipMatrices.hinv`, or from
  `hinv_apy` with genotypes and a core, which forms no
  ``n_2 \times n_2`` matrix.

### Breaking changes

- None. Compat: RelationshipMatrices 0.7.7 required (`hinv_apy`, and the
  `maf` and `loci` options of `grm`).

## v0.5.0 (2026-11-26)

### New

- `animal_model(data; traits, fixed, covariates, random, ped, R0)` builds
  an `AnimalModel` from a table of records and a pedigree with any labels:
  trait-specific means, categorical fixed effects (first level the
  reference, `X` checked for full column rank) and covariates, the same
  for every trait or per trait; random terms `column => G0`,
  `column => (:A, G0)` (A⁻¹ from the pedigree through
  `RelationshipMatrices.renumber` and `ainv`) or
  `column => ((Kinv, labels), G0)`, with tuples of columns for correlated
  components such as direct and maternal effects; several traits stacked
  trait-major with missing records left out and one residual covariance
  matrix among the traits of a row.
- `blup(m; pev = false)` solves it and returns the fixed effects and
  each random effect as `DataFrame`s keyed by the original labels;
  `mme(m)` and `reml(m)` give the equations and REML of the model, and
  `animal_model(m, r)` puts REML estimates into it.

### Breaking changes

- None. The new exports `AnimalModel`, `animal_model` and `blup` may
  clash with names in user code.

## v0.4.0 (2026-11-18)

### Breaking changes

- `TM1997` and `OC_fixsex2` return an `OCSContributions`, a read-only
  `AbstractVector{Float64}` of the contributions with two more fields:
  `feasible` (whether ``c'Ac \le K`` holds, read with `feasible(c)`) and
  `cAc` (the coancestry reached). Indexing, broadcasting (`2 .* c` is a
  `Vector{Float64}`) and `≈` work as before; code that needs a
  `Vector{Float64}` (e.g. to mutate it) uses `c.c` or `collect(c)`.
- No warning is issued when `K` cannot be met; the flag replaces it.

### Fixed

- `TM1997` with an unattainable `K` could return negative contributions:
  the minimum-coancestry fallback was the unconstrained solution on the
  candidates left after the last iteration. It is now computed over all
  candidates under ``c \ge 0`` (dropping negative contributions), and
  the tests check the KKT conditions of that minimum.
- `OC_fixsex2` with an unattainable `K` ignored the fixed females in its
  fallback (it returned equal row sums of ``A_{11}^{-1}``); it now
  returns the male contributions of minimum coancestry given the
  females, ``A_{11}^{-1}(\mu 1 - A_{12} c_2)``.

## v0.3.1 (2026-11-17)

- Compat: BnGStructs 0.4 (no change in Breeding; BnGStructs 0.4 removed
  `Species.nid` and `aTrait.QTL`, which Breeding does not use).

## v0.3.0 (2026-11-14)

### REML

- The REML rewrite of the `rr-reml` branch is merged:
  `reml(...; residual = ...)` with `Homogeneous`, `HetClasses`
  (heterogeneous residual classes) and `MultiTrait` residual structures,
  log-Cholesky AI steps, constraints (`fix`, `equal`), and a sparse
  back-end (`backend = :sparse`, the default above 2000 equations) that
  takes its traces from a selected inverse. `nested` builds nested
  design columns. New dependency: SelectedInversion.jl.
- `reml` no longer makes a dense copy of each `K⁻¹` to get `log|K|`. That
  copy alone needed 80 GB for 100 000 animals.

### Changed REML output

- `reml` records the log-likelihood of the final iterate as well, so
  `history` and `logLs` have the same number of columns (`logLs[k]`
  belongs to `history[:, k]`). In v0.2.1 `history` had one column more;
  code that paired them by dropping the last column of `history` must
  take `1:length(logLs)` instead. *(Added after release; it is also in
  the GitHub release notes.)*

### Prediction error variances

- `selected_inverse`: the elements of `C⁻¹` on the pattern of the Cholesky
  factor, at the cost of the factorisation.
- `pev` and `reliability` take the diagonal from the selected inverse
  instead of solving one column per level, and `reliability` no longer
  inverts `K⁻¹` densely. Values agree with the dense inverse (tests).

### Scale

`bench/scale.jl` times a single-trait animal model on a simulated
pedigree. On a Ryzen 9 3900X, 8 threads, Julia 1.13.3:

| Animals | all PEV | one REML iteration | PEV by one solve per animal (extrapolated from 20) |
| ---: | ---: | ---: | ---: |
| 10 000 | 0.19 s | 0.29 s | 18 s |
| 100 000 | 4.8 s | 9.2 s | about 3 h |

One run each, no replication.

Added after release: on a Ryzen 9 5950X with 93 GB, 16 threads, Julia
1.13.3 (one run, `bench/results/scale-2026-11-14-ryzen5950x.txt`):

| Animals | `ainv` | solve | all PEV | one REML iteration |
| ---: | ---: | ---: | ---: | ---: |
| 100 000 | 0.20 s | 1.5 s | 3.4 s | 6.6 s |
| 1 000 000 | 2.3 s | 71 s | 376 s | 892 s |

The process holding both runs peaked at 79 GB. From 10⁵ to 10⁶ animals
PEV took 110 times and REML 135 times as long, far more than linear; fill
in the Cholesky factor of this pedigree is the likely cause but has not
been measured. A first attempt at 10⁶ on a 31 GB desktop stalled and was
stopped, which is why `bench/scale.jl` now reports each stage on
`stderr`.

### Validation

`validation/wombat/validate.jl` compares `reml` with WOMBAT (version
26/05/2025) on simulated data: 3000 animals in 6 generations, 2500 with
records, 20 contemporary groups. For a univariate animal model and a
bivariate one with 19% of the records of the second trait missing, all
(co)variance estimates agree to a relative difference of 1.2e-5 or
less, the approximate standard errors to the four decimals WOMBAT
prints, and the maximised log-likelihoods to 4e-4. See
`validation/wombat/results.txt`.

## v0.2.2 (not registered; released as part of v0.3.0)

- `pev_candidates`: the prediction error (co)variance matrix of a set of
  candidates, from the mixed-model equations (`pev_candidates(m, k,
  candidates)`, solving one right-hand side per candidate) or from the
  selection-index form (`pev_candidates(K, ref, candidates, X, λ)`,
  which needs no inverse of `K`). The result is the `Ω` that `rocs`
  takes.
- `TM1997` and `OC_fixsex2` factor the relationship matrix of the active
  set by Cholesky instead of forming its inverse. Contributions agree
  with v0.2.1 to rounding (about 1e-11 on test problems), not bit for
  bit, and a relationship matrix that is not positive definite now
  throws `PosDefException`.
- Works with BnGStructs 0.2.6 and 0.3. With 0.3, `mtpblup` takes its
  column names from `BnGStructs.trait_columns`.
- Package metadata (`license`, `description`, URLs) in `Project.toml`;
  the tests are split by topic and run Aqua.jl.

## v0.2.1

- Support Julia 1.10 (LTS) through the latest release (1.13): `julia`
  compat lowered from `1.12` to `1.10`, stdlib compat relaxed to `1`.
  CI now tests 1.10, 1.12 and the latest release.

## v0.2.0

### Breaking

- Forward breeding simulation has moved to `BnGsim`. Removed from
  `Breeding`: `gene_drop`, `sum_map`, `sumMap`, `sampleID`, `sampleLoci`,
  `eqtl`, `tbv!`, `phenotype!` (and the internal `dummy_traits` and
  reproduction helpers). `StatsBase` is no longer a dependency.
- The unexported `TM2024` wrapper (which called an undefined `DOSop`) was
  removed.

### New

- `rocs` / `robust_ocs` and `ROCSResult`: robust optimum contribution
  selection of Fogg et al. (2026), covering TS, RTS, OCS and ROCS.
- `TM1997` and `OC_fixsex2` are now exported and documented; `TM1997`
  also accepts `(u, sex, A, K)` vectors. `OC_fixsex2` no longer prints
  debugging output.
- `zpz_hap!` accepts `BnGStructs.Haplotype` and `BnGStructs.Genotype`.
