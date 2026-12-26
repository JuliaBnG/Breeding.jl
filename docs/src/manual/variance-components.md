# Variance Component Estimation

Reliable estimation of genetic and environmental variance components is essential for accurate
genetic evaluation, breeding program design, and predicting selection response.

`Breeding.jl` provides modern likelihood-based methods (REML), fully Bayesian Markov chain Monte
Carlo samplers (Gibbs), classical ANOVA-based estimation (Henderson's Method 3), and longitudinal
covariance functions.

---

## Restricted Maximum Likelihood (REML)

[`reml`](@ref) implements Restricted Maximum Likelihood (Patterson and Thompson, 1971) for general
mixed models:

```math
\mathbf{y} = \mathbf{Xb} + \sum_{k} \mathbf{Z}_k \mathbf{u}_k + \mathbf{e}, \quad \operatorname{var}(\mathbf{u}_k) = \mathbf{G}_{0k} \otimes \mathbf{K}_k, \quad \operatorname{var}(\mathbf{e}) = \mathbf{R}
```

with $\mathbf{R} = \mathbf{I}\sigma^2_e$ ([`Homogeneous`](@ref)) or
$\mathbf{R} = \bigoplus_c \mathbf{I}_{n_c}\sigma^2_c$ for classes of
records ([`HetClasses`](@ref)), e.g. classes of days in milk in a
test-day random-regression model.

### Optimization Algorithms

1. **Average Information (AI-REML)**:
   Gilmour et al.'s (1995) algorithm replaces the expected information with the average of observed and expected information, computed efficiently using working variates $\mathbf{f}_i = (\partial \mathbf{V} / \partial \theta_i)\mathbf{P}\mathbf{y}$. Steps must not decrease the log-likelihood (step halving, EM step as fall-back).
2. **EM-type updates (Mrode Eqns 17.5–17.6)**:
   $\sigma^2_e = \mathbf{e}'\mathbf{y} / (n - p)$ (residual classes:
   $n_c\sigma^2_c = \mathbf{e}_c'\mathbf{e}_c + \operatorname{tr}(\mathbf{C}^{-1}\mathbf{W}_c'\mathbf{W}_c)$) and
   $\mathbf{G}_{0k} = (\hat{\mathbf{U}}_k'\mathbf{K}_k^{-1}\hat{\mathbf{U}}_k + \mathbf{T}_k)/q_k$.
   Estimates stay positive definite, but convergence is slow: in Mrode's
   Section 17.7 AI-REML converges in 5 rounds, while these updates are
   still changing in the fourth decimal after 1000.

```julia
# Fit AI-REML:
res = reml(y, X, [RandomEffect(Z, ainv(ped), 0.2)]; σ²e = 0.4, method = :ai)

# Estimates and standard errors:
σ²e_est = res.σ²e
G0_est  = res.G0[1]
vc_cov  = res.AIinv  # approximate sampling covariance (inverse AI matrix)
```

### Random regression with heterogeneous residual variances

A random-regression term is a [`RandomEffect`](@ref) with one incidence
matrix per regression coefficient, `Diagonal(Φ[:, c]) * Z`. Residual
classes are given with [`HetClasses`](@ref):

```julia
Φ  = legendre(dim, 3)                     # or linear_spline(dim, knots)
ga = RandomEffect([Diagonal(Φ[:, c]) * Z for c in 1:3], Ainv, G0)
pe = RandomEffect([Diagonal(Φ[:, c]) * Zp for c in 1:3], I, P0)
res = reml(y, X, [ga, pe]; residual = HetClasses(dim, [6:25, 26:93, 94:305], σ²),
           param = :cholesky, ltol = 5e-4)
res.residual                               # class variances
```

With `param = :cholesky` the AI steps are taken on the log-Cholesky
scale (log residual variances; Cholesky factors of each $\mathbf{G}_{0k}$
with log-transformed diagonals), so every iterate is positive definite.
Gradient and AI matrix are computed for the covariances and transformed
with the Jacobian. As in WOMBAT, the AI matrix is modified to be safely
positive definite, steps that do not increase the log-likelihood are
halved, and `ltol = 5e-4` stops when an AI step gains less than that in
log-likelihood. Estimates on the boundary of the parameter space (a
covariance matrix of reduced rank) are common for random regressions;
there the likelihood is flat in some directions and the parameter-change
criterion `tol` alone may need many iterates.

### Spatial analysis of field trials (AR1 × AR1)

Neighbouring plots of a field trial share environmental trends. The
separable autoregressive model (Gilmour, Cullis and Verbyla, 1997) adds
a spatial effect with one level per cell of the `nrow × ncol` grid,

```math
\operatorname{var}(\mathbf{s}) = \sigma^2_s\,
\mathbf{\Sigma}_c(\rho_c) \otimes \mathbf{\Sigma}_r(\rho_r),
\qquad [\mathbf{\Sigma}(\rho)]_{ij} = \rho^{|i-j|},
```

and keeps an independent residual (the nugget). [`AR1xAR1`](@ref) is
its sparse inverse correlation matrix (a 9-point stencil, from the
tridiagonal [`ar1_inv`](@ref)); [`grid_incidence`](@ref) relates plots
to cells, rows varying fastest. [`reml`](@ref) estimates both
correlations with the variances, by AI-REML with exact derivatives of
``\mathbf{K}^{-1}``:

```julia
Zg = incidence(d.geno, ngeno)
Zs = grid_incidence(d.row, d.col)               # nrow × ncol cells
X  = incidence(d.rep)[1]
res = reml(d.y, X, [RandomEffect(Zg, I, 10.0; name = "geno"),
                    RandomEffect(Zs, AR1xAR1(nrow, ncol, 0.3, 0.3), 10.0; name = "spatial")];
           σ²e = 5.0, param = :cholesky)
res.G0[2], res.ρ, res.σ²e                       # σ²s, (ρ_row, ρ_col), nugget
```

This is the likelihood of ASReml's or Echidna's `residual ar1(col).ar1(row)`
with a `units` term, and of sommer's `vsm(ar1m(col), ar1m(row), ism(one))`:
on a 20 × 25 field with 100 genotypes and 5 replicates, the estimates
agree with sommer 4.5 to ``10^{-9}`` and with Echidna 2.17 to
``2 \times 10^{-6}``. Because the spatial effect is random rather than
residual, cells without plots and several plots per cell need no special
treatment. A spatial process without a nugget is the boundary
``\sigma^2_e \to 0`` of this model.

### Spatial trends as 2D P-splines (PS-ANOVA)

Instead of a parametric correlation, the trend can be a smooth surface
of the plot coordinates: a tensor-product P-spline (Eilers and Marx,
1996) written as a mixed model. [`pspline_2d`](@ref) builds it in the
PS-ANOVA form of SpATS (Rodríguez-Álvarez et al., 2018): fixed linear
terms and five smooth terms (two main effects, two varying
coefficients and the interaction), each a [`RandomEffect`](@ref) with a
diagonal ``\mathbf{K}^{-1}`` from the eigenvalues of the difference
penalty. Their variances are the smoothing parameters, so
[`reml`](@ref) needs nothing special:

```julia
Xs, sp = pspline_2d(d.col, d.row; nseg = (10, 10), names = ("col", "row"))
X = hcat(incidence(d.rep)[1], Xs)
res = reml(d.y, X, [RandomEffect(Zg, I, 10.0; name = "geno"); sp];
           σ²e = 5.0, param = :cholesky, maxiter = 1000)
```

The basis, its reparametrisation and its scaling follow SpATS's
`PSANOVA()`, so the variance components are comparable: on a 20 × 25
field (the same model as SpATS with `genotype.as.random = TRUE`) the
log-likelihood equals SpATS's deviance, and the nonzero components
agree to ``4 \times 10^{-6}``. Smooth terms often have zero variance;
on the log-Cholesky scale such a term approaches the boundary slowly
(127 iterations there), and `param = :natural` may not converge.

### Factor-analytic covariance matrices (multi-environment trials)

For genotype-by-environment effects over many environments an
unstructured ``\mathbf{G}_0`` has ``m(m+1)/2`` parameters and is often
estimated on the boundary of the parameter space. A
[`FactorAnalytic`](@ref) structure, ``\mathbf{G}_0 =
\boldsymbol{\Lambda}\boldsymbol{\Lambda}' +
\operatorname{diag}(\boldsymbol{\psi})`` with ``k`` factors (Smith et
al., 2001), is given per random effect with the `structure` keyword:

```julia
Zs = [sparse(findall(==(j), env), geno[env .== j], 1.0, n, ngeno) for j in 1:E]
r = reml(y, X, [RandomEffect(Zs, I, G0)]; residual = HetClasses(env, R0),
         param = :cholesky, structure = [FactorAnalytic(2)])
r.Λ[1], r.ψ[1]        # loadings (E × 2, Λ[1, 2] = 0) and specific variances
r.G0[1]               # Λ Λ′ + diag(ψ)
```

Specific variances at the boundary (Heywood cases) are fixed at 0
automatically, as ASReml and Echidna do: a ``\psi_j`` that stays at its
floor (``10^{-8}`` times the largest variance of ``\mathbf{G}_0``) for two
iterates, with a non-positive score there, is set to 0 and the fit goes
on in the extended equations below; at convergence it is released again
if the log-likelihood would increase. `zero = [4]` fixes ``\psi_4`` at 0
from the start, `autozero = false` leaves it at the floor.
A reduced-rank matrix ``\mathbf{G}_0 = \boldsymbol{\Lambda}\boldsymbol{\Lambda}'``
(the leading principal components, WOMBAT's `PC` models) is
[`ReducedRank`](@ref)`(k)`. Both are fitted through the extended
mixed-model equations, with common factors and specific effects as
random effects, so that the singular ``\mathbf{G}_0`` is never inverted.
On a simulated trial of 15 environments the log-likelihoods of FA1 and
FA2 equal Echidna's, and those of PC1 and PC2 WOMBAT's.

---

## Bayesian Gibbs Sampling

### Univariate Mixed Model (`gibbs`)

[`gibbs`](@ref) performs Gibbs sampling for location parameters and variance components (Wang et al., 1993; Sorensen and Gianola, 2002):

```math
\sigma^2_e \mid \cdot \sim \frac{\mathbf{e}'\mathbf{e} + \nu_e S_e}{\chi^2_{n + \nu_e}}, \quad \mathbf{G}_{0k} \mid \cdot \sim \operatorname{IW}(\nu_{uk} + q_k, \mathbf{U}_k'\mathbf{K}_k^{-1}\mathbf{U}_k + \mathbf{V}_{uk})
```

Location sweeps ([`gibbs_sweep!`](@ref)) are performed directly on the MME system. Fixing variance components (`estimate_variances = false`) allows sampling posterior EBVs whose means converge to BLUP.

```julia
res = gibbs(y, X, [a]; σ²e = 40.0, niter = 10_000, burnin = 1_000, thin = 5)
```

### Multivariate Block Gibbs (`gibbs_mt`)

[`gibbs_mt`](@ref) implements Jensen et al.'s (1994) multi-trait block Gibbs sampler. Incomplete multivariate records are imputed in each round via **data augmentation** conditioned on observed traits and current covariance estimates.

```julia
res_mt = gibbs_mt(Y_pheno, X, Z, ainv(ped); R0 = R_init, G0 = G_init, niter = 5_000, burnin = 500)
```

### Several chains and convergence diagnostics

[`gibbs`](@ref), [`gibbs_mt`](@ref) and [`bayes_snp`](@ref) run `nchains`
chains (default 1) on separate threads, each with its own random stream
seeded from `rng`; chains after the first start from overdispersed
variances. With one chain, `rng` is used directly, so seeded results are
those of earlier versions. The draws of the variance parameters, and of
the location parameters listed in `keep`, are returned in a
[`SamplerChains`](@ref). [`chain_summary`](@ref) gives, per parameter, the
posterior mean and quantiles, the Monte Carlo standard error, the bulk and
tail effective sample sizes and the rank-normalized split-$\hat R$ of
Vehtari et al. (2021), as implemented in Stan, and flags parameters with
$\hat R > 1.01$ or an ESS below 400.

```julia
res = gibbs(y, X, [a]; σ²e = 40.0, niter = 6_000, burnin = 1_000, nchains = 4, keep = [1])
chain_summary(res.chains)
rhat(res.chains["G0[1][1,1]"]), ess_bulk(res.chains["G0[1][1,1]"])
```

### Half-t variance priors

`prior = :half_t` puts half-$t$ priors with `νt` degrees of freedom
(default 1, half-Cauchy) and given scales on the standard deviations
(Gelman, 2006): `Ae` for the residual and `Au` (one per single-component
effect) in [`gibbs`](@ref), `Ae` and `Ag` for the common SNP variance of
BayesC and Cπ in [`bayes_snp`](@ref). The random-effect variance is
sampled through the parameter expansion $u = \alpha\xi$, which keeps the
updates conjugate and does not stick near $\sigma^2_u = 0$; the residual
variance through the auxiliary variable of Huang and Wand (2013).

```julia
res = gibbs(y, X, [a]; σ²e = 40.0, prior = :half_t, Ae = 20.0, Au = [10.0],
            niter = 6_000, burnin = 1_000, nchains = 4)
```

When $\sigma^2_u \gg \sigma^2_e$, single-site sampling hardly moves the
mean of a random effect against the intercept (check the ESS of the
fixed effects with `keep`); `block_mean = true` adds an exact draw along
that direction after each round. Even with it, chains mix slowly when
$\sigma^2_u/\sigma^2_e$ exceeds about 100 ($h^2 > 0.99$): the
autocorrelation of the variance draws then decays so slowly that a short
run over-estimates the ESS. Run longer chains and compare their means.

### Model comparison and predictive checks

With `save_loglik = true` the samplers store the pointwise
log-likelihood, from which [`psis_loo`](@ref) estimates the leave-one-out
expected log predictive density by Pareto-smoothed importance sampling,
with a Pareto $\hat k$ per record (above 0.7: unreliable), and
[`waic`](@ref) gives WAIC (Vehtari et al., 2017). [`elpd_compare`](@ref)
gives the difference between two models fitted to the same records and
its standard error. `ppc` saves statistics of replicated data at each
draw, and [`ppc_pvalues`](@ref) gives the posterior predictive p-values.

```julia
st = (; max = maximum, sd = std)
m1 = gibbs(y, X, [a]; σ²e = 40.0, nchains = 4, save_loglik = true, ppc = st)
m2 = gibbs(y, X, [a, pe]; σ²e = 40.0, nchains = 4, save_loglik = true)
elpd_compare(psis_loo(m2.chains), psis_loo(m1.chains))
ppc_pvalues(m1.chains, y, st)
```

---

## Henderson's Method 3 (ANOVA)

For historical benchmarking or balanced sire models, [`henderson3`](@ref) evaluates the classical
sums of squares:

```math
\mathbf{y}'\mathbf{X}(\mathbf{X}'\mathbf{X})^-\mathbf{X}'\mathbf{y}, \quad \mathbf{y}'\mathbf{SZ}(\mathbf{Z}'\mathbf{SZ})^-\mathbf{Z}'\mathbf{Sy}, \quad \mathbf{R} = \mathbf{y}'\mathbf{y} - \mathbf{F} - \mathbf{S}_s
```

Canonical sire contrasts and iterated weighted least squares on mean squares are supported via
[`sire_contrasts`](@ref) and [`fit_mean_squares`](@ref).

---

## Covariance Functions

Longitudinal, test-day, and growth trajectories can be modelled as continuous covariance functions
(Kirkpatrick et al., 1990) of Legendre polynomials:

```math
\mathbf{G} \approx \boldsymbol{\Phi} \mathbf{C} \boldsymbol{\Phi}'
```

[`covariance_function`](@ref) gives the exact coefficient matrix for a
full-order fit and, for a reduced order, fits it by generalized least
squares with Kirkpatrick's $\chi^2$ goodness-of-fit statistic.

```julia
# Fit order-2 covariance function to a 3-age covariance matrix:
cf = covariance_function(G_matrix, [90, 160, 240]; k = 2)
```
