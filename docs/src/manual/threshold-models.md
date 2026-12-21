# Threshold & Categorical Models

Many economically critical agricultural traits—such as calving ease, disease incidence, survival,
and fertility—are observed as binary outcomes or ordered categorical scores rather than continuous
measurements.

`Breeding.jl` implements the liability threshold model (Wright, 1934;
Gianola and Foulley, 1983), solved for the posterior mode by Fisher
scoring, the joint analysis of a continuous and a binary trait, and a
Gibbs sampler that gives the full posterior of the liability-scale
variances.

---

## Ordered Categorical Threshold Model

Following Gianola and Foulley (1983) and Harville and Mee (1984), an observed categorical response
$Y \in \{1, 2, \dots, m\}$ is generated when an unobserved continuous liability $\ell$ falls between
fixed thresholds:

```math
Y = k \iff t_{k-1} < \ell \le t_k, \quad \text{with } t_0 = -\infty, \ t_m = +\infty
```

Under the probit link function, the conditional probability of category $k$ given liability mean
$\eta = \mathbf{x}'\mathbf{b} + \mathbf{z}'\mathbf{u}$ is:

```math
P(Y = k \mid \eta) = \Phi(t_k - \eta) - \Phi(t_{k-1} - \eta)
```

where $\Phi(\cdot)$ is the standard normal cumulative distribution function. The residual variance
of the liability is set to $1$ for identification.

### Newton–Raphson Fisher Scoring

[`threshold_model`](@ref) iteratively solves the augmented scoring equations:

```math
\begin{bmatrix}
\mathbf{Q} & \mathbf{L}'\mathbf{X} & \mathbf{L}'\mathbf{Z} \\
\mathbf{X}'\mathbf{L} & \mathbf{X}'\mathbf{W}\mathbf{X} & \mathbf{X}'\mathbf{W}\mathbf{Z} \\
\mathbf{Z}'\mathbf{L} & \mathbf{Z}'\mathbf{W}\mathbf{X} & \mathbf{Z}'\mathbf{W}\mathbf{Z} + \lambda \mathbf{K}^{-1}
\end{bmatrix}
\begin{bmatrix}
\Delta \mathbf{t} \\ \Delta \mathbf{b} \\ \Delta \mathbf{u}
\end{bmatrix}
=
\begin{bmatrix}
\mathbf{p} \\ \mathbf{X}'\mathbf{v} \\ \mathbf{Z}'\mathbf{v} - \lambda \mathbf{K}^{-1}\mathbf{u}
\end{bmatrix}
```

```julia
# N: contingency table of subclass counts across m categories
res = threshold_model(N, X, Z, ainv(ped), λ; t0 = [0.5, 1.2], zero = [1])

# Extract threshold and breeding value solutions:
thresholds = res.t
ebv_liability = res.u
```

### Computing Predicted Probabilities

The probabilities of falling into each category for individuals with liability means $\boldsymbol{\eta}$
are computed via [`category_probabilities`](@ref):

```julia
P = category_probabilities(res.t, X * res.b + Z * res.u)
```

---

## Joint Continuous and Binary Analysis

In breeding programs, continuous performance traits (e.g., birth weight) often exhibit genetic and
environmental correlations with binary threshold traits (e.g., calving difficulty).

[`joint_binary_quantitative`](@ref) implements Foulley et al.'s (1983) joint mixed model (Mrode Section 15.3).
The liability of the binary trait is conditioned on the observed continuous record via the residual
regression:

```math
\beta = \frac{r_{12}}{\sigma_{e1}\sqrt{1 - r_{12}^2}}
```

This decouples the residual errors, enabling stable iterative estimation of fixed and genetic effects
across both scales.

```julia
# d_binary = 1 for the category with probability Φ(μ), e.g. difficult calving
res_joint = joint_binary_quantitative(y_quant, d_binary, X1, Z1, X2, Z2, ainv(ped), G_cov, σ²e1, r12)
```

## Bayesian Analysis by Gibbs Sampling

The posterior-mode solution conditions on the variance components.
[`gibbs_threshold`](@ref) samples them instead, by data augmentation
(Albert and Chib, 1993; Sorensen et al., 1995): each round draws the
liabilities from normals truncated to the observed categories, then
treats them as a Gaussian trait with residual variance 1. The location
parameters ``(b, u)`` are drawn jointly from their full conditional by a
sparse Cholesky factor of the mixed-model coefficient matrix, and each
``G_{0k}`` from its inverse Wishart. For three or more categories the
free thresholds ``t_2, …, t_{m-1}`` are updated by the Metropolis–Hastings
step of Cowles (1996), with the liabilities integrated out; ``t_1 = 0``.

```julia
# y: categories 1..m (or Bool); X: full rank, intercept in its column space
a = RandomEffect(Z, ainv(ped), 1.0)               # animal effect, starting σ²u = 1
r = gibbs_threshold(y, X, [a]; νu = [12.0], Vu = [fill(12.0, 1, 1)],   # ν = 12, S = 1
                    niter = 110_000, burnin = 10_000, thin = 10, nchains = 4)
chain_summary(r.chains)                           # G0[1][1,1], t[k]: mean, R̂, ESS
```

The prior ``G_{0k} \sim IW(\nu_{uk}, V_{uk})`` is the same as in
[`gibbs`](@ref); for one component it is a scaled inverse χ² with
``\nu = \nu_u`` and scale ``S = V_u/\nu_u``, MCMCglmm's
`G = list(V = S, nu = ν)`. `νu` must be given; there is no default.

A proper prior on ``\sigma^2_u`` does not by itself make the posterior
proper. With a flat prior on the fixed effects, scaling ``b``, ``u`` and the
free thresholds by ``\sigma_u`` shows that the integrated likelihood grows like
``(\sigma^2_u)^{(p + m - 2)/2}`` (``p`` = rank of ``X``, ``m`` categories).
So for a one-component effect the posterior is proper only if
``\nu_u > p + m - 2``. It has a finite mean only if ``\nu_u > p + m``, and a
finite variance only if ``\nu_u > p + m + 2``. In the example above, ``p = 6``
and ``m = 2``, so ``\nu = 12`` gives a proper posterior with finite mean and
variance; ``\nu = 4`` would not, and would give a warning. With one binary record per animal the
records say little about ``\sigma^2_u``, so such a prior also has a large
influence. State it, and vary it, when reporting results.

Mixing is slower than for a Gaussian trait, because the liabilities and
``u`` are highly correlated when the variance is large; check
`ess_bulk` and `rhat` of `G0[k][i,j]`, and run several chains
(`nchains`, on threads when Julia has them).

On a 550-record binary animal model with 600 animals in the pedigree,
4 chains of 110 000 rounds (prior ``\nu = 12``, ``S = 1``) took 2–3 min
on 4 threads.

