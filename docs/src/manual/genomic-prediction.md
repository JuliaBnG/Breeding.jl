# Genomic Prediction & Bayesian Alphabet

Genomic prediction estimates breeding values using dense genome-wide single nucleotide
polymorphism (SNP) markers or sequence variants.

`Breeding.jl` provides comprehensive utilities for genomic prediction, ranging from marker centring
and selection index formulations to linear GBLUP back-solving and Bayesian alphabet Markov chain
Monte Carlo (MCMC) models.

---

## Genotype Centring & Scaling

Given an $n \times m$ matrix of marker dosages $\mathbf{M}$ ($0, 1, 2$ copies of the counted allele),
VanRaden's (2008) method centres the markers according to allele frequencies:

```math
\mathbf{Z} = \mathbf{M} - 2\mathbf{1}\mathbf{p}'
```

The scaling denominator relates the SNP variance to total additive genetic variance:

```math
k = 2 \sum_{j=1}^{m} p_j(1 - p_j), \quad \sigma^2_g = \frac{\sigma^2_a}{k}
```

```julia
Zc, p, k = center_genotypes(M)
```

---

## Genomic Selection Index (GBLUP)

For reference populations with pre-corrected phenotypes $\mathbf{y}_c$ and variance ratio $\lambda = \sigma^2_e / \sigma^2_a$, [`gblup_index`](@ref) solves the selection index directly for all animals present in $\mathbf{G}$:

```math
\hat{\mathbf{a}} = \mathbf{G}_{\cdot r} (\mathbf{G}_{rr} + \lambda \mathbf{R})^{-1} \mathbf{y}_c
```

Theoretical reliabilities are $b_{ii}/g_{ii}$, with
$\mathbf{B} = \mathbf{G}_{\cdot r}(\mathbf{G}_{rr} + \lambda\mathbf{R})^{-1}\mathbf{G}_{r\cdot}$:

```julia
dgv, rel = gblup_index(G, ref_indices, yc, λ)
```

---

## Back-Solving SNP Effects from GBLUP

Following Strandén and Garrick (2009), SNP effects $\hat{\mathbf{g}}$ can be back-solved from GBLUP breeding values $\hat{\mathbf{a}}$:

```math
\hat{\mathbf{g}} = \frac{1}{k} \mathbf{Z}' \mathbf{G}^{-1} \hat{\mathbf{a}}
```

```julia
g_hat = snp_from_gblup(Zc, inv(G), a_hat; k = k)
```

---

## Base Allele Frequencies (Gengler's Method)

In populations where only a subset of individuals are genotyped, estimating allele frequencies of
the ungenotyped base generation is required to ensure compatibility between pedigree and genomic
relationship matrices.

[`base_allele_frequencies`](@ref) implements Gengler et al.'s (2007) linear mixed model approach,
treating each locus as a continuous trait with pedigree relationship $\mathbf{A}$. The common coefficient
matrix is factorized once, solving all $m$ markers simultaneously:

```julia
p0, μ, d_blup = base_allele_frequencies(M_genotyped, ainv(ped), genotyped_indices; λ = 0.01)
```

---

## Exact $\mathbf{Z'Z}$ Accumulation & Bit-Parallel Haplotypes

For large-scale SNP-BLUP evaluations, forming and updating the marker
crossproduct $\mathbf{Z'Z}$ directly from streaming batches of
genotyped individuals avoids keeping the full genotype matrix in
memory.

[`zpz!`](@ref) updates an $m \times m$ coefficient block from an
$n \times m$ dosage matrix $\mathbf{Z}$ (e.g. `Int8` or centred
floats). For BLAS element types, it computes the lower triangle via
blocked `syrk` and mirrors it across threads:

```julia
# Accumulate batches of dosages into ZZ without re-allocating:
ZZ = zeros(m, m)
zpz!(ZZ, Z_batch1)
zpz!(ZZ, Z_batch2; accumulate = true)
```

When phased 0/1 haplotypes are available (e.g. a `BnGStructs.Haplotype`
or `Genotype` from a simulation), [`zpz_hap!`](@ref) computes the exact integer
dosages $\mathbf{Z'Z}$ directly from bit-packed haplotype vectors
without unpacking or forming $\mathbf{Z}$. Each 64-bit word processes
64 individuals in parallel using bitwise AND and hardware population
count instructions (`count_ones`):

```julia
# Bit counting on phased haplotypes:
ZZ = zeros(Int, m, m)
zpz_hap!(ZZ, haplotypes; loci = :rows)
```

---

## Pseudo-SNPs from Phased Haplotypes

When genomic models utilize haplotype alleles across sliding or linkage-disequilibrium blocks
(e.g., Teissier et al., 2020), [`pseudo_snps`](@ref) converts phased haplotypes into pseudo-SNP counts:

```julia
P, alleles = pseudo_snps(haplotypes, [1:10, 11:25, 26:50])
```

---

## Bayesian Alphabet (`bayes_snp`)

`Breeding.jl` implements Gibbs samplers with residual updating (Legarra and Misztal, 2008)
for the regression model $\mathbf{y} = \mathbf{Xb} + \mathbf{Zg} + \mathbf{e}$:

- **BayesA**: Marker-specific variances sampled from inverted chi-squared distributions (Meuwissen et al., 2001).
- **BayesB**: a marker variance of zero with probability $\pi$, else as BayesA; each marker variance is sampled jointly with its effect by Metropolis–Hastings, using the prior as proposal (Meuwissen et al., 2001).
- **BayesC**: Common variance across active markers with indicator variable sampling (Habier et al., 2011).
- **BayesCπ**: BayesC with posterior sampling of the sparsity parameter $\pi \sim \operatorname{Beta}$.
- **BayesR**: each marker in one of the classes of `γ` (default 0, 10⁻⁴,
  10⁻³, 10⁻² of the additive variance), $g_j \mid \delta_j = k \sim
  N(0, \gamma_k\sigma^2_A/(2p_jq_j))$, class probabilities $\boldsymbol\pi
  \sim \operatorname{Dirichlet}$ (Erbe et al., 2012). The $2p_jq_j$
  scaling makes $\gamma_k$ the share of $\sigma^2_A$ a marker of class $k$
  explains, as with the standardized genotypes of Erbe et al., while the
  dosages stay uncentred; give `freq` when `M` is centred.

```julia
# Run BayesB with 10,000 iterations and 3,000 burn-in:
res = bayes_snp(y, X, M; method = :B, π = 0.95, niter = 10_000, burnin = 3_000)

# Posterior mean of SNP effects and inclusion probabilities:
g_mean = res.g
pip = res.inclusion

# BayesR, four chains, with convergence and model-comparison output:
res_r = bayes_snp(y, X, M; method = :R, niter = 20_000, burnin = 5_000, nchains = 4,
                  save_loglik = true)
chain_summary(res_r.chains)      # σ²g is σ²A here; π[k] are the class probabilities
psis_loo(res_r.chains)
```

For large marker sets, give `bayes_snp` packed genotypes instead of a
dense matrix: a [`PackedGenotypes`](@ref) (2 bits per dosage, built from
any integer or 0/1/2 matrix) or a phased `BnGStructs.Genotype` as
simulated by BnGsim. Columns are unpacked one SNP at a time into a buffer
of $n$ values, and the results are those of the dense matrix, bit for
bit. At $n = 5000$ and $m = 500\,000$ (one thread, BayesC) the dense
path allocates 18.7 GiB and takes 0.79 s per round; the packed one
allocates 0.06 GiB and takes 0.74 s.

```julia
P = PackedGenotypes(M)            # M: n × m dosages, e.g. Matrix{Int8}
res = bayes_snp(y, X, P; method = :R, nchains = 4)
```

With `estimate_variances = false` (BayesC, Cπ and R) the variances and
π stay at their starting values; for BayesR, `π` may then be the full
vector of class probabilities. The multi-chain options, half-t priors
(`prior = :half_t`, scales `Ae` and `Ag`), `save_loglik` and `ppc` are
described under [Variance components](variance-components.md).
