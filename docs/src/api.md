# API reference

## Package

```@docs
Breeding.Breeding
```

## Models from a table of records

```@docs
AnimalModel
animal_model
blup
```

## Mixed model equations (MME)

```@docs
RandomEffect
MME
MMEOperator
mme
solve_mme
solutions
lhs_inverse
pev
pev_candidates
selected_inverse
reliability
```

## Solvers and iteration-on-data (IOD)

```@docs
pcg
Breeding.BlockJacobi
Breeding.CholeskyPrecond
gauss_seidel
jacobi
AnimalModelIOD
rhs
```

## Design matrices and multi-trait helpers

```@docs
incidence
nested
legendre
linear_spline
mt_blocks
mt_stack
mt_rinv
associate_incidence
grid_incidence
bspline_basis
pspline_2d
mtpblup
```

## Variance component estimation

```@docs
reml
REMLResult
ResidualStructure
Homogeneous
HetClasses
MultiTrait
FactorAnalytic
ReducedRank
AR1xAR1
ar1_inv
gibbs
gibbs_mt
gibbs_sweep!
GibbsResult
SamplerChains
chain_summary
rhat
ess_bulk
ess_tail
mcse_mean
mcse_quantile
ELPDResult
waic
psis_loo
elpd_compare
ppc_pvalues
henderson3
sire_contrasts
fit_mean_squares
covariance_function
```

## Genomic prediction and Bayesian alphabet

```@docs
center_genotypes
snp_from_gblup
gblup_index
base_allele_frequencies
pseudo_snps
zpz!
zpz_hap!
bayes_snp
BayesResult
PackedGenotypes
```

## Threshold and categorical models

```@docs
threshold_model
ThresholdResult
category_probabilities
gibbs_threshold
ThresholdGibbsResult
joint_binary_quantitative
JointBinaryResult
```

## Pedigree partitions and reduced animal model (RAM)

```@docs
mendelian_precision
ebv_partition
ebv_partition_mt
ram_design
ram_backsolve
```

## Optimum contribution selection (OCS & ROCS)

```@docs
TM1997
OC_fixsex2
OCSContributions
feasible
ocs
OCSResult
rocs
ROCSResult
```
