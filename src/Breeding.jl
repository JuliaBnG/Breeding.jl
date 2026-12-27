"""
    Breeding

Quantitative-genetics tools for genetic evaluation, genomic prediction,
variance component estimation, and optimum contribution selection from
pedigree and marker data.

# Features
- **Mixed-model equations (MME)**: Henderson's MME with any number of
  random terms, each with correlated components (``G_0 \\otimes K``):
  multiple traits with missing records, maternal and
  social/associative effects, random regressions on Legendre
  polynomials or linear splines; PEV and reliabilities.
- **Solvers and iteration on data**: sparse Cholesky, preconditioned
  conjugate gradients (`pcg`), Gauss–Seidel and SOR (`gauss_seidel`
  with `ω`), Jacobi (`jacobi`), and matrix-free iteration on data
  (`AnimalModelIOD`).
- **Variance components**: REML (`reml`, average-information or EM
  updates), Gibbs samplers (`gibbs`, `gibbs_mt`), Henderson's method 3
  (`henderson3`), canonical sire contrasts (`sire_contrasts`,
  `fit_mean_squares`) and covariance functions (`covariance_function`).
- **Genomic prediction**: genotype centring (`center_genotypes`), GBLUP
  in selection-index form (`gblup_index`), SNP effects from GBLUP
  (`snp_from_gblup`), base allele frequencies (`base_allele_frequencies`),
  pseudo-SNPs from phased haplotypes (`pseudo_snps`), ``Z'Z`` of SNP-BLUP
  from dosages or haplotypes, accumulated over record batches (`zpz!`,
  `zpz_hap!`), and Bayes A, B, C and Cπ (`bayes_snp`).
- **Threshold models**: probit threshold models solved by Fisher
  scoring (`threshold_model`), category probabilities
  (`category_probabilities`), and joint analysis of a quantitative and
  a binary trait (`joint_binary_quantitative`).
- **Partitions and reduced animal model**: Mendelian-sampling
  precisions (`mendelian_precision`), PA/YD/PC and DYD partitions of
  EBV (`ebv_partition`, `ebv_partition_mt`), and the reduced animal
  model (`ram_design`, `ram_backsolve`).
- **Optimum contribution selection (OCS & ROCS)**: Meuwissen's (1997)
  target-coancestry OCS (`TM1997`, `OC_fixsex2`), large-scale OCS with the
  options of GENCONT-2 (Dagnachew & Meuwissen 2016): ΔF, relationship or
  minimum constraints, groups with their own shares, maximum and minimum
  contributions, fixed numbers selected, previous contributions and
  availability (`ocs`, `OCSResult`), and Fogg et al.'s (2026) robust
  optimal contribution selection (`rocs`, `robust_ocs`, `ROCSResult`).
"""
module Breeding

using RelationshipMatrices
using DataFrames
using Distributions
using LinearAlgebra
using Statistics
using Random
using SparseArrays
using SelectedInversion: SelectedInversion, SupernodalMatrix, selinv, selinv_extract!, selinv_extract_setup

include("mcmc/diagnostics.jl")
include("mcmc/loo.jl")
include("prediction/predict.jl")
include("vc/vc.jl")
include("ocs/ocs.jl")
include("animal-model.jl")

export mtpblup
export AnimalModel, animal_model, blup
export incidence, nested, legendre, linear_spline, mt_blocks, mt_stack, mt_rinv, associate_incidence
export RandomEffect, MME, MMEOperator, mme, solve_mme, solutions, lhs_inverse, pev, reliability, pev_candidates, selected_inverse
export jacobi, gauss_seidel, pcg, AnimalModelIOD, rhs
export covariance_function, henderson3, sire_contrasts, fit_mean_squares, reml, REMLResult
export ResidualStructure, Homogeneous, HetClasses, MultiTrait, FactorAnalytic, ReducedRank
export AR1xAR1, ar1_inv, grid_incidence, bspline_basis, pspline_2d
export gibbs_sweep!, gibbs, gibbs_mt, GibbsResult, gibbs_threshold, ThresholdGibbsResult
export center_genotypes, snp_from_gblup, gblup_index, base_allele_frequencies, pseudo_snps
export zpz!, zpz_hap!
export bayes_snp, BayesResult, PackedGenotypes
export threshold_model, ThresholdResult, category_probabilities
export joint_binary_quantitative, JointBinaryResult
export mendelian_precision, ebv_partition, ebv_partition_mt, ram_design, ram_backsolve
export SamplerChains, chain_summary, rhat, ess_bulk, ess_tail, mcse_mean, mcse_quantile
export ELPDResult, waic, psis_loo, elpd_compare, ppc_pvalues
export TM1997, OC_fixsex2, OCSContributions, feasible, rocs, robust_ocs, ROCSResult, ocs, OCSResult

include("precompile.jl")

end # module Breeding
