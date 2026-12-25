using Breeding
using DataFrames
using RelationshipMatrices
using LinearAlgebra
using Random
using SparseArrays
using Statistics
using Test
using Aqua
using BnGStructs: Trait, Haplotype, Genotype

# A matrix seen only through size, mul! and diag (tests of the matrix-free MME)
struct OpWrap
    K::SparseMatrixCSC{Float64,Int}
end
Base.size(o::OpWrap, d::Integer...) = size(o.K, d...)
LinearAlgebra.mul!(Y::AbstractVecOrMat, o::OpWrap, X::AbstractVecOrMat) = mul!(Y, o.K, X)
LinearAlgebra.diag(o::OpWrap) = diag(o.K)

# An operator that records the number of columns of every product
struct CountOp
    K::SparseMatrixCSC{Float64,Int}
    ncols::Vector{Int}
end
Base.size(o::CountOp, d::Integer...) = size(o.K, d...)
LinearAlgebra.mul!(Y::AbstractVecOrMat, o::CountOp, X::AbstractVecOrMat) = (push!(o.ncols, size(X, 2)); mul!(Y, o.K, X))
LinearAlgebra.diag(o::CountOp) = diag(o.K)

# A⁻¹ from RelationshipMatrices for parent vectors
ainv_ref(s, d) = Matrix(ainv(DataFrame(sire = s, dam = d)))

# Mrode Example 4.1
const SIRE = [0, 0, 0, 1, 3, 1, 4, 3]
const DAM = [0, 0, 0, 0, 2, 2, 5, 6]
const CALF = [4, 5, 6, 7, 8]
const SEX = ["M", "F", "F", "M", "M"]
const WWG = [4.5, 2.9, 3.9, 3.5, 5.0]

# Shared by the files below: the animal model of Example 4.1
Ai = ainv_ref(SIRE, DAM)
X, lv = incidence(SEX; levels = ["M", "F"])
Z = incidence(CALF, 8)
a = RandomEffect(Z, sparse(Ai), 20.0)

@testset "Breeding" begin
    @testset "Aqua" begin
        Aqua.test_all(Breeding)
    end
    include("ocs.jl")
    include("design.jl")
    include("mme.jl")
    include("multicomponent.jl")
    include("mtpblup.jl")
    include("animal-model.jl")
    include("zpz.jl")
    include("iod.jl")
    include("ram.jl")
    include("pedigree.jl")
    include("genomic.jl")
    include("bayes.jl")
    include("threshold.jl")
    include("gibbs-threshold.jl")
    include("covfun.jl")
    include("vc.jl")
    include("reml.jl")
    include("spatial.jl")
    include("pspline.jl")
    include("selinv.jl")
    include("mcmc.jl")
    include("mcmc2.jl")
    include("mcmc3.jl")
    include("packed.jl")
    include("mme-operator.jl")
end
