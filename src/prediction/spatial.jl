# Separable first-order autoregressive (AR1 ⊗ AR1) covariance of a field
# of plots, for spatial analyses of field trials (Gilmour, Cullis and
# Verbyla, 1997).

"""
    ar1_inv(n, ρ) -> SparseMatrixCSC{Float64,Int}

Inverse of the ``n \\times n`` AR1 correlation matrix ``\\Sigma_{ij} =
\\rho^{|i-j|}``, ``|\\rho| < 1``: the tridiagonal matrix
``(1-\\rho^2)^{-1}`` × (diagonal ``1, 1+\\rho^2, \\ldots, 1+\\rho^2, 1``,
off-diagonal ``-\\rho``). The off-diagonals are stored even when ``\\rho
= 0``, so the pattern does not depend on ``\\rho``.
"""
function ar1_inv(n::Integer, ρ::Real)
    n ≥ 1 || throw(ArgumentError("n must be positive"))
    abs(ρ) < 1 || throw(ArgumentError("|ρ| must be < 1"))
    d, o = _ar1_tri(n, Float64(ρ))
    _kron_tri([1.0], Float64[], d, o)
end

# diagonal and off-diagonal of the AR1 precision matrix, and of its
# derivative with respect to ρ
function _ar1_tri(n, ρ)
    n == 1 && return [1.0], Float64[]
    s = 1 / (1 - ρ^2)
    d = fill((1 + ρ^2) * s, n)
    d[1] = d[n] = s
    d, fill(-ρ * s, n - 1)
end

function _ar1_dtri(n, ρ)
    n == 1 && return [0.0], Float64[]
    t = 1 / (1 - ρ^2)^2
    d = fill(4ρ * t, n)
    d[1] = d[n] = 2ρ * t
    d, fill(-(1 + ρ^2) * t, n - 1)
end

_tri(d, o, i, j) = i == j ? d[i] : o[min(i, j)]

# kron(A, B) of symmetric tridiagonal A (na × na; diagonal dA, off-diagonal
# oA) and B, with all 9-point neighbours stored: the pattern depends only on
# the orders, so matrices from different ρ (and derivatives) share it
function _kron_tri(dA, oA, dB, oB)
    na, nb = length(dA), length(dB)
    N = na * nb
    colptr = Vector{Int}(undef, N + 1)
    rowval = Int[]
    nzval = Float64[]
    colptr[1] = 1
    for c in 1:na, r in 1:nb
        for c2 in max(1, c - 1):min(na, c + 1), r2 in max(1, r - 1):min(nb, r + 1)
            push!(rowval, (c2 - 1) * nb + r2)
            push!(nzval, _tri(dA, oA, c2, c) * _tri(dB, oB, r2, r))
        end
        colptr[(c-1)*nb+r+1] = length(rowval) + 1
    end
    SparseMatrixCSC(N, N, colptr, rowval, nzval)
end

"""
    AR1xAR1(nrow, ncol, ρrow, ρcol)

The inverse correlation matrix ``K^{-1} = \\Sigma_c^{-1}(\\rho_{col})
\\otimes \\Sigma_r^{-1}(\\rho_{row})`` of a field of `nrow × ncol` cells,
for a [`RandomEffect`](@ref) with one level per cell, cell `(r, c)`
being level `(c - 1) * nrow + r` (rows vary fastest; see
[`grid_incidence`](@ref)). ``\\Sigma`` are AR1 correlation matrices
([`ar1_inv`](@ref)).

It is a sparse matrix (9-point stencil), usable wherever `Kinv` is, and
[`reml`](@ref) estimates ``\\rho_{row}`` and ``\\rho_{col}`` together with
the variances, starting from the values given here (the estimates are
`REMLResult.ρ`). With a homogeneous residual (the nugget), the model

```math
y = Xb + Z_s s + e, \\quad \\operatorname{var}(s) = \\sigma^2_s
\\Sigma_c \\otimes \\Sigma_r, \\quad \\operatorname{var}(e) = \\sigma^2_e I
```

has the same likelihood as ASReml's or Echidna's `residual ar1(col).ar1(row)`
with `units` (and as sommer's `vsm(ar1m(col), ar1m(row), ism(one))`):
the spatial variance there is the residual variance and the nugget the
`units` variance. Cells without records are allowed, and so are several
records per cell.
"""
struct AR1xAR1 <: AbstractMatrix{Float64}
    nrow::Int
    ncol::Int
    ρrow::Float64
    ρcol::Float64
    M::SparseMatrixCSC{Float64,Int}
end

function AR1xAR1(nrow::Integer, ncol::Integer, ρrow::Real, ρcol::Real)
    nrow ≥ 1 && ncol ≥ 1 || throw(ArgumentError("nrow and ncol must be positive"))
    abs(ρrow) < 1 && abs(ρcol) < 1 || throw(ArgumentError("|ρ| must be < 1"))
    AR1xAR1(nrow, ncol, Float64(ρrow), Float64(ρcol), _ar1xar1(nrow, ncol, ρrow, ρcol))
end

_ar1xar1(nr, nc, ρr, ρc) = _kron_tri(_ar1_tri(nc, ρc)..., _ar1_tri(nr, ρr)...)

Base.size(K::AR1xAR1) = size(K.M)
Base.getindex(K::AR1xAR1, i::Int, j::Int) = K.M[i, j]
Base.:*(K::AR1xAR1, x::VecOrMat{Float64}) = K.M * x
LinearAlgebra.mul!(y::Vector{Float64}, K::AR1xAR1, x::Vector{Float64}) = mul!(y, K.M, x)
LinearAlgebra.mul!(y::Matrix{Float64}, K::AR1xAR1, x::Matrix{Float64}) = mul!(y, K.M, x)
LinearAlgebra.diag(K::AR1xAR1) = diag(K.M)
LinearAlgebra.issymmetric(::AR1xAR1) = true
SparseArrays.sparse(K::AR1xAR1) = copy(K.M)
SparseArrays.SparseMatrixCSC{Float64,Int}(K::AR1xAR1) = copy(K.M)
SparseArrays.SparseMatrixCSC(K::AR1xAR1) = copy(K.M)
SparseArrays.issparse(::AR1xAR1) = true
_kinv(K::AR1xAR1, q) = K

# log|K| (K the correlation matrix, not its inverse)
_ar1xar1_logdet(nr, nc, ρr, ρc) = nc * (nr - 1) * log1p(-ρr^2) + nr * (nc - 1) * log1p(-ρc^2)

# Σ ∂Σ⁻¹/∂ρ of an n × n AR1 matrix (dense), so that K ∂K⁻¹/∂ρ_row =
# I_c ⊗ (Σ_r ∂Σ_r⁻¹) and K ∂K⁻¹/∂ρ_col = (Σ_c ∂Σ_c⁻¹) ⊗ I_r
function _ar1_sdsi(n, ρ)
    Σ = [ρ^abs(i - j) for i in 1:n, j in 1:n]
    d, o = _ar1_dtri(n, ρ)
    Σ * Matrix(SymTridiagonal(d, o))
end

# values of K⁻¹, ∂K⁻¹/∂ρ_row and ∂K⁻¹/∂ρ_col on the pattern of K.M
function _ar1xar1_parts(nr, nc, ρr, ρc)
    tr_, tc = _ar1_tri(nr, ρr), _ar1_tri(nc, ρc)
    M = _kron_tri(tc..., tr_...)
    dr = _kron_tri(tc..., _ar1_dtri(nr, ρr)...)
    dc = _kron_tri(_ar1_dtri(nc, ρc)..., tr_...)
    (; M, dr, dc)
end

"""
    grid_incidence(row, col, nrow = maximum(row), ncol = maximum(col))
        -> SparseMatrixCSC{Float64,Int}

Incidence matrix (records × `nrow * ncol` cells) relating record `i` to
cell `(row[i], col[i])`, i.e. level `(col[i] - 1) * nrow + row[i]`, the
order of [`AR1xAR1`](@ref).
"""
function grid_incidence(row::AbstractVector{<:Integer}, col::AbstractVector{<:Integer},
                        nrow::Integer = maximum(row), ncol::Integer = maximum(col))
    length(row) == length(col) || throw(DimensionMismatch("row and col differ in length"))
    all(r -> 1 ≤ r ≤ nrow, row) || throw(ArgumentError("rows must be in 1:$nrow"))
    all(c -> 1 ≤ c ≤ ncol, col) || throw(ArgumentError("columns must be in 1:$ncol"))
    n = length(row)
    sparse(1:n, (col .- 1) .* nrow .+ row, 1.0, n, nrow * ncol)
end
