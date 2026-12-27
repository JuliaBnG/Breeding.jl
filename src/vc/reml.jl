"""
    ResidualStructure

Residual (co)variance structure for [`reml`](@ref):
[`Homogeneous`](@ref), [`HetClasses`](@ref) or [`MultiTrait`](@ref).
"""
abstract type ResidualStructure end

"""
    Homogeneous(σ²)

Homogeneous residual variance, ``\\operatorname{var}(e) = I\\sigma^2``.
"""
struct Homogeneous <: ResidualStructure
    σ²::Float64
end

"""
    HetClasses(class, σ²)
    HetClasses(t, ranges, σ²)

Heterogeneous residual variances: record `i` has variance
`σ²[class[i]]`, classes `1:length(σ²)`, records independent
(``\\operatorname{var}(e) = \\bigoplus_c I_{n_c}\\sigma^2_c``). The
second form assigns record `i` to the first of `ranges` that contains
`t[i]`, e.g. classes of days in milk for random-regression models
(WOMBAT `VAR residual 1 HET`).
"""
struct HetClasses <: ResidualStructure
    class::Vector{Int}
    σ²::Vector{Float64}
    function HetClasses(class::AbstractVector{<:Integer}, σ²::AbstractVector{<:Real})
        m = length(σ²)
        all(c -> 1 ≤ c ≤ m, class) || throw(ArgumentError("classes must be in 1:$m"))
        all(c -> any(==(c), class), 1:m) || throw(ArgumentError("every class needs records"))
        new(Vector{Int}(class), Vector{Float64}(σ²))
    end
end

function HetClasses(t::AbstractVector, ranges::AbstractVector, σ²::AbstractVector{<:Real})
    class = map(t) do x
        c = findfirst(r -> x in r, ranges)
        c === nothing && throw(ArgumentError("value $x is in none of the ranges"))
        c
    end
    HetClasses(class, σ²)
end

"""
    MultiTrait(trait, group, R0; class = nothing)

Residual covariances among traits, for multi-trait (and multi-trait
random-regression) models with the observations in long format:
observation `i` is a record of trait `trait[i]` ∈ `1:t` in residual
group `group[i]` (any values, e.g. `(animal, time)` for records taken
together). Residuals in the same group have covariance matrix
`R0[S, S]`, `S` the traits recorded in the group (each at most once);
residuals in different groups are independent, so missing records need
no special treatment. `R0` is the ``t \\times t`` starting matrix, or a
vector of them with `class` (per observation, constant within a group)
for heterogeneous residual covariance matrices. Every pair of traits
must be recorded together in some group of every class.

WOMBAT: `VAR residual t` of a multivariate analysis with `RPTCOV
TSELECT` or `ALIGNED` (groups: animal × time), and `VAR residual 1` of a
multivariate random regression (groups: subject × control variable).
"""
struct MultiTrait <: ResidualStructure
    trait::Vector{Int}
    group::Vector{Int}
    class::Vector{Int}
    R0::Vector{Matrix{Float64}}
end

function MultiTrait(trait::AbstractVector{<:Integer}, group::AbstractVector,
                    R0::AbstractVector{<:AbstractMatrix}; class = nothing)
    n = length(trait)
    length(group) == n || throw(DimensionMismatch("$(length(group)) groups for $n observations"))
    t = size(R0[1], 1)
    all(R -> size(R) == (t, t), R0) || throw(DimensionMismatch("every R0 must be $t × $t"))
    all(R -> isposdef(Symmetric(Matrix{Float64}(R))), R0) ||
        throw(ArgumentError("R0 must be positive definite"))
    all(x -> 1 ≤ x ≤ t, trait) || throw(ArgumentError("traits must be in 1:$t"))
    cls = class === nothing ? ones(Int, n) : Vector{Int}(class)
    length(cls) == n || throw(DimensionMismatch("$(length(cls)) classes for $n observations"))
    all(c -> 1 ≤ c ≤ length(R0), cls) || throw(ArgumentError("classes must be in 1:$(length(R0))"))
    ids = Dict{eltype(group),Int}()
    g = [get!(ids, k, length(ids) + 1) for k in group]
    allunique(zip(g, trait)) || throw(ArgumentError("a residual group has a trait more than once"))
    MultiTrait(Vector{Int}(trait), g, cls, [Matrix{Float64}(R) for R in R0])
end

MultiTrait(trait::AbstractVector{<:Integer}, group::AbstractVector, R0::AbstractMatrix; class = nothing) =
    MultiTrait(trait, group, [R0]; class = class)

"""
    MultiTrait(obs::AbstractMatrix{Bool}, R0; class = nothing)

The same for records stacked from an `n × t` table by
[`mt_stack`](@ref) (trait-major): every row of the table is a residual
group, `obs` its observation pattern; `class` (optional) is per row.
"""
function MultiTrait(obs::AbstractMatrix{Bool}, R0; class = nothing)
    trait = [j for j in axes(obs, 2) for i in axes(obs, 1) if obs[i, j]]
    row = [i for j in axes(obs, 2) for i in axes(obs, 1) if obs[i, j]]
    MultiTrait(trait, row, R0 isa AbstractMatrix ? [R0] : R0;
               class = class === nothing ? nothing : class[row])
end

# Residual blocks: the groups of class `c` with recorded traits `P`
# (sorted); `rows[a, g]` is the observation of trait `P[a]` in the g-th
# of these groups. Single-trait structures are the case t = 1.
struct _RBlock
    c::Int
    P::Vector{Int}
    rows::Matrix{Int}
end

_rmats(r::Homogeneous) = [fill(r.σ², 1, 1)]
_rmats(r::HetClasses) = [fill(s, 1, 1) for s in r.σ²]
_rmats(r::MultiTrait) = [copy(R) for R in r.R0]

_rblocks(::Homogeneous, n) = [_RBlock(1, [1], reshape(collect(1:n), 1, n))]

function _rblocks(r::HetClasses, n)
    length(r.class) == n || throw(DimensionMismatch("$(length(r.class)) classes for $n records"))
    [_RBlock(c, [1], reshape(findall(==(c), r.class), 1, :)) for c in eachindex(r.σ²)]
end

function _rblocks(r::MultiTrait, n)
    length(r.trait) == n || throw(DimensionMismatch("$(length(r.trait)) traits for $n records"))
    t = size(r.R0[1], 1)
    members = Dict{Int,Vector{Int}}()
    for i in 1:n
        push!(get!(members, r.group[i], Int[]), i)
    end
    cols = Dict{Tuple{Int,Vector{Int}},Vector{Vector{Int}}}()
    for g in sort!(collect(keys(members)))
        obs = sort!(members[g]; by = i -> r.trait[i])
        P = r.trait[obs]
        allunique(P) || throw(ArgumentError("a residual group has a trait more than once"))
        c = r.class[obs[1]]
        all(==(c), r.class[obs]) || throw(ArgumentError("class not constant within a residual group"))
        push!(get!(cols, (c, P), Vector{Int}[]), obs)
    end
    blocks = [_RBlock(c, P, reshape(reduce(vcat, v), length(P), :)) for ((c, P), v) in sort!(collect(cols); by = first)]
    for c in eachindex(r.R0)
        seen = falses(t, t)
        for b in blocks
            b.c == c && (seen[b.P, b.P] .= true)
        end
        if !all(seen)
            bad = [(i, j) for j in 1:t for i in j:t if !seen[i, j]]
            throw(ArgumentError("class $c: traits never recorded together in a residual group: $bad"))
        end
    end
    blocks
end

"""
    FactorAnalytic(k; zero = Int[], extended = false, autozero = true)
    FactorAnalytic(Λ, ψ; zero = Int[], extended = false, autozero = true)

Factor-analytic structure ``\\mathrm{FA}_k`` for the covariance matrix
of a random effect with ``m`` components, for the `structure` keyword
of [`reml`](@ref):

```math
G_0 = \\Lambda\\Lambda' + \\operatorname{diag}(\\psi),
```

with ``m \\times k`` loadings ``\\Lambda`` (``\\Lambda_{ij} = 0`` for ``j >
i``, which fixes the rotation; ``mk - k(k-1)/2`` free loadings) and ``m``
specific variances ``\\psi_j \\ge 0``, as ASReml's `fa(env, k)` (Smith et
al., 2001). The number of parameters must not exceed ``m(m+1)/2``.
`FactorAnalytic(k)` starts from the effect's `G0` (its ``k`` leading
eigenvectors, rotated to the lower-trapezoidal form, and the remaining
diagonal, at least a tenth of each variance); `FactorAnalytic(Λ, ψ)`
starts from the given values (entries of `Λ` above the diagonal must
be 0).

`zero` lists components whose ``\\psi_j`` is fixed at 0 (a Heywood
case, as ASReml and Echidna fix it on the boundary). Such a model, or
any with `extended = true`, is fitted through the extended mixed-model
equations (Thompson et al., 2003): ``u = (\\Lambda \\otimes I)f + \\delta``
with common factors ``f \\sim N(0, I_k \\otimes K)`` and specific effects
``\\delta_j \\sim N(0, \\psi_j K)`` for the ``\\psi_j > 0`` only, so that
``G_0^{-1}`` is never formed and ``G_0`` may be singular. See also
[`ReducedRank`](@ref).

With `autozero` (default), a ``\\psi_j`` that stays at its floor
(``10^{-8}`` times the largest variance of ``G_0``) for two iterates,
with ``\\partial \\log L/\\partial\\psi_j \\le 0`` there, is fixed at 0 and the
iteration continues in the extended equations (not for an effect with
an [`AR1xAR1`](@ref) `Kinv`). At convergence every ``\\psi_j`` so fixed is
checked again at the floor: if the log-likelihood would increase by more
than ``10^{-6}`` (``\\tfrac12 g_j^2/H_{jj}``, from the score and average
information of ``\\psi_j``), it is released and the iteration resumes; a
``\\psi_j`` is released at most once. With `autozero = false` a ``\\psi_j``
on the boundary stays at its floor, where the log-likelihood has a
curvature of order ``1/\\psi_j`` along a curved ridge: the iteration then
creeps, or stops on the parameter criterion before the maximum (seen
0.36 below it in a 4-trait model).
"""
struct FactorAnalytic
    k::Int
    Λ::Union{Nothing,Matrix{Float64}}
    ψ::Union{Nothing,Vector{Float64}}
    zero::Vector{Int}
    extended::Bool
    autozero::Bool
    function FactorAnalytic(k::Integer; zero = Int[], extended::Bool = false, autozero::Bool = true)
        k ≥ 1 || throw(ArgumentError("FactorAnalytic needs k ≥ 1"))
        new(Int(k), nothing, nothing, sort!(unique(collect(Int, zero))), extended, autozero)
    end
    function FactorAnalytic(Λ::AbstractMatrix{<:Real}, ψ::AbstractVector{<:Real}; zero = Int[], extended::Bool = false,
                            autozero::Bool = true)
        m, k = size(Λ)
        1 ≤ k < m || throw(ArgumentError("Λ must be m × k with 1 ≤ k < m"))
        length(ψ) == m || throw(ArgumentError("ψ must have $m elements"))
        z = sort!(unique(collect(Int, zero)))
        all(j -> 1 ≤ j ≤ m, z) || throw(ArgumentError("zero must be in 1:$m"))
        all(ψ[j] > 0 for j in 1:m if !(j in z)) || throw(ArgumentError("specific variances must be positive"))
        all(Λ[i, j] == 0 for j in 1:k for i in 1:j-1) ||
            throw(ArgumentError("Λ must be 0 above the diagonal (Λ[i, j] = 0 for j > i)"))
        new(k, Matrix{Float64}(Λ), Vector{Float64}(ψ), z, extended, autozero)
    end
end

"""
    ReducedRank(k)
    ReducedRank(Λ)

Reduced-rank structure for the covariance matrix of a random effect
with ``m`` components, for the `structure` keyword of [`reml`](@ref):
``G_0 = \\Lambda\\Lambda'`` of rank ``k \\le m``, with ``m \\times k``
loadings ``\\Lambda`` (``\\Lambda_{ij} = 0`` for ``j > i``), i.e. the
leading ``k`` principal components of ``G_0`` (WOMBAT's `PC` models;
Kirkpatrick and Meyer, 2004; ASReml's `rr()`). Fitted through the
extended mixed-model equations, ``u = (\\Lambda \\otimes I)f``, ``f \\sim
N(0, I_k \\otimes K)`` (a [`FactorAnalytic`](@ref) structure with every
``\\psi_j`` at 0). `ReducedRank(k)` starts from the ``k`` leading
eigenvectors of the effect's `G0`.
"""
struct ReducedRank
    k::Int
    Λ::Union{Nothing,Matrix{Float64}}
    function ReducedRank(k::Integer)
        k ≥ 1 || throw(ArgumentError("ReducedRank needs k ≥ 1"))
        new(Int(k), nothing)
    end
    function ReducedRank(Λ::AbstractMatrix{<:Real})
        m, k = size(Λ)
        1 ≤ k ≤ m || throw(ArgumentError("Λ must be m × k with 1 ≤ k ≤ m"))
        all(Λ[i, j] == 0 for j in 1:k for i in 1:j-1) ||
            throw(ArgumentError("Λ must be 0 above the diagonal (Λ[i, j] = 0 for j > i)"))
        new(k, Matrix{Float64}(Λ))
    end
end

"""
    REMLResult

Output of [`reml`](@ref), all at the returned estimates:

- `σ²e`: the residual variance (homogeneous residuals; `NaN`
  otherwise); `R0`: the residual covariance matrix of every class
  (``1 \\times 1`` for single-trait structures); `residual`: the
  residual parameters (the lower triangle of each `R0` by columns, i.e.
  the variance of every class for [`HetClasses`](@ref));
- `G0`: the covariance matrices of the random effects;
- `logL`: the restricted log-likelihood (Mrode's form, without
  constants, as in WOMBAT);
- `AIinv`: the inverse of the average-information matrix on the
  covariance scale (approximate sampling covariances); parameter order:
  `residual`, then the lower triangle of each `G0`, by columns, then
  `ρ`;
- `history`: parameters per iterate (one column each, starting with the
  initial values), `logLs`: their log-likelihoods;
- `iterations`, and the mixed-model `solutions`;
- `steps`: for every iterate, the fraction of the AI step taken (1 for
  a full step, ``2^{-h}`` after ``h`` halvings), or 0 for an EM step;
- `ρ`: the correlations `(ρrow, ρcol)` of every random effect with an
  [`AR1xAR1`](@ref) `Kinv`, in the order of the effects (empty if
  none). They follow the covariances in `AIinv` and `history`;
- `Λ`, `ψ`: the loadings and specific variances of every random effect
  with a [`FactorAnalytic`](@ref) or [`ReducedRank`](@ref) structure
  (empty for the others; `ψ` has every component, 0 where fixed at 0
  and for reduced rank). In `AIinv` and `history` such an effect has, in
  place of the lower triangle of its `G0`, its free loadings (the lower
  trapezoid of `Λ`, by columns), then, for a factor-analytic one, all
  ``m`` elements of `ψ` (those fixed at 0, given in `zero` or by
  `autozero`, with zero rows and columns in `AIinv`).
"""
struct REMLResult
    σ²e::Float64
    G0::Vector{Matrix{Float64}}
    logL::Float64
    AIinv::Matrix{Float64}
    history::Matrix{Float64}
    logLs::Vector{Float64}
    iterations::Int
    solutions::Vector{Float64}
    residual::Vector{Float64}
    steps::Vector{Float64}
    R0::Vector{Matrix{Float64}}
    ρ::Vector{Float64}
    Λ::Vector{Matrix{Float64}}
    ψ::Vector{Vector{Float64}}
end

# ---- parameters ------------------------------------------------------
# θ: the parameters of all covariance matrices, residual matrices first,
# then the G₀ₖ; `dims` their orders. An unstructured matrix has its lower
# triangle (by columns); a factor-analytic or reduced-rank one its free
# loadings (the lower trapezoid of the m × k Λ, by columns), then its
# specific variances ψ (all m, or those of the set J kept in the extended
# mixed-model equations; none for reduced rank). On the Cholesky scale
# (φ), 1 × 1 residual matrices are parameterised by log σ² (`logv`), other
# unstructured ones by their Cholesky factor with log diagonal,
# structured ones by their loadings and log ψ. `fa`: one `_Blk` per
# matrix, or `nothing` if every matrix is unstructured.

# structure of one covariance matrix: k = 0 unstructured; k > 0 Λ is
# m × k; J = nothing: G₀ = ΛΛ′ + diag(ψ) with all ψ > 0, through G₀⁻¹ in
# the usual equations; J a vector: G₀ = ΛΛ′ + Σ_{j∈J} ψ_j e_j e_j′ in the
# extended equations (u = (Λ ⊗ I)f + δ, no G₀⁻¹; ψ_j = 0 outside J)
struct _Blk
    k::Int
    J::Union{Nothing,Vector{Int}}
end
Base.:(==)(a::_Blk, b::_Blk) = a.k == b.k && a.J == b.J

# lower-triangle index pairs of an m × m covariance matrix
_vech(m) = [(i, j) for j in 1:m for i in j:m]

# index pairs of the free loadings of an m × k lower-trapezoidal Λ
_lpairs(m, k) = [(i, j) for j in 1:k for i in j:m]

_kfa(fa, b) = fa === nothing ? 0 : fa[b].k
_jfa(fa, b) = fa === nothing ? nothing : fa[b].J
_isext(fa, b) = _jfa(fa, b) !== nothing
_anyext(fa) = fa !== nothing && any(x -> x.J !== nothing, fa)
_npsi(fa, b, m) = _isext(fa, b) ? length(fa[b].J) : m

# number of parameters of a matrix of order m (k = 0: unstructured)
_npar(m, k) = k == 0 ? m * (m + 1) ÷ 2 : m * k - k * (k - 1) ÷ 2 + m
_bnp(fa, b, m) = (k = _kfa(fa, b); k == 0 ? m * (m + 1) ÷ 2 : m * k - k * (k - 1) ÷ 2 + _npsi(fa, b, m))

_pars(mats) = reduce(vcat, [[M[i, j] for (i, j) in _vech(size(M, 1))] for M in mats]; init = Float64[])

# Λ and the last nψ elements (ψ, or log ψ) of a structured block
function _fa_parts(v, m, k, nψ = m)
    Λ = zeros(m, k)
    for (c, (i, j)) in enumerate(_lpairs(m, k))
        Λ[i, j] = v[c]
    end
    Λ, v[end-nψ+1:end]
end

# ψ of all m components (0 outside J)
_psifull(ψ, J, m) = J === nothing ? collect(ψ) : (p = zeros(m); p[J] = ψ; p)

_fa_pars(Λ, ψ) = [[Λ[i, j] for (i, j) in _lpairs(size(Λ)...)]; ψ]

# starting FA_k parameters from a covariance matrix G: the k leading
# eigenvectors, rotated to lower-trapezoidal form (Λ₀′ = QR, Λ = R′, so
# that ΛΛ′ = Λ₀Λ₀′) with a non-negative diagonal, and ψ the remaining
# diagonal, at least a tenth of each variance (for J ⊂ 1:m, of those in J)
function _fa_start(G, k, J = nothing)
    m = size(G, 1)
    E = eigen(Symmetric(Matrix{Float64}(G)))
    idx = sortperm(E.values; rev = true)[1:k]
    Λ0 = E.vectors[:, idx] * Diagonal(sqrt.(max.(E.values[idx], 0.0)))
    Λ = Matrix(qr(Matrix(Λ0')).R')[:, 1:k]
    for j in 1:k
        Λ[j, j] < 0 && (Λ[:, j] .*= -1)
    end
    d = diag(G)
    ψ = max.(d .- vec(sum(abs2, Λ; dims = 2)), 0.1 .* d)
    _fa_pars(Λ, J === nothing ? ψ : ψ[J])
end

function _unpack(θ, dims, fa = nothing)
    mats = Matrix{Float64}[]
    k = 0
    for (b, m) in enumerate(dims)
        kf = _kfa(fa, b)
        np = _bnp(fa, b, m)
        if kf > 0
            Λ, ψ = _fa_parts(view(θ, k+1:k+np), m, kf, _npsi(fa, b, m))
            push!(mats, Λ * Λ' + Diagonal(_psifull(ψ, _jfa(fa, b), m)))
        else
            M = zeros(m, m)
            for (c, (i, j)) in enumerate(_vech(m))
                M[i, j] = M[j, i] = θ[k+c]
            end
            push!(mats, M)
        end
        k += np
    end
    mats
end

# number of covariance parameters; any further elements of θ are the
# correlations (ρ_row, ρ_col) of the AR1xAR1 effects, |ρ| < 1
_ncov(dims, fa = nothing) = sum(_bnp(fa, b, m) for (b, m) in enumerate(dims); init = 0)

# ψ > 0 in every structured block
function _psi_pos(θ, dims, fa)
    fa === nothing && return true
    k = 0
    for (b, m) in enumerate(dims)
        np = _bnp(fa, b, m)
        nψ = _kfa(fa, b) > 0 ? _npsi(fa, b, m) : 0
        all(>(0), view(θ, k+np-nψ+1:k+np)) || return false
        k += np
    end
    true
end

# in the parameter space: ψ > 0, covariance matrices positive definite
# (in the extended equations G₀ may be singular), |ρ| < 1
function _valid(θ, dims, fa = nothing)
    _psi_pos(θ, dims, fa) || return false
    mats = _unpack(θ, dims, fa)
    all(isposdef(Symmetric(M)) for (b, M) in enumerate(mats) if !_isext(fa, b)) &&
        all(x -> abs(x) < 1, @view θ[_ncov(dims, fa)+1:end])
end

function _to_phi(θ, dims, logv, fa = nothing)
    φ = Float64[]
    k = 0
    for (b, (m, lv)) in enumerate(zip(dims, logv))
        kf = _kfa(fa, b)
        np = _bnp(fa, b, m)
        v = θ[k+1:k+np]
        if kf > 0
            nψ = _npsi(fa, b, m)
            v[end-nψ+1:end] .= log.(v[end-nψ+1:end])
            append!(φ, v)
        elseif lv
            push!(φ, log(v[1]))
        else
            M = _unpack(v, [m])[1]
            L = cholesky(Symmetric(M)).L
            append!(φ, [i == j ? log(L[i, i]) : L[i, j] for (i, j) in _vech(m)])
        end
        k += np
    end
    append!(φ, atanh.(θ[k+1:end]))          # correlations: ρ = tanh φ
end

function _from_phi(φ, dims, logv, fa = nothing)
    θ = Float64[]
    k = 0
    for (b, (m, lv)) in enumerate(zip(dims, logv))
        kf = _kfa(fa, b)
        np = _bnp(fa, b, m)
        if kf > 0
            nψ = _npsi(fa, b, m)
            v = φ[k+1:k+np]
            v[end-nψ+1:end] .= exp.(v[end-nψ+1:end])
            append!(θ, v)
        elseif lv
            push!(θ, exp(φ[k+1]))
        else
            L = zeros(m, m)
            for (c, (i, j)) in enumerate(_vech(m))
                L[i, j] = i == j ? exp(φ[k+c]) : φ[k+c]
            end
            G = L * L'
            append!(θ, [G[i, j] for (i, j) in _vech(m)])
        end
        k += np
    end
    append!(θ, tanh.(φ[k+1:end]))
end

# keep every Cholesky pivot at least `rel` times the largest one of its
# matrix (WOMBAT's limit for "small pivots"), and every specific variance
# of a factor-analytic matrix at least rel² times its largest variance,
# so that estimates on the boundary of the parameter space stay
# numerically positive definite
function _floor_phi!(φ, dims, logv, fa = nothing; rel = 1e-4)
    k = 0
    for (b, (m, lv)) in enumerate(zip(dims, logv))
        kf = _kfa(fa, b)
        np = _bnp(fa, b, m)
        if kf > 0
            nψ = _npsi(fa, b, m)
            if nψ > 0
                Λ, lψ = _fa_parts(view(φ, k+1:k+np), m, kf, nψ)
                lo = log(maximum(vec(sum(abs2, Λ; dims = 2)) .+ _psifull(exp.(lψ), _jfa(fa, b), m))) + 2log(rel)
                φ[k+np-nψ+1:k+np] .= max.(lψ, lo)
            end
        elseif !lv
            d = [k + c for (c, (i, j)) in enumerate(_vech(m)) if i == j]
            lo = maximum(φ[d]) + log(rel)
            φ[d] .= max.(φ[d], lo)
        end
        k += np
    end
    φ[k+1:end] .= clamp.(φ[k+1:end], -9.0, 9.0)       # |ρ| ≤ tanh 9 ≈ 1 - 3e-8
    φ
end

# ∂vech(G)/∂(loadings, ψ) of a factor-analytic block; with `logpsi`,
# with respect to log ψ
function _fa_jacobian(Λ, ψ, logpsi)
    m, k = size(Λ)
    pr = _vech(m)
    lp = _lpairs(m, k)
    J = zeros(length(pr), length(lp) + m)
    for (c, (i, j)) in enumerate(lp)
        for (r, (a, b)) in enumerate(pr)     # ∂G_ab/∂Λ_ij = δ_ai Λ_bj + Λ_aj δ_bi
            J[r, c] = (a == i ? Λ[b, j] : 0.0) + (b == i ? Λ[a, j] : 0.0)
        end
    end
    for (r, (a, b)) in enumerate(pr)
        a == b && (J[r, length(lp)+a] = logpsi ? ψ[a] : 1.0)
    end
    J
end

# Jacobian ∂θ_cov/∂φ (block diagonal; θ_cov the scale of the gradient and
# AI matrix of `_reml_eval`: the lower triangles of the covariance
# matrices, except the loadings and ψ of a block in the extended
# equations, then the correlations)
function _jacobian(θ, dims, logv, fa = nothing)
    blocks = Matrix{Float64}[]
    k = 0
    for (b, (m, lv)) in enumerate(zip(dims, logv))
        kf = _kfa(fa, b)
        np = _bnp(fa, b, m)
        if kf > 0
            v = view(θ, k+1:k+np)
            nψ = _npsi(fa, b, m)
            push!(blocks, _isext(fa, b) ? Matrix(Diagonal([ones(np - nψ); v[end-nψ+1:end]])) :
                                          _fa_jacobian(_fa_parts(v, m, kf)..., true))
            k += np
            continue
        end
        M = _unpack(θ[k+1:k+np], [m])[1]
        k += np
        if lv
            push!(blocks, fill(M[1, 1], 1, 1))
            continue
        end
        L = cholesky(Symmetric(M)).L
        pr = _vech(m)
        J = zeros(length(pr), length(pr))
        for (c, (i, j)) in enumerate(pr)
            for (r, (a, b)) in enumerate(pr)     # ∂G_ab/∂L_ij = δ_ai L_bj + L_aj δ_bi
                J[r, c] = (a == i ? L[b, j] : 0.0) + (b == i ? L[a, j] : 0.0)
            end
            i == j && (J[:, c] .*= L[i, i])      # log-transformed diagonal
        end
        push!(blocks, J)
    end
    ρ = θ[k+1:end]
    isempty(ρ) || push!(blocks, Matrix(Diagonal(1 .- ρ .^ 2)))
    cat(blocks...; dims = (1, 2))
end

# Jacobian ∂θ_cov/∂θ (identity except for a factor-analytic block through
# G₀⁻¹, ∂vech(G)/∂(loadings, ψ)); `nothing` if there is none
function _jacobian_nat(θ, dims, fa)
    (fa === nothing || all(x -> x.k == 0 || x.J !== nothing, fa)) && return nothing
    blocks = Matrix{Float64}[]
    k = 0
    for (b, m) in enumerate(dims)
        np = _bnp(fa, b, m)
        push!(blocks, fa[b].k > 0 && fa[b].J === nothing ?
                      _fa_jacobian(_fa_parts(view(θ, k+1:k+np), m, fa[b].k)..., false) : Matrix(1.0I, np, np))
        k += np
    end
    nρ = length(θ) - k
    nρ > 0 && push!(blocks, Matrix(1.0I, nρ, nρ))
    cat(blocks...; dims = (1, 2))
end

"""
    reml(y, X, effects; σ²e | residual, method = :ai, param = :natural,
         zero = Int[], fix = Int[], equal = Vector{Int}[], tol = 1e-8, ltol = nothing,
         ntol = nothing, maxiter = 200, maxhalve = 10, maxstep = 5.0,
         backend = :auto, structure = nothing) -> REMLResult

Restricted maximum likelihood (Patterson and Thompson, 1971) for the
mixed model

```math
y = Xb + \\sum_k Z_k u_k + e, \\quad \\operatorname{var}(u_k) = G_{0k} \\otimes K_k,
\\quad \\operatorname{var}(e) = R,
```

where each [`RandomEffect`](@ref) in `effects` supplies ``Z_k``,
``K_k^{-1}`` and the starting ``G_{0k}`` (so correlated direct–maternal
effects or random-regression covariance matrices are estimated too).
If ``K_k^{-1}`` is an [`AR1xAR1`](@ref), its row and column correlations
are estimated as well (spatial analyses of field trials), starting from
the values it holds.
The residual structure is given either as `σ²e` (starting value of a
homogeneous variance) or as `residual`, a [`Homogeneous`](@ref),
[`HetClasses`](@ref) or [`MultiTrait`](@ref) with starting values.
`zero` lists constrained fixed effects (as in [`solve_mme`](@ref)).

Multi-trait models use observations in long format (one element of `y`
per record of one trait): trait-specific fixed effects are columns of
`X`, and a random effect covering several traits has one component per
trait (and regression coefficient), its `Z` having nonzeros only for the
records of that trait; ``G_{0k}`` is then the covariance matrix among
all of them. The residual structure is a [`MultiTrait`](@ref).

`method`:
- `:ai` – average information (Gilmour et al., 1995): first derivatives
  from MME solutions and traces of ``C^{-1}``, and
  ``AI_{ij} = \\tfrac12 f_i'Pf_j`` from working variates
  ``f_i = (\\partial V/\\partial\\theta_i)Py`` (``(\\partial R/\\partial\\theta_i)
  R^{-1}\\hat e`` for residual parameters, ``Z_k(\\partial G_{0k}
  G_{0k}^{-1} \\otimes I)\\hat u_k`` for ``G_{0k}``). The AI matrix is
  made safely positive definite by adding ``\\tau I``, ``\\tau = \\max(0,
  \\delta - \\lambda_{min})``, ``\\delta = 3 \\times 10^{-6}\\lambda_{max}``
  (WOMBAT's default modification); with `param = :cholesky`, the rows of
  single variance components (log Cholesky pivots, whose AI elements
  vanish as the variance goes to 0) are scaled by ``\\sqrt{H_{ii}}`` first,
  so that ``\\tau`` does not swamp them. A step must not decrease the
  log-likelihood; otherwise half of it is tried, then up to `maxhalve`
  Marquardt-damped steps ``(H + \\mu\\operatorname{diag}H)^{-1}g``, ``\\mu =
  10^{-3}, 10^{-2}, \\ldots``, which turn towards scaled gradient ascent in
  the directions where ``H`` is nearly singular (near the boundary of the
  parameter space) instead of shortening the whole step, then an EM step,
  shortened towards the current point until it is in the parameter space
  and does not decrease the log-likelihood. If none does, the iteration
  stops (the maximum within rounding).
- `:em` – expectation maximization: for homogeneous residuals
  ``(n - p)\\sigma^2_e = e'y``; otherwise, for every residual class,
  ``R_0 = N^{-1}\\sum_g E(e_g e_g' \\mid y)`` over its ``N`` groups, with
  ``E(e_ge_g') = B_g(\\hat e_g\\hat e_g' + W_gC^{-1}W_g')B_g'`` plus the
  conditional covariance of the residuals of traits not recorded in the
  group (``B_g`` predicts them from those recorded; for single-trait
  classes ``n_c\\sigma^2_c = e_c'e_c + \\operatorname{tr}(C^{-1}W_c'W_c)``);
  and ``G_{0k} = (\\hat U_k'K_k^{-1}\\hat U_k + T_k)/q_k`` with ``T_k[i,j] =
  \\operatorname{tr}(C^{k_ik_j}K_k^{-1})``.

Constraints (with `param = :natural`): `fix` lists parameters (indices
into the parameter vector, ordered as `AIinv`) kept at their starting
values, e.g. zero covariances between blocks of a covariance matrix;
`equal` lists sets of parameters estimated as one value (started at
their mean), e.g. the same variance in several classes. Steps are taken
on the free parameters ``\beta`` with ``\theta = \theta_0 + K\beta``,
gradient ``K'g`` and average information ``K'AK``; `AIinv` is then
``K(K'AK)^{-1}K'``. A fall-back EM step is projected onto the
constraints and taken only if it does not decrease the log-likelihood.

`param` (AI only): `:natural` takes AI steps on the covariances
themselves (steps leaving the parameter space are damped);
`:cholesky` on log residual variances (single-trait structures), the
Cholesky factors of all other covariance matrices with log-transformed
diagonals, and ``\\operatorname{atanh}\\rho`` for AR1 correlations,
which keeps every iterate in the parameter space.
The average information is computed on the covariance scale and
transformed with the Jacobian (as in WOMBAT). With `:cholesky`, no
element of a step may exceed `maxstep` (the elements of single variance
components are clamped, then the whole step is scaled down), and
every Cholesky pivot is kept at least ``10^{-4}`` times the largest
pivot of its matrix, so that estimates on the boundary of the parameter
space remain numerically positive definite. With either `param`, every
covariance matrix of order > 1 is kept at a condition number of at most
``10^{10}`` (eigenvalues floored at ``10^{-10}`` times the largest):
otherwise, near a singular matrix, rounding in ``\\log|C|`` can make the
log-likelihood appear to increase without bound.

`structure`: a vector with one element per random effect, `nothing`
(unstructured ``G_{0k}``), a [`FactorAnalytic`](@ref) ``\\mathrm{FA}_k``
structure (``G_0 = \\Lambda\\Lambda' + \\operatorname{diag}(\\psi)``) or a
[`ReducedRank`](@ref) one (``G_0 = \\Lambda\\Lambda'`` of rank ``k``), e.g.
for genotype-by-environment covariance matrices of many environments,
where an unstructured matrix has too many parameters and is often
estimated on the boundary. They need `method = :ai` and `param =
:cholesky` (no `fix` or `equal`); the loadings and ``\\log\\psi`` are
stepped on, the ``\\log\\psi`` scaled and clamped as single variance
components (above), and there is no EM fall-back (if no AI step keeps
the log-likelihood, the iteration stops). A factor-analytic ``G_0`` with
every ``\\psi_j`` estimated is by default fitted through ``G_0^{-1}``,
with the gradient and AI matrix of ``G_0`` transformed by ``\\partial
G_0/\\partial(\\Lambda, \\log\\psi)``, every ``\\psi_j`` kept at least
``10^{-8}`` times the largest variance of its ``G_0``; with `autozero`
(default) a ``\\psi_j`` that stays there is then fixed at 0 and the fit
continues in the extended equations (see [`FactorAnalytic`](@ref)). Reduced-rank matrices, factor-analytic
ones with ``\\psi_j`` fixed at 0 (`zero`) and those with `extended = true`
are fitted through the extended mixed-model equations (Thompson et al.,
2003; Meyer, 2009): ``u = (\\Lambda \\otimes I)f + \\delta`` with common
factors ``f \\sim N(0, I_k \\otimes K)`` and specific effects ``\\delta_j
\\sim N(0, \\psi_j K)`` for the ``\\psi_j`` estimated, so ``G_0^{-1}`` is
never formed. The derivatives with respect to ``\\Lambda_{jc}`` are
``-\\operatorname{tr}(KZ_c^{*\\prime}PZ_j) + s_j'\\hat f_c`` (``Z^*_c =
\\sum_a \\Lambda_{ac}Z_a``, ``s_j = Z_j'Py``), the trace taken from
elements of ``C^{-1}`` on the pattern of ``C``, and the working variates
``Z_j\\hat f_c + Z^*_cKs_j`` (``K`` from a factorisation of ``K^{-1}``).
Their design depends on ``\\Lambda``, but not their pattern: their setup
is made once per structure, and an evaluation forms the products
``W_a'W_b`` of their design from those of the original equations
(``W_{ext} = W T(\\Lambda)``, every entry a fixed entry times ``1``,
``\\Lambda_{ac}`` or ``\\Lambda_{ac}\\Lambda_{bd}``), keeping the symbolic
factorisation and selected-inversion plan. They are not supported with an
[`AR1xAR1`](@ref) `Kinv` for the structured effect. Multi-trait models
([`MultiTrait`](@ref) residuals, one component per trait) are supported:
the elements of ``C^{-1}`` needed lie on the pattern of ``C`` for any
residual grouping.

Iteration stops when the largest change in a covariance parameter is
below `tol` times the largest parameter (at least 1); or, if `ltol` is
given, when an AI step increases the log-likelihood by less than `ltol`
(WOMBAT uses ``5 \\times 10^{-4}``) and, if `ntol` is given, the
increase expected from the next AI step, ``\\tfrac12 g'H^{-1}g`` (half the
Newton decrement, with ``g`` the gradient and ``H`` the modified AI
matrix on the scale of `param`), is below `ntol`; or after `maxiter`
iterates. On flat likelihood surfaces a single small increase does not
mean that the maximum is near; `ntol` guards against stopping early.
Near the boundary of the parameter space the likelihood can be very
flat in some directions, and the parameter criterion alone may need
many iterates.

The log-likelihood is ``-\\tfrac12[y'Py + \\log|V| + \\log|X'V^{-1}X|]``
computed through ``\\log|C| + \\log|R| + \\sum_k \\log|G_k|``.

`backend`: both back-ends assemble ``C`` on one sparsity pattern kept
over all iterates. `:dense` then inverts ``C`` densely (small models);
`:sparse` reuses the symbolic CHOLMOD factorisation, takes the traces
from the selected inverse of ``C`` on its own pattern (Takahashi
equations, via SelectedInversion.jl) and the AI matrix from solves with
the factor. Dense relationship matrices (e.g. ``G^{-1}``) make the
corresponding blocks of ``C`` and its factor dense. `:vspace` works with
``V = \\sum_c \\sigma^2_c D_c + \\sum_k \\sigma^2_k Z_kK_kZ_k'`` (``n \\times
n``) instead of ``C``, as GCTA, HIBLUP and LDAK do: ``K_k`` is computed
once from the given ``K_k^{-1}``, and each evaluation factors and
inverts ``V`` (about ``n^3`` flops and two ``n \\times n`` matrices plus
one per kernel, whatever the number of kernels). It needs
single-component random effects with dense `Kinv` and a `Homogeneous`
or `HetClasses` residual. `:auto` (default) uses `:vspace` for such
models when ``n`` is at most twice the number of random levels and the
matrices take less than half the free memory, otherwise `:sparse` above
2000 equations and `:dense` below.
"""
# Inverse of the AI matrix for the sampling covariance of the estimates. At a
# point on the boundary of the parameter space (a variance at zero, a
# covariance matrix of reduced rank) the AI matrix can be singular; the
# Moore–Penrose pseudo-inverse is returned then (zero variance along the
# null directions) instead of failing at the end of an otherwise usable fit.
function _aiinv(AI::AbstractMatrix)
    S = Symmetric(Matrix{Float64}(AI))
    try
        inv(S)
    catch e
        e isa Union{SingularException,LAPACKException} || rethrow()
        pinv(S)
    end
end

function reml(y::AbstractVector, X::AbstractMatrix, effects::AbstractVector{<:RandomEffect};
              σ²e = nothing, residual = nothing, method::Symbol = :ai, param::Symbol = :natural,
              zero = Int[], fix = Int[], equal = Vector{Int}[], tol = 1e-8, ltol = nothing,
              ntol = nothing, maxiter = 200, maxhalve = 10, maxstep = 5.0, backend::Symbol = :auto,
              structure = nothing)
    _check_matrix_kinv(effects, "reml")
    method in (:ai, :em) || throw(ArgumentError("method must be :ai or :em"))
    param in (:natural, :cholesky) || throw(ArgumentError("param must be :natural or :cholesky"))
    backend in (:auto, :dense, :sparse, :vspace) || throw(ArgumentError("backend must be :auto, :dense, :sparse or :vspace"))
    (σ²e === nothing) == (residual === nothing) &&
        throw(ArgumentError("give exactly one of σ²e or residual"))
    res = residual === nothing ? Homogeneous(σ²e) : residual
    hom = res isa Homogeneous
    n = length(y)
    yv = Vector{Float64}(y)
    blocks = _rblocks(res, n)
    Rm = _rmats(res)
    nR = length(Rm)
    G0 = [copy(r.G0) for r in effects]
    dims = [size.(Rm, 1); size.(G0, 1)]
    logv = [k ≤ nR && dims[k] == 1 for k in eachindex(dims)]
    fa = _fa_check(structure, effects, nR, method, param, fix, equal)
    W = SparseMatrixCSC{Float64,Int}(hcat(sparse(X), (r.Z for r in effects)...))
    sk = [k for (k, r) in enumerate(effects) if r.Kinv isa AR1xAR1]   # spatial effects
    vok = _vspace_ok(effects, res, n)
    backend == :vspace && !vok && throw(ArgumentError(
        "backend = :vspace needs single-component effects with dense K⁻¹, a Homogeneous or HetClasses residual, and memory for the n × n matrices"))
    neq = size(X, 2) - length(unique(zero)) + sum(size(r.Z, 2) for r in effects; init = 0)
    be = backend == :auto ? (vok ? :vspace : neq > 2000 ? :sparse : :dense) : backend
    if be == :vspace
        store = _vspace_setup(yv, X, effects, res, zero, n)
        logK = zeros(length(effects))                  # in log|V|
    else
        # log|K_k| from K_k⁻¹ (constant over iterations)
        logK = [-_logdet_spd(r.Kinv) for r in effects]
        store = _setup(yv, X, W, effects, blocks, zero)
    end
    p = neq - sum(size(r.Z, 2) for r in effects; init = 0)
    θ = [_pars(Rm); _gpars(G0, structure, fa, nR); reduce(vcat, [[r.Kinv.ρrow, r.Kinv.ρcol] for r in effects[sk]]; init = Float64[])]
    K = _constraints(length(θ), fix, equal)
    if K !== nothing
        param == :natural && method == :ai ||
            throw(ArgumentError("fix and equal need method = :ai and param = :natural"))
        for g in equal
            θ[g] .= sum(θ[g]) / length(g)
        end
    end
    cons = (; K, fix, equal)
    # extc: setups of the extended equations kept across evaluations
    ctx = (; yv, X, zero, W, effects, blocks, nR, dims, logv, logK, hom, p, be, store, cons, sk, fa,
           extc = Dict{Any,Any}())

    ev = _reml_eval(ctx, θ; full = true)
    # automatic ψ_j = 0 (FactorAnalytic autozero): the layout of AIinv and
    # history (`fac`: every ψ of a factor-analytic matrix), and per matrix
    # the ψ fixed by the user and by autozero
    fac = _fa_layout(structure, fa, nR)
    az = _az_setup(structure, effects, fa, nR)
    hist = [_reparam(θ, dims, fa, fac)]
    logLs = [ev.logL]
    steps = Float64[]
    it = 0
    while true
        while it < maxiter
            θn, λ = method == :em ? (_em_pars(ev, θ, dims), 0.0) :
                    _ai_step(ctx, θ, ev, param, maxhalve, maxstep)
            λ < 0 && break                      # no step keeps the log-likelihood: stop at θ
            evn = _reml_eval(ctx, θn; full = true)
            conv = maximum(abs, θn - θ) < tol * max(1, maximum(abs, θ)) ||
                   (ltol !== nothing && λ > 0 && evn.logL - ev.logL < ltol &&
                    (ntol === nothing || _gain(evn, θn, ctx, param) < ntol))
            θ, ev = θn, evn
            it += 1
            if az !== nothing && _az_count!(az, θ, ev, dims, fa)
                # ψ_j at the floor: fix them at 0 and go on in the extended
                # equations (this iterate is recorded after the switch)
                fan = _az_fa(az, dims)
                θ = _reparam(θ, dims, fa, fan)
                fa = fan
                ctx = merge(ctx, (; fa))
                ev = _reml_eval(ctx, θ; full = true)
                conv = false
            end
            push!(hist, _reparam(θ, dims, fa, fac))
            push!(logLs, ev.logL)
            push!(steps, λ)
            conv && break
        end
        (az === nothing || it ≥ maxiter) && break
        # release a ψ_j fixed by autozero if the likelihood increases from 0
        r = _az_release!(az, ctx, θ, dims, fa)
        r === nothing && break
        θ, fa = r
        ctx = merge(ctx, (; fa))
        ev = _reml_eval(ctx, θ; full = true)
    end
    mats = _unpack(θ, dims, fa)
    R = mats[1:nR]
    nθR = sum(d * (d + 1) ÷ 2 for d in dims[1:nR])
    Jn = _jacobian_nat(θ, dims, fa)
    AIinv = K !== nothing ? K * _aiinv(K' * ev.AI * K) * K' :
            Jn !== nothing ? _aiinv(Jn' * ev.AI * Jn) : _aiinv(ev.AI)
    if fa !== fac                            # every ψ (0 rows where fixed at 0)
        M = _reparam_matrix(length(θ), dims, fa, fac)
        AIinv = M * AIinv * M'
    end
    Λs, ψs = _fa_result(θ, dims, fa, nR)
    REMLResult(hom ? R[1][1, 1] : NaN, mats[nR+1:end], ev.logL, AIinv, reduce(hcat, hist), logLs, it,
               ev.x, θ[1:nθR], steps, R, θ[_ncov(dims, fa)+1:end], Λs, ψs)
end

# EM update of the covariances; correlations are kept (an ECM step)
_em_pars(ev, θ, dims) = [_pars([ev.em_R; ev.em_G]); θ[_ncov(dims)+1:end]]

# the structure of every covariance matrix (residuals first), or nothing
# if no random effect has one
function _fa_check(structure, effects, nR, method, param, fix, equal)
    structure === nothing && return nothing
    length(structure) == length(effects) ||
        throw(ArgumentError("structure needs one element per random effect"))
    fa = [_Blk(0, nothing) for _ in 1:nR+length(effects)]
    for (k, (s, r)) in enumerate(zip(structure, effects))
        s === nothing && continue
        m = ncomponents(r)
        if s isa ReducedRank
            s.k ≤ m || throw(ArgumentError("effect $k: ReducedRank($(s.k)) of a matrix of order $m"))
            s.Λ === nothing || size(s.Λ, 1) == m ||
                throw(ArgumentError("effect $k: Λ has $(size(s.Λ, 1)) rows, the effect $m components"))
            fa[nR+k] = _Blk(s.k, Int[])
        elseif s isa FactorAnalytic
            s.k < m || throw(ArgumentError("effect $k: FactorAnalytic($(s.k)) needs more than $(s.k) components, it has $m"))
            s.Λ === nothing || size(s.Λ, 1) == m ||
                throw(ArgumentError("effect $k: Λ has $(size(s.Λ, 1)) rows, the effect $m components"))
            all(j -> 1 ≤ j ≤ m, s.zero) || throw(ArgumentError("effect $k: zero must be in 1:$m"))
            ext = s.extended || !isempty(s.zero)
            b = _Blk(s.k, ext ? setdiff(1:m, s.zero) : nothing)
            np = _bnp([b], 1, m)
            np ≤ m * (m + 1) ÷ 2 ||
                throw(ArgumentError("effect $k: FA$(s.k) of order $m has more parameters ($np) than an unstructured matrix ($(m * (m + 1) ÷ 2))"))
            fa[nR+k] = b
        else
            throw(ArgumentError("structure elements must be nothing, FactorAnalytic or ReducedRank"))
        end
        fa[nR+k].J !== nothing && r.Kinv isa AR1xAR1 &&
            throw(ArgumentError("effect $k: the extended equations need a Kinv that is not AR1xAR1"))
    end
    any(x -> x.k > 0, fa) || return nothing
    method == :ai && param == :cholesky && isempty(fix) && isempty(equal) ||
        throw(ArgumentError("FactorAnalytic and ReducedRank structures need method = :ai and param = :cholesky, without fix or equal"))
    fa
end

# starting parameters of the random-effect covariance matrices
function _gpars(G0, structure, fa, nR)
    structure === nothing && return _pars(G0)
    out = Float64[]
    for (k, (G, s)) in enumerate(zip(G0, structure))
        J = _jfa(fa, nR + k)
        if s === nothing
            append!(out, _pars([G]))
        elseif s isa ReducedRank
            v = s.Λ === nothing ? _fa_start(G, s.k, Int[]) : _fa_pars(s.Λ, Float64[])
            append!(out, v)
        else
            append!(out, s.Λ === nothing ? _fa_start(G, s.k, J) : _fa_pars(s.Λ, J === nothing ? s.ψ : s.ψ[J]))
        end
    end
    out
end

# loadings and specific variances (of all components, 0 where fixed) per
# random effect (empty if unstructured)
function _fa_result(θ, dims, fa, nR)
    Λs, ψs = Matrix{Float64}[], Vector{Float64}[]
    k = 0
    for (b, m) in enumerate(dims)
        kf = _kfa(fa, b)
        np = _bnp(fa, b, m)
        if b > nR
            if kf > 0
                Λ, ψ = _fa_parts(θ[k+1:k+np], m, kf, _npsi(fa, b, m))
                push!(Λs, Λ); push!(ψs, _psifull(ψ, _jfa(fa, b), m))
            else
                push!(Λs, zeros(0, 0)); push!(ψs, Float64[])
            end
        end
        k += np
    end
    Λs, ψs
end

# θ of structures `from` in the layout of `to` (same matrices and
# factors; ψ_j absent in one of them are 0 or dropped)
function _reparam(θ, dims, from, to)
    from === to && return copy(θ)
    out = Float64[]
    k = 0
    for (b, m) in enumerate(dims)
        np = _bnp(from, b, m)
        v = θ[k+1:k+np]
        kf = _kfa(from, b)
        if kf > 0 && _jfa(from, b) != _jfa(to, b)
            Λ, ψ = _fa_parts(v, m, kf, _npsi(from, b, m))
            ψf = _psifull(ψ, _jfa(from, b), m)
            J = _jfa(to, b)
            v = _fa_pars(Λ, J === nothing ? ψf : ψf[J])
        end
        append!(out, v)
        k += np
    end
    append!(out, θ[k+1:end])
end

# the (linear) map of _reparam as a matrix
_reparam_matrix(n, dims, from, to) =
    reduce(hcat, [_reparam((e = zeros(n); e[i] = 1.0; e), dims, from, to) for i in 1:n])

# layout of AIinv and history: every ψ of a factor-analytic matrix
function _fa_layout(structure, fa, nR)
    fa === nothing && return nothing
    out = [b > nR && x.k > 0 && x.J !== nothing && structure[b-nR] isa FactorAnalytic ? _Blk(x.k, nothing) : x
           for (b, x) in enumerate(fa)]
    out == fa ? fa : out
end

# autozero bookkeeping: for every matrix, whether autozero applies, the ψ
# fixed by the user (`zero`) and by autozero, those released (never fixed
# again), the extended option, the count of successive iterates at the
# floor per ψ_j, and the structures at the start (`fa0`)
function _az_setup(structure, effects, fa, nR)
    fa === nothing && return nothing
    nb = length(fa)
    on = falses(nb)
    for (e, s) in enumerate(structure)
        on[nR+e] = s isa FactorAnalytic && s.autozero && !(effects[e].Kinv isa AR1xAR1)
    end
    any(on) || return nothing
    m(e) = ncomponents(effects[e])
    user = [b > nR && structure[b-nR] isa FactorAnalytic ? copy(structure[b-nR].zero) : Int[] for b in 1:nb]
    ext = [b > nR && structure[b-nR] isa FactorAnalytic && structure[b-nR].extended for b in 1:nb]
    cnt = [b > nR ? zeros(Int, m(b - nR)) : Int[] for b in 1:nb]
    (; on, user, auto = [Int[] for _ in 1:nb], released = [Int[] for _ in 1:nb], ext, cnt, fa0 = fa)
end

# the structure of matrix b of order m with ψ_j = 0 for j in `z`
_az_blk(k, m, z, ext) = _Blk(k, ext || !isempty(z) ? setdiff(1:m, z) : nothing)
_az_fa(az, dims) = [az.on[b] ? _az_blk(x.k, dims[b], sort!(union(az.user[b], az.auto[b])), az.ext[b]) : x
                    for (b, x) in enumerate(az.fa0)]

# floor of ψ (as in _floor_phi!, rel = 1e-4) and position of ∂logL/∂ψ_j in
# the gradient of _reml_eval (covariance scale: vech of G₀ through G₀⁻¹,
# loadings and ψ_J in the extended equations)
function _psi_floor(θ, dims, fa, b)
    k = sum(_bnp(fa, a, dims[a]) for a in 1:b-1; init = 0)
    m = dims[b]
    Λ, ψ = _fa_parts(θ[k+1:k+_bnp(fa, b, m)], m, fa[b].k, _npsi(fa, b, m))
    ψf = _psifull(ψ, fa[b].J, m)
    ψf, 1e-8 * maximum(vec(sum(abs2, Λ; dims = 2)) .+ ψf)
end
function _psi_gpos(dims, fa, b, j)
    o = sum(_isext(fa, a) ? _bnp(fa, a, dims[a]) : dims[a] * (dims[a] + 1) ÷ 2 for a in 1:b-1; init = 0)
    m = dims[b]
    _isext(fa, b) ? o + length(_lpairs(m, fa[b].k)) + findfirst(==(j), fa[b].J) :
                    o + findfirst(==((j, j)), _vech(m))
end

# count iterates with ψ_j at its floor and ∂logL/∂ψ_j ≤ 0; true if some
# ψ_j has been there for two (they are added to az.auto)
function _az_count!(az, θ, ev, dims, fa)
    sw = false
    for b in eachindex(dims)
        az.on[b] || continue
        ψf, lo = _psi_floor(θ, dims, fa, b)
        for j in 1:dims[b]
            (j in az.user[b] || j in az.auto[b]) && continue
            if ψf[j] ≤ 1.001 * lo && ev.grad[_psi_gpos(dims, fa, b, j)] ≤ 0
                az.cnt[b][j] += 1
                if az.cnt[b][j] ≥ 2 && !(j in az.released[b])
                    push!(az.auto[b], j)
                    sw = true
                end
            else
                az.cnt[b][j] = 0
            end
        end
    end
    sw
end

# at convergence: evaluate with every ψ_j fixed by autozero at its floor;
# release those whose score promises an increase of more than 1e-6 in log
# L (½g²/H). Returns the new θ and structures, or nothing.
function _az_release!(az, ctx, θ, dims, fa)
    any(!isempty, az.auto) || return nothing
    cand = [copy(a) for a in az.auto]
    for b in eachindex(dims)
        az.on[b] && filter!(j -> !(j in az.released[b]), cand[b])
    end
    any(!isempty, cand) || return nothing
    trial = [az.on[b] ? _az_blk(x.k, dims[b], sort!(union(az.user[b], setdiff(az.auto[b], cand[b]))), az.ext[b]) : x
             for (b, x) in enumerate(fa)]
    θt = _reparam(θ, dims, fa, trial)
    for b in eachindex(dims)
        isempty(cand[b]) && continue
        _, lo = _psi_floor(θt, dims, trial, b)
        k = sum(_bnp(trial, a, dims[a]) for a in 1:b-1; init = 0)
        np = _bnp(trial, b, dims[b])
        J = trial[b].J === nothing ? collect(1:dims[b]) : trial[b].J
        for j in cand[b]
            θt[k+np-length(J)+findfirst(==(j), J)] = lo
        end
    end
    ev = _reml_eval(merge(ctx, (; fa = trial)), θt; full = true)
    haskey(ev, :grad) || return nothing
    rel = false
    for b in eachindex(dims), j in cand[b]
        i = _psi_gpos(dims, trial, b, j)
        g, h = ev.grad[i], ev.AI[i, i]
        if g > 0 && g^2 / (2 * max(h, floatmin())) > 1e-6
            push!(az.released[b], j)
            filter!(!=(j), az.auto[b])
            az.cnt[b][j] = 0
            rel = true
        end
    end
    rel || return nothing
    fan = _az_fa(az, dims)
    θn = _reparam(θt, dims, trial, fan)          # released ψ_j start at their floor
    θn, fan
end

# θ = θ₀ + Kβ: one column of K per free parameter and per set in `equal`
function _constraints(np, fix, equal)
    isempty(fix) && isempty(equal) && return nothing
    inset = reduce(vcat, [collect(Int, fix); [collect(Int, g) for g in equal]])
    all(i -> 1 ≤ i ≤ np, inset) || throw(ArgumentError("constraint index outside 1:$np"))
    allunique(inset) || throw(ArgumentError("a parameter is in more than one constraint"))
    cols = Vector{Float64}[]
    for i in 1:np
        i in inset && continue
        v = zeros(np); v[i] = 1
        push!(cols, v)
    end
    for g in equal
        v = zeros(np); v[g] .= 1
        push!(cols, v)
    end
    reduce(hcat, cols)
end

# project parameters onto the constraints (fixed at θ₀, equal sets averaged)
function _project(θ, θ0, cons)
    c = copy(θ)
    c[cons.fix] = θ0[cons.fix]
    for g in cons.equal
        c[g] .= sum(c[g]) / length(g)
    end
    c
end

# WOMBAT's default modification of the AI matrix: add τI so that the
# smallest eigenvalue is at least 3e-6 times the largest. With `scaled`
# (a mask of parameters), those rows and columns are first divided by
# √A_ii and τ is added on that scale, i.e. A + τD with D = diag(A_ii) on
# them (1 elsewhere): a parameter whose AI element is tiny only because
# of its scale (the log Cholesky pivot of a variance near 0, element
# 4σ⁴AI_σσ) is then not swamped by τ, which would shrink its step in
# proportion to σ² and make the iterate creep towards the boundary.
function _modify_ai(A, scaled = nothing)
    M = Matrix(A)
    if scaled === nothing || !any(scaled)
        λ = eigvals(Symmetric(M))
        τ = max(0.0, 3e-6 * λ[end] - λ[1])
        return Symmetric(M + τ * I)
    end
    d = diag(M)
    lo = 1e-300 * max(maximum(d), floatmin())
    s = [m ? sqrt(max(d[i], lo)) : 1.0 for (i, m) in enumerate(scaled)]
    λ = eigvals(Symmetric(M ./ (s * s')))
    τ = max(0.0, 3e-6 * λ[end] - λ[1])
    Symmetric(M + τ * Diagonal(s .^ 2))
end

# parameters of the Cholesky-scale step that are the log pivot of a 1 × 1
# random-effect covariance (a single variance component; residual
# log-variances excluded) or the log specific variance of a factor-analytic
# matrix
function _scalar_pivots(np, dims, logv, fa = nothing)
    mask = falses(np)
    k = 0
    for (b, (m, lv)) in enumerate(zip(dims, logv))
        kf = _kfa(fa, b)
        m == 1 && !lv && (mask[k+1] = true)
        k += _bnp(fa, b, m)
        if kf > 0                                # log ψ of a factor-analytic matrix
            nψ = _npsi(fa, b, m)
            mask[k-nψ+1:k] .= true
        end
    end
    mask
end

# increase in log L expected from a (modified) AI step: ½ g′H⁻¹g
function _gain(ev, θ, ctx, param)
    g, H = ev.grad, ev.AI
    if ctx.cons.K !== nothing
        K = ctx.cons.K
        g, H = K' * g, K' * H * K
    elseif param == :cholesky
        J = _jacobian(θ, ctx.dims, ctx.logv, ctx.fa)
        g, H = J' * g, J' * H * J
    end
    dot(g, _modify_ai(H) \ g) / 2
end

# AI step from θ: the full step, or half of it, if the log-likelihood does
# not decrease; otherwise a Marquardt-damped step (H + μ diag H)⁻¹g with μ
# = 10⁻³, 10⁻², … (`maxhalve` tries), which turns towards scaled gradient
# ascent in the directions where the AI matrix is nearly singular (on the
# boundary of the parameter space), instead of shortening the whole
# step; then an EM step. Returns the new parameters and the step factor
# (1 or ½ for the undamped step, 1/(1 + μ) for a damped one, 0 for the EM
# step, -1 if no step keeps the log-likelihood: θ is returned and the
# iteration stops, at the maximum within rounding).
function _ai_step(ctx, θ, ev, param, maxhalve, maxstep)
    (; dims, logv, fa) = ctx
    K = ctx.cons.K
    if K !== nothing
        g, H = K' * ev.grad, K' * ev.AI * K
        cand = s -> θ + K * s
    elseif param == :natural
        g, H = ev.grad, ev.AI
        cand = s -> θ + s
    else
        J = _jacobian(θ, dims, logv, fa)
        φ = _to_phi(θ, dims, logv, fa)
        g, H = J' * ev.grad, J' * ev.AI * J
        cand = s -> _from_phi(_floor_phi!(φ + s, dims, logv, fa), dims, logv, fa)
    end
    cap = param == :cholesky && K === nothing
    sp = cap ? _scalar_pivots(length(g), dims, logv, fa) : nothing
    Hm = Matrix(_modify_ai(H, sp))
    function attempt(s)
        # no element of a step beyond maxstep: the log pivots of single
        # variances are clamped one by one (a variance heading for 0 takes
        # a large step there, which would otherwise scale down, and so
        # freeze, all the others); then the whole step is scaled down
        if cap
            any(sp) && (s = copy(s); s[sp] .= clamp.(s[sp], -maxstep, maxstep))
            b = maximum(abs, s; init = 0.0)
            b > maxstep && (s = s .* (maxstep / b))
        end
        c = cand(s)
        _valid(c, dims, fa) || return nothing
        K === nothing && (c = _condfloor(c, dims, fa))
        _reml_eval(ctx, c; full = false).logL ≥ ev.logL ? c : nothing
    end
    s0 = Symmetric(Hm) \ g
    for λ in (1.0, 0.5)
        c = attempt(λ .* s0)
        c === nothing || return c, λ
    end
    dH = diag(Hm)
    D = Diagonal(max.(dH, 1e-12 * maximum(dH)))
    μ = 1e-3
    for _ in 1:maxhalve
        c = attempt(Symmetric(Hm + μ * D) \ g)
        c === nothing || return c, 1 / (1 + μ)
        μ *= 10
    end
    # EM step (projected onto the constraints), shortened towards θ until
    # it is in the parameter space and does not decrease the log-likelihood:
    # in exact arithmetic an EM step never does either, but on the boundary
    # rounding can leave it outside (an indefinite matrix). Not with
    # factor-analytic matrices (an EM step is unstructured): stop.
    fa === nothing || return θ, -1.0
    em = _em_pars(ev, θ, dims)
    K === nothing || (em = _project(em, θ, ctx.cons))
    α = 1.0
    for _ in 0:maxhalve
        c = θ + α * (em - θ)
        # on the Cholesky scale, EM steps keep the pivot floor of AI steps:
        # otherwise a covariance matrix can become numerically singular,
        # where log|G| swamps the log-likelihood
        _valid(c, dims) && cap && (c = _from_phi(_floor_phi!(_to_phi(c, dims, logv), dims, logv), dims, logv))
        _valid(c, dims) && K === nothing && (c = _condfloor(c, dims))
        _valid(c, dims) && _reml_eval(ctx, c; full = false).logL ≥ ev.logL && return c, 0.0
        α /= 2
    end
    θ, -1.0
end

# keep every covariance matrix of order > 1 at a condition number of at
# most 1/rel (eigenvalues floored at rel times the largest): a pivot floor
# alone does not bound it, and with G₀⁻¹ of order 10¹⁴ in C the
# log-likelihood is lost to rounding (it can even appear to increase
# without bound towards a singular G₀)
function _condfloor(θ, dims, fa = nothing; rel = 1e-10)
    fa === nothing || return _condfloor_fa(θ, dims, fa; rel)
    mats = _unpack(θ, dims)
    changed = false
    for (k, M) in enumerate(mats)
        size(M, 1) > 1 || continue
        E = eigen(Symmetric(M))
        lo = rel * maximum(E.values)
        minimum(E.values) ≥ lo && continue
        mats[k] = Matrix(Symmetric(E.vectors * Diagonal(max.(E.values, lo)) * E.vectors'))
        changed = true
    end
    changed || return θ
    [_pars(mats); θ[_ncov(dims)+1:end]]
end

# the same, block by block, leaving factor-analytic matrices (kept
# positive definite by their ψ floor) as they are
function _condfloor_fa(θ, dims, fa; rel)
    out = Float64[]
    k = 0
    for (b, m) in enumerate(dims)
        np = _bnp(fa, b, m)
        v = θ[k+1:k+np]
        append!(out, fa[b].k > 0 ? v : _condfloor(v, [m]; rel))
        k += np
    end
    append!(out, θ[k+1:end])
end

# ---- extended equations (factor-analytic and reduced-rank G₀) ---------
# A random effect with G₀ = ΛΛ′ + Σ_{j∈J} ψ_j e_j e_j′ is written as
# u = (Λ ⊗ I)f + δ: common factors f with design Z*_c = Σ_a Λ_ac Z_a and
# variance I_k ⊗ K, and specific effects δ_j (j ∈ J) with design Z_j and
# variance ψ_j K (Thompson et al., 2003; Meyer, 2009). The model is the
# same (V is), G₀⁻¹ is never formed, and G₀ may be singular. Each
# evaluation builds these effects and calls `_reml_eval` on them; the
# derivatives with respect to the loadings come from a hook:
#   ∂logL/∂Λ_jc = −tr(K Z*_c′ P Z_j) + s_j′f̂_c,  s_j = Z_j′Py,
# with tr(K Z*_c′ P Z_j) = Σ_g [C⁻¹ W′R⁻¹Z_j]_{(f_c,g), g} (as (I ⊗ K)Z*′P
# = C⁻¹W′R⁻¹ on the rows of f), whose elements of C⁻¹ are on the pattern
# of C; and working variates ∂V/∂Λ_jc Py = Z_j f̂_c + Z*_c K s_j. The
# derivatives for ψ_j are those of the variance of δ_j.

# Σ_a λ_a Z_a, every stored entry of every Z_a kept (zero loadings too, so
# that the pattern of C does not depend on the values of Λ)
function _zstar(Zs, λ)
    I_, J_, V_ = Int[], Int[], Float64[]
    for (a, Z) in enumerate(Zs)
        i, j, v = findnz(Z)
        append!(I_, i); append!(J_, j); append!(V_, λ[a] .* v)
    end
    sparse(I_, J_, V_, size(Zs[1])...)
end

# horizontal concatenation that keeps stored zeros (`hcat` of sparse
# matrices drops them)
function _hcat_keep(mats)
    I_, J_, V_ = Int[], Int[], Float64[]
    o = 0
    for M in mats
        i, j, v = findnz(sparse(M))
        append!(I_, i); append!(J_, j .+ o); append!(V_, v)
        o += size(M, 2)
    end
    sparse(I_, J_, V_, size(mats[1], 1), o)
end

# index into S.nzval of entry (r, c), 0 if not stored
function _spos(S::SparseMatrixCSC, r::Integer, c::Integer)
    rows = rowvals(S)
    lo, hi = S.colptr[c], S.colptr[c+1] - 1
    k = searchsortedfirst(rows, r, lo, hi, Base.Order.Forward)
    k ≤ hi && rows[k] == r ? k : 0
end

function _ext_eval(ctx, θ; full::Bool)
    (; yv, X, zero, effects, blocks, nR, dims, logv, logK, fa) = ctx
    _valid(θ, dims, fa) || return (logL = -Inf,)
    nθR = sum(d * (d + 1) ÷ 2 for d in dims[1:nR])      # residual matrices are unstructured
    θt = θ[1:nθR]
    efft = RandomEffect[]
    logKt, dimst = Float64[], collect(dims[1:nR])
    idx = collect(1:nθR)        # position in the gradient of the extended model of every parameter
    ext = NamedTuple[]
    k0, pos = nθR, nθR
    for (e, r) in enumerate(effects)
        b = nR + e
        m = dims[b]
        np = _bnp(fa, b, m)
        v = θ[k0+1:k0+np]
        k0 += np
        if !_isext(fa, b)
            G = _unpack(v, [m], [fa[b]])[1]
            push!(efft, RandomEffect(r.Z, r.Kinv, G, r.name)); push!(logKt, logK[e]); push!(dimst, m)
            nv = m * (m + 1) ÷ 2
            append!(θt, _pars([G])); append!(idx, pos+1:pos+nv)
            pos += nv
            continue
        end
        kf, J, q = fa[b].k, fa[b].J, nlevels(r)
        Λ, ψ = _fa_parts(v, m, kf, length(J))
        Zs = [r.Z[:, (a-1)*q+1:a*q] for a in 1:m]
        Zst = [_zstar(Zs, Λ[:, c]) for c in 1:kf]
        push!(efft, RandomEffect(_hcat_keep(Zst), r.Kinv, Matrix(1.0I, kf, kf), r.name))
        push!(logKt, logK[e]); push!(dimst, kf)
        append!(θt, _pars([Matrix(1.0I, kf, kf)]))     # fixed: these derivatives are not used
        pos += kf * (kf + 1) ÷ 2
        itf = length(efft)
        nλ = length(_lpairs(m, kf))
        ipos = length(idx)
        append!(idx, zeros(Int, nλ))                    # filled below (the hook's derivatives)
        for (t, j) in enumerate(J)
            push!(efft, RandomEffect(Zs[j], r.Kinv, fill(ψ[t], 1, 1), r.name)); push!(logKt, logK[e]); push!(dimst, 1)
            push!(θt, ψ[t])
            push!(idx, pos += 1)
        end
        push!(ext, (; m, kf, q, Zs, Zst, Λ, J, itf, nλ, ipos))
    end
    nρ = length(θ) - k0
    append!(θt, θ[k0+1:end])
    append!(idx, pos+1:pos+nρ)
    h = pos + nρ
    for E in ext
        idx[E.ipos+1:E.ipos+E.nλ] = h+1:h+E.nλ
        h += E.nλ
    end
    Wt = _hcat_keep(Any[sparse(X), (r.Z for r in efft)...])
    wv = [1.0; reduce(vcat, [vec(E.Λ) for E in ext]; init = Float64[])]   # coefficients of the products
    st, hc = _ext_store!(ctx, Wt, efft, wv)
    skt = [k for (k, r) in enumerate(efft) if r.Kinv isa AR1xAR1]
    ctxt = merge(ctx, (; W = Wt, effects = efft, dims = dimst, logv = [logv[1:nR]; falses(length(efft))],
                       logK = logKt, store = st, sk = skt, fa = nothing))
    ev = _reml_eval(ctxt, θt; full, hook = full ? (hk -> _ext_hook(hk, ext, hc)) : nothing)
    (full && haskey(ev, :grad)) || return ev
    # solutions in the layout of the original model: û = (Λ ⊗ I)f̂ + δ̂
    xt = ev.x
    x = zeros(size(ctx.W, 2))
    p0 = size(X, 2)
    x[1:p0] = xt[1:p0]
    ot, oo, ie = p0, p0, 0
    for (e, r) in enumerate(effects)
        nq = size(r.Z, 2)
        if !_isext(fa, nR + e)
            x[oo+1:oo+nq] = xt[ot+1:ot+nq]
            ot += nq
        else
            E = ext[ie+=1]
            U = reshape(xt[ot+1:ot+E.kf*E.q], E.q, E.kf) * E.Λ'
            ot += E.kf * E.q
            for j in E.J
                U[:, j] .+= xt[ot+1:ot+E.q]
                ot += E.q
            end
            x[oo+1:oo+nq] = vec(U)
        end
        oo += nq
    end
    (logL = ev.logL, grad = ev.grad[idx], AI = Symmetric(Matrix(ev.AI)[idx, idx]), em_R = ev.em_R, em_G = ev.em_G, x = x)
end

# Σ_t C⁻¹[pos[t, c]] B[t] (function barrier: the positions are cached untyped)
function _ext_trace(Ev::Vector{Float64}, pos::Matrix{Int}, vals::Vector{Float64}, c::Int)
    acc = 0.0
    @inbounds for t in eachindex(vals)
        acc += Ev[pos[t, c]] * vals[t]
    end
    acc
end

# The setup of the extended equations (`_setup`) for one structure (the
# sets J of every extended effect), kept across evaluations in ctx.extc.
# The patterns of W, C and R⁻¹ do not depend on Λ (structural zero
# loadings stay stored), and W_ext = W T(Λ), with T mapping the columns of
# u_a to those of f_c (coefficient Λ_ac) and of δ_a (1), so every stored
# product M_i = W_a′W_b of the extended equations is a sum of fixed
# entries of the same product of the original equations (ctx.store) times
# 1, Λ_ac or Λ_ac Λ_bd. These terms are listed once; an evaluation then
# copies the values of W through a fixed index map and accumulates the
# terms, and the CHOLMOD symbolic factorisation and selected-inversion
# plan are kept. A changed pattern of W, or a nonzero term outside the
# stored pattern, falls back to a new setup. Returns the setup and the
# hook's cache. `wv`: [1; vec(Λ) of every extended effect].
function _ext_store!(ctx, Wt, efft, wv)
    (; yv, X, blocks, zero, fa, extc) = ctx
    key = [(b, x.k, x.J) for (b, x) in enumerate(fa) if x.J !== nothing]
    c = get(extc, key, nothing)
    if c !== nothing && Wt.colptr == c.colptr && Wt.rowval == c.rowval && _ext_refresh!(c, Wt, wv)
        return c.st, c.hook
    end
    st = _setup(yv, X, Wt, efft, blocks, zero)
    c = ctx.be == :vspace ? nothing : _ext_cache(ctx, st, Wt)
    c === nothing ? delete!(extc, key) : (extc[key] = c)
    st, c === nothing ? Dict{Any,Any}() : c.hook
end

# columns of the extended equations (after `keepcol`) and coefficient
# codes (index into wv) of every column of the original ones
function _ext_colmap(ctx, st)
    (; X, effects, fa, nR, zero, store) = ctx
    p0 = size(X, 2)
    ow = Vector{Vector{Tuple{Int,Int}}}()          # per original W column
    for j in 1:p0
        push!(ow, [(j, 1)])
    end
    o, lo = p0, 1                                  # next extended column; offset of Λ in wv (minus one)
    for (e, r) in enumerate(effects)
        b = nR + e
        m, q = ncomponents(r), nlevels(r)
        if !_isext(fa, b)
            for t in 1:m*q
                push!(ow, [(o + t, 1)])
            end
            o += m * q
            continue
        end
        kf, J = fa[b].k, fa[b].J
        for a in 1:m, g in 1:q
            v = [(o + (c - 1) * q + g, lo + a + (c - 1) * m) for c in 1:kf]
            ja = findfirst(==(a), J)
            ja === nothing || push!(v, (o + kf * q + (ja - 1) * q + g, 1))
            push!(ow, v)
        end
        o += (kf + length(J)) * q
        lo += m * kf
    end
    # to kept columns: original (store.keepcol) and extended (st.keepcol)
    ke = zeros(Int, o)
    ke[st.keepcol] = 1:length(st.keepcol)
    [[(ke[c], w) for (c, w) in ow[k] if ke[c] > 0] for k in store.keepcol]
end

function _ext_cache(ctx, st, Wt)
    store = ctx.store
    length(store.Mkey) == length(st.Mkey) && store.Mkey == st.Mkey || return nothing
    # tags: entry t of Wt carries the value t
    tag = SparseMatrixCSC(Wt.m, Wt.n, Wt.colptr, Wt.rowval, collect(1.0:nnz(Wt)))[:, st.keepcol]
    nnz(tag) == nnz(st.Wk) || return nothing
    cm = _ext_colmap(ctx, st)
    terms = Any[]
    for (i, Mo) in enumerate(store.M)
        Me = st.M[i]
        rows = rowvals(Mo)
        pe, po, ca, cb = Int[], Int[], Int[], Int[]          # in the stored pattern
        qo, qa, qb = Int[], Int[], Int[]                     # outside it (must stay 0)
        for s_ in axes(Mo, 2), t in nzrange(Mo, s_)
            for (p_, a_) in cm[rows[t]], (q_, b_) in cm[s_]
                k = _spos(Me, p_, q_)
                if k == 0
                    push!(qo, t); push!(qa, a_); push!(qb, b_)
                else
                    push!(pe, k); push!(po, t); push!(ca, a_); push!(cb, b_)
                end
            end
        end
        push!(terms, (; pe, po, ca, cb, qo, qa, qb))
    end
    (; st, store_M = store.M, colptr = copy(Wt.colptr), rowval = copy(Wt.rowval), wkmap = Int.(nonzeros(tag)), terms,
     hook = Dict{Any,Any}())
end

# new values of W and of the products M_i in a kept setup; false if a
# nonzero term falls outside the stored pattern
function _ext_refresh!(c, Wt, wv)
    st = c.st
    nonzeros(st.Wk) .= view(nonzeros(Wt), c.wkmap)
    Mo = c.store_M
    for (i, tm) in enumerate(c.terms)
        vo = nonzeros(Mo[i])
        _ext_outside_zero(tm.qo, tm.qa, tm.qb, wv, vo) || return false
        _ext_accum!(nonzeros(st.M[i]), tm.pe, tm.po, tm.ca, tm.cb, wv, vo)
    end
    true
end

# function barriers (the cache is held untyped)
function _ext_outside_zero(qo::Vector{Int}, qa::Vector{Int}, qb::Vector{Int}, wv::Vector{Float64}, vo::Vector{Float64})
    @inbounds for u in eachindex(qo)
        iszero(wv[qa[u]] * wv[qb[u]] * vo[qo[u]]) || return false
    end
    true
end

function _ext_accum!(nz::Vector{Float64}, pe::Vector{Int}, po::Vector{Int}, ca::Vector{Int}, cb::Vector{Int},
                     wv::Vector{Float64}, vo::Vector{Float64})
    fill!(nz, 0.0)
    @inbounds for u in eachindex(pe)
        nz[pe[u]] += wv[ca[u]] * wv[cb[u]] * vo[po[u]]
    end
    nz
end

# derivatives with respect to the loadings of every extended effect (in
# the order of `_lpairs`), and their working variates
function _ext_hook(hk, ext, hc = Dict{Any,Any}())
    (; Ev, store, Rinv, re, x, Km, blocksU) = hk
    S, Wk = store.S, store.Wk
    grads, fs = Float64[], Vector{Vector{Float64}}()
    for (ie, E) in enumerate(ext)
        (; m, kf, q, Zs, Zst, itf) = E
        F̂ = reshape(x[blocksU[itf]], q, kf)
        # factor of K⁻¹ (constant: no AR1xAR1 in the extended equations)
        Kf = get!(() -> cholesky(Symmetric(Km[itf] isa SparseMatrixCSC ? Km[itf] : Matrix(Km[itf]))), hc, (:Kf, ie))
        off = store.off[itf]
        s = [Zs[j]' * re for j in 1:m]
        TL = zeros(m, kf)
        for j in 1:m
            B = Wk' * (Rinv * Zs[j])                    # W′R⁻¹Z_j
            rows, vals = rowvals(B), nonzeros(B)
            # positions in C (and C⁻¹) of the entries (f_c level g, row of B),
            # kept while the pattern of B is unchanged
            P = get(hc, (:pos, ie, j), nothing)
            if P === nothing || P.colptr != B.colptr || P.rowval != rows
                pos = Matrix{Int}(undef, length(vals), kf)
                for g in 1:q, t in nzrange(B, g), c in 1:kf
                    pp = _spos(S, off + (c - 1) * q + g, rows[t])
                    pp == 0 && error("extended equations: element ($(off + (c - 1) * q + g), $(rows[t])) of C⁻¹ outside the pattern of C (factor $c, level $g, component $j; offsets $(store.off), $(size(S, 1)) equations)")
                    pos[t, c] = pp
                end
                P = (; colptr = copy(B.colptr), rowval = copy(rows), pos)
                hc[(:pos, ie, j)] = P
            end
            for c in 1:kf
                TL[j, c] += _ext_trace(Ev, P.pos, vals, c)
            end
        end
        for (j, c) in _lpairs(m, kf)
            push!(grads, -TL[j, c] + dot(s[j], F̂[:, c]))
            push!(fs, Zs[j] * F̂[:, c] + Zst[c] * (Kf \ s[j]))
        end
    end
    grads, fs
end

# ---- assembly --------------------------------------------------------
# The coefficient matrix C keeps one sparsity pattern over all iterates:
# the union of the patterns of W_a′W_b for every residual block and pair
# of its traits, and of every block (a, b) of G₀ₖ⁻¹ ⊗ Kₖ⁻¹. Positions of
# every contribution in that pattern are computed once, so that each
# evaluation only refills values. R⁻¹ (block diagonal by residual group)
# likewise keeps one pattern. The sparse back-end reuses the symbolic
# Cholesky factorisation (CHOLMOD) and extracts C⁻¹ on the pattern of C
# from the selected inverse (SelectedInversion.jl) with a plan made once.

# index into `S.nzval` of every stored entry of `M`, shifted by (ro, co)
function _positions(S::SparseMatrixCSC, M::SparseMatrixCSC, ro::Integer, co::Integer)
    out = Vector{Int}(undef, nnz(M))
    rows = rowvals(S)
    rm = rowvals(M)
    t = 0
    for j in axes(M, 2)
        lo, hi = S.colptr[j+co], S.colptr[j+co+1] - 1
        for p in nzrange(M, j)
            k = searchsortedfirst(rows, rm[p] + ro, lo, hi, Base.Order.Forward)
            (k ≤ hi && rows[k] == rm[p] + ro) || error("entry outside the pattern of C")
            out[t+=1] = k
        end
    end
    out
end

# Σ_t E[pos[t]] v[t]: the trace tr(E M) over the stored entries of M
function _dotpos(E::Vector{Float64}, pos::Vector{Int}, v::Vector{Float64})
    acc = 0.0
    @inbounds @simd for t in eachindex(pos, v)
        acc += E[pos[t]] * v[t]
    end
    acc
end

mutable struct _SparseState
    F::Any          # CHOLMOD factor, reused across evaluations
    plan::Any       # SelectedInversion extraction plan on C[p, p] (supernodal)
    Cp::Any         # pattern of C[p, p], p the factor's permutation
    back::Vector{Int}  # entry t of C[p, p] is entry back[t] of C
end

function _setup(yv, X, W, effects, blocks, zero)
    n = length(yv)
    keepcol = [setdiff(1:size(X, 2), zero); size(X, 2)+1:size(W, 2)]
    Wk = W[:, keepcol]
    neq = size(Wk, 2)
    # M[i] = W_a′W_b + W_b′W_a (W_a′W_a for a = b) of block `ib`, traits
    # a ≥ b (local indices in P), with Mkey[i] = (ib, a, b)
    M = SparseMatrixCSC{Float64,Int}[]
    Mkey = Tuple{Int,Int,Int}[]
    for (ib, b) in enumerate(blocks)
        Ws = [Wk[b.rows[a, :], :] for a in eachindex(b.P)]
        for bb in eachindex(b.P), a in bb:length(b.P)
            Mab = sparse(Ws[a]' * Ws[bb])
            push!(M, a == bb ? Mab : Mab + sparse(Mab'))
            push!(Mkey, (ib, a, bb))
        end
    end
    off = Int[]                                   # first equation of each effect, minus one
    o = neq - sum(size(r.Z, 2) for r in effects; init = 0)
    K = SparseMatrixCSC{Float64,Int}[]
    for r in effects
        push!(off, o)
        push!(K, r.Kinv isa SparseMatrixCSC ? r.Kinv : r.Kinv isa AR1xAR1 ? r.Kinv.M : sparse(Matrix(r.Kinv)))
        o += size(r.Z, 2)
    end
    # pattern of C
    I_, J_ = Int[], Int[]
    for Mi in M
        i, j, _ = findnz(Mi)
        append!(I_, i); append!(J_, j)
    end
    for (k, r) in enumerate(effects)
        q, mk = nlevels(r), ncomponents(r)
        i, j, _ = findnz(K[k])
        for a in 1:mk, b in 1:mk
            append!(I_, i .+ (off[k] + (a - 1) * q)); append!(J_, j .+ (off[k] + (b - 1) * q))
        end
    end
    S = sparse(I_, J_, 1.0, neq, neq)
    posM = [_positions(S, Mi, 0, 0) for Mi in M]
    posK = [[_positions(S, K[k], off[k] + (a - 1) * nlevels(r), off[k] + (b - 1) * nlevels(r))
             for a in 1:ncomponents(r), b in 1:ncomponents(r)] for (k, r) in enumerate(effects)]
    # pattern of R⁻¹; Rslot[t]: index of stored entry t in the
    # concatenation of vec(Q_b), Q_b = R₀[P, P]⁻¹ of block b
    I_, J_, sl = Int[], Int[], Int[]
    qo = 0
    for b in blocks
        np = length(b.P)
        for g in axes(b.rows, 2), bb in 1:np, a in 1:np
            push!(I_, b.rows[a, g]); push!(J_, b.rows[bb, g]); push!(sl, qo + (bb - 1) * np + a)
        end
        qo += np^2
    end
    Rp = sparse(I_, J_, collect(1:length(I_)), n, n)
    Rslot = sl[nonzeros(Rp)]
    (; keepcol, Wk, M, Mkey, off, K, S, posM, posK, Rp, Rslot,
     state = _SparseState(nothing, nothing, nothing, Int[]))
end

# C at the residual inverses Q (per block), G0 and the values Kv[k] of
# every K_k⁻¹ on its pattern
function _fill_C(st, Q, G0, Kv)
    S = st.S
    nz = zeros(nnz(S))
    for (i, (ib, a, b)) in enumerate(st.Mkey)
        w = Q[ib][a, b]
        v = nonzeros(st.M[i])
        pos = st.posM[i]
        @inbounds for t in eachindex(pos)
            nz[pos[t]] += w * v[t]
        end
    end
    for k in eachindex(st.K)
        Gi = inv(Symmetric(G0[k]))
        v = Kv[k]
        for a in axes(Gi, 1), b in axes(Gi, 2)
            g = Gi[a, b]
            pos = st.posK[k][a, b]
            @inbounds for t in eachindex(pos)
                nz[pos[t]] += g * v[t]
            end
        end
    end
    SparseMatrixCSC(S.m, S.n, S.colptr, S.rowval, nz)
end

function _sparse_factor!(st, C)
    if st.state.F === nothing
        st.state.F = cholesky(Symmetric(C); check = false)
    else
        cholesky!(st.state.F, Symmetric(C); check = false)
    end
    st.state.F
end

# C⁻¹ on the pattern of C (values aligned with S.nzval). The selected
# inverse is taken in the factor's ordering p and mapped back through a
# permutation of entry indices made once; building the extraction plan on
# C[p, p] is much cheaper than SelectedInversion's own depermutation.
function _sparse_cinv(st, F, C)
    Z, p = selinv(F; depermute = false)
    stt = st.state
    if stt.Cp === nothing
        tag = SparseMatrixCSC(C.m, C.n, C.colptr, C.rowval, collect(1:nnz(C)))[p, p]
        stt.back = nonzeros(tag)
        stt.Cp = SparseMatrixCSC(C.m, C.n, tag.colptr, tag.rowval, zeros(nnz(C)))
        Z isa SupernodalMatrix && (stt.plan = selinv_extract_setup(Z, stt.Cp))
    end
    Ep = stt.Cp
    if Z isa SupernodalMatrix
        selinv_extract!(Ep, Z, stt.plan)
    else
        selinv_extract!(Ep, Z, stt.Cp)
    end
    Ev = Vector{Float64}(undef, nnz(C))
    Ev[stt.back] = nonzeros(Ep)
    Ev
end

# dense C⁻¹ gathered on the pattern of C
function _gather(Ci, S)
    rows = rowvals(S)
    Ev = Vector{Float64}(undef, nnz(S))
    for j in axes(S, 2), p in nzrange(S, j)
        Ev[p] = Ci[rows[p], j]
    end
    Ev
end

# ---- evaluation ------------------------------------------------------
# log-likelihood at θ; with `full`, also gradient, AI matrix (covariance
# scale), EM updates and solutions
function _reml_eval(ctx, θ; full::Bool, hook = nothing)
    _anyext(ctx.fa) && return _ext_eval(ctx, θ; full)
    ctx.be == :vspace && return _vspace_eval(ctx, θ; full)
    (; yv, W, effects, blocks, nR, dims, hom, p, be, store, sk, fa) = ctx
    _valid(θ, dims, fa) || return (logL = -Inf,)
    mats = _unpack(θ, dims, fa)
    R, G0 = mats[1:nR], mats[nR+1:end]
    # K_k⁻¹ (values on its pattern), K_k⁻¹ as a matrix, and log|K_k|;
    # AR1xAR1 effects at the current correlations
    ρ = θ[_ncov(dims, fa)+1:end]
    Kv = [nonzeros(Kk) for Kk in store.K]
    Km = Any[r.Kinv for r in effects]
    logK = copy(ctx.logK)
    sp = Dict{Int,Any}()
    for (j, k) in enumerate(sk)
        r = effects[k].Kinv
        ρr, ρc = ρ[2j-1], ρ[2j]
        pa = _ar1xar1_parts(r.nrow, r.ncol, ρr, ρc)
        Kv[k] = nonzeros(pa.M)
        Km[k] = pa.M
        logK[k] = _ar1xar1_logdet(r.nrow, r.ncol, ρr, ρc)
        sp[k] = (; pa..., ρr, ρc, nr = r.nrow, nc = r.ncol)
    end
    n = length(yv)
    Q = [Matrix(inv(Symmetric(R[b.c][b.P, b.P]))) for b in blocks]
    ldR = sum(size(b.rows, 2) * logdet(Symmetric(R[b.c][b.P, b.P])) for b in blocks)
    Rp = store.Rp
    Rinv = SparseMatrixCSC(n, n, Rp.colptr, Rp.rowval, reduce(vcat, vec.(Q))[store.Rslot])
    ry = Rinv * yv
    rhs = store.Wk' * ry
    C = _fill_C(store, Q, G0, Kv)
    if be == :sparse
        F = _sparse_factor!(store, C)
        issuccess(F) || return (logL = -Inf,)
    else
        F = cholesky(Symmetric(Matrix(C)); check = false)
        issuccess(F) || return (logL = -Inf,)
    end
    xk = F \ rhs
    x = zeros(size(W, 2))
    x[store.keepcol] = xk
    e = yv - store.Wk * xk
    ldG = sum(size(r.Kinv, 1) * logdet(G0[k]) + size(G0[k], 1) * logK[k]
              for (k, r) in enumerate(effects); init = 0.0)
    logL = -0.5 * (dot(ry, e) + logdet(F) + ldR + ldG)
    full || return (logL = logL,)
    # C⁻¹ on the pattern of C; solves with C
    if be == :sparse
        Ev = _sparse_cinv(store, F, C)
        quadW = RF -> (WRF = store.Wk' * RF; WRF' * (F \ WRF))
    else
        Ci = inv(F)
        Ev = _gather(Ci, store.S)
        quadW = RF -> (WRF = store.Wk' * RF; WRF' * (Ci * WRF))
    end
    # traces: T[ib][a,b] = tr(C⁻¹W_a′W_b) per residual block,
    # Ts[k][a,b] = tr(C^{ab}K_k⁻¹) per random effect
    T = [zeros(length(b.P), length(b.P)) for b in blocks]
    for (i, (ib, a, b)) in enumerate(store.Mkey)
        v = _dotpos(Ev, store.posM[i], nonzeros(store.M[i]))
        T[ib][a, b] = T[ib][b, a] = a == b ? v : v / 2
    end
    Ts = [[_dotpos(Ev, store.posK[k][a, b], Kv[k])
           for a in 1:ncomponents(r), b in 1:ncomponents(r)] for (k, r) in enumerate(effects)]
    # residual parameters: per block, Σ_g r_g r_g′ (r = R⁻¹ê) and Σ_g ê_g ê_g′
    re = Rinv * e
    Rr = [(v = re[b.rows]; v * v') for b in blocks]
    Ee = [(v = e[b.rows]; v * v') for b in blocks]
    grad = Float64[]
    fs = Vector{Vector{Float64}}()
    em_R = Matrix{Float64}[]
    for c in 1:nR
        t = dims[c]
        for (i, j) in _vech(t)
            D = zeros(t, t)
            D[i, j] = D[j, i] = 1
            val = 0.0
            f = zeros(n)
            for (ib, b) in enumerate(blocks)
                b.c == c || continue
                DP = D[b.P, b.P]
                iszero(DP) && continue
                Qb = Q[ib]
                val += size(b.rows, 2) * tr(Qb * DP) - sum((Qb * DP * Qb) .* T[ib]) - sum(DP .* Rr[ib])
                f[b.rows] = DP * re[b.rows]
            end
            push!(grad, -0.5 * val)
            push!(fs, f)
        end
        if hom
            push!(em_R, fill(dot(e, yv) / (n - p), 1, 1))
        else
            Rc = R[c]
            acc = zeros(t, t)
            N = 0
            for (ib, b) in enumerate(blocks)
                b.c == c || continue
                P = b.P
                ng = size(b.rows, 2)
                B = zeros(t, length(P))
                B[P, :] = I(length(P))
                Mi = setdiff(1:t, P)
                if !isempty(Mi)
                    B[Mi, :] = Rc[Mi, P] / Symmetric(Rc[P, P])
                    acc[Mi, Mi] .+= ng .* (Rc[Mi, Mi] - Rc[Mi, P] * (Symmetric(Rc[P, P]) \ Rc[P, Mi]))
                end
                acc .+= B * (Ee[ib] + T[ib]) * B'
                N += ng
            end
            push!(em_R, (acc + acc') ./ 2N)
        end
    end
    # random effects
    em_G = Matrix{Float64}[]
    blocksU = [store.keepcol[store.off[k]+1:store.off[k]+size(r.Z, 2)] for (k, r) in enumerate(effects)]
    for (k, r) in enumerate(effects)
        q, mk = nlevels(r), ncomponents(r)
        U = reshape(x[blocksU[k]], q, mk)
        Gi = inv(Symmetric(G0[k]))
        Tk = Ts[k]
        S = U' * (Km[k] * U)                      # Û'K⁻¹Û
        push!(em_G, (S + Tk) ./ q)
        for (i, j) in _vech(mk)
            D = zeros(mk, mk)
            D[i, j] = D[j, i] = 1
            trP = q * tr(Gi * D) - tr(Tk * Gi * D * Gi)
            quad = tr(Gi * D * Gi * S)
            push!(grad, -0.5 * (trP - quad))
            push!(fs, r.Z * vec(U * (D * Gi)'))
        end
    end
    # correlations of AR1xAR1 effects: with ∂G⁻¹ = G₀⁻¹ ⊗ ∂K⁻¹,
    # ∂logL = -½[tr(C^{uu}∂G⁻¹) - m tr(K∂K⁻¹) + û'∂G⁻¹û], and the working
    # variate Z(∂G)G⁻¹û = -Z vec((K∂K⁻¹)U)
    for k in sk
        r = effects[k]
        q, mk = nlevels(r), ncomponents(r)
        U = reshape(x[blocksU[k]], q, mk)
        Gi = inv(Symmetric(G0[k]))
        s = sp[k]
        for (dK, ρk, nn, no, byrow) in ((s.dr, s.ρr, s.nr, s.nc, true), (s.dc, s.ρc, s.nc, s.nr, false))
            dv = nonzeros(dK)
            trC = sum(Gi[a, b] * _dotpos(Ev, store.posK[k][a, b], dv) for a in 1:mk, b in 1:mk)
            trK = no * (nn - 1) * 2ρk / (1 - ρk^2)          # tr(K ∂K⁻¹)
            quad = tr(Gi * (U' * (dK * U)))
            push!(grad, -0.5 * (trC - mk * trK + quad))
            A = _ar1_sdsi(nn, ρk)
            KU = similar(U)
            for a in 1:mk
                V = reshape(view(U, :, a), s.nr, s.nc)
                KU[:, a] = vec(byrow ? A * V : V * A')
            end
            push!(fs, -(r.Z * vec(KU)))
        end
    end
    if hook !== nothing                      # derivatives of extended equations
        g2, f2 = hook((; Ev, store, Rinv, re, x, Km, blocksU))
        append!(grad, g2); append!(fs, f2)
    end
    # average information: AI_ij = ½ f_i' P f_j, P f = R⁻¹f − R⁻¹W C⁻¹ W'R⁻¹ f
    Fm = reduce(hcat, fs)
    RF = Rinv * Fm
    AI = 0.5 .* (Fm' * RF .- quadW(RF))
    (logL = logL, grad = grad, AI = Symmetric(AI), em_R = em_R, em_G = em_G, x = x)
end

# log-determinant of a symmetric positive definite matrix; a sparse matrix
# is factored sparsely, so K⁻¹ of a large pedigree is never made dense
_logdet_spd(K::SparseMatrixCSC) = logdet(cholesky(Symmetric(K)))
_logdet_spd(K::AbstractMatrix) = logdet(cholesky(Symmetric(Matrix(K))))

# ---- V-space back-end --------------------------------------------------
# Models whose random effects all have one component and a dense K⁻¹
# (genomic relationship matrices), with a diagonal residual: the REML
# quantities are computed from V = Σ_c σ²_c D_c + Σ_k σ²_k Z_k K_k Z_k′
# (n × n, D_c the indicator of residual class c), as in GCTA, HIBLUP and
# LDAK, instead of the mixed-model equations, whose coefficient matrix
# would be dense of order p + Σ q_k: ½(n³ + …) flops per evaluation
# whatever the number of kernels, and memory for 1 + (number of kernels)
# n × n matrices.

# eligible: single-component effects with dense K⁻¹ (no AR1xAR1), a
# Homogeneous or HetClasses residual, n no larger than twice the levels
# (otherwise the MME are smaller), and the matrices within half the free
# memory
function _vspace_ok(effects, res, n)
    isempty(effects) && return false
    res isa Union{Homogeneous,HetClasses} || return false
    all(r -> ncomponents(r) == 1 && r.Kinv isa Matrix && !(r.Kinv isa AR1xAR1), effects) || return false
    q = sum(nlevels, effects)
    n ≤ 2q || return false
    8.0 * (length(effects) + 2) * n^2 + 8.0 * maximum(nlevels, effects)^2 < 0.5 * Sys.free_memory()
end

# row → column of Z if every row has one entry equal to 1 (else nothing)
function _single_ones(Z::SparseMatrixCSC)
    col = zeros(Int, size(Z, 1))
    rows, vals = rowvals(Z), nonzeros(Z)
    for j in axes(Z, 2), t in nzrange(Z, j)
        (vals[t] == 1 && col[rows[t]] == 0) || return nothing
        col[rows[t]] = j
    end
    all(>(0), col) ? col : nothing
end

function _vspace_setup(yv, X, effects, res, zero, n)
    keepcol = setdiff(1:size(X, 2), zero)
    Xd = Matrix{Float64}(X[:, keepcol])
    Vk, Kk, cols = Matrix{Float64}[], Any[], Any[]
    for r in effects
        F = cholesky(Symmetric(Matrix{Float64}(r.Kinv)))
        K = inv(F)                                     # K from K⁻¹, once
        F = nothing
        c = _single_ones(r.Z)
        push!(Vk, c === nothing ? Matrix(r.Z * K * r.Z') : c == 1:size(K, 1) ? K : K[c, c])
        # û = σ² K Z′Py: with every level recorded exactly once, Z′(V_k Py)
        bij = c !== nothing && length(c) == size(r.Z, 2) && allunique(c)
        push!(Kk, bij ? nothing : K)
        push!(cols, c)
    end
    cls = res isa Homogeneous ? ones(Int, n) : copy(res.class)
    (; keepcol, Xd, Vk, Kk, cols, cls, ncls = maximum(cls),
     buf = Matrix{Float64}(undef, n, n), last = Ref(Float64[]))
end

function _vspace_eval(ctx, θ; full::Bool)
    (; yv, W, effects, nR, dims, store) = ctx
    _valid(θ, dims) || return (logL = -Inf,)
    (; Xd, Vk, Kk, cols, cls, buf) = store
    n = length(yv)
    σc, σk = θ[1:nR], θ[nR+1:end]
    V = buf
    if store.last[] == θ                               # factor of this θ still in buf
        F = Cholesky(V, 'U', 0)
    else
        store.last[] = Float64[]
        copyto!(V, Vk[1])
        lmul!(σk[1], V)
        for k in 2:length(Vk)
            axpy!(σk[k], Vk[k], V)
        end
        @inbounds for i in 1:n
            V[i, i] += σc[cls[i]]
        end
        F = cholesky!(Symmetric(V, :U); check = false)
        issuccess(F) || return (logL = -Inf,)
        store.last[] = copy(θ)
    end
    ViX = F \ Xd
    Viy = F \ yv
    Fx = cholesky(Symmetric(Xd' * ViX); check = false)
    issuccess(Fx) || return (logL = -Inf,)
    b = Fx \ (Xd' * Viy)
    Py = Viy - ViX * b
    logL = -0.5 * (dot(yv, Py) + logdet(F) + logdet(Fx))
    full || return (logL = logL,)
    # V⁻¹ in place of the factor; P = V⁻¹ − B (V⁻¹X)′ with B = V⁻¹X(X′V⁻¹X)⁻¹
    # is applied, never formed
    LinearAlgebra.inv!(F)
    store.last[] = Float64[]
    Vi = buf
    B = ViX / Fx
    Pmul(Fm) = Vi * Fm - B * (ViX' * Fm)
    grad, fs = Float64[], Vector{Float64}[]
    em_R, em_G = Matrix{Float64}[], Matrix{Float64}[]
    for c in 1:nR
        idx = findall(==(c), cls)
        trP = sum(Vi[i, i] - dot(view(B, i, :), view(ViX, i, :)) for i in idx)
        quad = sum(abs2, view(Py, idx))
        push!(grad, -0.5 * (trP - quad))
        f = zeros(n)
        f[idx] = Py[idx]
        push!(fs, f)
        push!(em_R, fill(σc[c] + σc[c]^2 * (quad - trP) / length(idx), 1, 1))
    end
    for k in eachindex(Vk)
        VPy = Vk[k] * Py
        trP = dot(Vi, Vk[k]) - dot(B, Vk[k] * ViX)     # tr(P V_k)
        quad = dot(Py, VPy)
        push!(grad, -0.5 * (trP - quad))
        push!(fs, VPy)
        push!(em_G, fill(σk[k] + σk[k]^2 * (quad - trP) / nlevels(effects[k]), 1, 1))
    end
    Fm = reduce(hcat, fs)
    AI = 0.5 .* (Fm' * Pmul(Fm))
    x = _vspace_solutions(W, effects, store, b, σk, Kk, cols, Py, fs[nR+1:end])
    (logL = logL, grad = grad, AI = Symmetric((AI + AI') ./ 2), em_R = em_R, em_G = em_G, x = x)
end

# b̂ and û_k = σ²_k K_k Z_k′Py in the order of the columns of W
function _vspace_solutions(W, effects, store, b, σk, Kk, cols, Py, VPy)
    x = zeros(size(W, 2))
    x[store.keepcol] = b
    o = size(W, 2) - sum(size(r.Z, 2) for r in effects)
    for (k, r) in enumerate(effects)
        q = size(r.Z, 2)
        if Kk[k] === nothing                           # Z a bijection of records and levels
            u = zeros(q)
            u[cols[k]] = σk[k] .* VPy[k]
        else
            u = σk[k] .* (Kk[k] * (r.Z' * Py))
        end
        x[o+1:o+q] = u
        o += q
    end
    x
end
