"""
    OCSContributions <: AbstractVector{Float64}

The contributions returned by [`TM1997`](@ref) and [`OC_fixsex2`](@ref): a
read-only vector (index it, broadcast over it, compare it with `≈` as a
`Vector{Float64}`) that also records whether the constraint was met.

# Fields
- `c::Vector{Float64}`: the contributions (the values of the vector).
- `feasible::Bool`: `true` if the contributions satisfy ``\\mathbf{c}'\\mathbf{A}\\mathbf{c}
  \\le K`` (to a relative tolerance of ``10^{-8}``); `false` if ``K`` could not be met, in
  which case `c` are the minimum-coancestry contributions that were found.
- `cAc::Float64`: ``\\mathbf{c}'\\mathbf{A}\\mathbf{c}`` of the contributions on the scale
  that `K` constrains (each sex contributing ½), with the fixed females included for
  `OC_fixsex2`.

Read the flag with [`feasible`](@ref). No warning is issued when ``K`` is not met; a caller
that iterates (e.g. one OCS step per generation) decides what to do.
"""
struct OCSContributions <: AbstractVector{Float64}
    c::Vector{Float64}
    feasible::Bool
    cAc::Float64
end

Base.size(r::OCSContributions) = size(r.c)
Base.getindex(r::OCSContributions, i::Int) = r.c[i]
Base.IndexStyle(::Type{OCSContributions}) = IndexLinear()

"""
    feasible(r::OCSContributions) -> Bool

Whether the contributions `r` satisfy the coancestry constraint ``\\mathbf{c}'\\mathbf{A}\\mathbf{c} \\le K``
they were computed for. See [`OCSContributions`](@ref).
"""
feasible(r::OCSContributions) = r.feasible

_meets(cAc, K) = cAc <= K + 1e-8 * max(abs(K), 1.0)

"""
    TM1997(ped::DataFrame, A::AbstractMatrix{<:Real}, K::Real) -> OCSContributions
    TM1997(u::AbstractVector{<:Real}, sex::AbstractVector, A::AbstractMatrix{<:Real}, K::Real) -> OCSContributions

Optimum genetic contribution selection with a predefined constraint on average
relationship `K` (Meuwissen, 1997, *J. Anim. Sci.* 75:934–940).

Maximizes expected genetic gain ``\\mathbf{c}'\\mathbf{u}`` subject to:
- ``\\mathbf{c}'\\mathbf{A}\\mathbf{c} \\le K``, where ``K = 2k_t`` is the maximum
  allowed average relationship among selected parents;
- ``\\mathbf{Q}'\\mathbf{c} = [\\tfrac{1}{2}, \\tfrac{1}{2}]'`` (equal total contribution
  from males and females);
- ``\\mathbf{c} \\ge \\mathbf{0}``.

The problem is solved by an active-set method on the closed-form Lagrangian
solution. For a set of free candidates (initially all), the solution with
``\\mathbf{c}'\\mathbf{A}\\mathbf{c} = K`` is computed in closed form and the
candidates with non-positive contributions are dropped, until all are positive.
The Karush–Kuhn–Tucker (KKT) conditions of the dropped candidates are then
checked: a dropped candidate ``j`` is re-admitted if
``u_j - \\lambda_{s(j)} - 2\\lambda_0 (\\mathbf{A}\\mathbf{c})_j > 0``, that is, if
a small contribution from it would raise the gain at the same coancestry, and
the iteration is repeated. If the free set becomes too small to reach ``K``,
or a free set recurs, the exact quadratic programme is solved instead (by
[`rocs`](@ref) with ``\\kappa = 0``, the coancestry penalty bisected to meet
``K``), and its support is polished with the closed form. The result
satisfies the KKT conditions, so it is the optimum. Before 0.6.0, dropped
candidates were never re-admitted and the result could fall short of the
optimum.

# Arguments
- `ped::DataFrame`: Candidate table with columns `tmi` (EBV or total merit index) and `sex` (`1`/`true` for males, `0`/`false` for females).
- `u::AbstractVector{<:Real}`: Vector of candidate EBVs or index values.
- `sex::AbstractVector`: Candidate sexes (`1`/`true` for males, `0`/`false` for females).
- `A::AbstractMatrix{<:Real}`: Symmetric positive definite relationship matrix of the candidates (`n × n`).
- `K::Real`: Upper constraint on ``\\mathbf{c}'\\mathbf{A}\\mathbf{c}``.

# Returns
An [`OCSContributions`](@ref): the contributions `c` (length `n`, summing to
`0.5` in each sex, all non-negative) as a vector, with `feasible(c)` and
`c.cAc`. If ``K`` is below the minimum coancestry attainable with
``\\mathbf{c} \\ge \\mathbf{0}``, the minimum-coancestry contributions are
returned instead (the same active-set method applied to
``\\mathbf{c} = \\tfrac12 \\mathbf{A}^{-1}\\mathbf{Q}(\\mathbf{Q}'\\mathbf{A}^{-1}\\mathbf{Q})^{-1}\\mathbf{1}``),
with `feasible(c) == false`. No warning is issued.
"""
function TM1997(ped::DataFrame, A::AbstractMatrix{<:Real}, K::Real)
    ["tmi", "sex"] ⊆ names(ped) || error("Not a proper pedigree")
    return TM1997(ped.tmi, ped.sex, A, K)
end

function TM1997(
    u_in::AbstractVector{<:Real},
    sex::AbstractVector,
    A::AbstractMatrix{<:Real},
    K::Real,
)
    issymmetric(A) || error("A is not symmetric")
    nid = length(u_in)
    length(sex) == nid || error("u and sex do not match")
    all(s -> s == 0 || s == 1, sex) ||
        throw(ArgumentError("sex must be coded 1/true (male) or 0/false (female)"))
    size(A, 1) == nid || error("A and ped do not match")
    u = Float64.(u_in)
    Af = Matrix{Float64}(A)
    male = sex .== 1
    tol = 1e-12 * max(1.0, maximum(abs, u; init = 0.0))
    id = collect(1:nid)
    seen = Set{Vector{Int}}()
    for _ = 1:max(50, nid)
        s = nothing
        while true                              # drop non-positive contributions
            s = _tm_onset(u, male, Af, K, id)
            s === nothing && return _tm_exact(u, male, Af, K, length(id) == nid)
            ix = findall(>(0), s.c)
            length(ix) == length(id) && break
            id = id[ix]
        end
        out = setdiff(1:nid, id)
        g = u[out] .- ifelse.(male[out], s.λ[1], s.λ[2]) .- 2s.λ₀ .* (Af[out, id] * s.c)
        viol = out[g .> tol]
        if isempty(viol)                        # KKT holds for the dropped candidates
            rc = zeros(nid)
            rc[id] = s.c
            cAc = dot(rc, Af * rc)
            return OCSContributions(rc, _meets(cAc, K), cAc)
        end
        id in seen && break
        push!(seen, copy(id))
        id = sort!(vcat(id, viol))              # re-admit
    end
    return _tm_exact(u, male, Af, K, false)
end

# Closed-form solution of max c'u, c'Ac = K, Q'c = ½ on the free set `id`
# (Meuwissen 1997): c, λ₀ (multiplier of the coancestry constraint) and λ
# (of the two sex constraints); `nothing` if K is below the minimum
# coancestry on `id`, or if `id` lacks a sex.
function _tm_onset(u, male, A, K, id)
    m = male[id]
    (any(m) && !all(m)) || return nothing
    Q = [Float64.(m) Float64.(.!m)]
    F = cholesky(Symmetric(A[id, id]))
    AiQ = F \ Q
    Aiu = F \ u[id]
    QAQi = inv(Symmetric(Q' * AiQ))               # 2 × 2
    Qu = Q' * Aiu
    f2 = 4K - sum(QAQi)
    f2 ≤ 0 && return nothing
    f1 = max(dot(u[id], Aiu) - dot(Qu, QAQi * Qu), 1e-10)
    λ₀ = sqrt(f1 / f2)
    λ = QAQi * (Qu .- λ₀)
    return (c = (Aiu - AiQ * λ) / (2λ₀), λ₀ = λ₀, λ = λ)
end

# Fallback of TM1997. If K is below the minimum coancestry (`whole`: the
# closed form failed on all candidates), the minimum-coancestry
# contributions; otherwise the exact QP, rocs(κ = 0) with the penalty λ
# bisected until c'Ac ≤ K is active, then the closed form on its support if
# that satisfies the KKT conditions.
function _tm_exact(u, male, A, K, whole::Bool)
    nid = length(u)
    cmin = _min_coancestry(male, A)
    kmin = dot(cmin, A * cmin)
    if whole || !_meets(kmin, K)
        return OCSContributions(cmin, _meets(kmin, K), kmin)
    end
    Ω0 = zeros(nid)
    solve(λ) = rocs(u, A; Ω = Ω0, sex = male, λ = λ, κ = 0.0, tol = 1e-12, maxiter = 1000)
    r = solve(0.0)
    if r.coancestry > K
        lo, hi = 0.0, 1.0
        r = solve(hi)
        while r.coancestry > K && hi < 1e12
            lo, hi = hi, 2hi
            r = solve(hi)
        end
        for _ = 1:200
            (K - r.coancestry <= 1e-12 * max(abs(K), 1.0) || hi - lo <= 1e-14 * hi) && break
            mid = (lo + hi) / 2
            rm = solve(mid)
            rm.coancestry <= K ? ((hi, r) = (mid, rm)) : (lo = mid)
        end
    end
    w = max.(r.w, 0.0)
    id = findall(>(1e-10), w)
    s = _tm_onset(u, male, A, K, id)
    if s !== nothing && all(>(0), s.c)
        out = setdiff(1:nid, id)
        g = u[out] .- ifelse.(male[out], s.λ[1], s.λ[2]) .- 2s.λ₀ .* (A[out, id] * s.c)
        if all(<=(1e-12 * max(1.0, maximum(abs, u))), g)
            w = zeros(nid)
            w[id] = s.c
        end
    end
    cAc = dot(w, A * w)
    return OCSContributions(w, _meets(cAc, K), cAc)
end

# Minimum c'Ac with ½ per sex and c ≥ 0: the unconstrained minimum
# ½A⁻¹Q(Q'A⁻¹Q)⁻¹1 on a free set, dropping non-positive contributions, then
# re-admitting dropped candidates whose (Ac)ⱼ is below the multiplier of
# their sex (KKT), until there are none.
function _min_coancestry(male, A)
    nid = length(male)
    id, rc = collect(1:nid), zeros(Float64, nid)
    seen = Set{Vector{Int}}()
    for _ = 1:max(50, nid)
        c = η = nothing
        while true
            m = male[id]
            Q = [Float64.(m) Float64.(.!m)]
            F = cholesky(Symmetric(A[id, id]))
            AiQ = F \ Q
            η = 0.5 .* (inv(Symmetric(Q' * AiQ)) * ones(2))   # Ac = Qη on the free set
            c = AiQ * η
            ix = findall(>(0), c)
            length(ix) == length(id) && break
            id = id[ix]
        end
        out = setdiff(1:nid, id)
        g = A[out, id] * c .- ifelse.(male[out], η[1], η[2])
        viol = out[g .< -1e-14]
        fill!(rc, 0.0)
        rc[id] = c
        (isempty(viol) || id in seen) && return rc
        push!(seen, copy(id))
        id = sort!(vcat(id, viol))
    end
    return rc
end

"""
    OC_fixsex2(EBV::AbstractVector{<:Real}, A::AbstractMatrix{<:Real}, K::Real, c2::AbstractVector{<:Real}) -> OCSContributions

Optimize genetic contributions on the male side (`n1 = length(EBV)` candidates) given
fixed female contributions `c2` (`n2 = length(c2)` selected females), subject to
overall group relationship constraint `K` (Meuwissen, 1997).

# Arguments
- `EBV::AbstractVector{<:Real}`: EBVs of the `n1` male candidates.
- `A::AbstractMatrix{<:Real}`: Combined `(n1 + n2) × (n1 + n2)` relationship matrix where `A[1:n1, 1:n1]` is the male candidate block and `A[(n1+1):(n1+n2), (n1+1):(n1+n2)]` is the selected female block.
- `K::Real`: Target upper bound on average relationship, ``\\mathbf{c}'\\mathbf{A}\\mathbf{c}`` of all `n1 + n2` animals with each sex contributing ½.
- `c2::AbstractVector{<:Real}`: Fixed relative contributions of the `n2` females (internally scaled so ``\\sum c_2 = 0.5``).

# Returns
An [`OCSContributions`](@ref): the contributions of the `n1` male candidates
(scaled to sum to `1.0`), with `feasible` and `cAc` (``\\mathbf{c}'\\mathbf{A}\\mathbf{c}``
of males and females together, each sex ½). If ``K`` cannot be met, the male
contributions that minimise the coancestry given the females are returned,
``\\mathbf{c}_1 = \\mathbf{A}_{11}^{-1}(\\mu\\mathbf{1} - \\mathbf{A}_{12}\\mathbf{c}_2)``
with ``\\mu`` such that ``\\mathbf{1}'\\mathbf{c}_1 = \\tfrac12`` on the males with
positive contributions, with `feasible == false`. No warning is issued.

The male contributions are found as in [`TM1997`](@ref): dropped males are
re-admitted when their Karush–Kuhn–Tucker condition fails, and the exact
problem is solved with [`rocs`](@ref) (the females fixed by equal bounds)
when the free set becomes too small to reach ``K``, so the result is the
optimum. Before 0.6.0, dropped males were never re-admitted.
"""
function OC_fixsex2(
    EBV::AbstractVector{<:Real},
    A::AbstractMatrix{<:Real},
    K::Real,
    c2::AbstractVector{<:Real},
)
    c2s = 0.5 .* Float64.(c2) ./ sum(c2)
    n1, n2 = length(EBV), length(c2s)
    size(A) == (n1 + n2, n1 + n2) ||
        throw(DimensionMismatch("A must have size ($(n1 + n2), $(n1 + n2))"))
    u = Float64.(EBV)
    Af = Matrix{Float64}(A)
    a = Af[1:n1, (n1+1):end] * c2s                 # A₁₂c₂
    k22 = dot(c2s, Af[(n1+1):end, (n1+1):end] * c2s)
    tol = 1e-12 * max(1.0, maximum(abs, u; init = 0.0))
    ind = collect(1:n1)
    seen = Set{Vector{Int}}()
    for _ = 1:max(50, n1)
        s = nothing
        while true                                  # drop non-positive contributions
            s = _fix_onset(u, Af, a, k22, K, ind)
            s === nothing && return _fix_exact(u, Af, a, k22, K, c2s, length(ind) == n1)
            ix = findall(>(0), s.c)
            length(ix) == length(ind) && break
            ind = ind[ix]
        end
        out = setdiff(1:n1, ind)
        g = u[out] .- s.μ .- 2s.λ₀ .* (Af[out, ind] * s.c .+ a[out])
        viol = out[g .> tol]
        if isempty(viol)                            # KKT holds for the dropped males
            cc = zeros(n1)
            cc[ind] = s.c
            return _fix_result(cc, c2s, Af, K)
        end
        ind in seen && break
        push!(seen, copy(ind))
        ind = sort!(vcat(ind, viol))                # re-admit
    end
    return _fix_exact(u, Af, a, k22, K, c2s, false)
end

_fix_result(cc, c2s, A, K) = (call = [cc; c2s]; cAc = dot(call, A * call);
    OCSContributions(2 .* cc, _meets(cAc, K), cAc))

# Closed form of max c'u, [c; c₂]'A[c; c₂] = K, 1'c = ½ on the free males
# `ind` (Meuwissen 1997): c, λ₀ (coancestry multiplier) and μ (sum
# multiplier); `nothing` if K is below the minimum coancestry on `ind`.
function _fix_onset(u, A, a, k22, K, ind)
    isempty(ind) && return nothing
    F = cholesky(Symmetric(A[ind, ind]))
    AI1 = F \ ones(length(ind))
    AIu = F \ u[ind]
    AIa = F \ a[ind]
    s1 = sum(AI1)
    # c'A₁₁c + 2c'a + k22 at the minimum over 1'c = ½ is k22 − a'A⁻¹a + (½ + 1'A⁻¹a)²/1'A⁻¹1
    d = 4 * (K - k22 + dot(a[ind], AIa) - (0.5 + sum(AIa))^2 / s1)
    d ≤ 0 && return nothing
    f1 = max(dot(u[ind], AIu) - sum(AIu)^2 / s1, 1e-10)
    λ₀ = sqrt(f1 / d)
    AIv = AIu .- 2λ₀ .* AIa
    μ = (sum(AIv) - λ₀) / s1
    return (c = (AIv .- μ .* AI1) ./ (2λ₀), λ₀ = λ₀, μ = μ)
end

# Minimum coancestry over the males given the females: c = A₁₁⁻¹(η1 − a),
# 1'c = ½, on a free set, dropping non-positive contributions and
# re-admitting males with (A₁₁c + a)ⱼ < η (KKT).
function _fix_min(A, a, n1)
    ind, cc = collect(1:n1), zeros(n1)
    seen = Set{Vector{Int}}()
    for _ = 1:max(50, n1)
        c = η = nothing
        while true
            F = cholesky(Symmetric(A[ind, ind]))
            AI1 = F \ ones(length(ind))
            AIa = F \ a[ind]
            η = (0.5 + sum(AIa)) / sum(AI1)
            c = η .* AI1 .- AIa
            ix = findall(>(0), c)
            length(ix) == length(ind) && break
            ind = ind[ix]
        end
        out = setdiff(1:n1, ind)
        g = A[out, ind] * c .+ a[out] .- η
        fill!(cc, 0.0)
        cc[ind] = c
        viol = out[g .< -1e-14]
        (isempty(viol) || ind in seen) && return cc
        push!(seen, copy(ind))
        ind = sort!(vcat(ind, viol))
    end
    return cc
end

# Fallback of OC_fixsex2: the minimum-coancestry males if K cannot be met
# (`whole`: the closed form failed on all males); otherwise the exact QP,
# rocs(κ = 0) over males and the fixed females (lb = ub = c₂), the penalty
# bisected until the coancestry constraint is active, then the closed form
# on its support if that satisfies the KKT conditions.
function _fix_exact(u, A, a, k22, K, c2s, whole::Bool)
    n1, n2 = length(u), length(c2s)
    cmin = _fix_min(A, a, n1)
    kmin = dot(cmin, A[1:n1, 1:n1] * cmin) + 2dot(cmin, a) + k22
    (whole || !_meets(kmin, K)) && return _fix_result(cmin, c2s, A, K)
    μv = [u; zeros(n2)]
    sx = [trues(n1); falses(n2)]
    lb = [zeros(n1); c2s]
    ub = [ones(n1); c2s]
    Ω0 = zeros(n1 + n2)
    solve(λ) = rocs(μv, A; Ω = Ω0, sex = sx, λ = λ, κ = 0.0, lb = lb, ub = ub, tol = 1e-12, maxiter = 1000)
    r = solve(0.0)
    if r.coancestry > K
        lo, hi = 0.0, 1.0
        r = solve(hi)
        while r.coancestry > K && hi < 1e12
            lo, hi = hi, 2hi
            r = solve(hi)
        end
        for _ = 1:200
            (K - r.coancestry <= 1e-12 * max(abs(K), 1.0) || hi - lo <= 1e-14 * hi) && break
            mid = (lo + hi) / 2
            rm = solve(mid)
            rm.coancestry <= K ? ((hi, r) = (mid, rm)) : (lo = mid)
        end
    end
    cc = max.(r.w[1:n1], 0.0)
    ind = findall(>(1e-10), cc)
    s = _fix_onset(u, A, a, k22, K, ind)
    if s !== nothing && all(>(0), s.c)
        out = setdiff(1:n1, ind)
        g = u[out] .- s.μ .- 2s.λ₀ .* (A[out, ind] * s.c .+ a[out])
        if all(<=(1e-12 * max(1.0, maximum(abs, u))), g)
            cc = zeros(n1)
            cc[ind] = s.c
        end
    end
    return _fix_result(cc, c2s, A, K)
end
