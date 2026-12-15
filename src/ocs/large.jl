# Large-scale optimum contribution selection with the options of GENCONT-2
# (Dagnachew & Meuwissen 2016, Genet. Sel. Evol. 48:70; Meuwissen 1997,
# J. Anim. Sci. 75:934). Decision 20 of the JuliaBnG roadmap.
#
# The problem, on the relationship scale of TM1997 and GENCONT-2:
#   maximize u't  subject to  Q't = s (group shares),  t'At + 2t'w ≤ K,
#   lo ≤ t ≤ hi  (lo: contributions already allocated, hi: maximum),
# with w = 0 for discrete generations. Without minimum contributions this
# is a convex QP; it is solved exactly by an active-set method on the
# closed form of Meuwissen (1997): the candidates with a free contribution
# form a set F that starts with the best few of each group and grows by
# KKT violators, so only A[F, F] is factorized and A enters otherwise
# through products with the (sparse) contributions. Minimum contributions
# and fixed numbers per group are met heuristically, as in GENCONT-2:
# the selected candidate furthest below its minimum is excluded and the
# problem solved again.

"""
    OCSResult

The result of [`ocs`](@ref).

# Fields
- `c::Vector{Float64}`: contributions of the candidates to all offspring
  (including any previously allocated `cprev`); those of each group sum
  to its share (½ per sex). `c ./ 0.5` are proportions of a sex's
  offspring, GENCONT-2's `%_progeny / 100`.
- `K::Float64`: the constraint on ``\\mathbf{c}'\\mathbf{A}\\mathbf{c}``
  (`Inf` for `:minim`); with overlapping generations, on ``\\mathbf{r}'\\bar{\\mathbf{A}}\\mathbf{r}``.
- `cAc::Float64`: ``\\mathbf{c}'\\mathbf{A}\\mathbf{c}`` of the solution, the
  average relationship of the selected parents weighted by their
  contributions; with overlapping generations, the constrained
  ``\\mathbf{r}'\\bar{\\mathbf{A}}\\mathbf{r}`` of the population after
  selection (Meuwissen and Sonesson 1998, Eq. 7B).
- `Abar::Float64`: the candidates' current average relationship ``\\bar A``
  used in `(:deltaF, ΔF)` (see [`ocs`](@ref)).
- `gain::Float64`: ``\\mathbf{c}'\\mathbf{u}``.
- `λ₀::Float64`, `λ::Vector{Float64}`: Lagrange multipliers of the
  relationship constraint (0 if not binding) and of the group shares.
- `nsel::Vector{Int}`: number of candidates with a contribution, per group.
- `groups::Vector`: the group labels, in the order of `λ` and `nsel`.
- `feasible::Bool`: `false` if `K` is below the minimum attainable; `c` are
  then the minimum-relationship contributions.
- `converged::Bool`: `false` if the active set did not settle (then `c`
  are the last contributions, not proven optimal).
- `iterations::Int`: closed-form solves.
- `r::Matrix{Float64}`: with overlapping generations, the long-term
  contributions ``r(i, g)`` of age class `i` of group `g` used in the
  constraint (they sum to 1); empty otherwise.
"""
struct OCSResult
    c::Vector{Float64}
    K::Float64
    cAc::Float64
    Abar::Float64
    gain::Float64
    λ₀::Float64
    λ::Vector{Float64}
    nsel::Vector{Int}
    groups::Vector
    feasible::Bool
    converged::Bool
    iterations::Int
    r::Matrix{Float64}
end

function Base.show(io::IO, r::OCSResult)
    print(io, "OCSResult: gain ", round(r.gain; sigdigits = 6), ", c'Ac ",
        round(r.cAc; sigdigits = 6), " (K ", round(r.K; sigdigits = 6), "), selected ",
        join(r.nsel, "/"), r.feasible ? "" : ", infeasible", r.converged ? "" : ", not converged")
end

# group-level or animal-level option: scalar, a Tuple per group, or a
# vector per animal (NaN for "not set")
function _gc_option(x, gi, n, G, default)
    x === nothing && return fill(default, n)
    x isa Real && return fill(Float64(x), n)
    if x isa Tuple
        length(x) == G || throw(DimensionMismatch("a Tuple option needs one value per group ($G)"))
        return [Float64(x[g]) for g in gi]
    end
    length(x) == n || throw(DimensionMismatch("a vector option needs one value per candidate ($n)"))
    v = Float64.(x)
    return [isnan(v[i]) ? default : v[i] for i = 1:n]
end

"""
    ocs(u, group, A; constraint = (:deltaF, 0.01), share = nothing,
            cmax = nothing, cmin = nothing, nsel = nothing,
            cprev = nothing, avail = nothing, age = nothing, r = :avail,
            rtol = 1e-6, maxouter = 100, maxiter = 10_000) -> OCSResult

Optimum contribution selection for large numbers of candidates, with the
options of GENCONT-2 (Dagnachew and Meuwissen, 2016, *Genet. Sel. Evol.*
48:70; Meuwissen, 1997, *J. Anim. Sci.* 75:934–940).

Maximizes ``\\mathbf{c}'\\mathbf{u}`` subject to
``\\mathbf{c}'\\mathbf{A}\\mathbf{c} \\le K``, the contributions of each
group summing to its share, and bounds on the contributions. The scale is
that of [`TM1997`](@ref) and GENCONT-2: ``\\mathbf{c}'\\mathbf{A}\\mathbf{c}``
is the average relationship of the selected parents, with all groups
together contributing 1.

# Arguments
- `u`: EBVs (or index values) of the candidates.
- `group`: group of each candidate (e.g. sex); any labels.
- `A`: relationship matrix of the candidates (pedigree ``\\mathbf{A}``,
  genomic ``\\mathbf{G}`` or single-step ``\\mathbf{H}``), symmetric
  positive definite.

# Keywords
- `constraint`: `(:deltaF, ΔF)` sets ``K = \\bar A + 2ΔF(1 - \\bar A/2)``,
  where ``\\bar A`` is the candidates' current average relationship: the
  average over pairs of groups of their mean relationships, weighted by
  the shares, a group's mean with itself excluding self-relationships
  (¼(Ā₁₁ + Ā₂₂ + 2Ā₁₂) for two sexes; as GENCONT-2 and Meuwissen and
  Sonesson, 1998). In coancestries this is ``C_t = C + ΔF(1 - C)``.
  `(:relat, K)` sets ``K`` directly; `:minim` minimizes
  ``\\mathbf{c}'\\mathbf{A}\\mathbf{c}``.
- `share`: total contribution of each group, a `Tuple` in the order of
  `sort(unique(group))`; default `1/G` for each of the `G` groups (½ per
  sex).
- `cmax`, `cmin`: maximum contribution, and minimum contribution of a
  selected candidate (a candidate gets 0 or at least `cmin`), as
  proportions of its group's offspring (0.05: at most 5 % of the
  offspring of its group, i.e. 0.025 of all offspring for a sex). A
  scalar for all, a `Tuple` per group, or a vector per candidate (`NaN`
  for the default). Default no bounds.
- `nsel`: a `Tuple` per group of the number to select, each with an equal
  contribution `share/nsel`, or `nothing` to optimize that group.
- `cprev`: contributions already allocated, as proportions of the
  group's offspring (vector); they count towards the shares and the
  relationship, and a candidate can get more on top.
- `avail`: `false` for candidates that cannot be selected (they still
  count through `cprev`). Default all available.
- `age`: age class of each candidate (integers, 1 the youngest) for
  overlapping generations (Meuwissen and Sonesson 1998). `A` then covers
  the animals of all age classes, available or not; with `avail`, only
  some of them can be selected. See *Overlapping generations* below.
- `r`: with `age`, the long-term contributions of the age classes:
  `:avail` (default, as GENCONT-2), `:iterate` (Meuwissen and Sonesson's
  iteration), or a matrix of age classes × groups that sums to 1.
- `rtol`, `maxouter`: convergence tolerance (largest change of an
  element of r) and the maximum number of rounds of `r = :iterate`.

# Returns
A [`OCSResult`](@ref). Without `cmin` and `nsel` the solution is the
exact optimum (it satisfies the KKT conditions); with them it is the
heuristic of GENCONT-2. If ``K`` is below the minimum attainable, the
minimum-relationship contributions are returned with `feasible = false`.

# Overlapping generations
With `age`, the constraint is on the average relationship of the
population after selection, ``\\mathbf{r}'\\bar{\\mathbf{A}}\\mathbf{r}``
(Meuwissen and Sonesson 1998, Eq. 7B):
```math
r_a^2\\,\\mathbf{c}'\\mathbf{A}\\mathbf{c} + 2r_a\\,\\mathbf{c}'\\mathbf{A}\\mathbf{J}\\mathbf{r}_b
+ \\mathbf{r}_b'\\bar{\\mathbf{A}}_{bb}\\mathbf{r}_b \\le K,
```
where classes are age × group, ``\\bar{\\mathbf{A}}`` holds the average
relationships within and between classes (over all animals of a class,
self-relationships excluded), ``r_a`` is the long-term contribution of the
new progeny and ``\\mathbf{r}_b`` that of the classes that remain, one age
older. The long-term contributions follow from the use of the age classes:
with ``P(j, g)`` the contribution of class ``(j, g)`` and ``L = \\sum j P``
the generation interval, ``r(i, g) = \\sum_{j \\ge i} P(j, g)/L``.

- `r = :avail` takes ``P`` from availability, each available candidate used
  equally, as GENCONT-2 does. The constraint is then fixed, and the
  solution exact.
- `r = :iterate` takes ``P`` from the contributions, iterated with a
  relaxation factor that starts at ½ and is halved when r moves away
  (Meuwissen and Sonesson 1998), starting from `:avail`.

``\\bar A`` for `(:deltaF, ΔF)` is ``\\mathbf{P}'\\bar{\\mathbf{A}}\\mathbf{P}`` with
``P`` from availability, in all three cases. GENCONT-2's `overlap yes` is
`r = :avail`.

# Algorithm
An active-set method on the closed-form Lagrangian solution of Meuwissen
(1997), with the bounds of Dagnachew and Meuwissen (2016, Appendix 1).
The free set starts with the best candidates of each group and grows by
those that violate the KKT conditions; only the relationship matrix of
the free set is factorized, and the full ``\\mathbf{A}`` enters through
products with the sparse contribution vector. ``\\mathbf{A}^{-1}`` is
never formed.
"""
function ocs(
    u_in::AbstractVector{<:Real},
    group::AbstractVector,
    A::AbstractMatrix{<:Real};
    constraint = (:deltaF, 0.01),
    share = nothing,
    cmax = nothing,
    cmin = nothing,
    nsel = nothing,
    cprev = nothing,
    avail = nothing,
    age = nothing,
    r = :avail,
    rtol::Real = 1e-6,
    maxouter::Integer = 100,
    maxiter::Integer = 10_000,
)
    n = length(u_in)
    length(group) == n || throw(DimensionMismatch("u and group differ in length"))
    size(A) == (n, n) || throw(DimensionMismatch("A must be $n × $n"))
    u = Float64.(u_in)
    labels = sort(unique(group))
    G = length(labels)
    gi = [searchsortedfirst(labels, g) for g in group]
    sh = share === nothing ? fill(1 / G, G) : Float64.(collect(share))
    length(sh) == G || throw(DimensionMismatch("share needs one value per group ($G)"))
    # bounds and previous contributions are proportions of the group's
    # offspring (as GENCONT-2); internally contributions to all offspring
    lo = cprev === nothing ? zeros(n) : Float64.(cprev)
    length(lo) == n || throw(DimensionMismatch("cprev needs one value per candidate"))
    any(<(0), lo) && throw(ArgumentError("cprev must be ≥ 0"))
    av = avail === nothing ? trues(n) : BitVector(Bool.(avail))
    hi = _gc_option(cmax, gi, n, G, Inf)
    mn = _gc_option(cmin, gi, n, G, 0.0)
    for i = 1:n
        lo[i] *= sh[gi[i]]
        hi[i] *= sh[gi[i]]
        mn[i] *= sh[gi[i]]
    end
    if nsel !== nothing
        length(nsel) == G || throw(DimensionMismatch("nsel needs one value per group ($G)"))
        for g = 1:G
            k = nsel[g]
            (k === nothing || k === :opt) && continue
            k ≥ 1 || throw(ArgumentError("nsel must be ≥ 1"))
            for i = 1:n
                gi[i] == g && (hi[i] = mn[i] = sh[g] / k)
            end
        end
    end
    hi .= max.(hi, lo)
    hi[.!av] .= lo[.!av]
    for g = 1:G
        sl = sum(lo[gi .== g])
        sl ≤ sh[g] + 1e-12 || throw(ArgumentError("cprev of group $(labels[g]) exceeds its share"))
        sum(hi[gi .== g]) ≥ sh[g] - 1e-12 ||
            throw(ArgumentError("group $(labels[g]) cannot reach its share within cmax"))
    end
    ov = age === nothing ? nothing : _gc_overlap(A, gi, G, sh, age, av)
    Abar = ov === nothing ? _gc_abar(A, gi, G, sh) : ov.Abar
    minim = constraint === :minim
    K = if minim
        Inf
    elseif constraint isa Tuple && constraint[1] === :deltaF
        Abar + 2constraint[2] * (1 - Abar / 2)
    elseif constraint isa Tuple && constraint[1] === :relat
        Float64(constraint[2])
    else
        throw(ArgumentError("constraint must be (:deltaF, ΔF), (:relat, K) or :minim"))
    end
    ov === nothing && return _gc_run(u, gi, G, sh, A, K, minim, zeros(n), 0.0, 1.0,
        lo, hi, mn, labels, Abar, maxiter, zeros(0, G))
    rv = if r === :avail || r === :iterate
        ov.r
    elseif r isa AbstractMatrix
        size(r) == size(ov.r) || throw(DimensionMismatch("r must be $(size(ov.r, 1)) × $G (age classes × groups)"))
        all(≥(0), r) && sum(r) ≈ 1 || throw(ArgumentError("r must be ≥ 0 and sum to 1"))
        Matrix{Float64}(r)
    else
        throw(ArgumentError("r must be :avail, :iterate or a matrix of age classes × groups"))
    end
    res = _gc_run_overlap(u, gi, G, sh, A, K, minim, ov, rv, lo, hi, mn, labels, Abar, maxiter)
    r === :iterate || return res
    # Meuwissen and Sonesson (1998): r from the contributions, iterated with
    # a relaxation factor ρ (start ½, halved when r moves away)
    ρ = 0.5
    dprev = Inf
    its = res.iterations
    for _ = 1:maxouter
        rnew = _gc_rfromc(res.c, ov)
        d = maximum(abs, rnew .- rv)
        d ≤ rtol && return _gc_withits(res, its, true)
        d > dprev && (ρ /= 2)
        dprev = d
        rv = ρ .* rnew .+ (1 - ρ) .* rv
        res = _gc_run_overlap(u, gi, G, sh, A, K, minim, ov, rv, lo, hi, mn, labels, Abar, maxiter)
        its += res.iterations
    end
    return _gc_withits(res, its, false)
end

_gc_withits(r, its, conv) = OCSResult(r.c, r.K, r.cAc, r.Abar, r.gain, r.λ₀, r.λ, r.nsel,
    r.groups, r.feasible, r.converged && conv, its, r.r)

# The problem, solved for given w, κ0 (constraint c'Ac + 2c'w + κ0 ≤ K/s²,
# reported as s² times that), with the minimum-contribution heuristic
function _gc_run(u, gi, G, sh, A, K, minim, w, κ0, s, lo, hi, mn, labels, Abar, maxiter, rv)
    s2 = s^2
    p = _GcProblem(u, gi, G, sh, A, K / s2, minim, w, κ0)
    r = _gc_cmin(p, lo, hi, mn, labels, Abar, maxiter)
    if !(r.feasible || minim || !any(>(0), mn))
        # K unreachable with minimum contributions (or a fixed number per
        # group): as for an unreachable K without them, the minimum-
        # relationship selection by the same heuristic, flagged infeasible
        q = _GcProblem(u, gi, G, sh, A, Inf, true, w, κ0)
        m = _gc_cmin(q, lo, hi, mn, labels, Abar, maxiter)
        r = OCSResult(m.c, K / s2, m.cAc, Abar, m.gain, NaN, m.λ, m.nsel, labels, false,
            m.converged, r.iterations + m.iterations, rv)
    end
    # multipliers on the reported scale: λ₀ of the constraint s² × (...) ≤ K;
    # for a minimum-relationship solution (:minim, or K unreachable) the
    # group multipliers are those of the objective s² × (...)
    minsol = minim || isnan(r.λ₀)
    λ₀ = minim ? r.λ₀ : r.λ₀ / s2
    λ = minsol ? s2 .* r.λ : r.λ
    return OCSResult(r.c, K, s2 * r.cAc, Abar, r.gain, λ₀, λ, r.nsel, labels,
        r.feasible, r.converged, r.iterations, rv)
end

# Overlapping generations (Meuwissen and Sonesson 1998), with the
# conventions of GENCONT-2 (inferred from its output). Classes are age ×
# group; a class average is over all its animals, available or not, with
# self-relationships excluded.
#   P(j, g) = share(g) n_avail(j, g) / n_avail(g)   (available animals used equally)
#   L = Σ j P(j, g),  r(i, g) = Σ_{j ≥ i} P(j, g) / L
#   current Ā = P'ĀP (normalized by the total share), K as without overlap
# The constraint is Eq. 7B: r_a² c'Ac + 2r_a c'AJr_b + r_b'Ā_bb r_b ≤ K, with
# r_a = Σ_g r(1, g) (the new progeny) and b the classes (i, g), i < q, which
# are age i + 1 after selection, weighted by r(i + 1, g).
function _gc_overlap(A, gi, G, sh, age, av)
    n = length(gi)
    length(age) == n || throw(DimensionMismatch("age needs one value per candidate"))
    all(a -> a isa Integer && a ≥ 1, age) || throw(ArgumentError("age classes must be integers ≥ 1"))
    q = maximum(age)
    cl = [(gi[i] - 1) * q + age[i] for i = 1:n]          # class index, age within group
    nc = q * G
    Q = zeros(n, nc)
    for i = 1:n
        Q[i, cl[i]] = 1.0
    end
    ncl = vec(sum(Q; dims = 1))
    AQ = A * Q
    S = Q' * AQ
    diagsum = zeros(nc)
    for i = 1:n
        diagsum[cl[i]] += A[i, i]
    end
    Ab = zeros(nc, nc)
    for k = 1:nc, l = 1:nc
        (ncl[k] == 0 || ncl[l] == 0) && continue
        Ab[k, l] = k == l ? (ncl[k] > 1 ? (S[k, k] - diagsum[k]) / (ncl[k] * (ncl[k] - 1)) : NaN) :
                   S[k, l] / (ncl[k] * ncl[l])
    end
    navc = zeros(nc)
    for i = 1:n
        av[i] && (navc[cl[i]] += 1)
    end
    P = zeros(q, G)
    for g = 1:G
        na = sum(navc[(g-1)*q+1:g*q])
        na > 0 || throw(ArgumentError("group $g has no available candidate"))
        for j = 1:q
            P[j, g] = sh[g] * navc[(g-1)*q+j] / na
        end
    end
    tot = sum(sh)
    Pn = P ./ tot
    L = sum(j * Pn[j, g] for j = 1:q, g = 1:G)
    r = [sum(Pn[j, g] for j = i:q) / L for i = 1:q, g = 1:G]
    # classes that carry weight must have their averages defined
    for k = 1:nc
        if vec(Pn)[k] > 0 && ncl[k] < 2
            throw(ArgumentError("age class $(mod1(k, q)) of group $((k - 1) ÷ q + 1) needs at least 2 animals"))
        end
    end
    Abar = dot(vec(Pn), Ab, vec(Pn))
    return (q = q, cl = cl, ncl = ncl, AQ = AQ, Ab = Ab, r = r, Abar = Abar, tot = tot, P = Pn)
end

# r from contributions c (Meuwissen and Sonesson 1998): P(j, g) the
# contributions of class (j, g), L = Σ j P, r(i, g) = Σ_{j ≥ i} P(j, g) / L
function _gc_rfromc(c, ov)
    q = ov.q
    G = size(ov.r, 2)
    P = zeros(q, G)
    for i in eachindex(c)
        k = ov.cl[i]
        P[mod1(k, q), (k - 1) ÷ q + 1] += c[i]
    end
    P ./= sum(P)
    L = sum(j * P[j, g] for j = 1:q, g = 1:G)
    return [sum(P[j, g] for j = i:q) / L for i = 1:q, g = 1:G]
end

function _gc_run_overlap(u, gi, G, sh, A, K, minim, ov, rv, lo, hi, mn, labels, Abar, maxiter)
    q = ov.q
    ra = sum(rv[1, :])
    ra > 0 || throw(ArgumentError("the new progeny need a positive long-term contribution r(1, ⋅)"))
    # b: classes (i, g), i = 1..q-1, weighted by r(i + 1, g)
    wb = zeros(q * G)
    for g = 1:G, i = 1:q-1
        wb[(g-1)*q+i] = rv[i+1, g]
    end
    for k in findall(>(0), wb)
        ov.ncl[k] ≥ 2 || throw(ArgumentError("age class $(mod1(k, q)) of group $((k - 1) ÷ q + 1) needs at least 2 animals"))
    end
    b = findall(>(0), wb)
    w = isempty(b) ? zeros(length(u)) : (ov.AQ[:, b] * (wb[b] ./ ov.ncl[b])) ./ ra
    κ0 = isempty(b) ? 0.0 : dot(wb[b], ov.Ab[b, b], wb[b]) / ra^2
    # contributions sum to the total share; r refers to proportions of it
    s = ra * 1 / ov.tot
    return _gc_run(u, gi, G, sh, A, K, minim, w .* ov.tot, κ0 * ov.tot^2, s, lo, hi, mn,
        labels, Abar, maxiter, rv)
end

# Minimum contributions (a selected candidate gets at least cmin; nsel
# sets cmin = cmax = share/k) make the problem combinatorial. Heuristic:
# solve the convex problem; while some selected candidates are below their
# minimum, lift the one closest to its minimum to it if it has at least
# half of it, otherwise exclude the half of them furthest below (at least
# one), and solve again; a lift that makes K unreachable is undone and
# that candidate excluded. With one exclusion per round this beat both
# pure rules, and GENCONT-2 (whose selections match pure exclusion), in 8
# of 9 simulated cases; excluding by halves gave the same gains to within
# 0.0002 in 11 of 12 cases (0.4 % less in one) with 2-8 times fewer
# iterations (validation/gencont2).
function _gc_cmin(p, lo, hi, mn, labels, Abar, maxiter)
    n = length(p.u)
    excl = falses(n)
    lift = falses(n)
    it = 0
    while true
        low = copy(lo)
        low[lift] .= max.(lo[lift], mn[lift])
        hiw = copy(hi)
        hiw[excl] .= lo[excl]
        s = _gc_solve(p, low, hiw, maxiter)
        it += s.iterations
        if !s.feasible && any(lift)            # a lift made K unreachable: undo the last
            j = findlast(lift)
            lift[j] = false
            excl[j] = true
            continue
        end
        sel = findall(i -> s.c[i] > lo[i] + 1e-12 && s.c[i] < mn[i] - 1e-10, 1:n)
        (isempty(sel) || !s.feasible) && return _gc_result(p, s, labels, Abar, it)
        ratio = [s.c[i] / mn[i] for i in sel]
        j = argmax(ratio)
        if ratio[j] ≥ 0.5
            lift[sel[j]] = true
        else
            # exclude the half furthest below their minimum (at least one)
            m = max(1, length(sel) ÷ 2)
            excl[sel[partialsortperm(ratio, 1:m)]] .= true
        end
        for g = 1:p.G
            if sum(hiw[i] for i = 1:n if p.gi[i] == g && !excl[i]; init = 0.0) +
               sum(lo[i] for i = 1:n if p.gi[i] == g && excl[i]; init = 0.0) < p.sh[g] - 1e-12
                return _gc_result(p, merge(s, (feasible = false,)), labels, Abar, it)
            end
        end
    end
end

# The current average relationship as GENCONT-2 reports it: the mean of
# the group-pair average relationships weighted by the shares, a group's
# average with itself excluding self-relationships (as Meuwissen and
# Sonesson 1998); ¼(Ā₁₁ + Ā₂₂ + 2Ā₁₂) for two sexes.
function _gc_abar(A, gi, G, sh)
    n = length(gi)
    Q = zeros(n, G)
    for i = 1:n
        Q[i, gi[i]] = 1.0
    end
    S = Q' * (A * Q)
    ng = vec(sum(Q; dims = 1))
    tot = sum(sh)
    a = 0.0
    for g = 1:G, h = 1:G
        if g == h
            dg = sum(A[i, i] for i = 1:n if gi[i] == g)
            m = ng[g] > 1 ? (S[g, g] - dg) / (ng[g] * (ng[g] - 1)) : 0.0
        else
            m = S[g, h] / (ng[g] * ng[h])
        end
        a += sh[g] * sh[h] / tot^2 * m
    end
    return a
end

struct _GcProblem
    u::Vector{Float64}
    gi::Vector{Int}
    G::Int
    sh::Vector{Float64}
    A::AbstractMatrix{<:Real}
    K::Float64
    minim::Bool
    w::Vector{Float64}       # linear term of the constraint (overlapping generations)
    κ0::Float64              # constant of the constraint
end

function _gc_result(p, s, labels, Abar, it)
    c = s.c
    nz = findall(>(1e-12), c)
    cAc = dot(c[nz], p.A[nz, nz] * c[nz]) + 2dot(c, p.w) + p.κ0
    nsel = [count(i -> p.gi[i] == g && c[i] > 1e-12, 1:length(c)) for g = 1:p.G]
    feas = s.feasible && (p.minim || cAc ≤ p.K + 1e-8 * max(1.0, abs(p.K))) &&
           all(g -> abs(sum(c[i] for i in eachindex(c) if p.gi[i] == g; init = 0.0) - p.sh[g]) ≤ 1e-9, 1:p.G)
    return OCSResult(c, p.K, cAc, Abar, dot(c, p.u), s.λ₀, s.λ, nsel, labels,
        feas, s.converged, it, zeros(0, p.G))
end

# A * t for a contribution vector with few non-zeros, plus w
function _gc_grad(p, t)
    nz = findall(!iszero, t)
    return p.A[:, nz] * t[nz] .+ p.w
end

# closed form on the free set F with the others fixed at t (Meuwissen 1997;
# Dagnachew & Meuwissen 2016, Appendix 1). Returns (d, λ₀, λ, ok): the free
# contributions d (to add to t[F] = 0), multipliers, and ok = false if the
# constraint cannot be met with this free set.
function _gc_closed(p, F, t)
    gF = p.gi[F]
    present = sort(unique(gF))
    Q = Float64[gF[k] == g for k in eachindex(F), g in present]
    AFF = Symmetric(Matrix{Float64}(p.A[F, F]))
    C = cholesky(AFF; check = false)
    issuccess(C) || return (d = zeros(length(F)), λ₀ = NaN, λ = fill(NaN, p.G), ok = false)
    Ft = findall(!iszero, t)
    b = (isempty(Ft) ? zeros(length(F)) : p.A[F, Ft] * t[Ft]) .+ p.w[F]
    κ = isempty(Ft) ? 0.0 : dot(t[Ft], p.A[Ft, Ft] * t[Ft]) + 2dot(t[Ft], p.w[Ft])
    κ += p.κ0
    s̃ = [p.sh[g] - sum(t[i] for i in eachindex(t) if p.gi[i] == g; init = 0.0) for g in present]
    uF = p.minim ? zeros(length(F)) : p.u[F]
    Aiu = C \ uF
    AiQ = C \ Q
    Aib = C \ b
    M = Symmetric(Q' * AiQ)
    Mi = inv(M)
    x = Aiu - AiQ * (Mi * (Q' * Aiu))
    z = Mi * (s̃ .+ Q' * Aib)
    y = AiQ * z - Aib
    λfull = fill(NaN, p.G)
    if p.minim
        λ₀ = 1.0
        d = y
        λ = Mi * (Q' * Aiu) .- 2λ₀ .* z
    else
        num = dot(uF, x)
        den = p.K - κ - dot(y, AFF * y) - 2dot(y, b)
        den > 0 || return (d = zeros(length(F)), λ₀ = NaN, λ = λfull, ok = false)
        if num ≤ 1e-14 * max(1.0, dot(uF, uF))
            λ₀ = 0.0
            d = y
            λ = Mi * (Q' * Aiu)
        else
            λ₀ = sqrt(num / (4den))
            d = x ./ (2λ₀) .+ y
            λ = Mi * (Q' * Aiu) .- 2λ₀ .* z
        end
    end
    λfull[present] = λ
    return (d = d, λ₀ = λ₀, λ = λfull, ok = true)
end

# the problem without minimum contributions: exact, by active sets
function _gc_solve(p, lo, hi, maxiter)
    n = length(p.u)
    room = hi .- lo
    canmove = room .> 1e-15
    # the constraint is slack if the best contributions (filling each group
    # from the top EBV up to hi) already meet K
    if !p.minim
        t = _gc_greedy(p, lo, hi)
        if dot(t, _gc_grad(p, t)) + dot(t, p.w) + p.κ0 ≤ p.K + 1e-12 * max(1.0, abs(p.K))
            λ = [maximum((p.u[i] for i = 1:n if p.gi[i] == gg && t[i] < hi[i] - 1e-15);
                init = -Inf) for gg = 1:p.G]
            return (c = t, λ₀ = 0.0, λ = λ, feasible = true, converged = true, iterations = 1)
        end
    end
    s = _gc_active(p, lo, hi, maxiter, p.minim)
    if s.ok && s.converged
        return (c = s.t, λ₀ = s.λ₀, λ = s.λ, feasible = true, converged = true,
            iterations = s.iterations)
    end
    @debug "ocs: fast active set gave up" s.ok s.converged s.iterations count(>(1e-12), s.t)
    # the fast method cycled or found K unreachable on its sets: the robust
    # one (an outer search on λ₀, a primal active set for each λ₀)
    # The minimum relationship first, by the fast method (no K, so no
    # cycling between too small and too large sets), else the robust one
    q = _GcProblem(p.u, p.gi, p.G, p.sh, p.A, Inf, true, p.w, p.κ0)
    mf = p.minim ? s : _gc_active(q, lo, hi, maxiter, true)
    m = if mf.ok && mf.converged
        (c = mf.t, λ = mf.λ, converged = true, iterations = mf.iterations)
    else
        _gc_boxqp(q, lo, hi, 1.0, _gc_feasible(p, lo, hi), maxiter)
    end
    kmin = _gc_value(p, m.c)
    if !p.minim && kmin ≤ p.K && m.converged
        # phase 2: from the minimum-relationship solution, a feasible point
        s2 = _gc_active(p, lo, hi, maxiter, false; t0 = m.c)
        if s2.ok && s2.converged
            return (c = s2.t, λ₀ = s2.λ₀, λ = s2.λ, feasible = true, converged = true,
                iterations = s.iterations + m.iterations + s2.iterations)
        end
        @debug "ocs: phase 2 gave up" s2.ok s2.converged s2.iterations
    end
    if p.minim
        return (c = m.c, λ₀ = 1.0, λ = m.λ, feasible = true, converged = m.converged,
            iterations = s.iterations + m.iterations)
    elseif kmin > p.K * (1 + 1e-10)             # K unreachable: minimum relationship
        return (c = m.c, λ₀ = NaN, λ = m.λ, feasible = false, converged = m.converged,
            iterations = s.iterations + m.iterations)
    end
    r = _gc_lambda0(p, lo, hi, m.c, maxiter)
    return (c = r.c, λ₀ = r.λ₀, λ = r.λ, feasible = true, converged = r.converged,
        iterations = s.iterations + m.iterations + r.iterations)
end

_gc_value(p, c) = dot(c, _gc_grad(p, c)) + dot(c, p.w) + p.κ0

# a feasible point: each group filled from its lower bounds in candidate order
function _gc_feasible(p, lo, hi)
    t = copy(lo)
    for g = 1:p.G
        need = p.sh[g] - sum(t[i] for i in eachindex(t) if p.gi[i] == g; init = 0.0)
        for i in findall(==(g), p.gi)
            need ≤ 0 && break
            add = min(hi[i] - t[i], need)
            t[i] += add
            need -= add
        end
    end
    return t
end

# For a fixed λ₀ > 0: minimize ½c'(2A)c - (u/λ₀ - 2w)'c, i.e.
# λ₀(c'Ac + 2c'w) - u'c, subject to the group sums and lo ≤ c ≤ hi (for
# :minim, u = 0), from the feasible point c0, by the active-set solver of
# ROCS. The group multipliers λ (in u - 2λ₀(Ac + w) - λ = 0 on free
# candidates) are recovered from the solution.
function _gc_boxqp(p, lo, hi, λ₀, c0, maxiter)
    n = length(p.u)
    H = 2 .* Matrix{Float64}(p.A)
    lin = (p.minim ? zeros(n) : p.u ./ λ₀) .- 2 .* p.w
    groups = [findall(==(g), p.gi) for g = 1:p.G]
    c = copy(c0)
    _, conv = _solve_qp_groups!(c, H, lin, groups, collect(Float64, p.sh), lo, hi;
        tol = 1e-13, maxiter = maxiter)
    uu = p.minim ? zeros(n) : p.u
    r = uu .- 2λ₀ .* (p.A * c .+ p.w)
    λ = zeros(p.G)
    for g = 1:p.G
        idx = groups[g]
        fr = [i for i in idx if c[i] > lo[i] + 1e-12 && c[i] < hi[i] - 1e-12]
        if !isempty(fr)
            λ[g] = sum(r[fr]) / length(fr)
        else                                  # bracket: max at lo ≤ λ ≤ min at hi
            a = maximum((r[i] for i in idx if c[i] ≤ lo[i] + 1e-12 && hi[i] > lo[i]); init = -Inf)
            b = minimum((r[i] for i in idx if c[i] ≥ hi[i] - 1e-12 && hi[i] > lo[i]); init = Inf)
            λ[g] = isfinite(a) && isfinite(b) ? (a + b) / 2 : isfinite(a) ? a : isfinite(b) ? b : 0.0
        end
    end
    return (c = c, λ = λ, converged = conv, iterations = 1)
end

# The λ₀ with c(λ₀)'Ac(λ₀) = K: c'Ac decreases in λ₀; bracket, then
# bisection on log λ₀ with warm starts, then the closed form on the final
# support for an exact K.
function _gc_lambda0(p, lo, hi, cfeas, maxiter)
    solve(λ₀, c0) = _gc_boxqp(p, lo, hi, λ₀, c0, maxiter)
    a, b = 1e-3, 1e-3
    ra = solve(a, cfeas)
    its = ra.iterations
    while _gc_value(p, ra.c) < p.K && a > 1e-12       # lower end: above K
        b, a = a, a / 10
        ra = solve(a, ra.c)
        its += ra.iterations
    end
    rb = solve(b, ra.c)
    its += rb.iterations
    while _gc_value(p, rb.c) > p.K && b < 1e12        # upper end: below K
        a, ra = b, rb
        b *= 10
        rb = solve(b, rb.c)
        its += rb.iterations
    end
    for _ = 1:200
        (_gc_value(p, rb.c) ≥ p.K * (1 - 1e-13) || b / a < 1 + 1e-14) && break
        m = sqrt(a * b)
        rm = solve(m, rb.c)
        its += rm.iterations
        _gc_value(p, rm.c) > p.K ? (a = m) : ((b, rb) = (m, rm))
    end
    return (c = rb.c, λ₀ = b, λ = rb.λ, converged = rb.converged, iterations = its)
end

# fill each group from the top u (or for :minim, any order) up to hi
function _gc_greedy(p, lo, hi)
    t = copy(lo)
    for g = 1:p.G
        need = p.sh[g] - sum(t[i] for i in eachindex(t) if p.gi[i] == g; init = 0.0)
        for i in sort(findall(==(g), p.gi); by = i -> -p.u[i])
            need ≤ 0 && break
            add = min(hi[i] - t[i], need)
            t[i] += add
            need -= add
        end
    end
    return t
end

function _gc_active(p, lo, hi, maxiter, minim; t0 = nothing)
    n = length(p.u)
    room = hi .- lo
    # states: 0 at lo, 1 free, 2 at hi
    st = zeros(Int8, n)
    # start: from a feasible point t0 (its support free), or the best
    # candidates of each group, enough to reach the share
    for g = 1:p.G
        t0 === nothing || break
        idx = sort(findall(i -> p.gi[i] == g && room[i] > 1e-15, 1:n); by = i -> -p.u[i])
        need = p.sh[g] - sum(lo[i] for i = 1:n if p.gi[i] == g; init = 0.0)
        m = 0
        acc = 0.0
        for i in idx
            m += 1
            acc += room[i]
            st[i] = 1
            (acc ≥ 2need && m ≥ min(20, length(idx))) && break
        end
    end
    seen = Set{Vector{Int8}}()
    t = copy(lo)
    λ₀, λ = NaN, fill(NaN, p.G)
    iters = 0
    # dropping all negative contributions at once can overshoot (K then
    # unreachable on the rest, the free set grows back, and so on): such a
    # drop is undone and the next one limited to the most negative `frac`
    frac = 1.0
    lastdrop = Int[]
    seendrop = Set{Tuple{Vector{Int8},Float64}}()
    # once a feasible point is known, bound violations are handled by a
    # ratio test from it (a primal active-set step): the point on the
    # segment is feasible (the constraint is convex), so K stays reachable
    tprev = nothing
    useratio = false
    if t0 !== nothing
        for i = 1:n
            room[i] > 1e-15 || continue
            st[i] = t0[i] ≥ hi[i] - 1e-15 ? 2 : t0[i] > lo[i] + 1e-15 ? 1 : 0
        end
        tprev = copy(t0)
    end
    while iters < maxiter
        iters += 1
        # no feasible point found yet: give up early, the caller starts
        # again from the minimum-relationship solution
        tprev === nothing && !minim && iters > 50 &&
            return (t = t, λ₀ = NaN, λ = λ, ok = true, converged = false, iterations = iters)
        # a group without a free candidate must have its share in fixed
        # contributions; otherwise free its best (short) or worst (over)
        for g = 1:p.G
            any(i -> p.gi[i] == g && st[i] == 1, 1:n) && continue
            fixed = sum((st[i] == 2 ? hi[i] : lo[i]) for i = 1:n if p.gi[i] == g; init = 0.0)
            if fixed < p.sh[g] - 1e-12
                idx = findall(i -> p.gi[i] == g && st[i] == 0 && room[i] > 1e-15, 1:n)
                isempty(idx) || (st[idx[argmax(p.u[idx])]] = 1)
            elseif fixed > p.sh[g] + 1e-12
                idx = findall(i -> p.gi[i] == g && st[i] == 2, 1:n)
                isempty(idx) || (st[idx[argmin(p.u[idx])]] = 1)
            end
        end
        F = findall(==(1), st)
        t = copy(lo)
        t[st .== 2] = hi[st .== 2]
        if isempty(F)
            s = nothing
        else
            s = _gc_closed(p, F, t)
        end
        # (a single dropped candidate is not undone: the free set is too
        # small for K, so more candidates are brought in below)
        # (with a feasible point known, K is reachable on the free set plus
        # the dropped ones: undo, and take a ratio-test step instead)
        if (s === nothing || !s.ok) && (length(lastdrop) > 1 || (tprev !== nothing && !isempty(lastdrop)))
            st[lastdrop] .= 1                  # undo the drop, drop fewer next time
            empty!(lastdrop)
            tprev === nothing ? (frac /= 2) : (useratio = true)
            continue
        end
        if s === nothing || !s.ok
            empty!(lastdrop)
            # K cannot be met on this free set: bring in more candidates,
            # those that lower the relationship most (smallest (At)ᵢ)
            cand = findall(i -> st[i] == 0 && room[i] > 1e-15, 1:n)
            isempty(cand) && return (t = t, λ₀ = NaN, λ = λ, ok = false, converged = true,
                iterations = iters)
            g = _gc_grad(p, t)
            k = min(length(cand), max(10, length(F)))
            st[cand[partialsortperm(g[cand], 1:k)]] .= 1
            continue
        end
        isempty(lastdrop) || (frac = min(1.0, 2frac))
        empty!(lastdrop)
        λ₀, λ = s.λ₀, s.λ
        d = s.d
        # free contributions outside their bounds
        jn = findall(<(-1e-15), d)
        if frac < 1 && length(jn) > 1
            jn = jn[partialsortperm(d[jn], 1:max(1, ceil(Int, frac * length(jn))))]
        end
        neg = F[jn]
        over = F[d .> room[F] .+ 1e-15]
        if useratio && tprev !== nothing && (!isempty(neg) || !isempty(over))
            useratio = false
            xnew = copy(t)
            xnew[F] .+= d
            αmin = Inf
            αs = fill(Inf, length(F))
            for (k, i) in enumerate(F)
                if xnew[i] < lo[i] - 1e-15
                    αs[k] = (tprev[i] - lo[i]) / (tprev[i] - xnew[i])
                elseif xnew[i] > hi[i] + 1e-15
                    αs[k] = (hi[i] - tprev[i]) / (xnew[i] - tprev[i])
                end
                αmin = min(αmin, αs[k])
            end
            αmin = clamp(αmin, 0.0, 1.0)
            tprev = tprev .+ αmin .* (xnew .- tprev)
            for (k, i) in enumerate(F)
                if αs[k] ≤ αmin + 1e-12
                    st[i] = xnew[i] < lo[i] ? 0 : 2
                    tprev[i] = st[i] == 0 ? lo[i] : hi[i]
                end
            end
            continue
        end
        if !isempty(neg) || !isempty(over)
            key = (copy(st), frac)
            key in seendrop &&
                return (t = t, λ₀ = λ₀, λ = λ, ok = true, converged = false, iterations = iters)
            push!(seendrop, key)
            append!(lastdrop, neg)
            st[neg] .= 0
            st[over] .= 2
            # a group that still has a share to fill keeps its least
            # negative candidate free
            for gg in unique(p.gi[neg])
                any(i -> p.gi[i] == gg && st[i] == 1, 1:n) && continue
                need = p.sh[gg] - sum(i -> p.gi[i] == gg ? (st[i] == 2 ? hi[i] : lo[i]) : 0.0, 1:n)
                if need > 1e-12
                    k = F[argmax([p.gi[f] == gg ? d[j] : -Inf for (j, f) in enumerate(F)])]
                    st[k] = 1
                end
            end
            continue
        end
        t[F] .+= d
        tprev = copy(t)
        # KKT of the fixed candidates
        gr = _gc_grad(p, t)
        ug = minim ? zeros(n) : p.u
        kkt = ug .- 2λ₀ .* gr
        for gg = 1:p.G
            if isnan(λ[gg])        # no free candidate in this group: bracket
                lowv = maximum((kkt[i] for i = 1:n if p.gi[i] == gg && st[i] == 0 && room[i] > 1e-15);
                    init = -Inf)
                upv = minimum((kkt[i] for i = 1:n if p.gi[i] == gg && st[i] == 2); init = Inf)
                λ[gg] = isfinite(upv) ? upv : lowv
            end
        end
        viol = Int[]
        vals = Float64[]
        scale = 1e-10 * max(1.0, maximum(abs, ug; init = 0.0), λ₀)
        for i = 1:n
            st[i] == 1 && continue
            gv = kkt[i] - λ[p.gi[i]]
            if st[i] == 0 && room[i] > 1e-15 && gv > scale
                push!(viol, i)
                push!(vals, gv)
            elseif st[i] == 2 && gv < -scale
                push!(viol, i)
                push!(vals, -gv)
            end
        end
        isempty(viol) &&
            return (t = t, λ₀ = λ₀, λ = λ, ok = true, converged = true, iterations = iters)
        key = copy(st)
        if key in seen
            return (t = t, λ₀ = λ₀, λ = λ, ok = true, converged = false, iterations = iters)
        end
        push!(seen, key)
        k = min(length(viol), max(20, length(F)))
        st[viol[partialsortperm(vals, 1:k; rev = true)]] .= 1
    end
    return (t = t, λ₀ = λ₀, λ = λ, ok = true, converged = false, iterations = iters)
end
