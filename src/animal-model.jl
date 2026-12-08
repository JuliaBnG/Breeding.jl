"""
    AnimalModel

A linear mixed model built from a table of records by
[`animal_model`](@ref). The equations are those of [`mme`](@ref) and
[`reml`](@ref):

- `y`: the observations, stacked trait-major (all records of trait 1,
  then trait 2, …), missing records left out;
- `X`: fixed-effect design, block-diagonal over traits, of full column
  rank;
- `effects`: the [`RandomEffect`](@ref)s, with their current `G0`;
- `residual`: [`Homogeneous`](@ref) for one trait, [`MultiTrait`](@ref)
  (one residual group per row of the table) for several;

and the maps back to the table:

- `traits`: trait names (columns of the table);
- `row`, `trait`: table row and trait index of every element of `y`;
- `fixed`: one row per fixed-effect level, with columns `trait`, `term`,
  `level` and `column` (column of `X`; `0` for a reference level, whose
  effect is set to zero);
- `levels`: the labels of the levels of every random effect, in the order
  of its equations;
- `components`: per random effect, the component names
  (`"<column>_<trait>"`), in the order of the rows of its `G0`;
- `ngroups`: per random effect, the number of equations of unknown parent
  groups, which follow those of the animals (0 without groups);
- `grouplevels`: per random effect, the labels of all its groups, those
  set to zero as reference levels included.
"""
struct AnimalModel{R<:ResidualStructure}
    y::Vector{Float64}
    X::SparseMatrixCSC{Float64,Int}
    effects::Vector{RandomEffect}
    residual::R
    traits::Vector{Symbol}
    row::Vector{Int}
    trait::Vector{Int}
    fixed::DataFrame
    levels::Vector{Vector}
    components::Vector{Vector{String}}
    ngroups::Vector{Int}
    grouplevels::Vector{Vector}
end

Base.show(io::IO, m::AnimalModel) = print(io, "AnimalModel: ", length(m.traits), " trait(s), ",
    length(m.y), " records, ", size(m.X, 2), " fixed and ",
    sum(size(r.Z, 2) for r in m.effects; init = 0), " random equations")

"""
    animal_model(data; traits, fixed = Symbol[], covariates = Symbol[],
                 random = Pair[], ped = nothing, genomic = nothing, id = :id,
                 sire = :sire, dam = :dam, groups = nothing,
                 group_variance = nothing, R0) -> AnimalModel

Build a linear mixed model from a table of records, without forming the
design matrices by hand:

```math
\\mathbf{y} = \\mathbf{Xb} + \\sum_k \\mathbf{Z}_k\\mathbf{u}_k + \\mathbf{e},
\\quad \\operatorname{var}(\\mathbf{u}_k) = \\mathbf{G}_{0k} \\otimes \\mathbf{K}_k,
\\quad \\operatorname{var}(\\mathbf{e}_i) = \\mathbf{R}_0[S_i, S_i],
```

where ``S_i`` are the traits recorded in row ``i`` of `data`. The result
goes to [`blup`](@ref), [`mme`](@ref) and [`reml`](@ref).

# Arguments
- `data`: any Tables.jl table, one row per record (repeated records of
  an animal are separate rows).
- `traits`: a column name, or a vector of them. A trait value that is
  `missing` or `NaN` is a missing record of that trait only.
- `fixed`: categorical fixed effects (column names), the same for every
  trait, or a `Dict` (or vector of pairs) `trait => columns`. Every trait
  has its own mean; the levels of a factor are those found among the
  records of the trait, sorted, and the first is the reference level,
  set to zero. Records of a trait with a `missing` fixed-effect value are
  dropped from that trait.
- `covariates`: numeric columns fitted as linear regressions within
  trait; given as `fixed`.
- `random`: a vector of `term => G0`, `term => (K, G0)` or
  `term => (K, G0, traits)`.
  - `term` is a column name, or a tuple of columns whose values index the
    same levels, e.g. `(:id, :dam)` for correlated direct and maternal
    genetic effects. A `missing` value gives no contribution for that
    record (e.g. an unknown dam).
  - `K` is `:I` (the default; levels independent, levels = the sorted
    values found in the records of the term's traits), `:A` (numerator relationships from
    `ped`; levels = the animals of the pedigree), `:H` (single step: the
    pedigree combined with the genomic relationships of `genomic`; levels
    = the animals of the pedigree), or `(Kinv, labels)`, a
    `q × q` ``\\mathbf{K}^{-1}`` (e.g. ``\\mathbf{G}^{-1}``,
    ``\\mathbf{H}^{-1}``) whose rows belong to the animals `labels`.
  - `G0` is the covariance matrix among the components of the term,
    ordered column-major: `(column 1, trait 1), (column 1, trait 2), …,
    (column 2, trait 1), …`. With one trait and one column it may be a
    number.
  - `traits` (a trait name or a vector of them) restricts the term to
    those traits: records of other traits get no contribution from it,
    and `G0` covers only the listed traits, in the order given, e.g.
    `:dam => (:A, 5.0, :ww)` for a maternal effect on weaning weight
    only. Without it the term covers every trait.
- `ped`: the pedigree, a table with columns `id`, `sire` and `dam`
  holding labels of the same type as the table (unknown parents `0`,
  `""`, `"0"`, `missing` or `nothing`). It is recoded by
  `RelationshipMatrices.renumber`, which adds parents without a row as
  founders, and ``\\mathbf{A}^{-1}`` comes from `RelationshipMatrices.ainv`.
- `genomic`: the genotyped animals for `K = :H`, a `NamedTuple` with
  - `ids`: their labels, all in `ped`;
  - either `G`, their genomic relationship matrix (rows in the order of
    `ids`), or `gt` and `p`, the `nlc × n₂` dosages (`Int8`, columns in the
    order of `ids`) and base allele frequencies, from which ``\\mathbf{G}``
    is made by `RelationshipMatrices.grm` (options `method`, `maf`, `loci`);
  - optionally `delta`, `tau`, `omega`, `tune` and `core` (labels of the
    core animals, a subset of `ids`), passed to `RelationshipMatrices.hinv`:
    ``\\mathbf{H}^{-1} = \\mathbf{A}^{-1} + \\operatorname{diag}(0,
    \\tau\\mathbf{G}^{*-1} - \\omega\\mathbf{A}_{22}^{-1})``,
    ``\\mathbf{G}^* = (1-\\delta)\\mathbf{G} + \\delta\\mathbf{A}_{22}``. With
    `gt` and `core`, `RelationshipMatrices.hinv_apy` computes the APY
    inverse without any ``n_2 \\times n_2`` matrix;
  - optionally `operator = true` (with `gt`, `p` and `core`): ``\\mathbf{H}^{-1}``
    is kept matrix-free, as `RelationshipMatrices.hinv_apy_operator`
    (option `diag`, `:approx` or `:exact`), without the
    ``n_c^2 + 2n_cn_n`` nonzeros of the APY block. [`mme`](@ref) then
    returns an [`MMEOperator`](@ref) and [`blup`](@ref) solves it by PCG;
    `blup(m; pev = true)` and [`reml`](@ref) need the explicit matrix.
- `groups`: labels of unknown parent groups (Quaas and Pollak 1981;
  Westell et al. 1988). A sire or dam in `ped` whose label is in
  `groups` is that group instead of an animal; a label may not be both.
  Every term with `K = :A` then uses the QP-transformed
  ``\\mathbf{A}^{-1}`` of `RelationshipMatrices.ainv_upg`, with the
  group equations after those of the animals, so its animal solutions
  are total breeding values ``\\mathbf{Q}\\hat{\\mathbf{g}} +
  \\hat{\\mathbf{a}}^*``. The groups are fixed effects: each needs records
  on its descendants, else an `ArgumentError`. Groups confounded with
  the fixed effects and the later groups are set to zero, as reference
  levels (the first of a confounded set, as the first level of a fixed
  factor). When every unknown parent is grouped, the rows of
  ``\\mathbf{Q}`` sum to 1, so the groups are confounded with the mean and
  the first group is set to zero (as in Mrode's Example 4.4). Not with `K = :H` (use
  metafounders), [`reml`](@ref) or `blup(m; pev = true)`.
- `group_variance`: a positive ``\\gamma`` makes the groups random with
  ``\\operatorname{var}(\\mathbf{g}) = \\gamma\\mathbf{G}_0`` (adds
  ``\\mathbf{I}/\\gamma`` to the group block of ``\\mathbf{K}^{-1}``),
  which also keeps groups without informative records estimable.
- `R0`: residual (co)variance matrix among traits (a number for one
  trait).

`id`, `sire` and `dam` name the pedigree columns. The starting values in
`G0` and `R0` are the covariances used by [`blup`](@ref) and the
starting point of [`reml`](@ref); `animal_model(m, r)` puts the REML
estimates `r` into the model.

Not covered: random regressions and heterogeneous residual classes,
which still need [`RandomEffect`](@ref) and [`mme`](@ref) directly.

# Examples
```julia
m = animal_model(df; traits = [:wwg, :pwg], fixed = [:herd, :sex],
                 random = [:id => (:A, G0)], ped = ped, R0 = R0)
r = reml(m)
est = blup(animal_model(m, r))
est.random[1]      # EBV of every animal of the pedigree, one column per trait
```
"""
function animal_model(data; traits, fixed = Symbol[], covariates = Symbol[],
                      random = Pair[], ped = nothing, genomic = nothing, id = :id,
                      sire = :sire, dam = :dam, groups = nothing, group_variance = nothing, R0)
    df = DataFrame(data; copycols = false)
    trts = traits isa AbstractVector ? Symbol.(traits) : [Symbol(traits)]
    T = length(trts)
    T > 0 || throw(ArgumentError("give at least one trait"))
    allunique(trts) || throw(ArgumentError("a trait is listed twice"))
    fx = _per_trait(fixed, trts, "fixed")
    cv = _per_trait(covariates, trts, "covariates")
    for c in unique(vcat(trts, fx..., cv...))
        hasproperty(df, c) || throw(ArgumentError("the table has no column $c"))
    end
    R = R0 isa Real ? fill(Float64(R0), 1, 1) : Matrix{Float64}(R0)
    size(R) == (T, T) || throw(DimensionMismatch("R0 must be $T × $T"))

    # records: trait-major, rows of the table with the trait and its fixed effects known
    n = nrow(df)
    obs = falses(n, T)
    for (t, c) in enumerate(trts)
        col = df[!, c]
        need = [df[!, f] for f in vcat(fx[t], cv[t])]
        for i = 1:n
            v = col[i]
            _isknown(v) || continue
            v isa Real || throw(ArgumentError("trait $c has a non-numeric value $(repr(v))"))
            all(x -> !ismissing(x[i]), need) || continue
            obs[i, t] = true
        end
        any(view(obs, :, t)) || throw(ArgumentError("trait $c has no usable record"))
    end
    row = [i for t = 1:T for i = 1:n if obs[i, t]]
    trait = [t for t = 1:T for i = 1:n if obs[i, t]]
    ycols = [df[!, c] for c in trts]
    y = Float64[ycols[t][i] for (i, t) in zip(row, trait)]
    nobs = length(y)

    # fixed effects
    I_, J_, V_ = Int[], Int[], Float64[]
    ftab = DataFrame(trait = Symbol[], term = Symbol[], level = Any[], column = Int[])
    p = 0
    for t = 1:T
        recs = findall(==(t), trait)
        p += 1
        push!(ftab, (trts[t], :mean, missing, p))
        append!(I_, recs), append!(J_, fill(p, length(recs))), append!(V_, ones(length(recs)))
        for f in fx[t]
            vals = df[row[recs], f]
            lv = sort(unique(vals))
            push!(ftab, (trts[t], f, lv[1], 0))
            col = Dict(l => p + j - 1 for (j, l) in enumerate(lv) if j > 1)
            for (k, v) in zip(recs, vals)
                j = get(col, v, 0)
                j == 0 && continue
                push!(I_, k), push!(J_, j), push!(V_, 1.0)
            end
            for j = 2:length(lv)
                push!(ftab, (trts[t], f, lv[j], p + j - 1))
            end
            p += length(lv) - 1
        end
        for c in cv[t]
            p += 1
            push!(ftab, (trts[t], c, missing, p))
            vals = df[!, c]
            for k in recs
                v = vals[row[k]]
                v isa Real || throw(ArgumentError("covariate $c has a non-numeric value $(repr(v))"))
                push!(I_, k), push!(J_, p), push!(V_, Float64(v))
            end
        end
    end
    X = sparse(I_, J_, V_, nobs, p)
    rk = rank(qr(X))
    rk == p || throw(ArgumentError("the fixed effects are confounded: X has rank $rk " *
                                   "for $p columns (empty subclasses or collinear factors)"))

    # pedigree
    _usesK(K) = any(s -> s isa Pair && s.second isa Tuple && first(s.second) === K, random)
    glabels = groups === nothing ? nothing : collect(groups)
    if glabels !== nothing
        isempty(glabels) && throw(ArgumentError("groups is empty; omit it for no unknown parent groups"))
        allunique(glabels) || throw(ArgumentError("a group label is listed twice"))
        ped === nothing && throw(ArgumentError("unknown parent groups need a pedigree `ped`"))
        _usesK(:A) || throw(ArgumentError("unknown parent groups enter random terms with K = :A; there is none"))
        _usesK(:H) && throw(ArgumentError("unknown parent groups are not supported with K = :H; " *
                                          "use metafounders (RelationshipMatrices.hinv with Γ)"))
    elseif group_variance !== nothing
        throw(ArgumentError("group_variance needs unknown parent groups `groups`"))
    end
    if group_variance !== nothing
        group_variance isa Real && group_variance > 0 ||
            throw(ArgumentError("group_variance must be a positive number"))
    end
    pedmap = nothing
    gsire = gdam = nothing
    if ped !== nothing
        P = DataFrame(ped; copycols = false)
        for c in (id, sire, dam)
            hasproperty(P, c) || throw(ArgumentError("the pedigree has no column $c"))
        end
        if glabels === nothing
            r = RelationshipMatrices.renumber(P[!, id], P[!, sire], P[!, dam])
        else
            gindex = Dict(l => g for (g, l) in enumerate(glabels))
            for l in P[!, id]
                haskey(gindex, l) && throw(ArgumentError("$(repr(l)) is both an animal and a group"))
            end
            r = RelationshipMatrices.renumber(P[!, id], P[!, sire], P[!, dam];
                                              unknown = x -> haskey(gindex, x) || _unknown_label(x))
            # parents coded for `ainv_upg`: animals > 0, group g as -g, ungrouped 0
            gsire, gdam = Vector{Int}(r.sire), Vector{Int}(r.dam)
            for (l, sl, dl) in zip(P[!, id], P[!, sire], P[!, dam])
                a = r.index[l]
                haskey(gindex, sl) && (gsire[a] = -gindex[sl])
                haskey(gindex, dl) && (gdam[a] = -gindex[dl])
            end
        end
        pedmap = (labels = r.id, index = r.index, sire = r.sire, dam = r.dam)
    end
    Ainv = nothing
    if _usesK(:A)
        pedmap === nothing && throw(ArgumentError("K = :A needs a pedigree `ped`"))
        Ainv = glabels === nothing ? SparseMatrixCSC{Float64,Int}(ainv(pedmap.sire, pedmap.dam)) :
               _ainv_groups(gsire, gdam, length(glabels), group_variance)
    end
    Hinv = nothing
    if _usesK(:H)
        pedmap === nothing && throw(ArgumentError("K = :H needs a pedigree `ped`"))
        genomic === nothing && throw(ArgumentError("K = :H needs the genotyped animals `genomic`"))
        Hinv = _hinv(pedmap, genomic)
    end

    # random effects
    effects = RandomEffect[]
    levels = Vector[]
    comps = Vector{String}[]
    ngroups = Int[]
    glevels = Vector[]
    for spec in random
        spec isa Pair || throw(ArgumentError(
            "a random term is `term => G0`, `term => (K, G0)` or `term => (K, G0, traits)`"))
        cols = spec.first isa Tuple ? Symbol.(collect(spec.first)) : [Symbol(spec.first)]
        sp = spec.second isa Tuple ? spec.second : (:I, spec.second)
        length(sp) in (2, 3) || throw(ArgumentError(
            "a random term is `term => G0`, `term => (K, G0)` or `term => (K, G0, traits)`"))
        K, G0 = sp[1], sp[2]
        # the traits of the term (indices into trts), all by default
        tt = if length(sp) == 3
            ts = sp[3] isa AbstractVector ? Symbol.(sp[3]) : [Symbol(sp[3])]
            isempty(ts) && throw(ArgumentError("the traits of $(Tuple(cols)) are empty"))
            allunique(ts) || throw(ArgumentError("a trait of $(Tuple(cols)) is listed twice"))
            for t in ts
                t in trts || throw(ArgumentError("$t, a trait of $(Tuple(cols)), is not among the traits"))
            end
            [findfirst(==(t), trts) for t in ts]
        else
            collect(1:T)
        end
        for c in cols
            hasproperty(df, c) || throw(ArgumentError("the table has no column $c"))
        end
        m = length(cols) * length(tt)
        G = G0 isa Real ? fill(Float64(G0), 1, 1) : Matrix{Float64}(G0)
        size(G) == (m, m) || throw(DimensionMismatch(
            "G0 of $(Tuple(cols)) must be $m × $m ($(length(cols)) column(s) × " *
            "$(length(tt)) trait(s))"))
        if K === :I
            trow = [row[k] for k = 1:nobs if trait[k] in tt]   # the records of the term's traits
            lv = sort(unique(v for c in cols for v in df[trow, c] if !ismissing(v)))
            index = Dict(l => j for (j, l) in enumerate(lv))
            Kinv = I
        elseif K === :A
            lv, index, Kinv = pedmap.labels, pedmap.index, Ainv
            glabels === nothing || (lv = vcat(lv, glabels))
        elseif K === :H
            lv, index, Kinv = pedmap.labels, pedmap.index, Hinv
        elseif K isa Tuple && length(K) == 2
            Kinv, lv = K
            size(Kinv) == (length(lv), length(lv)) ||
                throw(DimensionMismatch("Kinv must be $(length(lv)) × $(length(lv)), one row per label"))
            index = Dict(l => j for (j, l) in enumerate(lv))
            length(index) == length(lv) || throw(ArgumentError("duplicated labels of Kinv"))
        else
            throw(ArgumentError("K must be :I, :A, :H or (Kinv, labels); got $(repr(K))"))
        end
        q = length(lv)
        Zs = SparseMatrixCSC{Float64,Int}[]
        names = String[]
        for c in cols
            vc = df[!, c]
            lvl = map(1:nobs) do k
                trait[k] in tt || return 0           # a record of a trait outside the term
                v = vc[row[k]]
                ismissing(v) && return 0
                j = get(index, v, 0)
                j == 0 && throw(ArgumentError("$(repr(v)) in column $c is not a level of its " *
                                              (K in (:A, :H) ? "pedigree" : "Kinv")))
                j
            end
            for t in tt
                push!(Zs, incidence([trait[k] == t ? lvl[k] : 0 for k = 1:nobs], q))
                push!(names, string(c, "_", trts[t]))
            end
        end
        ng = K === :A && glabels !== nothing ? length(glabels) : 0
        if ng > 0 && group_variance === nothing
            keep = _fixed_groups(X, Zs, gsire, gdam, glabels)
            Kinv = Kinv[keep, keep]
            Zs = [Z[:, keep] for Z in Zs]
            lv = lv[keep]
        end
        push!(effects, RandomEffect(Zs, Kinv, G; name = join(cols, "+")))
        push!(levels, collect(lv))
        push!(comps, names)
        push!(ngroups, length(lv) - (ng > 0 ? length(pedmap.labels) : length(lv)))
        push!(glevels, ng > 0 ? copy(glabels) : [])
    end

    res = T == 1 ? Homogeneous(R[1, 1]) : MultiTrait(trait, row, R)
    AnimalModel(y, X, effects, res, trts, row, trait, ftab, levels, comps, ngroups, glevels)
end

# Fixed groups: the equations to keep (animals, then groups). Each group
# needs records on its descendants. A group whose effect is confounded with
# the fixed effects and the groups after it (e.g. with the mean, when every
# unknown parent is grouped, since the rows of Q then sum to 1) is set to
# zero, as a reference level: the first groups of a confounded set, as the
# first level of a fixed factor.
function _fixed_groups(X, Zs, s, d, glabels)
    N, ng = length(s), length(glabels)
    Q = group_contributions((sire = s, dam = d))
    Q = size(Q, 2) < ng ? hcat(Q, zeros(N, ng - size(Q, 2))) : Q
    cols = [[sparse(Z[:, 1:N] * Q[:, g]) for Z in Zs] for g = 1:ng]
    for g = 1:ng
        all(c -> nnz(dropzeros(c)) == 0, cols[g]) && throw(ArgumentError(
            "group $(repr(glabels[g])) has no records on its descendants, so its effect is not " *
            "estimable as a fixed effect; drop it, merge it, or give group_variance"))
    end
    W, rk = X, size(X, 2)
    kept = Int[]
    for g = ng:-1:1
        Wg = hcat(W, cols[g]...)
        if rank(qr(Wg)) == rk + length(cols[g])
            W, rk = Wg, rk + length(cols[g])
            push!(kept, N + g)
        end
    end
    vcat(1:N, reverse(kept))
end

# An unknown parent, as `RelationshipMatrices.renumber` reads it by default.
_unknown_label(x) = ismissing(x) || x === nothing
_unknown_label(x::Integer) = x == 0
_unknown_label(x::AbstractString) = isempty(x) || x == "0"

# QP-transformed A⁻¹ with `ng` unknown parent groups (`ainv_upg`), padded to
# N + ng when the last groups have no offspring, and with (1/γ) I added to
# the group block for random groups, var(g) = γ G0.
function _ainv_groups(s, d, ng, γ)
    N = length(s)
    A = SparseMatrixCSC{Float64,Int}(ainv_upg((sire = s, dam = d)))
    if size(A, 1) < N + ng
        I_, J_, V_ = findnz(A)
        A = sparse(I_, J_, V_, N + ng, N + ng)
    end
    γ === nothing && return A
    A + sparse(N+1:N+ng, N+1:N+ng, fill(1 / Float64(γ), ng), N + ng, N + ng)
end

# H⁻¹ over the animals of the renumbered pedigree
function _hinv(pedmap, g)
    g isa NamedTuple || throw(ArgumentError("genomic must be a NamedTuple"))
    known = (:ids, :G, :gt, :p, :method, :maf, :loci, :delta, :tau, :omega, :tune, :core,
             :operator, :diag)
    for k in keys(g)
        k in known || throw(ArgumentError("unknown field $k of genomic; use $(join(known, ", "))"))
    end
    haskey(g, :ids) || throw(ArgumentError("genomic needs ids, the labels of the genotyped animals"))
    haskey(g, :gt) == haskey(g, :p) || throw(ArgumentError("genomic needs both gt and p together"))
    hasG, hasgt = haskey(g, :G), haskey(g, :gt)
    hasG != hasgt || throw(ArgumentError("genomic needs either G, or gt and p"))
    pos = map(g.ids) do l
        k = get(pedmap.index, l, 0)
        k == 0 && throw(ArgumentError("genotyped animal $(repr(l)) is not in the pedigree"))
        Int(k)
    end
    allunique(pos) || throw(ArgumentError("a genotyped animal is listed twice"))
    hkw = (; (k => g[k] for k in (:delta, :tau, :omega, :tune) if haskey(g, k))...)
    gkw = (; (k => g[k] for k in (:method, :maf, :loci) if haskey(g, k))...)
    !(hasG && !isempty(gkw)) || throw(ArgumentError("method, maf and loci apply only with gt and p, not G"))
    core = nothing
    if haskey(g, :core)
        at = Dict(l => k for (k, l) in enumerate(g.ids))
        core = map(g.core) do l
            k = get(at, l, 0)
            k == 0 && throw(ArgumentError("core animal $(repr(l)) is not among the genotyped ids"))
            k
        end
        allunique(core) || throw(ArgumentError("a core animal is listed twice"))
    end
    op = haskey(g, :operator) && g.operator
    op && !(hasgt && core !== nothing) &&
        throw(ArgumentError("operator = true needs gt, p and core (the matrix-free H⁻¹ is the APY one)"))
    haskey(g, :diag) && !op && throw(ArgumentError("diag applies only with operator = true"))
    ped = (sire = pedmap.sire, dam = pedmap.dam)
    op && return hinv_apy_operator(ped, g.gt, g.p, pos, core; gkw..., hkw...,
                                   (haskey(g, :diag) ? (; diag = g.diag) : (;))...)
    H = if hasG
        hinv(ped, g.G, pos; core = core, hkw...)
    elseif core === nothing
        hinv(ped, grm(g.gt, g.p; gkw...), pos; hkw...)
    else
        hinv_apy(ped, g.gt, g.p, pos, core; gkw..., hkw...)
    end
    SparseMatrixCSC{Float64,Int}(H)
end

_isknown(v) = !(ismissing(v) || v === nothing || (v isa AbstractFloat && isnan(v)))

function _per_trait(spec, trts, what)
    _cols(x) = x isa AbstractVector ? Symbol.(x) : [Symbol(x)]
    if spec isa AbstractDict || (spec isa AbstractVector && !isempty(spec) && all(x -> x isa Pair, spec))
        d = Dict(Symbol(k) => _cols(v) for (k, v) in spec)
        for k in keys(d)
            k in trts || throw(ArgumentError("$what given for $k, which is not a trait"))
        end
        [get(d, t, Symbol[]) for t in trts]
    else
        c = _cols(spec)
        [c for _ in trts]
    end
end

"""
    animal_model(m::AnimalModel, r::REMLResult) -> AnimalModel

The model `m` with the covariance matrices estimated by
[`reml`](@ref)`(m)`.
"""
function animal_model(m::AnimalModel, r::REMLResult)
    length(r.G0) == length(m.effects) || throw(ArgumentError("r does not come from this model"))
    effects = RandomEffect[RandomEffect(e.Z, e.Kinv, copy(G), e.name) for (e, G) in zip(m.effects, r.G0)]
    res = m.residual isa Homogeneous ? Homogeneous(r.σ²e) :
          MultiTrait(m.trait, m.row, r.R0[1])
    AnimalModel(m.y, m.X, effects, res, m.traits, m.row, m.trait, m.fixed, m.levels, m.components,
                m.ngroups, m.grouplevels)
end

"""
    mme(m::AnimalModel) -> MME

The mixed-model equations of `m` at its current covariances: scaled by
``\\sigma^2_e`` for one trait, with the block-diagonal ``\\mathbf{R}^{-1}``
of the residual groups for several.
"""
function mme(m::AnimalModel)
    effs = [e for e in m.effects]
    m.residual isa Homogeneous && return mme(m.y, m.X, effs; σ²e = m.residual.σ²)
    mme(m.y, m.X, effs; Rinv = _rinv(m.residual))
end

# R⁻¹ of a MultiTrait structure with one class: block (R₀[S,S])⁻¹ per group
function _rinv(r::MultiTrait)
    length(r.R0) == 1 || throw(ArgumentError("heterogeneous residual classes are not supported here"))
    R0 = r.R0[1]
    groups = Dict{Int,Vector{Int}}()
    for (k, g) in enumerate(r.group)
        push!(get!(groups, g, Int[]), k)
    end
    cache = Dict{Vector{Int},Matrix{Float64}}()
    I_, J_, V_ = Int[], Int[], Float64[]
    for ks in values(groups)
        S = r.trait[ks]
        Ri = get!(() -> inv(Symmetric(R0[S, S])), cache, S)
        for (b, kb) in enumerate(ks), (a, ka) in enumerate(ks)
            push!(I_, ka), push!(J_, kb), push!(V_, Ri[a, b])
        end
    end
    n = length(r.trait)
    sparse(I_, J_, V_, n, n)
end

"""
    reml(m::AnimalModel; kw...) -> REMLResult

[`reml`](@ref) of the model `m`, started at its covariances; keywords
are passed on. Put the estimates into the model with
`animal_model(m, r)`.
"""
function reml(m::AnimalModel; kw...)
    any(>(0), m.ngroups) && throw(ArgumentError(
        "reml with unknown parent groups is not supported; estimate the covariances without groups"))
    reml(m.y, m.X, [e for e in m.effects]; residual = m.residual, kw...)
end

"""
    blup(m::AnimalModel; pev = false, kw...) -> (fixed, random, solutions, groups)

Solve the mixed-model equations of `m` at its covariances (keywords go to
[`solve_mme`](@ref)) and return the estimates as tables:

- `fixed`: a `DataFrame` with columns `trait`, `term`, `level` and
  `estimate` (reference levels have `0.0`; the mean of a trait is the
  expectation of the reference subclass at covariates `0`);
- `random`: one `DataFrame` per random effect, a column `level` (the
  labels) and one column per component (`"<column>_<trait>"`); with
  `pev = true`, also `"pev_<column>_<trait>"`, the prediction-error
  variances from the selected inverse of the coefficient matrix;
- `solutions`: the solution vector of [`mme`](@ref)`(m)`;
- `groups`: one `DataFrame` per random effect, as `random`, with the
  solutions of its unknown parent groups, `0.0` for a group set to zero
  as a reference level (no rows without groups).
"""
function blup(m::AnimalModel; pev::Bool = false, kw...)
    pev && any(_isop, m.effects) && throw(ArgumentError(
        "pev = true needs every Kinv as a matrix; build the model without operator = true"))
    pev && any(>(0), m.ngroups) && throw(ArgumentError(
        "pev = true is not supported with unknown parent groups"))
    M = mme(m)
    x = solve_mme(M; kw...)
    b, us = solutions(M, x)
    fixed = select(m.fixed, :trait, :term, :level)
    fixed.estimate = [c == 0 ? 0.0 : b[c] for c in m.fixed.column]
    P = pev ? [Breeding.pev(M, k) for k in eachindex(m.effects)] : nothing
    random = map(eachindex(m.effects)) do k
        na = length(m.levels[k]) - m.ngroups[k]
        d = DataFrame(level = m.levels[k][1:na])
        for (j, c) in enumerate(m.components[k])
            d[!, c] = us[k][1:na, j]
        end
        if pev
            for (j, c) in enumerate(m.components[k])
                d[!, "pev_" * c] = P[k][:, j]
            end
        end
        d
    end
    groups = map(eachindex(m.effects)) do k
        na = length(m.levels[k]) - m.ngroups[k]
        at = Dict(l => na + j for (j, l) in enumerate(m.levels[k][na+1:end]))
        gl = m.grouplevels[k]
        d = DataFrame(level = gl)
        for (j, c) in enumerate(m.components[k])
            d[!, c] = [haskey(at, l) ? us[k][at[l], j] : 0.0 for l in gl]
        end
        d
    end
    (fixed = fixed, random = random, solutions = x, groups = groups)
end
