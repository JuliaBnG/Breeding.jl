"""
    gibbs_sweep!(x, C, r; scale = 1.0, skip = Int[], rng = Random.default_rng()) -> x

One round of single-site Gibbs sampling of the location parameters of
mixed-model equations ``Cx = r`` (Mrode Eqns 18.11–18.12): in equation
order, ``x_j`` is drawn from

```math
N\\big((r_j - \\textstyle\\sum_{k \\ne j} c_{jk}x_k)/c_{jj},\\ \\text{scale}/c_{jj}\\big),
```

using the newest values of all other parameters. `scale` is
``\\sigma^2_e`` when `C` are the equations multiplied by the residual
variance (Mrode's form), `1` for unscaled equations. Equations in `skip`
are left unchanged (constraints). `C` must be symmetric; row `j` is read
from column `j`.
"""
function gibbs_sweep!(
    x::AbstractVector,
    C::SparseMatrixCSC,
    r::AbstractVector;
    scale = 1.0,
    skip = Int[],
    rng::AbstractRNG = Random.default_rng(),
)
    rv, nz, cp = rowvals(C), nonzeros(C), C.colptr
    sk = falses(length(x))
    sk[skip] .= true
    @inbounds for j in eachindex(x)
        sk[j] && continue
        s = r[j]
        d = 0.0
        for p = cp[j]:(cp[j+1]-1)
            i = rv[p]
            i == j ? (d = nz[p]) : (s -= nz[p] * x[i])
        end
        x[j] = s / d + randn(rng) * sqrt(scale / d)
    end
    x
end

"""
    GibbsResult

Output of [`gibbs`](@ref) and [`gibbs_mt`](@ref): posterior means of
the location parameters `x`, of the residual (co)variance `R` and of the
random-effect covariance matrices `G0`; the saved samples of the
variance parameters (one column per saved round; residual first, then
the lower triangles of each `G0`; the chains one after another); the
number of saved samples (over all chains); and the draws in `chains` (a
[`SamplerChains`](@ref): the same variance parameters, named `R[i,j]` and
`G0[k][i,j]` (lower triangles), and `x[i]` for the location parameters in
`keep`).
"""
struct GibbsResult
    x::Vector{Float64}
    R::Matrix{Float64}
    G0::Vector{Matrix{Float64}}
    samples::Matrix{Float64}
    nsample::Int
    chains::SamplerChains
end

# Shared by gibbs and gibbs_mt: pool the per-chain results
# (xs, Rs, Gs, samples, nsave, D) into a GibbsResult.
function _gibbs_result(rs, pnames)
    ntot = sum(r[5] for r in rs)
    GibbsResult(
        sum(r[1] for r in rs) ./ ntot,
        sum(r[2] for r in rs) ./ ntot,
        [sum(r[3][k] for r in rs) ./ ntot for k in eachindex(rs[1][3])],
        reduce(hcat, [reduce(hcat, r[4]) for r in rs]),
        ntot,
        _chains([hcat(permutedims(reduce(hcat, r[4])), r[6]) for r in rs], pnames,
            [r[7] for r in rs]),
    )
end

function _mean_lines(X, effects, blocks, ms, Kis, p)
    Xd = Matrix{Float64}(X)
    F = qr(Xd, ColumnNorm())
    out = []
    for (k, r) in enumerate(effects)
        q = nlevels(r)
        kq = Vector(Kis[k] * ones(q))
        for j = 1:ms[k]
            cols = blocks[k][((j-1)*q+1):(j*q)]
            z1 = Vector(r.Z[:, ((j-1)*q+1):(j*q)] * ones(q))
            β = F \ z1
            push!(out, (k = k, j = j, cols = cols, db = -β, wd = z1 - Xd * β,
                kq = kq, s1 = sum(kq)))
        end
    end
    out
end

# Exact Gibbs draws of x + c·d along each line of `_mean_lines`: the
# conditional of c is normal with precision d'W'Wd/σ²e + (G⁻¹)ⱼⱼ 1'K⁻¹1
# and mean (d'W'e/σ²e − (G⁻¹)ⱼ· U'K⁻¹1)/precision; e is updated in place.
# Lines touching a constrained equation (`zero`) are skipped.
function _mean_moves!(rng, x, e, lines, G0, ve, blocks, ms, zero)
    for L in lines
        any(i -> i in zero, L.cols) && continue
        any(i -> i in zero && L.db[i] != 0, eachindex(L.db)) && continue
        Gi = inv(Symmetric(G0[L.k]))
        q = length(L.cols)
        U = reshape(view(x, blocks[L.k]), q, ms[L.k])
        pu = U' * L.kq                                    # U'K⁻¹1
        P = dot(L.wd, L.wd) / ve + Gi[L.j, L.j] * L.s1
        μ = (dot(L.wd, e) / ve - dot(view(Gi, L.j, :), pu)) / P
        c = μ + randn(rng) / sqrt(P)
        view(x, L.cols) .+= c
        x[1:length(L.db)] .+= c .* L.db
        e .-= c .* L.wd
    end
    e
end

_check_prior(prior, νt) =
    prior === :half_t ? (νt > 0 || throw(ArgumentError("νt must be positive")); true) :
    prior === :scaled_inv_chisq ? false :
    throw(ArgumentError("prior must be :scaled_inv_chisq or :half_t"))

# σ²e under σe ~ half-t(νt, A), through σ² | a ~ IG(ν/2, ν/a), a ~ IG(1/2, 1/A²)
# (Huang and Wand, 2013): a is redrawn from its conditional, then σ².
function _half_t_residual(rng, ve, ee, n, νt, A)
    a = (νt / ve + 1 / A^2) / rand(rng, Gamma((νt + 1) / 2))
    return (νt / a + ee / 2) / rand(rng, Gamma((νt + n) / 2))
end

# Parameter-expanded update of a random effect u = αξ with α ~ N(0, A²) and
# τ² ~ νt/χ²_νt, so that σ_u = |α|τ ~ half-t(νt, A) (Gelman, 2006): draw α
# given ξ = u/α by regressing the partial residual e + h on h/α (h = Zu),
# rescale u and e in place, then draw τ² given ξ. `quad` = u'K⁻¹u of the u
# passed in (before rescaling), so ξ'K⁻¹ξ = quad/α², over `q` levels;
# returns (α, τ²).
function _px_scale!(rng, u, e, h, α, ve, A, νt, quad, q)
    w = h ./ α
    r = e .+ h
    P = dot(w, w) / ve + 1 / A^2
    αnew = dot(w, r) / ve / P + randn(rng) / sqrt(P)
    c = αnew / α
    u .*= c
    e .= r .- c .* h
    τ² = (νt + quad / α^2) / rand(rng, Chisq(νt + q))
    return αnew, τ²
end

function _normal_loglik!(out, y, μ, v)
    c = -0.5 * log(2π * v)
    @inbounds for i in eachindex(y)
        out[i] = c - 0.5 * (y[i] - μ[i])^2 / v
    end
    out
end

_ppc_stats(rrep, ppc, μ, v) =
    isempty(ppc) ? Float64[] : (yr = μ .+ sqrt(v) .* randn(rrep, length(μ)); [Float64(f(yr)) for f in values(ppc)])

# draw from an inverse Wishart / scaled inverse χ² with sum-of-squares matrix S
function _riw(rng, df, S)
    if size(S, 1) == 1
        return fill(S[1, 1] / rand(rng, Chisq(df)), 1, 1)
    end
    Matrix(rand(rng, InverseWishart(df, Matrix(Symmetric(S)))))
end

"""
    gibbs(y, X, effects; σ²e, νe = -2, Se = 0.0, νu = nothing, Vu = nothing,
          zero = Int[], niter = 10_000, burnin = 1_000, thin = 1,
          estimate_variances = true, nchains = 1, keep = Int[],
          prior = :scaled_inv_chisq, νt = 1, Ae = nothing, Au = nothing,
          block_mean = false, save_loglik = false, ppc = (;),
          rng = Random.default_rng()) -> GibbsResult

Gibbs sampler for variance components and breeding values of the
univariate mixed model of [`mme`](@ref) (Wang et al., 1993; Sorensen and
Gianola, 2002; Mrode Section 18.2): flat priors on fixed effects,
``u_k | G_{0k} \\sim N(0, G_{0k} \\otimes K_k)``, and

- ``\\sigma^2_e | \\cdot \\sim (e'e + \\nu_e S_e)/\\chi^2_{n + \\nu_e}``;
- ``G_{0k} | \\cdot \\sim IW(\\nu_{uk} + q_k,\\ U_k'K_k^{-1}U_k + V_{uk})``,
  a scaled inverse χ² for single-component effects.

The defaults (`νe = -2`, `Se = 0`, `νu = -(m+1)`, `Vu = 0`) are the
uniform priors of Mrode's examples. Locations are sampled with
[`gibbs_sweep!`](@ref) on the MME, which are rebuilt from the
precomputed ``W'W`` and ``W'y`` at every round. Samples after `burnin`
are kept every `thin` rounds. With `estimate_variances = false` the
variances stay at their starting values, and the posterior means of the
location parameters converge to the BLUP solutions.

`nchains` chains are run on separate threads. With one, `rng` is used
directly, so a seeded call gives the same result as before `nchains`
existed; with more, each chain has its own `Xoshiro` stream seeded from
`rng`, and chains after the first start from overdispersed variances (the
starting values times a log-uniform factor in ``[1/4, 4]``) when
`estimate_variances` is `true`. Means and `samples` pool all chains; the
location parameters with indices in `keep` (into `[b; u₁; u₂; …]`) are
saved in `chains` too.

`prior = :half_t` replaces the priors on the variances by half-``t``
priors on the standard deviations, ``\\sigma_e \\sim t^+_{\\nu_t}(0, A_e)``
and ``\\sigma_{u_k} \\sim t^+_{\\nu_t}(0, A_{u_k})`` (`νt = 1`: half-Cauchy;
Gelman, 2006), for single-component effects only; the scales `Ae` and
`Au` (one per effect) must be given. Each ``\\sigma_{u_k}`` is sampled
with the parameter expansion ``u_k = \\alpha_k\\xi_k``, ``\\alpha_k \\sim
N(0, A_{u_k}^2)``, ``\\xi_k \\sim N(0, \\tau_k^2 K_k)``,
``\\tau^2_k \\sim \\nu_t/\\chi^2_{\\nu_t}`` (Gelman, 2006, §3.2; BDA3 §15.5),
which keeps the updates conjugate and lets the chain leave the region
near ``\\sigma^2_u = 0`` where the standard sampler sticks; ``\\sigma_e``
uses the auxiliary-variable form of Huang and Wand (2013).

Single-site sampling mixes slowly along the direction in which the
fixed effects and the mean of a random effect trade off (adding ``c`` to
every level of ``u_k`` and taking it from an intercept leaves ``Wx``
unchanged), and very slowly when ``\\sigma^2_u \\gg \\sigma^2_e``: the
chain then barely moves the random-effect mean, and the variance draws
lose about one degree of freedom (``\\sigma^2_u`` is under-estimated by a
factor near ``(q-1)/q``). `block_mean = true` adds, after each sweep and
for each effect and component, an exact Gibbs draw of ``c`` along the
direction ``(-\\beta, \\mathbf 1)``, with ``X\\beta`` the least-squares fit
of ``Z_k\\mathbf 1``. It costs ``O(n + q)`` per effect and round, and
changes the random stream, so seeded results differ from those without
it. Keep the fixed effects in `keep` and check their ESS to see whether
it is needed.

`save_loglik = true` saves ``\\log p(y_i | \\theta^{(s)})`` of every record
at every saved round in `chains.loglik` (``8n`` bytes per saved round and
chain), for [`waic`](@ref) and [`psis_loo`](@ref). `ppc`, a `NamedTuple`
of functions of a data vector, saves at every saved round each statistic
of a replicate ``y^{\\mathrm{rep}} \\sim N(Wx, \\sigma^2_e I)`` as
`ppc[name]`, for [`ppc_pvalues`](@ref). Neither changes the posterior
draws.
"""
function gibbs(
    y::AbstractVector,
    X::AbstractMatrix,
    effects::AbstractVector{<:RandomEffect};
    σ²e::Real,
    νe::Real = -2,
    Se::Real = 0.0,
    νu = nothing,
    Vu = nothing,
    zero = Int[],
    niter::Integer = 10_000,
    burnin::Integer = 1_000,
    thin::Integer = 1,
    estimate_variances::Bool = true,
    nchains::Integer = 1,
    keep::AbstractVector{<:Integer} = Int[],
    prior::Symbol = :scaled_inv_chisq,
    νt::Real = 1,
    Ae = nothing,
    Au = nothing,
    block_mean::Bool = false,
    save_loglik::Bool = false,
    ppc::NamedTuple = (;),
    rng::AbstractRNG = Random.default_rng(),
)
    _check_matrix_kinv(effects, "gibbs")
    n = length(y)
    yv = Vector{Float64}(y)
    W = SparseMatrixCSC{Float64,Int}(hcat(sparse(X), (r.Z for r in effects)...))
    WW, Wy = W'W, W'yv
    p = size(X, 2)
    blocks = UnitRange{Int}[]
    o = p
    for r in effects
        push!(blocks, (o+1):(o+size(r.Z, 2)))
        o += size(r.Z, 2)
    end
    ms = [ncomponents(r) for r in effects]
    νuv = νu === nothing ? [-(m + 1) for m in ms] : νu
    Vuv = Vu === nothing ? [zeros(m, m) for m in ms] : Vu
    Kis = [r.Kinv isa SparseMatrixCSC ? r.Kinv : sparse(r.Kinv) for r in effects]
    all(i -> 1 <= i <= size(W, 2), keep) ||
        throw(ArgumentError("keep must hold indices into the $(size(W, 2)) location parameters"))
    half = _check_prior(prior, νt)
    if half
        all(==(1), ms) ||
            throw(ArgumentError("prior = :half_t is for single-component effects only"))
        (Ae === nothing || Au === nothing || length(Au) != length(effects)) &&
            throw(ArgumentError("prior = :half_t needs the scales Ae and Au (one per effect)"))
        (Ae > 0 && all(>(0), Au)) || throw(ArgumentError("the half-t scales must be positive"))
    end
    nsv = max(niter - burnin, 0) ÷ thin
    # block_mean: per (effect, component), the column ranges of the levels,
    # the fixed-effect part -β of the direction, W·d, K⁻¹1 and 1'K⁻¹1
    lines = block_mean ? _mean_lines(X, effects, blocks, ms, Kis, p) : nothing
    function chain_run(rng, chain)
        od(v) = estimate_variances ? _overdisperse(rng, v, chain) : v
        G0 = [od(1.0) .* copy(r.G0) for r in effects]
        ve = od(Float64(σ²e))
        x = zeros(size(W, 2))
        nsave = 0
        xs = zeros(length(x))
        Rs = 0.0
        Gs = [zeros(m, m) for m in ms]
        samples = Vector{Float64}[]
        D = zeros(0, length(keep) + length(ppc))
        LL = zeros(nsv, save_loglik ? n : 0)
        rrep = _reprng(rng)
        α = ones(length(effects))                         # half-t: expansion
        τ² = half ? [G[1, 1] for G in G0] : Float64[]
        for it = 1:niter
            pen = blockdiag(
                spzeros(p, p),
                (kron(sparse(inv(Symmetric(G0[k]))), Kis[k]) for k in eachindex(effects))...,
            )
            C = WW ./ ve + pen
            gibbs_sweep!(x, C, Wy ./ ve; skip = zero, rng = rng)
            block_mean && _mean_moves!(rng, x, yv - W * x, lines, G0, ve, blocks, ms, zero)
            if estimate_variances && half
                e = yv - W * x
                ve = _half_t_residual(rng, ve, dot(e, e), n, νt, Ae)
                for (k, r) in enumerate(effects)
                    uk = view(x, blocks[k])
                    h = r.Z * uk
                    α[k], τ²[k] = _px_scale!(rng, uk, e, h, α[k], ve, Au[k], νt,
                        dot(uk, Kis[k] * uk), nlevels(r))
                    G0[k] = fill(α[k]^2 * τ²[k], 1, 1)
                end
            elseif estimate_variances
                e = yv - W * x
                ve = (dot(e, e) + νe * Se) / rand(rng, Chisq(n + νe))
                for (k, r) in enumerate(effects)
                    q = nlevels(r)
                    U = reshape(view(x, blocks[k]), q, ms[k])
                    S = U' * (Kis[k] * U) + Vuv[k]
                    G0[k] = _riw(rng, νuv[k] + q, S)
                end
            end
            if it > burnin && (it - burnin) % thin == 0
                nsave += 1
                xs .+= x
                Rs += ve
                Gs .+= G0
                push!(
                    samples,
                    [
                        ve;
                        reduce(vcat, [[G[i, j] for (i, j) in _vech(size(G, 1))] for G in G0])
                    ],
                )
                if save_loglik || !isempty(ppc)
                    μ = W * x
                    save_loglik && _normal_loglik!(view(LL, nsave, :), yv, μ, ve)
                    D = vcat(D, [x[keep]; _ppc_stats(rrep, ppc, μ, ve)]')
                else
                    D = vcat(D, x[keep]')
                end
            end
        end
        return (xs, fill(Rs, 1, 1), Gs, samples, nsave, D, LL)
    end
    rs = _run_chains(chain_run, rng, nchains)
    pnames = ["R[1,1]"; reduce(vcat, [["G0[$k][$i,$j]" for (i, j) in _vech(ms[k])] for k in eachindex(effects)]); ["x[$i]" for i in keep]; ["ppc[$s]" for s in keys(ppc)]]
    return _gibbs_result(rs, pnames)
end

"""
    gibbs_mt(Y, X, Z, Kinv; R0, G0, νe = -(t+1), Ve = 0, νu = -(t+1), Vu = 0,
             niter = 10_000, burnin = 1_000, thin = 1, estimate_variances = true,
             nchains = 1, keep = Int[], save_loglik = false,
             rng = Random.default_rng()) -> GibbsResult

Block Gibbs sampler for a multi-trait animal model with equal design
matrices (Jensen et al., 1994; Mrode Section 18.3):
``Y = XB + ZU + E``, rows of ``E`` ``\\sim N(0, R)``,
``\\operatorname{vec}(U) \\sim N(0, G \\otimes K)``. `Y` is `n × t` and may
contain `missing` or `NaN`; missing records are sampled from their
conditional distribution given the observed traits of the same record
(data augmentation) before each round.

Each round samples, for every fixed-effect level and every animal, the
`t` effects jointly (Eqns 18.23–18.24), then
``R \\sim IW(\\nu_e + n, E'E + V_e)`` and ``G \\sim IW(\\nu_u + q, U'K^{-1}U +
V_u)`` (Eqns 18.25–18.26). The defaults are uniform priors;
`estimate_variances = false` keeps `R0` and `G0` fixed. In the result,
`x` holds `vec([B; U])` (levels in rows, traits in columns). `nchains` and
`keep` (indices into `vec([B; U])`) are as in [`gibbs`](@ref).
`save_loglik = true` saves, for each record with at least one observed
trait (in record order), the log density of its observed traits,
``\\log N(y_{i,o} | \\mu_{i,o}, R_{oo})``.
"""
function gibbs_mt(
    Y::AbstractMatrix,
    X::AbstractMatrix,
    Z::AbstractMatrix,
    Kinv::AbstractMatrix;
    R0::AbstractMatrix,
    G0::AbstractMatrix,
    νe = nothing,
    Ve = nothing,
    νu = nothing,
    Vu = nothing,
    niter::Integer = 10_000,
    burnin::Integer = 1_000,
    thin::Integer = 1,
    estimate_variances::Bool = true,
    nchains::Integer = 1,
    keep::AbstractVector{<:Integer} = Int[],
    save_loglik::Bool = false,
    rng::AbstractRNG = Random.default_rng(),
)
    n, t = size(Y)
    miss = map(v -> ismissing(v) || (v isa AbstractFloat && isnan(v)), Y)
    Y0 = [miss[i, j] ? 0.0 : Float64(Y[i, j]) for i = 1:n, j = 1:t]
    Xs, Zs = sparse(Matrix{Float64}(X)), SparseMatrixCSC{Float64,Int}(Z)
    K = Kinv isa SparseMatrixCSC ? SparseMatrixCSC{Float64,Int}(Kinv) : sparse(Kinv)
    p, q = size(X, 2), size(Z, 2)
    νe_ = νe === nothing ? -(t + 1) : νe
    νu_ = νu === nothing ? -(t + 1) : νu
    Ve_ = Ve === nothing ? zeros(t, t) : Ve
    Vu_ = Vu === nothing ? zeros(t, t) : Vu
    all(i -> 1 <= i <= (p + q) * t, keep) ||
        throw(ArgumentError("keep must hold indices into vec([B; U]) (1:$((p + q) * t))"))
    nsv = max(niter - burnin, 0) ÷ thin
    obsrec = [i for i = 1:n if !all(view(miss, i, :))]
    function chain_run(rng, chain)
        od(v) = estimate_variances ? _overdisperse(rng, v, chain) : v
        R, G = od(1.0) .* Matrix{Float64}(R0), od(1.0) .* Matrix{Float64}(G0)
        B, U = zeros(p, t), zeros(q, t)
        Yc = copy(Y0)                                    # this chain's imputed records
        E = Yc - Xs * B - Zs * U                         # residuals (updated in place)
        xx = vec(sum(abs2, Xs; dims = 1))
        zz = vec(sum(abs2, Zs; dims = 1))
        nsave = 0
        xs = zeros((p + q) * t)
        Rs, Gs = zeros(t, t), zeros(t, t)
        samples = Vector{Float64}[]
        D = zeros(0, length(keep))
        LL = zeros(nsv, save_loglik ? length(obsrec) : 0)
        for it = 1:niter
            # data augmentation of missing records
            for i = 1:n
                any(view(miss, i, :)) || continue
                o, m = findall(.!miss[i, :]), findall(miss[i, :])
                μ = Yc[i, :] - E[i, :]                    # current fitted values
                cμ = μ[m]
                cV = R[m, m]
                if !isempty(o)
                    Kc = R[m, o] / R[o, o]
                    cμ = cμ + Kc * (Yc[i, o] - μ[o])
                    cV = cV - Kc * R[o, m]
                end
                new = cμ + cholesky(Symmetric(cV)).L * randn(rng, length(m))
                E[i, m] .+= new .- Yc[i, m]
                Yc[i, m] = new
            end
            Ri, Gi = inv(Symmetric(R)), inv(Symmetric(G))
            for k = 1:p                                   # fixed effects, Eqn 18.23
                rows, vals = rowvals(Xs)[nzrange(Xs, k)], nonzeros(Xs)[nzrange(Xs, k)]
                s = zeros(t)
                for (i, v) in zip(rows, vals)
                    @views s .+= v .* (E[i, :] .+ v .* B[k, :])
                end
                Fd = cholesky(Symmetric(xx[k] .* Ri))      # D = U'U; U⁻¹z ~ N(0, D⁻¹)
                new = Fd \ (Ri * s) + Fd.U \ randn(rng, t)
                for (i, v) in zip(rows, vals)
                    @views E[i, :] .-= v .* (new .- B[k, :])
                end
                B[k, :] = new
            end
            for j = 1:q                                   # animals, Eqn 18.24
                rows, vals = rowvals(Zs)[nzrange(Zs, j)], nonzeros(Zs)[nzrange(Zs, j)]
                s = zeros(t)
                for (i, v) in zip(rows, vals)
                    @views s .+= v .* (E[i, :] .+ v .* U[j, :])
                end
                off = zeros(t)
                kjj = 0.0
                for p_ in nzrange(K, j)
                    l = rowvals(K)[p_]
                    l == j ? (kjj = nonzeros(K)[p_]) : (off .+= nonzeros(K)[p_] .* U[l, :])
                end
                Fd = cholesky(Symmetric(zz[j] .* Ri + kjj .* Gi))
                new = Fd \ (Ri * s - Gi * off) + Fd.U \ randn(rng, t)
                for (i, v) in zip(rows, vals)
                    @views E[i, :] .-= v .* (new .- U[j, :])
                end
                U[j, :] = new
            end
            if estimate_variances
                R = _riw(rng, νe_ + n, E'E + Ve_)           # Eqn 18.25
                G = _riw(rng, νu_ + q, U' * (K * U) + Vu_)  # Eqn 18.26
            end
            if it > burnin && (it - burnin) % thin == 0
                nsave += 1
                xs .+= vec([B; U])
                Rs .+= R
                Gs .+= G
                push!(
                    samples,
                    [[R[i, j] for (i, j) in _vech(t)]; [G[i, j] for (i, j) in _vech(t)]],
                )
                D = vcat(D, vec([B; U])[keep]')
                save_loglik && _mt_loglik!(view(LL, nsave, :), E, miss, obsrec, R)
            end
        end
        return (xs, Rs, [Gs], samples, nsave, D, LL)
    end
    rs = _run_chains(chain_run, rng, nchains)
    pnames = [["R[$i,$j]" for (i, j) in _vech(t)]; ["G0[1][$i,$j]" for (i, j) in _vech(t)]; ["x[$i]" for i in keep]]
    return _gibbs_result(rs, pnames)
end

# log N(e_io | 0, R_oo) of each record in `obsrec` (observed traits o).
function _mt_loglik!(out, E, miss, obsrec, R)
    cache = Dict{BitVector,Tuple{Vector{Int},Cholesky{Float64,Matrix{Float64}}}}()
    for (t, i) in enumerate(obsrec)
        pat = BitVector(view(miss, i, :))
        o, F = get!(cache, pat) do
            o = findall(.!pat)
            (o, cholesky(Symmetric(R[o, o])))
        end
        z = F.L \ E[i, o]
        out[t] = -0.5 * (length(o) * log(2π) + logdet(F) + dot(z, z))
    end
    out
end
