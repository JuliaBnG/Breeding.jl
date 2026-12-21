"""
    ThresholdGibbsResult

Output of [`gibbs_threshold`](@ref): posterior means of the location
parameters `x` (`[b; u₁; u₂; …]`), of the thresholds `t` (all ``m-1`` of
them, `t[1] = 0` fixed) and of the random-effect covariance matrices
`G0`; the saved samples of the free parameters (one column per saved
round; thresholds `t[2:m-1]` first, then the lower triangles of each
`G0`; the chains one after another); the number of saved samples (over
all chains); the acceptance rate of the threshold Metropolis–Hastings
step after burn-in (`NaN` for a binary trait); and the draws in `chains`
(a [`SamplerChains`](@ref): the same parameters, named `t[k]` and
`G0[k][i,j]`, and `x[i]` for the location parameters in `keep`).
"""
struct ThresholdGibbsResult
    x::Vector{Float64}
    t::Vector{Float64}
    G0::Vector{Matrix{Float64}}
    samples::Matrix{Float64}
    nsample::Int
    acceptance::Float64
    chains::SamplerChains
end

# z ~ N(0, 1) truncated to [a, ∞) (Robert, 1995): rejection from N(0, 1)
# for a ≤ 0.45, otherwise from the optimal translated exponential.
function _rtnorm_lower(rng, a)
    if a <= 0.45
        while true
            z = randn(rng)
            z >= a && return z
        end
    end
    α = (a + sqrt(a^2 + 4)) / 2
    while true
        z = a + randexp(rng) / α
        rand(rng) <= exp(-(z - α)^2 / 2) && return z
    end
end

# l ~ N(μ, 1) truncated to (a, b]
function _rtnorm(rng, μ, a, b)
    isinf(b) && return μ + _rtnorm_lower(rng, a - μ)
    isinf(a) && return μ - _rtnorm_lower(rng, μ - b)
    return μ + rand(rng, truncated(Normal(), a - μ, b - μ))
end

# log P(t_{k-1} < l ≤ t_k) for l ~ N(η, 1); tt = [-Inf; t; Inf], category k
function _logpcat(tt, k, η)
    lo, hi = tt[k] - η, tt[k+1] - η
    isinf(hi) && return logccdf(Normal(), lo)
    isinf(lo) && return logcdf(Normal(), hi)
    return lo > 0 ? logdiffcdf(Normal(), -lo, -hi) : logdiffcdf(Normal(), hi, lo)
end

# nzval positions of the entries of `M` (pattern ⊆ pattern of `T`) in `T`
function _nzpos(M::SparseMatrixCSC, T::SparseMatrixCSC)
    pos = Vector{Int}(undef, nnz(M))
    rt = rowvals(T)
    for j in 1:size(M, 2)
        pt = T.colptr[j]
        for p in nzrange(M, j)
            r = rowvals(M)[p]
            while rt[pt] != r
                pt += 1
            end
            pos[p] = pt
        end
    end
    pos
end

"""
    gibbs_threshold(y, X, effects; νu, Vu = nothing, t0 = nothing,
                    niter = 20_000, burnin = 5_000, thin = 5,
                    estimate_variances = true, nchains = 1, keep = Int[],
                    threshold_sd = 0.1, save_loglik = false,
                    rng = Random.default_rng()) -> ThresholdGibbsResult

Gibbs sampler for the probit threshold model of a binary or ordered
categorical trait (Albert and Chib, 1993; Sorensen, Andersen, Gianola
and Korsgaard, 1995): the liability ``\\ell = Xb + \\sum_k Z_k u_k + e``,
``e \\sim N(0, I)``, ``u_k \\sim N(0, G_{0k} \\otimes K_k)``, and record ``i``
is in category ``y_i = c`` when ``t_{c-1} < \\ell_i \\le t_c``
(``t_0 = -\\infty``, ``t_m = \\infty``). The residual variance of the
liability is 1 and ``t_1 = 0``; `X` must therefore have full column rank
and contain the intercept in its column space. `y` holds categories
`1:m` (each one observed) or `Bool`s (`false` → 1, `true` → 2).

Priors: flat on `b`; ``G_{0k} \\sim IW(\\nu_{uk}, V_{uk})``, so that
``G_{0k} | \\cdot \\sim IW(\\nu_{uk} + q_k,\\ U_k'K_k^{-1}U_k + V_{uk})``, as in
[`gibbs`](@ref); for one component this is
``\\sigma^2_u \\sim (u'K^{-1}u + V_u)/\\chi^2_{q + \\nu_u}``, i.e. the scaled
inverse χ² prior with `ν = νu` and scale `S = Vu/νu` (MCMCglmm's
`G = list(V = S, nu = ν)`). `νu` (one value per effect) has no default
and must be given whenever `effects` is not empty; `Vu` defaults to
`νu·I` (scale ``S = I`` on the liability scale).

The posterior of a liability-scale variance is improper unless the prior
is strong enough. With the flat prior on `b`, scaling ``b``, ``u`` and the
free thresholds by ``\\sigma_u`` shows that the integrated likelihood grows
like ``(\\sigma^2_u)^{(p + m - 2)/2}`` as ``\\sigma^2_u \\to \\infty``
(``p`` = rank of `X`, ``m`` categories). So for a one-component effect,
the posterior of ``\\sigma^2_u`` is proper only if ``\\nu_u > p + m - 2``. It
has a finite mean only if ``\\nu_u > p + m``, and a finite variance only if
``\\nu_u > p + m + 2``. This bound was checked numerically for binary traits;
the corresponding bound for multi-component effects is not established.
A one-component effect with ``\\nu_u \\le p + m - 2`` gets a warning
(unless `estimate_variances = false`).
With one binary record per animal the data say little about
``\\sigma^2_u``, so a prior strong enough for propriety also has a large
influence. State the prior, and vary it, when reporting results.

Each round
1. updates the thresholds `t[2:m-1]` and the liabilities jointly (for
   ``m \\ge 3``; Cowles, 1996): each ``t_k`` is proposed from a normal
   centred at its current value with sd `threshold_sd`, truncated to keep
   the order, and accepted with the Metropolis–Hastings ratio of the
   likelihood of the categories given ``Xb + Zu`` (liabilities integrated
   out); `threshold_sd` is tuned during burn-in towards an acceptance of
   about 0.35 and then kept fixed;
2. draws each liability from ``N(x_i'b + z_i'u, 1)`` truncated to its
   category;
3. draws ``(b, u)`` jointly from ``N(C^{-1}W'\\ell, C^{-1})``,
   ``C = W'W + \\operatorname{blockdiag}(0, G_{01}^{-1} \\otimes K_1^{-1}, …)``,
   by a sparse Cholesky factorization whose symbolic analysis is done
   once;
4. draws each ``G_{0k}`` from its inverse Wishart (unless
   `estimate_variances = false`).

Drawing ``(b, u)`` jointly avoids the slow mixing of single-site
sampling along the intercept–random-mean direction; liabilities make the
liability-scale variances mix more slowly than in a Gaussian model, so
check the ESS of `G0[k][i,j]` with [`chain_summary`](@ref).

`nchains`, `keep` and `rng` are as in [`gibbs`](@ref): several chains run
on separate threads with their own streams, and chains after the first
start from overdispersed variances. `t0` gives starting thresholds
(`t0[1] = 0`); by default they are the probits of the cumulative
category proportions, shifted so that ``t_1 = 0``. `save_loglik = true`
saves ``\\log P(y_i | b, u, t)`` of every record at every saved round in
`chains.loglik`, for [`waic`](@ref) and [`psis_loo`](@ref).
"""
function gibbs_threshold(
    y::AbstractVector,
    X::AbstractMatrix,
    effects::AbstractVector{<:RandomEffect};
    νu = nothing,                     # required when effects is not empty
    Vu = nothing,
    t0 = nothing,
    niter::Integer = 20_000,
    burnin::Integer = 5_000,
    thin::Integer = 5,
    estimate_variances::Bool = true,
    nchains::Integer = 1,
    keep::AbstractVector{<:Integer} = Int[],
    threshold_sd::Real = 0.1,
    save_loglik::Bool = false,
    rng::AbstractRNG = Random.default_rng(),
)
    _check_matrix_kinv(effects, "gibbs_threshold")
    n = length(y)
    size(X, 1) == n || throw(DimensionMismatch("X has $(size(X, 1)) rows for $n records"))
    all(r -> size(r.Z, 1) == n, effects) ||
        throw(DimensionMismatch("every Z must have $n rows"))
    yc = eltype(y) <: Bool ? [v ? 2 : 1 for v in y] : Int.(y)
    m = maximum(yc)
    m >= 2 || throw(ArgumentError("y needs at least two categories"))
    cnt = [count(==(k), yc) for k in 1:m]
    (minimum(yc) >= 1 && all(>(0), cnt)) ||
        throw(ArgumentError("y must take every value in 1:$m (counts $cnt)"))
    Xd = Matrix{Float64}(X)
    p = size(Xd, 2)
    rank(Xd) == p || throw(ArgumentError("X must have full column rank"))
    norm(ones(n) - Xd * (Xd \ ones(n))) <= 1e-8 * sqrt(n) ||
        throw(ArgumentError("the intercept must be in the column space of X (t₁ = 0 is fixed)"))
    threshold_sd > 0 || throw(ArgumentError("threshold_sd must be positive"))

    W = SparseMatrixCSC{Float64,Int}(hcat(sparse(Xd), (r.Z for r in effects)...))
    nx = size(W, 2)
    all(i -> 1 <= i <= nx, keep) ||
        throw(ArgumentError("keep must hold indices into the $nx location parameters"))
    ms = [ncomponents(r) for r in effects]
    qs = [nlevels(r) for r in effects]
    νu === nothing && !isempty(effects) && throw(ArgumentError(
        "gibbs_threshold needs νu (one per random effect): with a flat prior on b the posterior of " *
        "σ²u is proper only if νu > rank(X) + (number of categories) - 2; see the docstring"))
    νuv = νu === nothing ? Float64[] : Float64.(νu)
    Vuv = Vu === nothing ? [νuv[k] * Matrix(1.0I, ms[k], ms[k]) for k in eachindex(ms)] :
          [Matrix{Float64}(V) for V in Vu]
    length(νuv) == length(Vuv) == length(effects) ||
        throw(ArgumentError("νu and Vu need one entry per random effect"))
    if estimate_variances                  # propriety bound, one-component effects
        νmin = p + m - 2
        for k in eachindex(effects)
            ms[k] == 1 && νuv[k] <= νmin && @warn(
                "gibbs_threshold: effect $k$(isempty(effects[k].name) ? "" : " ($(effects[k].name))") has νu = $(νuv[k]) ≤ rank(X) + " *
                "categories - 2 = $νmin; with the flat prior on b the posterior of its variance is improper " *
                "and the draws describe only where the chains stay. Use νu > $νmin (> $(νmin + 2) " *
                "for a finite posterior mean).")
        end
    end
    Kis = [SparseMatrixCSC{Float64,Int}(r.Kinv isa SparseMatrixCSC ? r.Kinv : sparse(r.Kinv)) for r in effects]
    blocks = UnitRange{Int}[]
    o = p
    for r in effects
        push!(blocks, (o+1):(o+size(r.Z, 2)))
        o += size(r.Z, 2)
    end

    # C = W'W + Σₖ Σₐ,ᵦ (G₀ₖ⁻¹)ₐᵦ Bₖₐᵦ on a fixed pattern T: Bₖₐᵦ places Kₖ⁻¹
    # at block (a, b) of effect k
    WW = W'W
    terms = Tuple{Int,Int,Int,SparseMatrixCSC{Float64,Int}}[]
    for (k, r) in enumerate(effects), a in 1:ms[k], b in 1:ms[k]
        I_, J_, V_ = findnz(Kis[k])
        off = blocks[k][1] - 1
        push!(terms, (k, a, b, sparse(I_ .+ (off + (a - 1) * qs[k]), J_ .+ (off + (b - 1) * qs[k]), V_, nx, nx)))
    end
    T = let P = WW + reduce(+, (B for (_, _, _, B) in terms); init = spzeros(nx, nx))
        P + P'                                    # symmetric pattern, values unused
    end
    w0 = zeros(nnz(T))
    w0[_nzpos(WW, T)] .= nonzeros(WW)
    tpos = [(_nzpos(B, T), nonzeros(B)) for (_, _, _, B) in terms]
    tinit = t0 === nothing ?
            let z = quantile.(Normal(), cumsum(cnt[1:m-1]) ./ n)
                z .- z[1]
            end : Float64.(t0)
    length(tinit) == m - 1 && tinit[1] == 0 && issorted(tinit; lt = <=) ||
        throw(ArgumentError("t0 must hold $(m - 1) increasing thresholds with t0[1] = 0"))
    nsv = max(niter - burnin, 0) ÷ thin
    np = (m - 2) + sum(mk * (mk + 1) ÷ 2 for mk in ms; init = 0)

    # chain_run is a closure: every name it assigns is declared local, so that
    # concurrent chains never share a captured variable of the outer function
    function chain_run(rng, chain)
        local G0, t, tt, x, l, C, Cf, σmh, acc, prop, wacc, wprop, nsave, xs, ts, Gs,
            samples, D, LL, η
        od(v) = estimate_variances ? _overdisperse(rng, v, chain) : v
        G0 = [od(1.0) .* copy(r.G0) for r in effects]
        t = copy(tinit)
        tt = [-Inf; t; Inf]
        x = zeros(nx)
        l = zeros(n)
        C = copy(T)
        Cf = nothing
        σmh = Float64(threshold_sd)
        acc, prop, wacc, wprop = 0, 0, 0, 0
        nsave = 0
        xs = zeros(nx)
        ts = zeros(m - 1)
        Gs = [zeros(mk, mk) for mk in ms]
        samples = Vector{Float64}[]
        D = zeros(nsv, length(keep))
        LL = zeros(nsv, save_loglik ? n : 0)
        η = zeros(n)
        for it in 1:niter
            mul!(η, W, x)
            if m >= 3                              # thresholds (Cowles, 1996)
                tn = copy(tt)
                lr = 0.0
                for k in 3:m                       # tt[k] = t_{k-1}, free for k ≥ 3
                    lo = (tn[k-1] - tt[k]) / σmh
                    hi = (tt[k+1] - tt[k]) / σmh
                    tn[k] = tt[k] + σmh * rand(rng, truncated(Normal(), lo, hi))
                end
                for k in 3:m
                    lr += log(cdf(Normal(), (tt[k+1] - tt[k]) / σmh) - cdf(Normal(), (tn[k-1] - tt[k]) / σmh))
                    lr -= log(cdf(Normal(), (tn[k+1] - tn[k]) / σmh) - cdf(Normal(), (tt[k-1] - tn[k]) / σmh))
                end
                @inbounds for i in 1:n
                    lr += _logpcat(tn, yc[i], η[i]) - _logpcat(tt, yc[i], η[i])
                end
                ok = log(rand(rng)) < lr
                ok && (tt = tn)
                if it <= burnin
                    wacc += ok; wprop += 1
                    if wprop == 50                 # tune the proposal during burn-in
                        σmh *= exp(wacc / wprop - 0.35)
                        wacc, wprop = 0, 0
                    end
                else
                    acc += ok; prop += 1
                end
            end
            @inbounds for i in 1:n                 # liabilities
                ci = yc[i]
                l[i] = _rtnorm(rng, η[i], tt[ci], tt[ci+1])
            end
            nz = nonzeros(C)                       # (b, u) jointly
            nz .= w0
            for (j, (k, a, b, _)) in enumerate(terms)
                g = inv(Symmetric(G0[k]))[a, b]
                pos, v = tpos[j]
                @inbounds for s in eachindex(pos)
                    nz[pos[s]] += g * v[s]
                end
            end
            Cf = Cf === nothing ? cholesky(Symmetric(C)) : cholesky!(Cf, Symmetric(C))
            x = Cf \ (W' * l) + Cf.UP \ randn(rng, nx)
            if estimate_variances
                for (k, r) in enumerate(effects)
                    U = reshape(view(x, blocks[k]), qs[k], ms[k])
                    G0[k] = _riw(rng, νuv[k] + qs[k], U' * (Kis[k] * U) + Vuv[k])
                end
            end
            if it > burnin && (it - burnin) % thin == 0
                nsave += 1
                xs .+= x
                ts .+= tt[2:m]
                Gs .+= G0
                push!(samples, [tt[3:m];
                    reduce(vcat, [[G[i, j] for (i, j) in _vech(size(G, 1))] for G in G0]; init = Float64[])])
                D[nsave, :] .= view(x, keep)
                if save_loglik
                    mul!(η, W, x)
                    for i in 1:n
                        LL[nsave, i] = _logpcat(tt, yc[i], η[i])
                    end
                end
            end
        end
        return (xs, ts, Gs, samples, nsave, D, LL, acc, prop)
    end
    rs = _run_chains(chain_run, rng, nchains)
    ntot = sum(r[5] for r in rs)
    pnames = [["t[$k]" for k in 2:(m-1)];
        reduce(vcat, [["G0[$k][$i,$j]" for (i, j) in _vech(ms[k])] for k in eachindex(effects)]; init = String[]);
        ["x[$i]" for i in keep]]
    smp = reduce(hcat, [reduce(hcat, r[4]; init = zeros(np, 0)) for r in rs])
    nacc, nprop = sum(r[8] for r in rs), sum(r[9] for r in rs)
    return ThresholdGibbsResult(
        sum(r[1] for r in rs) ./ ntot,
        sum(r[2] for r in rs) ./ ntot,
        [sum(r[3][k] for r in rs) ./ ntot for k in eachindex(effects)],
        smp,
        ntot,
        nprop == 0 ? NaN : nacc / nprop,
        _chains([hcat(permutedims(reduce(hcat, r[4]; init = zeros(np, 0))), r[6]) for r in rs], pnames,
            [r[7] for r in rs]),
    )
end
