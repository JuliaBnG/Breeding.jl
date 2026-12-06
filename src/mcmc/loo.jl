# Model comparison by the expected log pointwise predictive density
# (Vehtari, Gelman and Gabry, 2017, Statistics and Computing 27:1413–1432;
# BDA3 Ch. 7), with Pareto-smoothed importance sampling (Vehtari, Simpson,
# Gelman, Yao and Gabry, 2024, JMLR 25(72)), following the R package loo.

"""
    ELPDResult

Output of [`waic`](@ref) and [`psis_loo`](@ref): `method` (`:waic` or
`:psis_loo`); the estimated expected log pointwise predictive density
`elpd` and its standard error `se`; the effective number of parameters
`p`; the information criterion `ic = -2elpd`; the `pointwise` elpd of
each observation; and, for PSIS-LOO, the Pareto shape `pareto_k` of each
observation's importance ratios (empty for WAIC).
"""
struct ELPDResult
    method::Symbol
    elpd::Float64
    se::Float64
    p::Float64
    ic::Float64
    pointwise::Vector{Float64}
    pareto_k::Vector{Float64}
end

function Base.show(io::IO, r::ELPDResult)
    print(io, "ELPDResult(", r.method, ": elpd = ", round(r.elpd; sigdigits = 6),
        " ± ", round(r.se; sigdigits = 3), ", p = ", round(r.p; sigdigits = 4))
    if !isempty(r.pareto_k)
        print(io, ", k̂ > 0.7: ", count(>(0.7), r.pareto_k), " of ", length(r.pareto_k))
    end
    print(io, ")")
end

function _loglik(ch::SamplerChains)
    size(ch.loglik, 3) > 0 ||
        throw(ArgumentError("no log-likelihood draws: run the sampler with save_loglik = true"))
    return ch.loglik
end

function _logsumexp(v)
    m = maximum(v)
    isfinite(m) || return m
    return m + log(sum(x -> exp(x - m), v))
end

"""
    waic(ch::SamplerChains) -> ELPDResult

Widely applicable information criterion (Watanabe, 2010) from the saved
pointwise log-likelihood: ``\\widehat{\\mathrm{elpd}}_i = \\log
\\overline{p(y_i | \\theta^{(s)})} - \\operatorname{var}_s \\log p(y_i |
\\theta^{(s)})`` (BDA3 §7.2). [`psis_loo`](@ref) is preferred
(Vehtari et al., 2017); WAIC is given for comparison.
"""
function waic(ch::SamplerChains)
    L = _loglik(ch)
    S, n = size(L, 1) * size(L, 2), size(L, 3)
    pw, pv = zeros(n), zeros(n)
    for i = 1:n
        l = vec(view(L, :, :, i))
        pv[i] = var(l)
        pw[i] = _logsumexp(l) - log(S) - pv[i]
    end
    elpd = sum(pw)
    return ELPDResult(:waic, elpd, sqrt(n * var(pw)), sum(pv), -2elpd, pw, Float64[])
end

# Generalized Pareto fit (Zhang and Stephens, 2009) with the weakly
# informative adjustment of k towards 0.5 used by loo; `x` sorted ascending.
function _gpdfit(x::AbstractVector{Float64})
    N = length(x)
    prior = 3
    M = 30 + floor(Int, sqrt(N))
    xstar = x[floor(Int, N / 4 + 0.5)]
    θ = [1 / x[N] + (1 - sqrt(M / (j - 0.5))) / prior / xstar for j = 1:M]
    lθ = map(θ) do t
        a = -t
        k = mean(log1p(a * xi) for xi in x)
        N * (log(a / k) - k - 1)
    end
    w = exp.(lθ .- _logsumexp(lθ))
    θhat = sum(θ .* w)
    k = mean(log1p(-θhat * xi) for xi in x)
    σ = -k / θhat
    k = k * N / (N + 10) + 10 * 0.5 / (N + 10)
    return k, σ
end

_qgpd(p, k, σ) = σ * expm1(-k * log1p(-p)) / k

# Pareto-smoothed log weights of one observation from its log ratios.
function _psis(lr::AbstractVector{Float64}, r_eff::Real)
    S = length(lr)
    lw = lr .- maximum(lr)
    M = ceil(Int, min(0.2S, 3sqrt(S / r_eff)))
    khat = Inf
    if M >= 5
        o = sortperm(lw)
        tail = o[(S-M+1):S]
        lt = lw[tail]
        if abs(lt[end] - lt[1]) >= eps() / 100
            cutoff = lw[o[S-M]]
            ec = exp(cutoff)
            k, σ = _gpdfit(exp.(lt) .- ec)
            if isfinite(k)
                lw[tail] .= log.(_qgpd.(((1:M) .- 0.5) ./ M, k, σ) .+ ec)
            end
            khat = k
        end
    end
    lw .= min.(lw, 0.0)
    return lw .- _logsumexp(lw), khat
end

"""
    psis_loo(ch::SamplerChains; r_eff = nothing) -> ELPDResult

Approximate leave-one-out cross-validation by Pareto-smoothed importance
sampling (Vehtari et al., 2017, 2024) from the saved pointwise
log-likelihood: the importance ratios ``1/p(y_i | \\theta^{(s)})`` of each
observation are smoothed by a generalized Pareto fit to their upper tail,
and ``\\widehat{\\mathrm{elpd}}_i = \\log \\sum_s w_i^{(s)} p(y_i |
\\theta^{(s)})``. `p` is ``\\mathrm{lpd} - \\widehat{\\mathrm{elpd}}``.
`pareto_k` above 0.7 marks observations whose estimate is unreliable
(above ``\\min(1 - 1/\\log_{10} S, 0.7)``, strictly); refit without them
or use exact cross-validation there. `r_eff`, the relative efficiency of
each observation's likelihood draws (a vector, or one number), sets the
tail length; by default it is estimated from the chains, as in loo.
"""
function psis_loo(ch::SamplerChains; r_eff = nothing)
    L = _loglik(ch)
    nd, nc, n = size(L)
    S = nd * nc
    pw, ks, lpd = zeros(n), zeros(n), zeros(n)
    for i = 1:n
        Li = view(L, :, :, i)
        l = vec(Li)
        re = if r_eff === nothing
            v = exp.(Li .- maximum(Li))
            all(==(v[1]), v) ? 1.0 : clamp(_ess_basic(Matrix(v)) / S, eps(), Inf)
        else
            r_eff isa Real ? r_eff : r_eff[i]
        end
        lw, ks[i] = _psis(-l, re)
        pw[i] = _logsumexp(lw .+ l)
        lpd[i] = _logsumexp(l) - log(S)
    end
    elpd = sum(pw)
    return ELPDResult(:psis_loo, elpd, sqrt(n * var(pw)), sum(lpd) - elpd, -2elpd, pw, ks)
end

"""
    elpd_compare(a::ELPDResult, b::ELPDResult) -> (diff, se)

Difference `a.elpd - b.elpd` and its standard error from the paired
pointwise differences, ``\\sqrt{n \\operatorname{var}(\\Delta_i)}``
(Vehtari et al., 2017, §5.2). Both must be on the same observations.
"""
function elpd_compare(a::ELPDResult, b::ELPDResult)
    length(a.pointwise) == length(b.pointwise) ||
        throw(DimensionMismatch("the results are on different numbers of observations"))
    d = a.pointwise .- b.pointwise
    return (diff = sum(d), se = sqrt(length(d) * var(d)))
end

"""
    ppc_pvalues(ch::SamplerChains, y, stats) -> DataFrame

Posterior predictive checks (BDA3 Ch. 6) from replicated statistics saved
by a sampler called with `ppc = stats`, a `NamedTuple` of functions of the
data vector (e.g. `(; max = maximum, sd = std)`). For each statistic, the
observed value ``T(y)`` and the posterior predictive p-value
``\\Pr(T(y^{\\mathrm{rep}}) \\ge T(y) | y)``; values near 0 or 1 show a
feature of the data that the model does not reproduce.
"""
function ppc_pvalues(ch::SamplerChains, y::AbstractVector, stats::NamedTuple)
    rows = map(collect(pairs(stats))) do (name, f)
        Tobs = f(y)
        Trep = vec(ch["ppc[$name]"])
        (statistic = String(name), observed = Tobs, mean_rep = mean(Trep),
            p = mean(Trep .>= Tobs))
    end
    return DataFrame(rows)
end
