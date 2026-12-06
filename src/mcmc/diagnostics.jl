# Convergence diagnostics for MCMC draws (Vehtari, Gelman, Simpson, Carpenter
# and Bürkner, 2021, Bayesian Analysis 16:667–718; BDA3 Ch. 11), following
# the reference implementation in Stan. `x` is an `ndraws × nchains` matrix.

# Chains split in halves (the middle draw dropped when ndraws is odd).
function _split(x::AbstractMatrix{<:Real})
    n, m = size(x)
    h = n ÷ 2
    h >= 2 || throw(ArgumentError("need at least 4 draws per chain"))
    return hcat(Float64.(x[1:h, :]), Float64.(x[(n-h+1):n, :]))
end

# Ranks over all draws, ties averaged, mapped to normal scores
# Φ⁻¹((r − 3/8)/(S + 1/4)) (Blom).
function _ranknorm(x::AbstractMatrix{<:Real})
    v = vec(x)
    S = length(v)
    o = sortperm(v)
    r = similar(v, Float64)
    i = 1
    while i <= S
        j = i
        while j < S && v[o[j+1]] == v[o[i]]
            j += 1
        end
        for k = i:j
            r[o[k]] = (i + j) / 2
        end
        i = j + 1
    end
    return reshape(quantile.(Normal(), (r .- 0.375) ./ (S + 0.25)), size(x))
end

# Classic potential scale reduction factor of chains (columns) of `x`.
function _rhat_basic(x::AbstractMatrix{Float64})
    n = size(x, 1)
    W = mean(var(c) for c in eachcol(x))
    B = n * var(vec(mean(x; dims = 1)))
    W > 0 || return NaN
    return sqrt(((n - 1) / n * W + B / n) / W)
end

# Effective sample size of the chains (columns) of `x`: multi-chain
# autocorrelations, Geyer's initial positive sequence made monotone, and the
# cap of Stan (τ ≥ 1/log10(S)).
function _ess_basic(x::AbstractMatrix{Float64})
    n, m = size(x)
    cm = vec(mean(x; dims = 1))
    xc = x .- cm'
    acov(t) = mean(sum(view(xc, 1:(n-t), c) .* view(xc, (1+t):n, c)) / n for c = 1:m)
    chain_var = [sum(abs2, view(xc, :, c)) / (n - 1) for c = 1:m]
    W = mean(chain_var)
    var_plus = W * (n - 1) / n + (m > 1 ? var(cm) : 0.0)
    var_plus > 0 || return NaN
    ρ = zeros(n)
    ρ[1] = 1.0                                  # lag 0
    ρe, ρo = 1.0, 1 - (W - acov(1)) / var_plus
    ρ[2] = ρo
    s = 1                                       # lags are s and s + 1 here
    while s < n - 4 && ρe + ρo > 0
        ρe = 1 - (W - acov(s + 1)) / var_plus
        ρo = 1 - (W - acov(s + 2)) / var_plus
        if ρe + ρo >= 0
            ρ[s+2] = ρe
            ρ[s+3] = ρo
        end
        s += 2
    end
    maxs = s
    ρe > 0 && (ρ[maxs+2] = ρe)
    for k = 1:2:(maxs-3)                        # initial monotone sequence
        if ρ[k+2] + ρ[k+3] > ρ[k] + ρ[k+1]
            ρ[k+2] = (ρ[k] + ρ[k+1]) / 2
            ρ[k+3] = ρ[k+2]
        end
    end
    τ = -1 + 2sum(view(ρ, 1:maxs)) + ρ[maxs+2]
    S = n * m
    return S / max(τ, 1 / log10(S))
end

"""
    rhat(x::AbstractMatrix) -> Float64

Rank-normalized split-``\\hat R`` of the draws `x` (`ndraws × nchains`):
the larger of the bulk ``\\hat R`` (on rank-normalized split chains) and the
folded ``\\hat R`` (on the rank-normalized ``|x - \\mathrm{median}(x)|``)
(Vehtari et al., 2021). Values above 1.01 indicate that the chains have not
mixed. `NaN` for constant draws.
"""
function rhat(x::AbstractMatrix{<:Real})
    xs = _split(x)
    bulk = _rhat_basic(_ranknorm(xs))
    tail = _rhat_basic(_ranknorm(abs.(xs .- median(xs))))
    return max(bulk, tail)
end

"""
    ess_bulk(x::AbstractMatrix) -> Float64

Bulk effective sample size of the draws `x` (`ndraws × nchains`): the ESS of
the rank-normalized split chains (Vehtari et al., 2021). It measures how well
the centre of the distribution, and the posterior mean, is estimated.
"""
ess_bulk(x::AbstractMatrix{<:Real}) = _ess_basic(_ranknorm(_split(x)))

"""
    ess_tail(x::AbstractMatrix) -> Float64

Tail effective sample size: the smaller of the ESS of the indicators
``I(x \\le q_{0.05})`` and ``I(x \\le q_{0.95})`` on split chains (Vehtari et
al., 2021). It measures how well the 5% and 95% quantiles are estimated.
"""
function ess_tail(x::AbstractMatrix{<:Real})
    xs = _split(x)
    q5, q95 = quantile(vec(xs), (0.05, 0.95))
    return min(_ess_basic(Float64.(xs .<= q5)), _ess_basic(Float64.(xs .<= q95)))
end

"""
    mcse_mean(x::AbstractMatrix) -> Float64

Monte Carlo standard error of the posterior mean, ``\\mathrm{sd}(x)/\\sqrt{S_\\mathrm{eff}}``,
with ``S_\\mathrm{eff}`` the ESS of the (not rank-normalized) split chains.
"""
mcse_mean(x::AbstractMatrix{<:Real}) = std(vec(x)) / sqrt(_ess_basic(_split(x)))

"""
    mcse_quantile(x::AbstractMatrix, p::Real) -> Float64

Monte Carlo standard error of the `p` quantile (Vehtari et al., 2021, §4.4):
half the distance between the draws' quantiles at the 15.9% and 84.1% points
of ``\\mathrm{Beta}(S_\\mathrm{eff} p + 1, S_\\mathrm{eff}(1 - p) + 1)``, with
``S_\\mathrm{eff}`` the ESS of ``I(x \\le q_p)`` on split chains.
"""
function mcse_quantile(x::AbstractMatrix{<:Real}, p::Real)
    0 < p < 1 || throw(ArgumentError("p must lie in (0, 1)"))
    xs = _split(x)
    v = vec(xs)
    se = _ess_basic(Float64.(xs .<= quantile(v, p)))
    isfinite(se) || return NaN
    β = Beta(se * p + 1, se * (1 - p) + 1)
    lo, hi = quantile(β, 0.15865525393145707), quantile(β, 0.8413447460685429)
    sv = sort(v)
    S = length(sv)
    th(q) = sv[clamp(ceil(Int, q * S), 1, S)]
    return (th(hi) - th(lo)) / 2
end

"""
    SamplerChains

Post-burn-in draws of a sampler: `draws[s, c, k]` is draw `s` of chain `c`
for parameter `names[k]`. Read one parameter as an `ndraws × nchains`
matrix with `ch[name]`, and summarize all with [`chain_summary`](@ref).
`loglik[s, c, i]` is the log-likelihood of observation `i` at that draw,
saved when the sampler is called with `save_loglik = true` (otherwise
its third dimension is empty), for [`waic`](@ref) and
[`psis_loo`](@ref).
"""
struct SamplerChains
    draws::Array{Float64,3}
    names::Vector{String}
    loglik::Array{Float64,3}
end

SamplerChains(draws::AbstractArray{<:Real,3}, names::AbstractVector{<:AbstractString}) =
    SamplerChains(Array{Float64,3}(draws), Vector{String}(names),
        zeros(size(draws, 1), size(draws, 2), 0))

function Base.getindex(ch::SamplerChains, name::AbstractString)
    k = findfirst(==(name), ch.names)
    k === nothing && throw(KeyError(name))
    return ch.draws[:, :, k]
end
Base.size(ch::SamplerChains) = size(ch.draws)

"""
    chain_summary(ch::SamplerChains; rhat_max = 1.01, ess_min = 400) -> DataFrame

One row per parameter: posterior mean, sd, 5%, 50% and 95% quantiles, MCSE
of the mean, bulk and tail ESS, ``\\hat R`` (see [`rhat`](@ref),
[`ess_bulk`](@ref), [`ess_tail`](@ref), [`mcse_mean`](@ref)), and `ok`,
which is `false` when ``\\hat R >`` `rhat_max` or either ESS is below
`ess_min` (Vehtari et al., 2021, recommend 1.01 and 100 per chain).
"""
function chain_summary(ch::SamplerChains; rhat_max::Real = 1.01, ess_min::Real = 400)
    rows = map(eachindex(ch.names)) do k
        x = view(ch.draws, :, :, k)
        v = vec(x)
        constant = all(==(v[1]), v)
        r = constant ? NaN : rhat(x)
        eb = constant ? NaN : ess_bulk(x)
        et = constant ? NaN : ess_tail(x)
        (
            parameter = ch.names[k],
            mean = mean(v),
            sd = std(v),
            q5 = quantile(v, 0.05),
            q50 = quantile(v, 0.5),
            q95 = quantile(v, 0.95),
            mcse_mean = constant ? 0.0 : mcse_mean(x),
            ess_bulk = eb,
            ess_tail = et,
            rhat = r,
            ok = constant || (r <= rhat_max && eb >= ess_min && et >= ess_min),
        )
    end
    return DataFrame(rows)
end

# Run `f(rng_c, c)` for chains c = 1:nchains. One chain uses `rng` itself, so
# a seeded single-chain call reproduces earlier versions; several chains use
# independent Xoshiro streams seeded from `rng`, run on separate threads.
function _run_chains(f, rng::AbstractRNG, nchains::Integer)
    nchains >= 1 || throw(ArgumentError("nchains must be at least 1"))
    nchains == 1 && return [f(rng, 1)]
    seeds = rand(rng, UInt64, nchains)
    first = f(Xoshiro(seeds[1]), 1)
    out = Vector{typeof(first)}(undef, nchains)
    out[1] = first
    Threads.@threads for c = 2:nchains
        out[c] = f(Xoshiro(seeds[c]), c)
    end
    return out
end

# Overdispersed starting variance for chains after the first (BDA3 §11.4):
# the default value times a factor between 1/4 and 4, log-uniform.
_overdisperse(rng, v, c) = c == 1 ? v : v * exp(log(4) * (2rand(rng) - 1))

# SamplerChains from per-chain draw matrices (ndraws × nparams each) and,
# optionally, per-chain log-likelihood matrices (ndraws × nobs each).
function _chains(mats, names, lls = nothing)
    d = permutedims(cat(mats...; dims = 3), (1, 3, 2))
    ll = lls === nothing || isempty(lls) || size(lls[1], 2) == 0 ?
         zeros(size(d, 1), size(d, 2), 0) : permutedims(cat(lls...; dims = 3), (1, 3, 2))
    return SamplerChains(d, names, ll)
end

# A random stream for posterior predictive replicates that leaves `rng`
# untouched, so the posterior draws are the same with or without them.
_reprng(rng) = Xoshiro(rand(copy(rng), UInt64) ⊻ 0x7070_7063_7070_7063)
