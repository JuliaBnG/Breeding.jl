"""
    BayesResult

Posterior means from [`bayes_snp`](@ref): fixed effects `b`, SNP
effects `g`, SNP variances `σ²g` (per SNP for BayesA/B, a common value
for BayesC/Cπ, repeated), residual variance `σ²e`, `π` (the
probability that a SNP has no effect), the posterior inclusion
frequency of each SNP and the number of samples averaged (over all
chains), and the draws in `chains` (a [`SamplerChains`](@ref): `b[j]`,
`σ²e`, `σ²g` (the common variance, or the mean over SNPs for BayesA/B),
`π`, `nfit` (the number of SNPs with an effect), and `g[i]` for the SNPs
in `keep`).
"""
struct BayesResult
    b::Vector{Float64}
    g::Vector{Float64}
    σ²g::Vector{Float64}
    σ²e::Float64
    π::Float64
    inclusion::Vector{Float64}
    nsample::Int
    chains::SamplerChains
end

"""
    bayes_snp(y, X, Z; method = :A, ν = 4.012, S = nothing, σ²g = nothing,
              σ²e = nothing, π = 0.3, g0 = 0.0, niter = 10_000, burnin = 3_000,
              nmh = 20, γ = [0, 1e-4, 1e-3, 1e-2], dirichlet = ones(length(γ)), freq = nothing,
              estimate_variances = true, nchains = 1, keep = Int[],
              prior = :scaled_inv_chisq, νt = 1, Ae = nothing, Ag = nothing,
              save_loglik = false, ppc = (;), rng = Random.default_rng()) -> BayesResult

Gibbs samplers with residual updating (Legarra and Misztal, 2008) for
the SNP model ``y = Xb + Zg + e`` (Meuwissen et al., 2001; Habier et
al., 2011; Mrode Section 11.7):

- `:A` – SNP-specific variances, ``\\sigma^2_{g_i} | g_i \\sim
  (S + g_i^2)/\\chi^2_{\\nu+1}``;
- `:B` – as A, but ``\\sigma^2_{g_i} = 0`` with probability `π`;
  ``(\\sigma^2_{g_i}, g_i)`` are sampled jointly with `nmh`
  Metropolis–Hastings steps using the prior as proposal;
- `:C` – common variance ``\\sigma^2_g | g \\sim (S + g'g)/\\chi^2_{\\nu+k}``
  over the `k` fitted SNPs; a SNP enters with probability
  ``1 - \\pi`` through its indicator's full conditional;
- `:Cpi` – as C, with ``\\pi \\sim \\mathrm{Beta}(m - k + 1, k + 1)``;
- `:R` – BayesR (Erbe et al., 2012): each SNP belongs to one of the
  classes of `γ` (by default 0, 10⁻⁴, 10⁻³, 10⁻²) with probabilities
  ``\\boldsymbol\\pi \\sim \\mathrm{Dirichlet}(`` `dirichlet` ``)``, and
  ``g_j | \\delta_j = k \\sim N(0, \\gamma_k\\sigma^2_A / (2p_jq_j))``, so that
  under Hardy–Weinberg a SNP of class ``k`` explains ``\\gamma_k`` of the
  additive variance ``\\sigma^2_A``, as with the standardized genotypes of
  Erbe et al.; ``\\sigma^2_A | \\cdot \\sim (S + \\sum_j g_j^2 2p_jq_j/\\gamma_{\\delta_j})
  /\\chi^2_{\\nu+k}`` over the `k` SNPs with an effect. Monomorphic SNPs
  (``p_jq_j = 0``) are left out. `freq` gives the allele frequencies
  ``p_j`` (by default the means of the columns of `Z` over 2, which
  requires uncentred dosages; give them when `Z` is centred). For `:R`, `σ²g` is the starting
  ``\\sigma^2_A`` (default ``\\operatorname{var}(y)/2``), `π` the starting
  class probabilities (a vector, or one number for the first class, the
  others sharing the rest), and the chains also hold `π[k]` for each
  class.

Flat priors are used for `b` and for ``\\sigma^2_e``
(``\\sigma^2_e = e'e/\\chi^2_{n-2}``). `S` is the scale, by default
``\\tilde\\sigma^2_g(\\nu - 2)/\\nu`` from the starting SNP variance
`σ²g`, which defaults to ``\\operatorname{var}(y)/2 / (2\\sum p_j q_j)``
with ``p`` from `Z` (taken as uncentred dosages). Starting values:
``b = (X'X)^{-1}X'y``, `g0` for every SNP, `σ²e` = var(y) / 2.

With `estimate_variances = false` (methods `:C`, `:Cpi` and `:R`),
``\\sigma^2_e``, ``\\sigma^2_g`` (``\\sigma^2_A``) and ``\\pi`` stay at their starting
values.

`Z` may be a dense matrix of dosages (copied once to `Float64`), a
[`PackedGenotypes`](@ref) (2 bits per genotype), or a phased
`BnGStructs.Genotype` (dosage of locus ``i``: alleles ``2i-1`` and
``2i``); packed genotypes are unpacked one SNP at a time into a buffer of
``n`` values, never into an ``n \\times m`` matrix, and give the same
results as the dense matrix, bit for bit (for `g0 = 0`).

Columns of `Z` are processed in place; the work per iteration is
``O(nm)`` and allocation-free.

`nchains` chains are run (on separate threads); with one chain, `rng` is
used directly, so a seeded call gives the same result as before
`nchains` existed. With more, each chain has its own `Xoshiro` stream seeded
from `rng`, and chains after the first start from overdispersed variances
(``\\sigma^2_e`` and ``\\sigma^2_g`` times a log-uniform factor in
``[1/4, 4]``) unless `estimate_variances` is `false`. Posterior means pool all chains; the draws of the scalar
parameters and of the SNP effects listed in `keep` are in `chains`, for
[`chain_summary`](@ref).

`prior = :half_t` (BayesC, Cπ and R) puts half-``t`` priors on
``\\sigma_e`` and on the common ``\\sigma_g``, with `νt` degrees of freedom
(1: half-Cauchy) and the scales `Ae` and `Ag`, which must be given;
``\\sigma_g`` is sampled by the parameter expansion ``g = \\alpha\\xi`` and
``\\sigma_e`` by the auxiliary variable of Huang and Wand (2013), as in
[`gibbs`](@ref). `ν` and `S` are then not used. `save_loglik` and `ppc`
(replicates ``y^{\\mathrm{rep}} \\sim N(Xb + Zg, \\sigma^2_e I)``) are as in
[`gibbs`](@ref).
"""
function bayes_snp(
    y::AbstractVector,
    X::AbstractMatrix,
    Z::AbstractMatrix;
    method::Symbol = :A,
    ν::Real = 4.012,
    S = nothing,
    σ²g = nothing,
    σ²e = nothing,
    π::Union{Real,AbstractVector{<:Real}} = 0.3,
    g0::Real = 0.0,
    niter::Integer = 10_000,
    burnin::Integer = 3_000,
    nmh::Integer = 20,
    γ::AbstractVector{<:Real} = [0, 1e-4, 1e-3, 1e-2],
    dirichlet::AbstractVector{<:Real} = ones(length(γ)),
    freq = nothing,
    estimate_variances::Bool = true,
    nchains::Integer = 1,
    keep::AbstractVector{<:Integer} = Int[],
    prior::Symbol = :scaled_inv_chisq,
    νt::Real = 1,
    Ae = nothing,
    Ag = nothing,
    save_loglik::Bool = false,
    ppc::NamedTuple = (;),
    rng::AbstractRNG = Random.default_rng(),
)
    method in (:A, :B, :C, :Cpi, :R) ||
        throw(ArgumentError("method must be :A, :B, :C, :Cpi or :R"))
    Zd = _snpsource(Z)
    n, m = _nind(Zd), _nsnp(Zd)
    size(X, 1) == length(y) == n ||
        throw(DimensionMismatch("y, X and Z must have the same number of individuals"))
    nf = size(X, 2)
    Xd = Matrix{Float64}(X)
    zsum, zsq = _snpsums(Zd)
    p = zsum ./ n ./ 2
    σ²g0 = σ²g !== nothing ? Float64(σ²g) :
           method == :R ? var(y) / 2 : var(y) / 2 / (2sum(p .* (1 .- p)))
    Sg = S === nothing ? σ²g0 * (ν - 2) / ν : Float64(S)
    all(i -> 1 <= i <= m, keep) || throw(ArgumentError("keep must hold SNP indices in 1:$m"))
    niter > burnin || throw(ArgumentError("niter must exceed burnin"))
    half = _check_prior(prior, νt)
    estimate_variances || method in (:C, :Cpi, :R) ||
        throw(ArgumentError("estimate_variances = false is for methods :C, :Cpi and :R"))
    K = length(γ)
    if method == :R
        (K >= 2 && all(>=(0), γ) && any(>(0), γ)) ||
            throw(ArgumentError("γ needs at least two classes, non-negative, one positive"))
        (length(dirichlet) == K && all(>(0), dirichlet)) ||
            throw(ArgumentError("dirichlet must hold $K positive values"))
    end
    γv = Float64.(γ)
    π isa AbstractVector && method != :R &&
        throw(ArgumentError("a vector π is for method :R only"))
    π0 = π isa AbstractVector ? Float64.(π) : [Float64(π); fill((1 - π) / (K - 1), K - 1)]
    if method == :R
        (length(π0) == K && all(>(0), π0) && sum(π0) ≈ 1) ||
            throw(ArgumentError("π must be a probability vector of length $K (or one number)"))
    end
    pf = freq === nothing ? p : Float64.(freq)
    length(pf) == m && all(x -> 0 <= x <= 1, pf) ||
        throw(ArgumentError("freq must hold $m allele frequencies in [0, 1]"))
    cs = [pf[j] * (1 - pf[j]) > 0 ? 1 / (2pf[j] * (1 - pf[j])) : 0.0 for j = 1:m]   # :R scaling
    if half
        method in (:C, :Cpi, :R) ||
            throw(ArgumentError("prior = :half_t is for methods :C, :Cpi and :R"))
        (Ae === nothing || Ag === nothing) &&
            throw(ArgumentError("prior = :half_t needs the scales Ae and Ag"))
        (Ae > 0 && Ag > 0) || throw(ArgumentError("the half-t scales must be positive"))
    end
    yv = Vector{Float64}(y)
    function chain_run(rng, chain)
        b = Xd \ y
        g = fill(Float64(g0), m)
        od(v) = estimate_variances ? _overdisperse(rng, v, chain) : v
        vg = fill(od(σ²g0), m)                     # per-SNP or common variance
        δ = trues(m)
        ve = od(σ²e === nothing ? var(y) / 2 : Float64(σ²e))
        πc = Float64(first(π))
        e = y - Xd * b - _snpmul(Zd, g)
        xx = vec(sum(abs2, Xd; dims = 1))
        zz = copy(zsq)
        zbuf = zeros(n)
        sb, sg, svg, sinc = zeros(nf), zeros(m), zeros(m), zeros(m)
        sve = sπ = 0.0
        ns = 0
        D = zeros(max(niter - burnin, 0),
            nf + 4 + length(keep) + length(ppc) + (method == :R ? K : 0))
        sA = vg[1]                                            # :R, σ²A
        πv = copy(π0)                                         # :R, class probabilities
        cls = ones(Int, m)
        lw = zeros(K)
        nk = zeros(Int, K)
        LL = zeros(max(niter - burnin, 0), save_loglik ? n : 0)
        rrep = _reprng(rng)
        α, τ² = 1.0, vg[1]                                    # half-t: expansion
        yb, h = zeros(n), zeros(n)
        χe = Chisq(n - 2)
        for it = 1:niter
            if estimate_variances
                ve = half ? _half_t_residual(rng, ve, dot(e, e), n, νt, Ae) :
                     dot(e, e) / rand(rng, χe)                # Eqn 11.21
            end
            for j = 1:nf                                      # Eqn 11.20
                xj = view(Xd, :, j)
                rhs = dot(xj, e) + xx[j] * b[j]
                new = rhs / xx[j] + randn(rng) * sqrt(ve / xx[j])
                axpy!(b[j] - new, xj, e)
                b[j] = new
            end
            k = 0
            for i = 1:m
                zi = _snpcol(Zd, i, zbuf)
                r = dot(zi, e) + zz[i] * g[i]                  # z'y*
                # A SNP with z'z = 0 (monomorphic at 0 in the data) carries no
                # information: its likelihood term is constant, so variance and
                # inclusion are sampled from their priors (and g from N(0, σ²g)).
                informative = zz[i] > 0
                fit = true
                if method == :R
                    if cs[i] == 0                               # monomorphic: left out
                        fit = false
                        vg[i] = 0.0
                    else
                        for c = 1:K
                            v = γv[c] * sA * cs[i]
                            V = v > 0 ? zz[i]^2 * v + zz[i] * ve : zz[i] * ve
                            lw[c] = log(πv[c]) - 0.5 * (log(V) + r^2 / V)
                        end
                        cls[i] = _draw_class(rng, lw)
                        vg[i] = γv[cls[i]] * sA * cs[i]
                        fit = vg[i] > 0
                    end
                elseif method == :A
                    vg[i] = (Sg + g[i]^2) / rand(rng, Chisq(ν + 1))   # Eqn 11.22
                elseif method == :B
                    v = vg[i]
                    l1 = _ll_b(v, informative, zz[i], r, ve)
                    for _ = 1:nmh
                        vnew = rand(rng) < 1 - πc ? Sg / rand(rng, Chisq(ν)) : 0.0
                        l2 = _ll_b(vnew, informative, zz[i], r, ve)
                        if rand(rng) < exp(l2 - l1)
                            v, l1 = vnew, l2
                        end
                    end
                    vg[i] = v
                    fit = v > 0
                else                                            # :C and :Cpi
                    l1, l0 = log(1 - πc), log(πc)
                    if informative
                        V1 = zz[i]^2 * vg[i] + zz[i] * ve
                        V0 = zz[i] * ve
                        l1 += -0.5 * (log(V1) + r^2 / V1)
                        l0 += -0.5 * (log(V0) + r^2 / V0)
                    end
                    fit = rand(rng) < 1 / (1 + exp(l0 - l1))
                end
                new = if fit                                    # Eqn 11.23
                    c = zz[i] + ve / vg[i]
                    r / c + randn(rng) * sqrt(ve / c)
                else
                    0.0
                end
                axpy!(g[i] - new, zi, e)
                g[i] = new
                δ[i] = fit
                k += fit
            end
            if method == :R
                if estimate_variances
                    Q = 0.0
                    for i = 1:m
                        δ[i] && (Q += g[i]^2 / (γv[cls[i]] * cs[i]))
                    end
                    if half
                        mul!(yb, Xd, b)
                        yb .= yv .- yb
                        h .= yb .- e
                        α, τ² = _px_scale!(rng, g, e, h, α, ve, Ag, νt, Q, k)
                        sA = α^2 * τ²
                    else
                        sA = (Sg + Q) / rand(rng, Chisq(ν + k))
                    end
                    fill!(nk, 0)
                    for i = 1:m
                        cs[i] > 0 && (nk[cls[i]] += 1)
                    end
                    πv .= rand(rng, Dirichlet(Float64.(dirichlet) .+ nk))
                end
                for i = 1:m
                    vg[i] = γv[cls[i]] * sA * cs[i]
                end
                πc = πv[1]
            elseif !estimate_variances
            elseif half
                mul!(yb, Xd, b)
                yb .= yv .- yb
                h .= yb .- e                                    # Zg
                α, τ² = _px_scale!(rng, g, e, h, α, ve, Ag, νt, dot(g, g), k)
                fill!(vg, α^2 * τ²)
                method == :Cpi && (πc = rand(rng, Beta(m - k + 1, k + 1)))
            elseif method in (:C, :Cpi)                         # Eqn 11.28
                fill!(vg, (Sg + dot(g, g)) / rand(rng, Chisq(ν + k)))
                method == :Cpi && (πc = rand(rng, Beta(m - k + 1, k + 1)))
            end
            if it > burnin
                ns += 1
                sb .+= b
                sg .+= g
                svg .+= vg
                sinc .+= δ
                sve += ve
                sπ += πc
                D[ns, 1:nf] .= b
                D[ns, nf+1] = ve
                D[ns, nf+2] = method == :R ? sA : method in (:C, :Cpi) ? vg[1] : mean(vg)
                D[ns, nf+3] = πc
                D[ns, nf+4] = k
                for (t, i) in enumerate(keep)
                    D[ns, nf+4+t] = g[i]
                end
                if save_loglik || !isempty(ppc)
                    μ = yv .- e
                    save_loglik && _normal_loglik!(view(LL, ns, :), yv, μ, ve)
                    D[ns, nf+4+length(keep).+(1:length(ppc))] .= _ppc_stats(rrep, ppc, μ, ve)
                end
                method == :R && (D[ns, (end-K+1):end] .= πv)
            end
        end
        return (sb, sg, svg, sve, sπ, sinc, ns, D, LL)
    end
    rs = _run_chains(chain_run, rng, nchains)
    ntot = sum(r[7] for r in rs)
    pnames = [["b[$j]" for j = 1:nf]; "σ²e"; "σ²g"; "π"; "nfit"; ["g[$i]" for i in keep];
              ["ppc[$s]" for s in keys(ppc)]; method == :R ? ["π[$c]" for c = 1:K] : String[]]
    BayesResult(
        sum(r[1] for r in rs) ./ ntot,
        sum(r[2] for r in rs) ./ ntot,
        sum(r[3] for r in rs) ./ ntot,
        sum(r[4] for r in rs) / ntot,
        sum(r[5] for r in rs) / ntot,
        sum(r[6] for r in rs) ./ ntot,
        ntot,
        _chains([r[8] for r in rs], pnames, [r[9] for r in rs]),
    )
end

# Draw a class from unnormalized log weights.
function _draw_class(rng, lw)
    mx = maximum(lw)
    t = 0.0
    for c in eachindex(lw)
        t += exp(lw[c] - mx)
    end
    u = rand(rng) * t
    for c in eachindex(lw)
        u -= exp(lw[c] - mx)
        u <= 0 && return c
    end
    return lastindex(lw)
end

# BayesB: log-likelihood of z'y* given the SNP variance v (a function, not a
# closure: a closure over the reassigned σ²e boxes it for the whole chain).
_ll_b(v, informative, zzi, r, ve) =
    informative ? (V = zzi^2 * v + zzi * ve; -0.5 * (log(V) + r^2 / V)) : 0.0
