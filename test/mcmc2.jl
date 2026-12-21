@testset "Variance priors, model comparison, PPC" begin
    # PSIS against PSIS.jl 0.9 (reference values) on deterministic log ratios
    # with light to very heavy tails
    L = [-0.3i * exp(2.5 * sin(0.37s + c) * cos(0.011 * s * c)) - 0.5 * (sin(0.7s + 1.3c) * 0.4i)^2
         for s = 1:400, c = 1:4, i = 1:5]
    lo = psis_loo(SamplerChains(zeros(400, 4, 0), String[], L); r_eff = 1.0)
    @test lo.pareto_k ≈ [-0.2892746287895414, 0.23897502194229364, 0.8143217561917766,
        1.4608278816492304, 2.112506719515284] rtol = 1e-10
    @test lo.pointwise ≈ [-1.1410277494535768, -3.6523301101544767, -6.941151356428935,
        -10.620337573866443, -14.643081513465166] rtol = 1e-10
    w = waic(SamplerChains(zeros(400, 4, 0), String[], L))
    l3 = vec(L[:, :, 3])
    @test w.pointwise[3] ≈ log(mean(exp.(l3))) - var(l3)
    @test w.ic ≈ -2w.elpd && isempty(w.pareto_k)
    @test_throws ArgumentError waic(SamplerChains(zeros(10, 1, 1), ["a"]))
    d = elpd_compare(lo, lo)
    @test d.diff == 0 && d.se == 0

    rng = Xoshiro(21)
    # exact LOO of a Gaussian model with known variances:
    # y_i | y_-i ~ N(y_i − e_i/(1 − h_ii), σ²e/(1 − h_ii))
    nf = 20
    sire = [zeros(Int, nf); rand(rng, 1:10, 80)]
    dam = [zeros(Int, nf); rand(rng, 11:20, 80)]
    N = length(sire)
    Ki = sparse(ainv(DataFrame(sire = sire, dam = dam)))
    rec = (nf+1):N
    n = length(rec)
    X = [ones(n) randn(rng, n)]
    Z = sparse(1:n, collect(rec), ones(n), n, N)
    y = X * [10, 1.0] .+ Z * (sqrt(0.5) .* randn(rng, N)) .+ randn(rng, n)
    y[5] += 6                                                  # an outlier
    W = [sparse(X) Z]
    C = Matrix(W'W)
    C[3:end, 3:end] .+= Matrix(Ki) ./ 0.5
    H = Matrix(W) * (C \ Matrix(W'))
    e = y - H * y
    h = diag(H)
    exact = [-0.5 * (log(2π / (1 - h[i])) + (e[i] / (1 - h[i]))^2 * (1 - h[i])) for i = 1:n]
    r = gibbs(y, X, [RandomEffect(Z, Ki, 0.5)]; σ²e = 1.0, niter = 3_000, burnin = 500,
        estimate_variances = false, nchains = 4, save_loglik = true, rng = Xoshiro(1))
    lo = psis_loo(r.chains)
    @test size(r.chains.loglik) == (2500, 4, n)
    @test abs(lo.elpd - sum(exact)) < 0.5
    # pointwise: Monte Carlo error grows with k̂ (about 0.17 seen at k̂ = 0.56
    # with 10 000 draws), so bound the mean and, on reliable records, the max
    ok = lo.pareto_k .<= 0.7
    @test mean(abs.(lo.pointwise .- exact)) < 0.03
    @test maximum(abs.(lo.pointwise[ok] .- exact[ok])) < 0.3
    @test lo.pareto_k[5] == maximum(lo.pareto_k)              # the outlier is flagged

    # 2-D quadrature of the (σ²u, σ²e) posterior (REML likelihood × prior)
    function quad_post(y, X, Z, logprior; G = 300)
        F = eigen(Symmetric(Matrix(Z * Z')))
        Q, λ = F.vectors, max.(F.values, 0)
        Qy, QX = Q'y, Q'X
        lu, le = range(-30.0, 4.0, length = G), range(-4.0, 3.0, length = G)
        lp = [begin
            su, se = exp(a), exp(b)
            Di = 1 ./ (se .+ su .* λ)
            XVX, XVy = QX' * (Di .* QX), QX' * (Di .* Qy)
            -0.5 * (-sum(log, Di) + logdet(XVX) + dot(Qy, Di .* Qy) - dot(XVy, XVX \ XVy)) +
            logprior(su, se) + a + b
        end for a in lu, b in le]
        w = exp.(lp .- maximum(lp))
        w ./= sum(w)
        return sum(w .* exp.(lu)), sum(w' .* exp.(le))
    end
    lht(σ², ν, A) = -0.5 * (ν + 1) * log1p(σ² / (ν * A^2)) - 0.5 * log(σ²)
    q = 30
    Zq = sparse(1:150, repeat(1:q, inner = 5), ones(150), 150, q)
    X1 = ones(150, 1)
    yq = 2 .+ Zq * (sqrt(0.02) .* randn(rng, q)) .+ randn(rng, 150)   # σ²u near 0
    su, se = quad_post(yq, X1, Zq, (u, e) -> lht(u, 1, 1.0) + lht(e, 1, 2.0))
    rh = gibbs(yq, X1, [RandomEffect(Zq, sparse(1.0I, q, q), 0.3)]; σ²e = 1.0, niter = 8_000,
        burnin = 500, nchains = 4, prior = :half_t, Au = [1.0], Ae = 2.0, rng = Xoshiro(2))
    for (nm, ex) in (("G0[1][1,1]", su), ("R[1,1]", se))
        dr = rh.chains[nm]
        @test abs(mean(dr) - ex) < 4mcse_mean(dr)
    end
    Zs = Float64.(rand(rng, 0:2, 150, 12))
    ys = 1 .+ Zs * (sqrt(0.3) .* randn(rng, 12)) .+ randn(rng, 150)
    sg, se = quad_post(ys, X1, Zs, (u, e) -> lht(u, 3, 0.5) + lht(e, 3, 2.0))
    rb = bayes_snp(ys, X1, Zs; method = :C, π = 0.0, niter = 8_000, burnin = 500, nchains = 4,
        prior = :half_t, νt = 3, Ag = 0.5, Ae = 2.0, rng = Xoshiro(3))
    for (nm, ex) in (("σ²g", sg), ("σ²e", se))
        dr = rb.chains[nm]
        @test abs(mean(dr) - ex) < 4mcse_mean(dr)
    end

    # block_mean: with σ²u ≫ σ²e single-site sampling barely moves the
    # intercept; the line move restores mixing
    yb = 3 .+ Zq * (4 .* randn(rng, q)) .+ 0.05 .* randn(rng, 150)
    eff = [RandomEffect(Zq, sparse(1.0I, q, q), 0.5)]
    r0 = gibbs(yb, X1, eff; σ²e = 1.0, niter = 6_000, burnin = 1_000, keep = [1], rng = Xoshiro(4))
    r1 = gibbs(yb, X1, eff; σ²e = 1.0, niter = 6_000, burnin = 1_000, keep = [1],
        block_mean = true, rng = Xoshiro(4))
    @test ess_bulk(r0.chains["x[1]"]) < 100
    @test ess_bulk(r1.chains["x[1]"]) > 2000
    @test var(r1.chains["x[1]"]) ≈ mean(r1.chains["G0[1][1,1]"]) / q rtol = 0.15

    # PPC and log-likelihood leave the posterior draws unchanged
    st = (; max = maximum, sd = std)
    a = gibbs(yq, X1, eff; σ²e = 1.0, niter = 600, burnin = 100, rng = Xoshiro(5))
    b = gibbs(yq, X1, eff; σ²e = 1.0, niter = 600, burnin = 100, rng = Xoshiro(5),
        save_loglik = true, ppc = st)
    @test a.x == b.x && a.samples == b.samples
    @test b.chains.names[end-1:end] == ["ppc[max]", "ppc[sd]"]
    pv = ppc_pvalues(b.chains, yq, st)
    @test pv.statistic == ["max", "sd"] && all(0 .<= pv.p .<= 1)
    @test pv.observed[2] ≈ std(yq)
    a = bayes_snp(ys, X1, Zs; method = :Cpi, niter = 600, burnin = 100, rng = Xoshiro(6))
    b = bayes_snp(ys, X1, Zs; method = :Cpi, niter = 600, burnin = 100, rng = Xoshiro(6),
        save_loglik = true, ppc = st)
    @test a.g == b.g && size(b.chains.loglik) == (500, 1, 150)

    # gibbs_mt: log-likelihood of records with at least one observed trait
    Y = [y y .+ randn(rng, n)]
    Y[1:5, 2] .= NaN
    Y[6:7, :] .= NaN
    rm = gibbs_mt(Y, X, Z, Ki; R0 = [1.0 0.3; 0.3 1.0], G0 = [0.5 0.2; 0.2 0.5],
        niter = 300, burnin = 100, save_loglik = true, rng = Xoshiro(7))
    @test size(rm.chains.loglik) == (200, 1, n - 2)
    @test all(isfinite, rm.chains.loglik)
    # chains do not share imputed records: each chain of a multi-chain run (on
    # threads when available) equals a single-chain run from its own seed (fixed
    # variances, so no overdispersed start)
    kw = (R0 = [1.0 0.3; 0.3 1.0], G0 = [0.5 0.2; 0.2 0.5], niter = 200, burnin = 0,
        estimate_variances = false, keep = [1, 2, 3])
    mc = gibbs_mt(Y, X, Z, Ki; nchains = 3, rng = Xoshiro(8), kw...)
    seeds = rand(Xoshiro(8), UInt64, 3)
    for c in 1:3
        sc = gibbs_mt(Y, X, Z, Ki; nchains = 1, rng = Xoshiro(seeds[c]), kw...)
        @test mc.chains.draws[:, c, :] == sc.chains.draws[:, 1, :]
    end

    # argument checks
    @test_throws ArgumentError gibbs(yq, X1, eff; σ²e = 1.0, niter = 10, burnin = 2, prior = :half_t)
    @test_throws ArgumentError gibbs(yq, X1, eff; σ²e = 1.0, niter = 10, burnin = 2, prior = :flat)
    @test_throws ArgumentError bayes_snp(ys, X1, Zs; method = :A, niter = 10, burnin = 2,
        prior = :half_t, Ae = 1.0, Ag = 1.0)
    @test_throws ArgumentError bayes_snp(ys, X1, Zs; method = :C, niter = 10, burnin = 2,
        prior = :half_t, Ae = 1.0, Ag = -1.0)
end
