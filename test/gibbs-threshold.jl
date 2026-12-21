@testset "gibbs_threshold" begin
    Φ = Breeding._Φ                                   # standard normal cdf

    # Exact posterior of an intercept-only probit model (flat prior on b):
    # p(b | y) ∝ Φ(b)^k (1 - Φ(b))^(n-k), by quadrature on a fine grid
    @testset "binary, intercept only: exact posterior" begin
        n, k = 40, 13
        y = [fill(true, k); fill(false, n - k)]
        g = range(-3, 2; length = 20_001)
        w = @. Φ(g)^k * (1 - Φ(g))^(n - k)
        μ = sum(g .* w) / sum(w)
        sd = sqrt(sum((g .- μ) .^ 2 .* w) / sum(w))
        r = gibbs_threshold(y, ones(n, 1), RandomEffect[]; niter = 42_000, burnin = 2_000,
            thin = 1, nchains = 2, keep = [1], rng = Xoshiro(11))
        s = chain_summary(r.chains)
        @test r.nsample == 80_000
        @test isnan(r.acceptance)
        @test r.t == [0.0]
        @test abs(r.x[1] - μ) < 4 * s.mcse_mean[1]
        @test abs(s.sd[1] - sd) / sd < 0.03
    end

    # Three ordered categories, intercept only: posterior of (b, t₂) ∝
    # Φ(-b)^n₁ (Φ(t₂-b) - Φ(-b))^n₂ (1 - Φ(t₂-b))^n₃, t₂ > 0, flat prior
    @testset "ordinal, intercept only: exact posterior (Cowles threshold step)" begin
        nc = [12, 9, 19]
        y = reduce(vcat, [fill(c, nc[c]) for c in 1:3])
        n = length(y)
        bs = range(-1.5, 2.5; length = 801)
        ts = range(1e-4, 2.5; length = 801)
        lp = [t <= 0 ? -Inf :
              nc[1] * log(Φ(-b)) + nc[2] * log(Φ(t - b) - Φ(-b)) + nc[3] * log(1 - Φ(t - b))
              for b in bs, t in ts]
        w = exp.(lp .- maximum(lp))
        w ./= sum(w)
        μb = sum(w .* bs)
        μt = sum(w .* ts')
        r = gibbs_threshold(y, ones(n, 1), RandomEffect[]; niter = 42_000, burnin = 2_000,
            thin = 1, nchains = 2, keep = [1], rng = Xoshiro(12))
        s = chain_summary(r.chains)
        it, ib = findfirst(==("t[2]"), s.parameter), findfirst(==("x[1]"), s.parameter)
        @test 0.2 < r.acceptance < 0.6
        @test r.t[1] == 0
        @test abs(r.t[2] - μt) < 4 * s.mcse_mean[it]
        @test abs(r.x[1] - μb) < 4 * s.mcse_mean[ib]
        @test all(s.rhat .< 1.01)
    end

    # A group (sire-like) effect with K = I: variance recovered on the liability scale
    @testset "random effect: recovery, chains, loglik" begin
        rng = Xoshiro(2026)
        q, per = 60, 30
        n = q * per
        grp = repeat(1:q; inner = per)
        sex = rand(rng, 1:2, n)
        u = sqrt(0.3) .* randn(rng, q)
        l = -0.4 .+ 0.3 .* (sex .== 2) .+ u[grp] .+ randn(rng, n)
        y = [li <= 0 ? 1 : li <= 0.8 ? 2 : 3 for li in l]
        X = hcat(ones(n), sex .== 2)
        Z = sparse(1:n, grp, 1.0, n, q)
        e = RandomEffect(Z, sparse(1.0I, q, q), 1.0)
        r = gibbs_threshold(y, X, [e]; νu = [6.0], niter = 3_000, burnin = 1_000, thin = 2, nchains = 2,
            keep = [1, 2], save_loglik = true, rng = Xoshiro(3))
        s = chain_summary(r.chains)
        @test s.parameter == ["t[2]", "G0[1][1,1]", "x[1]", "x[2]"]
        @test size(r.samples) == (2, r.nsample)
        @test r.nsample == 2_000
        @test size(r.chains.loglik) == (1_000, 2, n)
        @test all(<=(0), r.chains.loglik)
        @test 0.12 < r.G0[1][1, 1] < 0.6
        @test abs(r.t[2] - 0.8) < 0.15
        @test abs(r.x[2] - 0.3) < 0.15
        @test isfinite(waic(r.chains).elpd)
        # fixed variances: G0 stays at its starting value
        f = gibbs_threshold(y, X, [e]; νu = [6.0], niter = 300, burnin = 100, estimate_variances = false,
            rng = Xoshiro(4))
        @test f.G0[1][1, 1] == 1.0
        # seeded single chain is reproducible
        a1 = gibbs_threshold(y, X, [e]; νu = [6.0], niter = 200, burnin = 50, rng = Xoshiro(5))
        a2 = gibbs_threshold(y, X, [e]; νu = [6.0], niter = 200, burnin = 50, rng = Xoshiro(5))
        @test a1.samples == a2.samples
        # chains do not interfere: each chain of a multi-chain run (on threads when
        # available) equals a single-chain run from its own seed (fixed variances,
        # so no overdispersed start)
        kw = (νu = [6.0], niter = 300, burnin = 0, thin = 1, estimate_variances = false, keep = [1, 2])
        mc = gibbs_threshold(y, X, [e]; nchains = 3, rng = Xoshiro(6), kw...)
        seeds = rand(Xoshiro(6), UInt64, 3)
        for c in 2:3
            sc = gibbs_threshold(y, X, [e]; nchains = 1, rng = Xoshiro(seeds[c]), kw...)
            @test mc.chains.draws[:, c, :] == sc.chains.draws[:, 1, :]
        end
        # νu is required with random effects
        @test_throws ArgumentError gibbs_threshold(y, X, [e]; niter = 10, burnin = 2)
        # warning when the posterior is improper: p = 2, 3 categories, so νu must exceed 3
        @test_logs (:warn, r"improper") gibbs_threshold(y, X, [e]; νu = [3.0], niter = 10, burnin = 2)
        @test_logs gibbs_threshold(y, X, [e]; νu = [3.5], niter = 10, burnin = 2)
        @test_logs gibbs_threshold(y, X, [e]; νu = [3.0], estimate_variances = false, niter = 10, burnin = 2)
    end

    @testset "argument checks" begin
        X = hcat(ones(6), [0, 1, 0, 1, 0, 1])
        @test_throws ArgumentError gibbs_threshold([1, 2, 1, 2, 1, 2], X[:, 2:2], RandomEffect[])
        @test_throws ArgumentError gibbs_threshold([1, 3, 1, 3, 1, 3], X, RandomEffect[])
        @test_throws ArgumentError gibbs_threshold([1, 2, 1, 2, 1, 2], [X X[:, 1]], RandomEffect[])
        @test_throws ArgumentError gibbs_threshold([1, 1, 1, 1, 1, 1], X, RandomEffect[])
        @test_throws ArgumentError gibbs_threshold([1, 2, 3, 1, 2, 3], X, RandomEffect[]; t0 = [0.5, 1.0])
        @test_throws DimensionMismatch gibbs_threshold([1, 2, 1, 2], X, RandomEffect[])
    end
end
