@testset "MCMC diagnostics and multiple chains" begin
    # reference values from MCMCDiagnosticTools.jl 0.3 (Stan's algorithms) for
    # deterministic, autocorrelated and skewed draws
    xr = [exp(0.5 * sin(0.37t + c) + 0.3 * sin(0.011 * t * t + 2c) + 0.2 * cos(1.3t * c))
          for t = 1:400, c = 1:4]
    @test ess_bulk(xr) ≈ 464.6284436138153 rtol = 1e-10
    @test ess_tail(xr) ≈ 1294.181623435855 rtol = 1e-10
    @test rhat(xr) ≈ 0.9986559083572508 rtol = 1e-10
    @test mcse_mean(xr) ≈ 0.02228697975577396 rtol = 1e-10

    rng = Xoshiro(11)
    ar(n, m, φ) = (x = zeros(n, m);
    for c = 1:m
        x[1, c] = randn(rng) / sqrt(1 - φ^2)
        for t = 2:n
            x[t, c] = φ * x[t-1, c] + randn(rng)
        end
    end;
    x)
    xi = randn(rng, 2000, 4)
    @test rhat(xi) < 1.01
    @test ess_bulk(xi) ≈ 8000 rtol = 0.15
    xa = ar(4000, 4, 0.5)                      # ESS ≈ S(1 − φ)/(1 + φ)
    @test ess_bulk(xa) ≈ 16000 / 3 rtol = 0.2
    @test mcse_mean(xa) ≈ std(xa) / sqrt(16000 / 3) rtol = 0.2
    xs = ar(1000, 4, 0.5) .+ [0 0 0 1.0]       # one chain elsewhere
    @test rhat(xs) > 1.05
    @test isnan(rhat(ones(100, 2)))
    @test mcse_quantile(xi, 0.5) ≈ sqrt(π / 2) / sqrt(8000) rtol = 0.3   # sd of the median
    @test_throws ArgumentError rhat(randn(rng, 3, 2))
    @test_throws ArgumentError mcse_quantile(xi, 1.0)

    xi1 = xi[1:1000, :]
    ch = SamplerChains(cat(xi1, xs; dims = 3), ["a", "b"])
    @test ch["a"] == xi1
    tab = chain_summary(ch)
    @test tab.parameter == ["a", "b"] && tab.ok == [true, false]
    @test tab.mean[1] ≈ mean(xi1)

    # Gibbs with fixed variances: the location parameters have the exact
    # normal posterior N(C⁻¹r, C⁻¹); four chains agree with it within MCSE
    nf = 20
    sire = [zeros(Int, nf); rand(rng, 1:10, 60)]
    dam = [zeros(Int, nf); rand(rng, 11:20, 60)]
    N = length(sire)
    Ki = sparse(ainv(DataFrame(sire = sire, dam = dam)))
    rec = (nf+1):N
    n = length(rec)
    Xg = ones(n, 1)
    Zg = sparse(1:n, collect(rec), ones(n), n, N)
    yg = 10 .+ randn(rng, n)
    σ²e, σ²u = 1.0, 0.5
    eff = [RandomEffect(Zg, Ki, σ²u)]
    W = [sparse(Xg) Zg]
    C = Matrix(W'W) ./ σ²e
    C[2:end, 2:end] .+= Matrix(Ki) ./ σ²u
    post_mean = C \ (W'yg ./ σ²e)
    post_var = diag(inv(C))
    keep = [1, 2, 30, 70]
    r = gibbs(yg, Xg, eff; σ²e, niter = 4000, burnin = 500, estimate_variances = false,
        nchains = 4, keep, rng = Xoshiro(5))
    @test size(r.chains) == (3500, 4, 2 + length(keep))
    @test r.nsample == 4 * 3500 && size(r.samples, 2) == 4 * 3500
    for (t, i) in enumerate(keep)
        d = r.chains["x[$i]"]
        @test abs(mean(d) - post_mean[i]) < 4mcse_mean(d)
        @test var(vec(d)) ≈ post_var[i] rtol = 0.1
        @test rhat(d) < 1.01
    end
    @test r.x[keep] ≈ [mean(r.chains["x[$i]"]) for i in keep]
    # reproducible for a seed, whatever the number of threads
    r2 = gibbs(yg, Xg, eff; σ²e, niter = 4000, burnin = 500, estimate_variances = false,
        nchains = 4, keep, rng = Xoshiro(5))
    @test r2.x == r.x && r2.chains.draws == r.chains.draws
    @test_throws ArgumentError gibbs(yg, Xg, eff; σ²e, niter = 10, burnin = 2, keep = [N + 2])
    @test_throws ArgumentError gibbs(yg, Xg, eff; σ²e, niter = 10, burnin = 2, nchains = 0)

    # bayes_snp: chains hold the scalar draws and the kept SNP effects; the
    # pooled posterior means are the means of the draws
    Zs = Float64.(rand(rng, 0:2, 80, 30))
    ys = Zs * (randn(rng, 30) .* (rand(rng, 30) .< 0.3)) .+ randn(rng, 80)
    rb = bayes_snp(ys, ones(80, 1), Zs; method = :Cpi, niter = 1200, burnin = 200,
        nchains = 3, keep = [3, 7], rng = Xoshiro(2))
    @test rb.chains.names == ["b[1]", "σ²e", "σ²g", "π", "nfit", "g[3]", "g[7]"]
    @test size(rb.chains) == (1000, 3, 7) && rb.nsample == 3000
    @test rb.σ²e ≈ mean(rb.chains["σ²e"])
    @test rb.π ≈ mean(rb.chains["π"])
    @test rb.g[3] ≈ mean(rb.chains["g[3]"]) && rb.b[1] ≈ mean(rb.chains["b[1]"])
    @test_throws ArgumentError bayes_snp(ys, ones(80, 1), Zs; keep = [31])
    @test_throws ArgumentError bayes_snp(ys, ones(80, 1), Zs; niter = 10, burnin = 10)

    # gibbs_mt: names of the draws and pooled means
    Y = [yg yg .+ randn(rng, n)]
    rm = gibbs_mt(Y, Xg, Zg, Ki; R0 = [1.0 0.3; 0.3 1.0], G0 = [0.5 0.2; 0.2 0.5],
        niter = 600, burnin = 100, nchains = 2, keep = [1], rng = Xoshiro(3))
    @test rm.chains.names == ["R[1,1]", "R[2,1]", "R[2,2]", "G0[1][1,1]", "G0[1][2,1]", "G0[1][2,2]", "x[1]"]
    @test rm.R[2, 1] ≈ mean(rm.chains["R[2,1]"])
    @test rm.x[1] ≈ mean(rm.chains["x[1]"])
end
