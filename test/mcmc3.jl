@testset "BayesR" begin
    # exact enumeration of the 4^4 class configurations with σ²A, σ²e and π
    # fixed and a flat prior on the intercept
    rng = Xoshiro(17)
    n, p = 80, 4
    Z = Float64.(rand(rng, 0:2, n, p))
    X = ones(n, 1)
    q = vec(mean(Z; dims = 1)) ./ 2
    c = 1 ./ (2q .* (1 .- q))
    γ = [0, 1e-2, 1e-1, 0.5]
    σ²A, ve = 2.0, 1.0
    πv = [0.4, 0.3, 0.2, 0.1]
    y = 1 .+ Z * [0.0, 0.8, 0.0, -0.4] .+ randn(rng, n)
    lp, Eg, cfg = Float64[], Vector{Float64}[], Vector{Int}[]
    for idx in CartesianIndices(ntuple(_ -> 4, p))
        δ = collect(Tuple(idx))
        Dg = γ[δ] .* σ²A .* c
        V = Symmetric(ve * I + Z * Diagonal(Dg) * Z')
        Vi = inv(V)
        XVX = X' * Vi * X
        P = Vi - Vi * X * (XVX \ (X' * Vi))
        push!(lp, -0.5 * (logdet(V) + logdet(XVX) + dot(y, P * y)) + sum(log.(πv[δ])))
        push!(Eg, Dg .* (Z' * (P * y)))
        push!(cfg, δ)
    end
    w = exp.(lp .- maximum(lp))
    w ./= sum(w)
    exact_incl = [sum(w[t] for t in eachindex(w) if cfg[t][j] > 1) for j = 1:p]
    exact_g = sum(w .* Eg)
    r = bayes_snp(y, X, Z; method = :R, γ, σ²g = σ²A, σ²e = ve, π = πv,
        estimate_variances = false, niter = 31_000, burnin = 1_000, nchains = 4,
        keep = 1:p, rng = Xoshiro(3))
    @test r.inclusion ≈ exact_incl atol = 0.01
    for j = 1:p
        d = r.chains["g[$j]"]
        @test abs(mean(d) - exact_g[j]) < 4mcse_mean(d)
    end
    @test all(==(0.4), r.chains["π[1]"]) && r.π ≈ 0.4       # fixed
    @test all(==(σ²A), r.chains["σ²g"]) && r.σ²e == ve

    # the same posterior with centred genotypes and their frequencies
    rc = bayes_snp(y, X, Z .- mean(Z; dims = 1); method = :R, freq = q, γ, σ²g = σ²A,
        σ²e = ve, π = πv, estimate_variances = false, niter = 31_000, burnin = 1_000,
        nchains = 4, rng = Xoshiro(4))
    @test rc.inclusion ≈ exact_incl atol = 0.01

    # estimated variances and π; a monomorphic SNP is left out
    Zm = Float64.(rand(rng, 0:2, 150, 12))
    Zm[:, 5] .= 2
    ym = 2 .+ Zm * [0.5; zeros(11)] .+ randn(rng, 150)
    r = bayes_snp(ym, ones(150, 1), Zm; method = :R, niter = 2_000, burnin = 500,
        nchains = 2, keep = [1, 5], save_loglik = true, ppc = (; sd = std), rng = Xoshiro(5))
    @test r.chains.names[end-4:end] == ["ppc[sd]", "π[1]", "π[2]", "π[3]", "π[4]"]
    @test all(x -> isapprox(x, 1; atol = 1e-12),
        sum(r.chains["π[$k]"] for k = 1:4))
    @test r.inclusion[5] == 0 && all(==(0), r.chains["g[5]"])
    @test r.inclusion[1] > 0.9
    @test size(r.chains.loglik) == (1500, 2, 150)
    @test r.π ≈ mean(r.chains["π[1]"])
    rh = bayes_snp(ym, ones(150, 1), Zm; method = :R, niter = 600, burnin = 100,
        prior = :half_t, νt = 3, Ae = 1.0, Ag = 1.0, rng = Xoshiro(6))
    @test all(isfinite, rh.chains.draws)

    # argument checks
    @test_throws ArgumentError bayes_snp(ym, ones(150, 1), Zm; method = :R, γ = [0.0])
    @test_throws ArgumentError bayes_snp(ym, ones(150, 1), Zm; method = :R, dirichlet = [1.0, 1.0])
    @test_throws ArgumentError bayes_snp(ym, ones(150, 1), Zm; method = :R, π = [0.5, 0.5])
    @test_throws ArgumentError bayes_snp(ym, ones(150, 1), Zm; method = :C, π = [0.5, 0.5])
    @test_throws ArgumentError bayes_snp(ym, ones(150, 1), Zm; method = :R, freq = fill(0.3, 3))
    @test_throws ArgumentError bayes_snp(ym, ones(150, 1), Zm; method = :A, estimate_variances = false)
end
