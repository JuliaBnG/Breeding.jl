@testset "Packed genotypes in bayes_snp" begin
    rng = Xoshiro(5)
    n, m = 203, 60                       # n not a multiple of 4 or 64
    H = rand(rng, Bool, n, 2m)           # phased alleles, individual-major
    Zi = [Int(H[k, 2i-1]) + Int(H[k, 2i]) for k = 1:n, i = 1:m]
    P = PackedGenotypes(Zi)
    @test size(P) == (n, m) && P == Zi && eltype(P) == Int8
    @test sizeof(P.data) == cld(n, 4) * m
    @test PackedGenotypes(Float64.(Zi)) == Zi
    @test_throws ArgumentError PackedGenotypes([0 3; 1 2])
    @test_throws ArgumentError PackedGenotypes([0 0.5; 1 2])
    @test_throws ArgumentError PackedGenotypes([0 missing; 1 2])
    G = Genotype(BitMatrix(H))
    X = [ones(n) randn(rng, n)]
    Z = Float64.(Zi)
    y = X * [1.0, 0.5] + Z * (randn(rng, m) .* (rand(rng, m) .< 0.2)) + randn(rng, n)
    fields = (:b, :g, :σ²g, :σ²e, :π, :inclusion, :nsample)
    for method in (:A, :B, :C, :Cpi, :R)
        kw = (; method, niter = 200, burnin = 50, keep = [1, 7], save_loglik = true)
        d = bayes_snp(y, X, Z; kw..., rng = Xoshiro(9))
        p = bayes_snp(y, X, P; kw..., rng = Xoshiro(9))
        g = bayes_snp(y, X, G; kw..., rng = Xoshiro(9))
        @test all(getfield(d, f) == getfield(p, f) for f in fields)    # bit for bit
        @test all(getfield(d, f) == getfield(g, f) for f in fields)
        @test d.chains.draws == p.chains.draws && d.chains.loglik == g.chains.loglik
    end
    @test_throws DimensionMismatch bayes_snp(y[1:end-1], X[1:end-1, :], P)
end
