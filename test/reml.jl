@testset "REML: random regression, heterogeneous residuals" begin
    # simulated: 20 founders, 60 offspring with 6 records each on two
    # Legendre coefficients; genetic, PE, 3 residual classes, 12 groups
    rng = Xoshiro(2026)
    nf, no, nr = 20, 60, 6
    sire = [zeros(Int, nf); rand(rng, 1:2:nf, no)]
    dam = [zeros(Int, nf); rand(rng, 2:2:nf, no)]
    n = nf + no
    Ai = sparse(ainv(DataFrame(sire = sire, dam = dam)))
    A = inv(Matrix(Ai))
    animal = repeat(nf+1:n, inner = nr)
    t = repeat(1:nr, outer = no)
    Φ = legendre(t, 2)
    class = [x ≤ 2 ? 1 : x ≤ 4 ? 2 : 3 for x in t]
    grp = t .+ nr .* (animal .% 2)
    G0 = [4.0 1.0; 1.0 2.0]
    P0 = [3.0 0.5; 0.5 1.0]
    σ² = [2.0, 3.0, 5.0]
    Ag = cholesky(Symmetric(A)).L * randn(rng, n, 2) * cholesky(G0).U
    Pp = randn(rng, no, 2) * cholesky(P0).U
    y = [sum(Φ[r, c] * (Ag[animal[r], c] + Pp[animal[r]-nf, c]) for c in 1:2) + grp[r] +
         sqrt(σ²[class[r]]) * randn(rng) for r in eachindex(t)]
    X, _ = incidence(grp)
    Za = incidence(animal, n)
    Zp = incidence(animal .- nf, no)
    effs(G, P) = [RandomEffect([Diagonal(Φ[:, c]) * Za for c in 1:2], Ai, G),
                  RandomEffect([Diagonal(Φ[:, c]) * Zp for c in 1:2], I, P)]
    res = HetClasses(t, [1:2, 3:4, 5:6], [2.5, 2.5, 4.0])
    @test res.class == class
    @test_throws ArgumentError HetClasses(t, [1:2, 3:4], [1.0, 1.0])
    @test_throws ArgumentError HetClasses([1, 1, 3], [1.0, 1.0, 1.0])

    # log-likelihood equals its dense definition
    Gs, Ps, ss = [3.5 0.8; 0.8 1.5], [2.5 0.3; 0.3 1.2], [2.5, 2.5, 4.0]
    Zg = reduce(hcat, [Diagonal(Φ[:, c]) * Za for c in 1:2])
    Zq = reduce(hcat, [Diagonal(Φ[:, c]) * Zp for c in 1:2])
    V = Zg * kron(Gs, A) * Zg' + Zq * kron(Ps, Matrix(1.0I, no, no)) * Zq' +
        Diagonal(ss[class])
    Vi = inv(Symmetric(Matrix(V)))
    Xd = Matrix(X)                            # full column rank (one column per group)
    P = Vi - Vi * Xd * ((Xd' * Vi * Xd) \ (Xd' * Vi))
    Ld = -0.5 * (y' * P * y + logdet(Symmetric(Matrix(V))) + logdet(Symmetric(Xd' * Vi * Xd)))
    @test reml(y, X, effs(Gs, Ps); residual = res, maxiter = 0).logL ≈ Ld

    # AI (natural and Cholesky scale) and EM reach the same maximum
    fit(; kw...) = reml(y, X, effs(Gs, Ps); residual = HetClasses(class, ss), kw...)
    rn = fit(; tol = 1e-10)
    rc = fit(; param = :cholesky, tol = 1e-10)
    re = fit(; method = :em, tol = 1e-12, maxiter = 5000)
    θn = rn.history[:, end]
    @test rc.logL ≈ rn.logL atol = 1e-6
    @test rc.history[:, end] ≈ θn rtol = 1e-4
    @test re.logL ≈ rn.logL atol = 1e-3           # EM converges slowly
    @test re.history[:, end] ≈ θn rtol = 1e-2
    @test rn.residual == θn[1:3] && isnan(rn.σ²e)
    @test rn.G0[1] ≈ [θn[4] θn[5]; θn[5] θn[6]]
    @test size(rn.AIinv) == (9, 9) && isposdef(Symmetric(rn.AIinv))
    @test rn.iterations < 30 && rc.iterations < 30
    @test length(rc.steps) == rc.iterations && all(0 .≤ rc.steps .≤ 1)

    # stopping on log L change; ntol adds the expected gain of the next step
    rl = fit(; param = :cholesky, ltol = 0.5)
    rln = fit(; param = :cholesky, ltol = 0.5, ntol = 1e-6)
    @test rl.iterations ≤ rln.iterations
    @test rln.logL ≈ rc.logL atol = 1e-5

    # stationary point: central finite differences of logL vanish
    function L(θ)
        G = [θ[4] θ[5]; θ[5] θ[6]]
        Pm = [θ[7] θ[8]; θ[8] θ[9]]
        reml(y, X, effs(G, Pm); residual = HetClasses(class, θ[1:3]), maxiter = 0).logL
    end
    g = [(h = 1e-4 * max(1, abs(θn[i])); e = zeros(9); e[i] = h; (L(θn + e) - L(θn - e)) / 2h)
         for i in 1:9]
    @test maximum(abs.(g) .* max.(1, abs.(θn))) < 1e-3

    # sparse back-end (fixed pattern, CHOLMOD, selected inverse) = dense
    rs = fit(; tol = 1e-10, backend = :sparse)
    @test rs.logL ≈ rn.logL atol = 1e-8
    @test rs.history[:, end] ≈ θn rtol = 1e-6
    @test rs.AIinv ≈ rn.AIinv rtol = 1e-6
    @test rs.solutions ≈ rn.solutions rtol = 1e-6
    rs0 = reml(y, X, effs(Gs, Ps); residual = res, maxiter = 0, backend = :sparse)
    @test rs0.logL ≈ Ld
    # constrained fixed effects are dropped in the sparse back-end
    Xc = [ones(length(y)) X]                  # rank-deficient: intercept + groups
    rcd = reml(y, Xc, effs(Gs, Ps); residual = res, zero = [2], maxiter = 3, backend = :dense)
    rcs = reml(y, Xc, effs(Gs, Ps); residual = res, zero = [2], maxiter = 3, backend = :sparse)
    @test rcs.logLs ≈ rcd.logLs
    @test rcs.solutions ≈ rcd.solutions rtol = 1e-8

    # one class and Homogeneous agree with the σ²e form
    h1 = reml(y, X, effs(Gs, Ps); σ²e = 3.0, tol = 1e-10)
    h2 = reml(y, X, effs(Gs, Ps); residual = Homogeneous(3.0), tol = 1e-10)
    h3 = reml(y, X, effs(Gs, Ps); residual = HetClasses(ones(Int, length(y)), [3.0]),
              tol = 1e-10)
    @test h1.history[:, end] ≈ h2.history[:, end]
    @test h3.logL ≈ h1.logL atol = 1e-6
    @test h1.σ²e ≈ h1.residual[1]

    # MultiTrait with one trait and one record per group = HetClasses
    m1 = reml(y, X, effs(Gs, Ps); residual = MultiTrait(ones(Int, length(y)), 1:length(y),
              [fill(s, 1, 1) for s in ss]; class = class), maxiter = 2)
    h4 = reml(y, X, effs(Gs, Ps); residual = HetClasses(class, ss), maxiter = 2)
    @test m1.logLs ≈ h4.logLs && m1.residual ≈ h4.residual
end
@testset "REML: multi-trait random regression, missing records" begin
    # two traits recorded at times 1:6 on 60 offspring, about a quarter
    # of the records missing; genetic RR (Legendre(2) per trait, 4 × 4
    # G0), PE intercept per trait, residual 2 × 2 per animal and time
    # with two classes of time
    rng = Xoshiro(11)
    nf, no, nt = 20, 60, 6
    sire = [zeros(Int, nf); rand(rng, 1:2:nf, no)]
    dam = [zeros(Int, nf); rand(rng, 2:2:nf, no)]
    n = nf + no
    Ai = sparse(ainv(DataFrame(sire = sire, dam = dam)))
    A = inv(Matrix(Ai))
    G0 = [4.0 1.0 2.0 0.5; 1.0 2.0 0.5 0.8; 2.0 0.5 5.0 1.0; 0.5 0.8 1.0 2.5]
    P0 = [3.0 1.0; 1.0 2.0]
    R0 = [[4.0 1.5; 1.5 3.0], [6.0 2.0; 2.0 5.0]]
    Ag = cholesky(Symmetric(A)).L * randn(rng, n, 4) * cholesky(G0).U
    Pp = randn(rng, no, 2) * cholesky(P0).U
    animal, time, trait, y = Int[], Int[], Int[], Float64[]
    Φt = legendre(1:nt, 2)
    for a in nf+1:n, s in 1:nt
        c = s ≤ 3 ? 1 : 2
        e = cholesky(R0[c]).L * randn(rng, 2)
        for tr in 1:2
            (tr == 2 ? rand(rng) < 0.35 : rand(rng) < 0.1) && continue
            push!(animal, a); push!(time, s); push!(trait, tr)
            u = sum(Φt[s, k] * Ag[a, 2(tr-1)+k] for k in 1:2)
            push!(y, 10tr + 0.5s + u + Pp[a-nf, tr] + e[tr])
        end
    end
    class = [s ≤ 3 ? 1 : 2 for s in time]
    Φ = legendre(time, 2)
    Za = incidence(animal, n)
    Zp = incidence(animal .- nf, no)
    X, _ = incidence(2 .* time .+ trait)     # trait × time means
    Zg = [Diagonal(Φ[:, k] .* (trait .== tr)) * Za for tr in 1:2 for k in 1:2]
    Zq = [Diagonal(Float64.(trait .== tr)) * Zp for tr in 1:2]
    effs(G, P) = [RandomEffect(Zg, Ai, G), RandomEffect(Zq, I, P)]
    grp = collect(zip(animal, time))
    mt(Rs) = MultiTrait(trait, grp, Rs; class = class)
    @test_throws ArgumentError MultiTrait([1, 1], [1, 1], [1.0 0; 0 1])      # trait twice
    @test_throws ArgumentError reml(y, X, effs(G0, P0);                     # never together
                                    residual = MultiTrait(trait, 1:length(y), [4.0 1; 1 3]))

    # log-likelihood equals its dense definition
    Gs = G0 + 0.5I
    Ps = [2.5 0.5; 0.5 1.5]
    Rs = [[3.0 1.0; 1.0 2.5], [5.0 1.0; 1.0 4.0]]
    Zgm = reduce(hcat, Zg)
    Zqm = reduce(hcat, Zq)
    Rd = zeros(length(y), length(y))
    for i in eachindex(y), j in eachindex(y)
        grp[i] == grp[j] && (Rd[i, j] = Rs[class[i]][trait[i], trait[j]])
    end
    V = Zgm * kron(Gs, A) * Zgm' + Zqm * kron(Ps, Matrix(1.0I, no, no)) * Zqm' + Rd
    Vi = inv(Symmetric(Matrix(V)))
    Xd = Matrix(X)
    P = Vi - Vi * Xd * ((Xd' * Vi * Xd) \ (Xd' * Vi))
    Ld = -0.5 * (y' * P * y + logdet(Symmetric(Matrix(V))) + logdet(Symmetric(Xd' * Vi * Xd)))
    @test reml(y, X, effs(Gs, Ps); residual = mt(Rs), maxiter = 0).logL ≈ Ld
    @test reml(y, X, effs(Gs, Ps); residual = mt(Rs), maxiter = 0, backend = :sparse).logL ≈ Ld

    # AI (natural and Cholesky scale) and EM reach the same maximum
    fit(; kw...) = reml(y, X, effs(Gs, Ps); residual = mt(Rs), kw...)
    rn = fit(; tol = 1e-10)
    rc = fit(; param = :cholesky, tol = 1e-10)
    re = fit(; method = :em, tol = 1e-12, maxiter = 5000)
    θn = rn.history[:, end]
    np = length(θn)
    @test np == 6 + 10 + 3
    @test rc.logL ≈ rn.logL atol = 1e-6
    @test rc.history[:, end] ≈ θn rtol = 1e-4
    @test re.logL ≈ rn.logL atol = 1e-3
    @test all(diff(re.logLs) .> -1e-8)                 # EM never decreases log L
    @test rn.R0[2] ≈ [θn[4] θn[5]; θn[5] θn[6]] && rn.residual == θn[1:6]
    @test isposdef(Symmetric(rn.AIinv)) && rn.iterations < 30

    # stationary point: central finite differences of logL vanish
    function L(θ)
        m = Breeding._unpack(θ, [2, 2, 4, 2])
        reml(y, X, effs(m[3], m[4]); residual = mt(m[1:2]), maxiter = 0).logL
    end
    g = [(h = 1e-4 * max(1, abs(θn[i])); e = zeros(np); e[i] = h; (L(θn + e) - L(θn - e)) / 2h)
         for i in 1:np]
    @test maximum(abs.(g) .* max.(1, abs.(θn))) < 1e-3

    # sparse back-end = dense
    rs = fit(; tol = 1e-10, backend = :sparse)
    @test rs.logL ≈ rn.logL atol = 1e-8
    @test rs.history[:, end] ≈ θn rtol = 1e-6
    @test rs.AIinv ≈ rn.AIinv rtol = 1e-6

    # constraints: a residual covariance fixed, two variances equal;
    # the constrained maximum is stationary in the free directions
    rf = fit(; fix = [5], equal = [[1, 4]], tol = 1e-10)
    θf = rf.history[:, end]
    @test all(rf.history[5, :] .== Rs[2][1, 2]) && θf[1] == θf[4]
    @test rf.logL < rn.logL
    dirs = [Matrix(1.0I, np, np)[:, setdiff(1:np, [1, 4, 5])] [1; zeros(2); 1; zeros(np - 4)]]
    gd = [(h = 1e-4 * max(1, maximum(abs, d .* θf)); (L(θf + h * d) - L(θf - h * d)) / 2h)
          for d in eachcol(dirs)]
    @test maximum(abs, gd) < 1e-3
    @test size(rf.AIinv) == (np, np) && all(rf.AIinv[5, :] .== 0)
    @test_throws ArgumentError fit(; fix = [5], param = :cholesky)
    @test_throws ArgumentError fit(; fix = [5], equal = [[5, 6]])

    # wide layout: rows of an n × t table are the residual groups
    Yw = [missing 1.0; 2.0 3.0; 4.0 missing; 5.0 6.5; 7.0 8.0; 2.5 missing]
    yw, ow = mt_stack(Yw)
    mw = MultiTrait(ow, [2.0 0.5; 0.5 1.0])
    @test mw.trait == [1, 1, 1, 1, 1, 2, 2, 2, 2] && mw.group == [1, 2, 3, 4, 5, 6, 1, 3, 4]
    Xw = reduce(hcat, mt_blocks(ow, [ones(6, 1), ones(6, 1)]))
    Vw = Matrix(inv(Matrix(mt_rinv([2.0 0.5; 0.5 1.0], ow))))
    Viw = inv(Symmetric(Vw))
    Pw = Viw - Viw * Xw * ((Xw' * Viw * Xw) \ (Xw' * Viw))
    Lw = -0.5 * (yw' * Pw * yw + logdet(Symmetric(Vw)) + logdet(Symmetric(Xw' * Viw * Xw)))
    @test reml(yw, Xw, RandomEffect[]; residual = mw, maxiter = 0).logL ≈ Lw
    @test nested([1.0 2; 3 4; 5 6], [2, 1, 2]) == sparse([0 0 1 2; 3 4 0 0; 0 0 5 6])
end

@testset "REML: V-space back-end" begin
    # 300 genotyped animals, two records each (in shuffled order), dense
    # kernels; V-space equals the MME (dense) back-end. Repeated records
    # keep every variance away from zero, whatever numbers the RNG of
    # the Julia version draws.
    rng = Xoshiro(20261224)
    q, m = 300, 400
    n = 2q
    M = Float64.(rand(rng, 0:2, q, m))
    Mc = M .- sum(M; dims = 1) ./ q
    G = Mc * Mc' ./ m
    G = 0.95 .* G ./ (sum(diag(G)) / q) + 0.05I
    D = Matrix(Symmetric(G .^ 2)) + 0.05I
    gi, di = inv(Symmetric(G)), inv(Symmetric(D))
    gi, di = Matrix((gi + gi') / 2), Matrix((di + di') / 2)
    ord = shuffle(rng, repeat(1:q, 2))
    u = cholesky(Symmetric(G)).L * randn(rng, q) .* sqrt(3.0)
    v = cholesky(Symmetric(D)).L * randn(rng, q)
    grp = rand(rng, 1:3, n)
    class = rand(rng, 1:2, n)
    y = [5.0 + grp[k] + u[ord[k]] + v[ord[k]] + randn(rng) * sqrt(class[k] == 1 ? 3.0 : 6.0) for k in 1:n]
    X, _ = incidence(grp)
    Z = incidence(ord, q)
    for (effs, res) in (([RandomEffect(Z, gi, 2.0)], Homogeneous(4.0)),
                        ([RandomEffect(Z, gi, 2.0), RandomEffect(Z, di, 1.0)],
                         HetClasses(class, [4.0, 4.0])))
        @test Breeding._vspace_ok(effs, res, n)
        rd = reml(y, X, effs; residual = res, backend = :dense, tol = 1e-10)
        rv = reml(y, X, effs; residual = res, backend = :vspace, tol = 1e-10)
        ra = reml(y, X, effs; residual = res, tol = 1e-10)          # :auto picks :vspace
        @test rv.logL ≈ rd.logL rtol = 1e-10
        @test ra.logL == rv.logL
        @test [G0[1] for G0 in rv.G0] ≈ [G0[1] for G0 in rd.G0] rtol = 1e-6
        @test [R[1] for R in rv.R0] ≈ [R[1] for R in rd.R0] rtol = 1e-6
        @test rv.AIinv ≈ rd.AIinv rtol = 1e-5
        @test rv.solutions ≈ rd.solutions rtol = 1e-5 atol = 1e-8
    end
    # not eligible: sparse K⁻¹, multi-component, MultiTrait
    @test !Breeding._vspace_ok([RandomEffect(Z, sparse(gi), 2.0)], Homogeneous(1.0), n)
    @test_throws ArgumentError reml(y, X, [RandomEffect(Z, sparse(gi), 2.0)]; σ²e = 4.0, backend = :vspace)
end

@testset "REML: AIinv at a singular AI matrix" begin
    A = [2.0 1.0; 1.0 3.0]
    @test Breeding._aiinv(A) ≈ inv(A)
    S = [1.0 1.0; 1.0 1.0]                      # exactly singular
    @test Breeding._aiinv(S) ≈ pinv(S)
end

@testset "REML: unstructured G, rank-1 truth (near the boundary)" begin
    # 4 environments, rank-1 genetic covariance among them: the REML
    # estimate is close to singular. Every iterate stays positive
    # definite with condition number ≤ 1e10, and the AI fit reaches the
    # log-likelihood of a long EM run.
    rng = Xoshiro(7)
    E, q = 4, 120
    λ = [2.0, 1.5, -1.0, 0.5]
    G = λ * λ'
    g = randn(rng, q) * λ'                      # q × E, rank 1
    env = repeat(1:E, inner = q)
    gen = repeat(1:q, outer = E)
    keep = rand(rng, length(env)) .< 0.8
    env, gen = env[keep], gen[keep]
    y = [3.0 * e + g[i, e] + randn(rng) * sqrt(1.0 + e / 2) for (i, e) in zip(gen, env)]
    X, _ = incidence(env)
    Zs = [sparse(findall(==(e), env), gen[env.==e], 1.0, length(y), q) for e in 1:E]
    res = HetClasses(env, fill(2.0, E))
    G0 = Matrix(1.0I, E, E) .+ 0.1
    for param in (:cholesky, :natural)
        r = reml(y, X, [RandomEffect(Zs, I, G0)]; residual = res, param, maxiter = 300)
        ev = eigvals(Symmetric(r.G0[1]))
        @test isfinite(r.logL)
        @test ev[1] > 0 && ev[1] ≥ 1e-10 * ev[end] * (1 - 1e-6)
        @test all(diff(r.logLs) .≥ -1e-9)               # never decreases
        rem = reml(y, X, [RandomEffect(Zs, I, G0)]; residual = res, method = :em, maxiter = 3000, tol = 1e-12)
        @test r.logL ≥ rem.logL - 1e-3
    end
end

@testset "REML: a single variance component at 0 (Cholesky scale)" begin
    # Kernel G and its Hadamard square GG, y simulated from G only; with
    # these designs the REML estimate of the GG variance is 0. The data
    # come from an explicit LCG, so they do not depend on the RNG streams
    # of the Julia version. Breeding 0.8.6 took 100–378 AI iterations here
    # (the AI element of the log pivot, 4σ⁴AI_σσ, was swamped by the
    # modification τI, and steps shrank with σ²); the fit must reach the
    # boundary quickly and equal the model without GG.
    function design(seed; q = 300, m = 500)
        lcg = Ref(UInt32(seed))
        unif() = (lcg[] = lcg[] * 0x0019660d + 0x3c6ef35f; (lcg[] + 0.5) / 2.0^32)
        nrm() = sqrt(-2log(unif())) * cospi(2unif())
        p = [0.1 + 0.8unif() for _ in 1:m]
        M = [Float64((unif() < p[j]) + (unif() < p[j])) for i in 1:q, j in 1:m]
        Mc = M .- sum(M; dims = 1) ./ q
        G = Mc * Mc' ./ m
        G = 0.95 .* G ./ (sum(diag(G)) / q) + 0.05I
        GG = G .^ 2
        GG = 0.95 .* GG ./ (sum(diag(GG)) / q) + 0.05I
        u = cholesky(Symmetric(G)).L * [nrm() for _ in 1:q] .* sqrt(2.0)
        grp = [1 + (i % 3) for i in 1:q]
        y = [5.0 + grp[i] + u[i] + 2nrm() for i in 1:q]
        inv2(K) = (Ki = inv(Symmetric(K)); Matrix((Ki + Ki') / 2))
        y, grp, inv2(G), inv2(GG)
    end
    for seed in (2, 4, 10)
        y, grp, gi, ggi = design(seed)
        X, _ = incidence(grp)
        Z = incidence(collect(1:length(y)), length(y))
        r = reml(y, X, [RandomEffect(Z, gi, 1.0), RandomEffect(Z, ggi, 1.0)];
                 σ²e = 3.0, param = :cholesky, maxiter = 500)
        r1 = reml(y, X, [RandomEffect(Z, gi, 1.0)]; σ²e = 3.0, param = :cholesky)
        @test r.iterations ≤ 30
        @test r.G0[2][1] < 1e-8 * r.G0[1][1]
        @test r.logL ≈ r1.logL atol = 1e-6
        @test r.G0[1][1] ≈ r1.G0[1][1] rtol = 1e-5
        @test r.σ²e ≈ r1.σ²e rtol = 1e-5
    end
end

@testset "REML: factor-analytic G (FA_k)" begin
    # Jacobian of vech(ΛΛ′ + Ψ) against central differences
    Λ = [1.2 0.0; -0.4 0.9; 0.7 0.3; 0.1 -0.5]
    ψ = [0.5, 0.8, 0.3, 1.1]
    v = Breeding._fa_pars(Λ, ψ)
    @test length(v) == Breeding._npar(4, 2) == 11
    f(w) = Breeding._pars(Breeding._unpack(w, [4], [Breeding._Blk(2, nothing)]))
    J = Breeding._fa_jacobian(Λ, ψ, false)
    Jd = reduce(hcat, [(f(v + 1e-6 * e) - f(v - 1e-6 * e)) / 2e-6 for e in eachcol(Matrix(1.0I, 11, 11))])
    @test J ≈ Jd atol = 1e-8
    φ = Breeding._to_phi(v, [4], [false], [Breeding._Blk(2, nothing)])
    @test Breeding._from_phi(φ, [4], [false], [Breeding._Blk(2, nothing)]) ≈ v
    @test Breeding._jacobian(v, [4], [false], [Breeding._Blk(2, nothing)]) ≈ J * Diagonal([ones(7); ψ])
    # starting values reproduce G where the FA structure is exact
    G = Λ * Λ' + Diagonal(ψ)
    s = Breeding._fa_start(G, 2)
    Ls, ps = Breeding._fa_parts(s, 4, 2)
    @test Ls[1, 2] == 0 && all(diag(Ls) .≥ 0) && all(ps .> 0)

    # E environments, q genotypes, 80% of the genotype × environment
    # cells recorded with two replicates each (with one record per cell,
    # the genetic and residual variance of an environment are confounded),
    # heterogeneous residuals
    function met(rng, Λ, ψ, q)
        E = size(Λ, 1)
        g = randn(rng, q, size(Λ, 2)) * Λ' + randn(rng, q, E) * Diagonal(sqrt.(ψ))
        env = repeat(1:E, inner = q)
        gen = repeat(1:q, outer = E)
        keep = rand(rng, length(env)) .< 0.8
        env, gen = repeat(env[keep], 2), repeat(gen[keep], 2)
        keep = trues(length(env))
        env, gen = env[keep], gen[keep]
        y = [2.0 * e + g[i, e] + randn(rng) * sqrt(1.0 + e / 4) for (i, e) in zip(gen, env)]
        X, _ = incidence(env)
        Zs = [sparse(findall(==(e), env), gen[env.==e], 1.0, length(y), q) for e in 1:E]
        y, X, Zs, HetClasses(env, fill(2.0, E))
    end

    # order 3, FA1 has as many parameters as an unstructured matrix: same
    # maximum, inside the parameter space
    y, X, Zs, res = met(Xoshiro(11), reshape([2.0, 1.5, 1.2], 3, 1), [1.0, 0.8, 1.2], 400)
    G0 = Matrix(1.0I, 3, 3) .+ 0.5
    ru = reml(y, X, [RandomEffect(Zs, I, G0)]; residual = res, param = :cholesky)
    rf = reml(y, X, [RandomEffect(Zs, I, G0)]; residual = res, param = :cholesky,
              structure = [FactorAnalytic(1)])
    @test rf.iterations < 200
    @test rf.logL ≈ ru.logL atol = 1e-6
    @test rf.G0[1] ≈ ru.G0[1] rtol = 1e-4
    @test rf.G0[1] ≈ rf.Λ[1] * rf.Λ[1]' + Diagonal(rf.ψ[1])
    @test size(rf.AIinv) == (3 + 6, 3 + 6)

    # order 5, FA2 truth: FA1 ≤ FA2 ≤ US; FA2 reaches the same maximum
    # from the default start and from the truth
    Λt = [1.5 0.0; 1.2 0.6; 0.8 -0.9; 1.0 0.4; -0.3 1.1]
    ψt = [0.4, 0.6, 0.3, 0.5, 0.7]
    y, X, Zs, res = met(Xoshiro(12), Λt, ψt, 300)
    G0 = Matrix(1.0I, 5, 5) .+ 0.3
    eff = [RandomEffect(Zs, I, G0)]
    ru = reml(y, X, eff; residual = res, param = :cholesky, maxiter = 500)
    r1 = reml(y, X, eff; residual = res, param = :cholesky, structure = [FactorAnalytic(1)])
    r2 = reml(y, X, eff; residual = res, param = :cholesky, structure = [FactorAnalytic(2)])
    r2t = reml(y, X, eff; residual = res, param = :cholesky, structure = [FactorAnalytic(Λt, ψt)])
    for r in (r1, r2, r2t)
        @test r.iterations < 200
        @test all(diff(r.logLs) .≥ -1e-9)
        @test all(r.ψ[1] .> 0)
    end
    @test r1.logL ≤ r2.logL + 1e-6
    @test r2.logL ≤ ru.logL + 1e-6
    @test r2.logL ≈ r2t.logL atol = 1e-5
    @test r2.G0[1] ≈ r2t.G0[1] rtol = 1e-3
    @test size(r2.Λ[1]) == (5, 2) && r2.Λ[1][1, 2] == 0
    @test size(r2.AIinv, 1) == size(r2.history, 1) == 5 + 14
    @test norm(r2.G0[1] - Λt * Λt' - Diagonal(ψt)) < norm(Λt * Λt' + Diagonal(ψt))   # sensible estimate

    # extended equations (u = (Λ ⊗ I)f + δ, no G₀⁻¹): with all ψ, the
    # same fit as through G₀⁻¹; reduced rank and ψ fixed at 0 in between
    r2e = reml(y, X, eff; residual = res, param = :cholesky, structure = [FactorAnalytic(2; extended = true)])
    @test r2e.logL ≈ r2.logL atol = 1e-6
    @test r2e.G0[1] ≈ r2.G0[1] rtol = 1e-4
    @test r2e.solutions ≈ r2.solutions rtol = 1e-4 atol = 1e-6
    @test size(r2e.AIinv) == size(r2.AIinv)
    rr2 = reml(y, X, eff; residual = res, param = :cholesky, structure = [ReducedRank(2)])
    rz = reml(y, X, eff; residual = res, param = :cholesky, structure = [FactorAnalytic(2; zero = [1, 3])])
    for r in (r2e, rr2, rz)
        @test r.iterations < 200
        @test all(diff(r.logLs) .≥ -1e-9)
    end
    @test rank(rr2.G0[1]; rtol = 1e-10) == 2
    @test rr2.G0[1] ≈ rr2.Λ[1] * rr2.Λ[1]'
    @test rz.ψ[1][[1, 3]] == [0.0, 0.0] && all(rz.ψ[1][[2, 4, 5]] .> 0)
    @test rr2.logL ≤ rz.logL + 1e-6
    @test rz.logL ≤ r2.logL + 1e-6
    @test size(rz.AIinv, 1) == size(rz.history, 1) == 5 + 9 + 5         # every ψ, 0 rows where fixed
    @test all(rz.AIinv[5+9+1, :] .== 0) && all(rz.AIinv[:, 5+9+3] .== 0) && all(rz.history[5+9+3, :] .== 0)
    # full rank: the Cholesky factor, the same maximum as unstructured
    rr5 = reml(y, X, eff; residual = res, param = :cholesky, structure = [ReducedRank(5)], maxiter = 500)
    @test rr5.logL ≈ ru.logL atol = 1e-5
    @test rr5.G0[1] ≈ ru.G0[1] rtol = 1e-3

    # argument checks
    @test_throws ArgumentError FactorAnalytic(0)
    @test_throws ArgumentError ReducedRank(0)
    @test_throws ArgumentError reml(y, X, eff; residual = res, param = :cholesky, structure = [ReducedRank(6)])
    @test_throws ArgumentError FactorAnalytic([1.0 0.5; 0.5 1.0; 0.2 0.1], [1.0, 1.0, 1.0])   # Λ[1, 2] ≠ 0
    @test_throws ArgumentError reml(y, X, eff; residual = res, structure = [FactorAnalytic(1)])   # :natural
    @test_throws ArgumentError reml(y, X, eff; residual = res, param = :cholesky, structure = [FactorAnalytic(5)])
    @test_throws ArgumentError reml(y, X, eff; residual = res, param = :cholesky, structure = [FactorAnalytic(4)])  # 5·4−6+5 > 15

    # multi-trait residuals (MultiTrait, missing records; two replicate
    # records per animal so that G₀ and R₀ separate): the extended
    # equations equal the G₀⁻¹ path, ReducedRank(T) the unstructured fit.
    # Here ψ₁ of FA1 is on the boundary: with autozero = false the G₀⁻¹
    # path stops early at its floor (curvature ∝ 1/ψ₁ along a curved
    # ridge, so the steps become tiny although the gradient is not)
    let rng = Xoshiro(5), T = 4, q = 300
        Gm = [1.2 0.0; 0.9 0.5; 0.6 -0.7; 1.0 0.3] * [1.2 0.0; 0.9 0.5; 0.6 -0.7; 1.0 0.3]' + Diagonal([0.3, 0.4, 0.2, 0.5])
        U = randn(rng, q, T) * cholesky(Gm).U
        Lr = cholesky(Symmetric(Matrix(1.5I(T) .+ 0.4))).U
        Er = [randn(rng, 1, T) * Lr for _ in 1:q, _ in 1:2]
        ob = rand(rng, q, T, 2) .< 0.75
        ob[:, 1, :] .= true
        cells = [(i, t, k) for t in 1:T for k in 1:2 for i in 1:q if ob[i, t, k]]
        ym = [2.0 * t + U[i, t] + Er[i, k][t] for (i, t, k) in cells]
        tr = [t for (i, t, k) in cells]
        nm = length(ym)
        Xm = sparse(1:nm, tr, 1.0, nm, T)
        Zm = [sparse(findall(==(t), tr), [i for (i, t2, k) in cells if t2 == t], 1.0, nm, q) for t in 1:T]
        resm = MultiTrait(tr, [(k - 1) * q + i for (i, t, k) in cells], Matrix(2.0I, T, T) .+ 0.2)
        effm = [RandomEffect(Zm, I, Matrix(1.0I, T, T) .+ 0.3)]
        fitm(st) = reml(ym, Xm, effm; residual = resm, param = :cholesky, structure = st)
        mu = fitm(nothing)
        m1 = fitm([FactorAnalytic(1)])
        m1e = fitm([FactorAnalytic(1; extended = true)])
        m1n = fitm([FactorAnalytic(1; autozero = false)])
        mr = fitm([ReducedRank(T)])
        @test m1.ψ[1][1] == 0 == m1e.ψ[1][1]
        @test m1e.logL ≈ m1.logL atol = 1e-5
        @test m1e.G0[1] ≈ m1.G0[1] rtol = 1e-3
        @test m1e.R0[1] ≈ m1.R0[1] rtol = 1e-3
        @test m1n.logL ≤ m1.logL + 1e-6
        @test mr.logL ≈ mu.logL atol = 1e-5
        @test m1.logL ≤ mu.logL + 1e-6
    end

    # Heywood case (true ψ₂ = 0): with autozero, ψ₂ is fixed at 0 once at
    # its floor; the same maximum as with ψ₂ fixed at 0 from the start, at
    # least that reached with ψ₂ left at the floor (which creeps). (`met`
    # assigns the testset's y and X: run last.)
    ψh = [0.4, 0.0, 0.3, 0.5, 0.7]
    yh, Xh, Zh, resh = met(Xoshiro(21), Λt, ψh, 300)   # ψ₂ on the boundary with Julia 1.10 and 1.13
    effh = [RandomEffect(Zh, I, G0)]
    ha = reml(yh, Xh, effh; residual = resh, param = :cholesky, structure = [FactorAnalytic(2)])
    hn = reml(yh, Xh, effh; residual = resh, param = :cholesky, structure = [FactorAnalytic(2; autozero = false)])
    hz = reml(yh, Xh, effh; residual = resh, param = :cholesky, structure = [FactorAnalytic(2; zero = [2])])
    @test hn.ψ[1][2] < 1e-6 * maximum(diag(hn.G0[1]))         # on the boundary
    @test ha.ψ[1][2] == 0 && all(ha.ψ[1][[1, 3, 4, 5]] .> 0)
    @test all(diff(ha.logLs) .≥ -1e-6)
    @test ha.logL ≥ hn.logL - 1e-6
    @test ha.logL - hn.logL < 1e-3
    @test ha.logL ≈ hz.logL atol = 1e-5
    @test ha.G0[1] ≈ hz.G0[1] rtol = 1e-3
    @test size(ha.AIinv, 1) == size(ha.history, 1) == size(hn.AIinv, 1) == 5 + 14
    @test all(ha.AIinv[5+9+2, :] .== 0) && ha.history[5+9+2, end] == 0
    @test ha.iterations < 200 && ha.iterations ≤ hn.iterations
end
