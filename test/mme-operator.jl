@testset "matrix-free MME (MMEOperator, block-Jacobi and Cholesky PCG)" begin
    rng = Xoshiro(141)
    N = 600
    s = [i <= 60 ? 0 : rand(rng, 1:i-1) for i in 1:N]
    d = [i <= 60 ? 0 : rand(rng, 1:i-1) for i in 1:N]
    Ainv = SparseMatrixCSC{Float64,Int}(ainv(DataFrame(sire = s, dam = d)))
    obs = sort(randperm(rng, N)[1:400])
    nobs = length(obs)
    Z = sparse(1:nobs, obs, 1.0, nobs, N)
    sex = rand(rng, ["M", "F"], nobs)
    X, _ = incidence(sex; levels = ["M", "F"])
    y = randn(rng, nobs) .+ 2

    @testset "single trait: equal to the explicit equations" begin
        me = mme(y, X, [RandomEffect(Z, Ainv, 0.4)]; σ²e = 0.6)
        mo = mme(y, X, [RandomEffect(Z, OpWrap(Ainv), 0.4)]; σ²e = 0.6)
        @test mo isa MMEOperator
        xe = solve_mme(me)
        for pc in (:block, :jacobi)
            r = solve_mme(mo; precond = pc, tol = 1e-12, info = true)
            @test r.converged
            @test maximum(abs, r.x - xe) < 1e-8
        end
        @test solutions(mo, xe).random[1] ≈ solutions(me, xe).random[1]
        # with the exact matrix as the sparse stand-in, the Cholesky preconditioner is exact
        r = solve_mme(mo; precond = :cholesky, precond_kinv = o -> o.K, tol = 1e-12, info = true)
        @test r.converged && r.iterations <= 2
        @test maximum(abs, r.x - xe) < 1e-8
        # a warm start from the solution converges at once
        @test solve_mme(mo; x0 = xe, tol = 1e-8, info = true).iterations <= 1
        # too few iterations: a warning, and converged = false
        r = @test_logs (:warn, r"maxiter") solve_mme(mo; maxiter = 2, info = true)
        @test !r.converged && r.iterations == 2
    end

    @testset "direct–maternal (2 components), zero constraint, weights" begin
        dam = [d[i] == 0 ? rand(rng, 1:60) : d[i] for i in obs]
        Zm = sparse(1:nobs, dam, 1.0, nobs, N)
        G0 = [0.3 -0.05; -0.05 0.15]
        X3 = hcat(X, randn(rng, nobs))
        w = 0.5 .+ rand(rng, nobs)
        me = mme(y, X3, [RandomEffect([Z, Zm], Ainv, G0)]; Rinv = w ./ 0.5)
        mo = mme(y, X3, [RandomEffect([Z, Zm], OpWrap(Ainv), G0)]; Rinv = w ./ 0.5)
        for zero in (Int[], [2])
            xe = solve_mme(me; zero)
            for pc in (:block, :jacobi, :cholesky)
                r = solve_mme(mo; zero, precond = pc, precond_kinv = o -> o.K, tol = 1e-12, info = true)
                @test r.converged
                @test maximum(abs, r.x - xe) < 1e-7 * maximum(abs, xe)
                @test all(r.x[zero] .== 0)
                pc == :cholesky && @test r.iterations <= 2
            end
        end
        it(pc) = solve_mme(mo; precond = pc, tol = 1e-10, info = true).iterations
        @test it(:block) <= it(:jacobi)
    end

    @testset "an operator effect next to a matrix effect" begin
        pe = rand(rng, 1:80, nobs)                          # e.g. permanent environment
        Zp = sparse(1:nobs, pe, 1.0, nobs, 80)
        me = mme(y, X, [RandomEffect(Z, Ainv, 0.3), RandomEffect(Zp, I, 0.1)]; σ²e = 0.6)
        mo = mme(y, X, [RandomEffect(Z, OpWrap(Ainv), 0.3), RandomEffect(Zp, I, 0.1)]; σ²e = 0.6)
        @test maximum(abs, solve_mme(mo; tol = 1e-12) - solve_mme(me)) < 1e-8
    end

    @testset "errors" begin
        mo = mme(y, X, [RandomEffect(Z, OpWrap(Ainv), 0.4)]; σ²e = 0.6)
        @test_throws ArgumentError solve_mme(mo; method = :direct)
        @test_throws ArgumentError solve_mme(mo; precond = :ilu)
        @test_throws ArgumentError solve_mme(mo; precond = :cholesky)            # no stand-in for OpWrap
        @test_throws DimensionMismatch solve_mme(mo; precond = :cholesky, precond_kinv = o -> o.K[1:10, 1:10])
        @test_throws ArgumentError solve_mme(mo; precond = :cholesky, precond_kinv = o -> -10.0 * o.K)
        @test_throws ArgumentError RandomEffect(Z, "not an operator", 0.4)
        @test_throws ArgumentError reml(y, X, [RandomEffect(Z, OpWrap(Ainv), 0.4)]; σ²e = 0.6)
        @test_throws ArgumentError gibbs(y, X, [RandomEffect(Z, OpWrap(Ainv), 0.4)]; σ²e = 0.6, niter = 10, burnin = 0)
    end

    @testset "several systems together (shared K⁻¹ product)" begin
        dam = [d[i] == 0 ? rand(rng, 1:60) : d[i] for i in obs]
        Zm = sparse(1:nobs, dam, 1.0, nobs, N)
        K = CountOp(Ainv, Int[])                  # one operator shared by three systems
        K2 = CountOp(Ainv, Int[])                 # a second object: its own product
        y2 = randn(rng, nobs)
        obs3 = sort(randperm(rng, N)[1:150])      # few records: converges at another pace
        Z3 = sparse(1:150, obs3, 1.0, 150, N)
        y3 = randn(rng, 150)
        ms = [mme(y, X, [RandomEffect(Z, K, 0.4)]; σ²e = 0.6),
              mme(y2, X, [RandomEffect([Z, Zm], K, [0.3 -0.05; -0.05 0.15])]; σ²e = 0.5),
              mme(y3, ones(150, 1), [RandomEffect(Z3, K, 0.2)]; σ²e = 0.8),
              mme(y2, X, [RandomEffect(Z, K2, 0.25)]; σ²e = 0.75)]
        zero = [Int[], [2], Int[], Int[]]
        x0 = [nothing, nothing, nothing, fill(0.1, length(ms[4].rhs))]
        # stand-in for :cholesky: a perturbed A⁻¹, so that PCG needs a few iterations
        pk = o -> o.K + 0.3I
        for crit in (:residual, :change), pc in (:block, :jacobi, :cholesky)
            sep = [solve_mme(ms[s]; zero = zero[s], x0 = x0[s], precond = pc, precond_kinv = pk,
                             criterion = crit, tol = 1e-10, info = true) for s in eachindex(ms)]
            empty!(K.ncols); empty!(K2.ncols)
            tog = solve_mme(ms; zero, x0, precond = pc, precond_kinv = pk, criterion = crit, tol = 1e-10, info = true)
            @test length(tog) == 4
            for s in eachindex(ms)
                @test tog[s].converged
                @test tog[s].iterations == sep[s].iterations
                @test maximum(abs, tog[s].x - sep[s].x) <= 1e-12 * maximum(abs, sep[s].x)
            end
            @test all(tog[2].x[[2]] .== 0)
            # one product of K per iteration, with the columns of the systems still iterating
            its = [r.iterations for r in tog[1:3]]
            @test length(K.ncols) == maximum(its) + 1
            @test K.ncols[1] == 4                  # 1 + 2 + 1 columns
            @test K.ncols[end] == sum(c for (c, i) in zip((1, 2, 1), its) if i == maximum(its))
            @test length(K2.ncols) == tog[4].iterations + 1 && all(==(1), K2.ncols)
        end
        # plain solutions, defaults, one system, and the warning at maxiter
        @test solve_mme(ms[1:1]; tol = 1e-10)[1] ≈ solve_mme(ms[1]; tol = 1e-10)
        r = @test_logs (:warn, r"system 1.*maxiter") (:warn, r"system 2.*maxiter") solve_mme(ms[1:2]; maxiter = 2, info = true)
        @test all(x -> !x.converged && x.iterations == 2, r)
        @test isempty(solve_mme(MMEOperator[]))
        @test_throws DimensionMismatch solve_mme(ms; zero = [Int[]])
        @test_throws DimensionMismatch solve_mme(ms; x0 = [nothing])
        @test_throws DimensionMismatch solve_mme(ms; x0 = [zeros(3), nothing, nothing, nothing])
        @test_throws ArgumentError solve_mme(ms; method = :direct)
        @test_throws ArgumentError solve_mme(ms; precond = :ilu)
        @test_throws ArgumentError solve_mme(ms; precond = :cholesky)            # no stand-in for CountOp
        @test_throws ArgumentError solve_mme(ms; criterion = :other)
    end

    # with RelationshipMatrices' HinvAPYOperator (≥ 0.7.13)
    if isdefined(RelationshipMatrices, :hinv_apy_operator)
        @testset "ssGBLUP with HinvAPYOperator equals hinv_apy" begin
            nlc = 400
            p = 0.1 .+ 0.8 .* rand(rng, nlc)
            hap = falses(nlc, 2N)
            for i in 1:N, h in 1:2
                par = h == 1 ? s[i] : d[i]
                hap[:, 2i-2+h] = par == 0 ? rand(rng, nlc) .< p :
                                 ifelse.(rand(rng, Bool, nlc), hap[:, 2par-1], hap[:, 2par])
            end
            gen = sort(randperm(rng, N)[1:250])
            gt = Int8.(hap[:, 1:2:end] .+ hap[:, 2:2:end])[:, gen]
            core = sort(randperm(rng, 250)[1:80])
            ped = DataFrame(sire = s, dam = d)
            H = hinv_apy(ped, gt, p, gen, core; delta = 0.05)
            op = RelationshipMatrices.hinv_apy_operator(ped, gt, p, gen, core; delta = 0.05)
            xe = solve_mme(mme(y, X, [RandomEffect(Z, H, 0.4)]; σ²e = 0.6))
            xo = solve_mme(mme(y, X, [RandomEffect(Z, op, 0.4)]; σ²e = 0.6); tol = 1e-12)
            @test maximum(abs, xo - xe) < 1e-8
            # two systems with the same operator, solved together
            ms = [mme(y, X, [RandomEffect(Z, op, 0.4)]; σ²e = 0.6),
                  mme(randn(rng, nobs), X, [RandomEffect(Z, op, 0.2)]; σ²e = 0.8)]
            sep = [solve_mme(m; tol = 1e-10, info = true) for m in ms]
            tog = solve_mme(ms; tol = 1e-10, info = true)
            @test [r.iterations for r in tog] == [r.iterations for r in sep]
            @test all(maximum(abs, t.x - r.x) <= 1e-8 * maximum(abs, r.x) for (t, r) in zip(tog, sep))
            # precond = :cholesky: A⁻¹ as the stand-in for H⁻¹, by default
            rc = solve_mme(ms[1]; precond = :cholesky, tol = 1e-12, info = true)
            @test rc.converged
            @test maximum(abs, rc.x - xe) < 1e-8
            @test solve_mme(ms[1]; precond = :cholesky, tol = 1e-10, info = true).iterations < sep[1].iterations
            sepc = [solve_mme(m; precond = :cholesky, tol = 1e-10, info = true) for m in ms]
            togc = solve_mme(ms; precond = :cholesky, tol = 1e-10, info = true)
            @test [r.iterations for r in togc] == [r.iterations for r in sepc]
            @test all(maximum(abs, t.x - r.x) <= 1e-8 * maximum(abs, r.x) for (t, r) in zip(togc, sepc))
        end
    end
end
