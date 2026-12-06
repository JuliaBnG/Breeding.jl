@testset "matrix-free MME (MMEOperator, block-Jacobi PCG)" begin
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
            for pc in (:block, :jacobi)
                r = solve_mme(mo; zero, precond = pc, tol = 1e-12, info = true)
                @test r.converged
                @test maximum(abs, r.x - xe) < 1e-7 * maximum(abs, xe)
                @test all(r.x[zero] .== 0)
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
        @test_throws ArgumentError RandomEffect(Z, "not an operator", 0.4)
        @test_throws ArgumentError reml(y, X, [RandomEffect(Z, OpWrap(Ainv), 0.4)]; σ²e = 0.6)
        @test_throws ArgumentError gibbs(y, X, [RandomEffect(Z, OpWrap(Ainv), 0.4)]; σ²e = 0.6, niter = 10, burnin = 0)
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
        end
    end
end
