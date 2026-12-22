@testset "AR1 × AR1 spatial effects" begin
    Σar(n, ρ) = [ρ^abs(i - j) for i in 1:n, j in 1:n]
    dΣar(n, ρ) = [i == j ? 0.0 : abs(i - j) * ρ^(abs(i - j) - 1) for i in 1:n, j in 1:n]

    # ---- the kernel
    for n in (1, 2, 7), ρ in (-0.4, 0.0, 0.8)
        @test Matrix(ar1_inv(n, ρ)) ≈ inv(Σar(n, ρ))
    end
    @test nnz(ar1_inv(5, 0.0)) == 13                      # off-diagonals stored at ρ = 0
    @test_throws ArgumentError ar1_inv(3, 1.0)
    K = AR1xAR1(4, 3, 0.5, -0.3)
    @test size(K) == (12, 12)
    @test Matrix(K) ≈ inv(kron(Σar(3, -0.3), Σar(4, 0.5)))
    @test nnz(sparse(K)) == nnz(sparse(AR1xAR1(4, 3, 0.0, 0.0)))
    x = randn(Xoshiro(1), 12)
    @test K * x ≈ Matrix(K) * x
    @test_throws ArgumentError AR1xAR1(4, 3, 0.5, -1.0)
    Zg = grid_incidence([1, 4, 2, 4], [1, 1, 3, 3], 4, 3)
    @test findall(!iszero, Zg) == CartesianIndex.(1:4, [1, 4, 10, 12])
    @test_throws ArgumentError grid_incidence([5], [1], 4, 3)
    @test Breeding._ar1xar1_logdet(4, 3, 0.5, -0.3) ≈ logdet(kron(Σar(3, -0.3), Σar(4, 0.5)))

    # ---- REML: 8 × 9 field, 3 empty cells, 6 plots recorded twice,
    # 3 blocks fixed, 20 genotypes iid, spatial AR1 × AR1, nugget
    rng = Xoshiro(2027)
    nr, nc = 8, 9
    cells = [(r, c) for c in 1:nc for r in 1:nr]
    cells = cells[setdiff(1:end, [5, 30, 61])]
    cells = [cells; cells[[2, 11, 20, 33, 47, 60]]]
    row, col = first.(cells), last.(cells)
    n = length(row)
    blk = [c ≤ 3 ? 1 : c ≤ 6 ? 2 : 3 for c in col]
    geno = rand(rng, 1:20, n)
    Kt = kron(Σar(nc, 0.5), Σar(nr, 0.7))
    s = cholesky(Symmetric(Kt)).L * randn(rng, nr * nc)
    Xs, _ = incidence(blk)
    Zgen = incidence(geno, 20)
    Zs = grid_incidence(row, col, nr, nc)
    y = Xs * [10.0, 12.0, 11.0] + Zgen * (2randn(rng, 20)) + 3 .* (Zs * s) + randn(rng, n)
    effs(g, sp, ρr, ρc) = [RandomEffect(Zgen, I, g), RandomEffect(Zs, AR1xAR1(nr, nc, ρr, ρc), sp)]
    Xd = Matrix(Xs)
    function dense(θ)                  # (σ²e, σ²g, σ²s, ρr, ρc): log L, gradient, AI
        Kc = kron(Σar(nc, θ[5]), Σar(nr, θ[4]))
        V = θ[1] * I + θ[2] * Matrix(Zgen * Zgen') + θ[3] * Matrix(Zs * Kc * Zs')
        Vi = inv(Symmetric(V))
        XV = Xd' * Vi * Xd
        P = Vi - Vi * Xd * (XV \ (Xd' * Vi))
        dV = [Matrix(1.0I, n, n), Matrix(Zgen * Zgen'), Matrix(Zs * Kc * Zs'),
              θ[3] * Matrix(Zs * kron(Σar(nc, θ[5]), dΣar(nr, θ[4])) * Zs'),
              θ[3] * Matrix(Zs * kron(dΣar(nc, θ[5]), Σar(nr, θ[4])) * Zs')]
        Py = P * y
        logL = -0.5 * (y' * Py + logdet(Symmetric(V)) + logdet(Symmetric(XV)))
        g = [-0.5 * (tr(P * D) - Py' * D * Py) for D in dV]
        f = [D * Py for D in dV]
        logL, g, [0.5 * f[i]' * P * f[j] for i in 1:5, j in 1:5]
    end

    # log L (up to a constant), gradient and AI at a trial point
    θa, θb = [1.5, 3.0, 6.0, 0.4, 0.3], [1.0, 4.0, 8.0, 0.6, 0.2]
    ra = reml(y, Xs, effs(θa[2:end]...); σ²e = θa[1], maxiter = 0)
    rb = reml(y, Xs, effs(θb[2:end]...); σ²e = θb[1], maxiter = 0)
    La, ga, Aa = dense(θa)
    @test ra.logL - rb.logL ≈ La - dense(θb)[1] rtol = 1e-10
    @test inv(ra.AIinv) ≈ Aa rtol = 1e-9
    r1 = reml(y, Xs, effs(θa[2:end]...); σ²e = θa[1], maxiter = 1)
    @test r1.steps == [1.0]
    @test r1.history[:, 2] - θa ≈ Symmetric(Aa) \ ga rtol = 1e-8
    @test r1.history[:, 1] == θa

    # estimates: the dense gradient vanishes; parameterisations and
    # back-ends agree
    fits = [reml(y, Xs, effs(θa[2:end]...); σ²e = θa[1], param, backend, tol = 1e-10)
            for param in (:natural, :cholesky), backend in (:dense, :sparse)]
    θ̂ = [fits[1].σ²e, fits[1].G0[1][1], fits[1].G0[2][1], fits[1].ρ...]
    @test length(fits[1].ρ) == 2
    @test all(abs(x) < 1 for x in fits[1].ρ)
    @test maximum(abs, dense(θ̂)[2] .* max.(1, abs.(θ̂))) < 1e-5 * abs(dense(θ̂)[1])
    for f in fits[2:end]
        @test [f.σ²e, f.G0[1][1], f.G0[2][1], f.ρ...] ≈ θ̂ rtol = 1e-6
        @test f.logL ≈ fits[1].logL rtol = 1e-10
    end
    @test all(f.iterations < 100 for f in fits)          # converged well before maxiter

    # ρ fixed by a constraint, and EM (ρ kept at its starting value) agree
    rf = reml(y, Xs, effs(θa[2:end-1]..., 0.25); σ²e = θa[1], fix = [5], tol = 1e-10)
    re = reml(y, Xs, effs(θa[2:end-1]..., 0.25); σ²e = θa[1], fix = [4, 5], tol = 1e-10)
    rm = reml(y, Xs, effs(θa[2:end-1]..., 0.25); σ²e = θa[1], method = :em, tol = 1e-9, maxiter = 5000)
    @test rf.ρ[2] == 0.25
    @test rf.logL ≤ fits[1].logL
    @test re.ρ == [θa[4], 0.25]
    @test [rm.σ²e, rm.G0[1][1], rm.G0[2][1]] ≈ [re.σ²e, re.G0[1][1], re.G0[2][1]] rtol = 1e-5
    @test dense([re.σ²e, re.G0[1][1], re.G0[2][1], re.ρ...])[2][1:3] ≈ zeros(3) atol = 1e-6

    # BLUP at given parameters: same as with the explicit sparse K⁻¹
    eA = effs(3.0, 6.0, 0.4, 0.3)
    eB = [RandomEffect(Zgen, I, 3.0), RandomEffect(Zs, sparse(AR1xAR1(nr, nc, 0.4, 0.3)), 6.0)]
    mA, mB = mme(y, Xs, eA; σ²e = 1.5), mme(y, Xs, eB; σ²e = 1.5)
    @test mA.lhs == mB.lhs
    @test solve_mme(mA) ≈ solve_mme(mB)
end
