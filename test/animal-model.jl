@testset "animal_model" begin
    # Example 4.1 with labels, the pedigree in no particular order
    lab = ["a$i" for i = 1:8]
    ped = DataFrame(id = lab[[8, 3, 5, 1, 7, 2, 6, 4]])
    ped.sire = [s == 0 ? "" : lab[s] for s in SIRE[[8, 3, 5, 1, 7, 2, 6, 4]]]
    ped.dam = [d == 0 ? "" : lab[d] for d in DAM[[8, 3, 5, 1, 7, 2, 6, 4]]]
    dat = DataFrame(id = lab[CALF], sex = SEX, wwg = WWG,
                    dam = [d == 0 ? missing : lab[d] for d in DAM[CALF]])
    x41 = solve_mme(mme(WWG, X, [a]; σ²e = 40.0))     # X: M, F; animals 1:8

    @testset "single trait (Example 4.1)" begin
        m = animal_model(dat; traits = :wwg, fixed = :sex, random = [:id => (:A, 20.0)],
                         ped = ped, R0 = 40.0)
        @test m.residual isa Homogeneous && size(m.X) == (5, 2)
        e = blup(m; pev = true)
        u = e.random[1]
        @test names(u) == ["level", "id_wwg", "pev_id_wwg"]
        o = [findfirst(==(l), u.level) for l in lab]
        @test u.id_wwg[o] ≈ x41[3:10]
        f = e.fixed
        @test f.level[2:3] == ["F", "M"] && f.estimate[2] == 0.0
        @test f.estimate[1] ≈ x41[2] && f.estimate[3] ≈ x41[1] - x41[2]
        # PEV equal to those of the hand-built equations
        p41 = vec(pev(mme(WWG, X, [a]; σ²e = 40.0), 1))
        @test u.pev_id_wwg[o] ≈ p41
        # the same with the animals already numbered
        m2 = animal_model(DataFrame(id = CALF, sex = SEX, wwg = WWG); traits = [:wwg],
                          fixed = [:sex], random = [:id => (:A, 20.0)],
                          ped = DataFrame(id = 1:8, sire = SIRE, dam = DAM), R0 = 40.0)
        @test blup(m2).random[1].id_wwg ≈ x41[3:10]
        # a user K⁻¹ with labels is the same as :A
        m3 = animal_model(dat; traits = :wwg, fixed = :sex,
                          random = [:id => ((sparse(Ai), lab), 20.0)], R0 = 40.0)
        @test blup(m3).random[1].id_wwg ≈ x41[3:10]
    end

    @testset "direct and maternal effects" begin
        G0 = [20.0 -4; -4 10]
        m = animal_model(dat; traits = :wwg, fixed = :sex,
                         random = [(:id, :dam) => (:A, G0)], ped = ped, R0 = 40.0)
        W2 = incidence([0, 2, 2, 5, 6], 8)                # the dam of animal 4 is unknown
        x = solve_mme(mme(WWG, X, [RandomEffect([Z, W2], sparse(Ai), G0)]; σ²e = 40.0))
        u = blup(m).random[1]
        @test names(u) == ["level", "id_wwg", "dam_wwg"]
        o = [findfirst(==(l), u.level) for l in lab]
        @test u.id_wwg[o] ≈ x[3:10] && u.dam_wwg[o] ≈ x[11:18]
    end

    @testset "several traits, missing records" begin
        rng = Xoshiro(11)
        n = 60
        s = [0; 0; 0; 0; rand(rng, 1:4, n - 4)]
        d = [0; 0; 0; 0; 0; 0; rand(rng, 5:6, n - 6)]
        s[5:6] .= 0
        A1 = ainv(DataFrame(sire = s, dam = d))
        herd = rand(rng, ["h1", "h2", "h3"], n)
        age = randn(rng, n)
        y1 = randn(rng, n) .+ (herd .== "h2")
        y2 = Vector{Union{Missing,Float64}}(randn(rng, n))
        y2[rand(rng, 1:n, 15)] .= missing
        y1m = Vector{Union{Missing,Float64}}(y1)
        y1m[[3, 9]] .= missing
        dm = DataFrame(id = 1:n, herd = herd, age = age, y1 = y1m, y2 = y2)
        G0 = [1.0 0.3; 0.3 0.8]
        R0 = [2.0 0.5; 0.5 1.5]
        m = animal_model(dm; traits = [:y1, :y2], fixed = [:y1 => [:herd], :y2 => [:herd]],
                         covariates = Dict(:y2 => :age), random = [:id => (:A, G0)],
                         ped = DataFrame(id = 1:n, sire = s, dam = d), R0)
        # by hand: trait-major records, trait-specific means, herd and age effects
        Y = [y1m y2]
        yv, obs = mt_stack(Y)
        @test m.y == yv && length(m.y) == count(obs)
        H, _ = incidence(herd)
        Xs = [[ones(n) H[:, 2:3]], [ones(n) H[:, 2:3] age]]
        Xh = reduce(hcat, mt_blocks(obs, Xs))
        @test Matrix(m.X) == Matrix(Xh)
        Zh = mt_blocks(obs, [sparse(1.0I, n, n), sparse(1.0I, n, n)])
        eh = RandomEffect(Zh, A1, G0)
        Mh = mme(yv, Xh, [eh]; Rinv = mt_rinv(R0, obs))
        M = mme(m)
        @test M.lhs ≈ Mh.lhs && M.rhs ≈ Mh.rhs
        e = blup(m)
        @test e.solutions ≈ solve_mme(Mh)
        @test names(e.random[1]) == ["level", "id_y1", "id_y2"]
        @test nrow(e.fixed) == 2 * 4 + 1 && e.fixed.term[end] == :age
        # REML: the same likelihood as the hand-built model, and the estimates go back in
        r = reml(m; maxiter = 3)
        rh = reml(yv, Xh, [eh]; residual = MultiTrait(obs, R0), maxiter = 3)
        @test r.logL ≈ rh.logL && r.G0[1] ≈ rh.G0[1] && r.R0[1] ≈ rh.R0[1]
        m2 = animal_model(m, r)
        @test m2.effects[1].G0 ≈ r.G0[1] && m2.residual.R0[1] ≈ r.R0[1]
        @test mme(m2).lhs ≈ mme(yv, Xh, [RandomEffect(Zh, A1, r.G0[1])];
                                Rinv = mt_rinv(r.R0[1], obs)).lhs
        # an independent effect (permanent environment) over both traits
        dm.pe = dm.id
        mp = animal_model(dm; traits = [:y1, :y2], fixed = :herd,
                          random = [:id => (:A, G0), :pe => [0.5 0.1; 0.1 0.4]],
                          ped = DataFrame(id = 1:n, sire = s, dam = d), R0)
        q = length(unique(mp.row))                        # animals with a record
        @test mp.effects[2].Kinv == sparse(1.0I, q, q) && mp.levels[2] == sort(unique(mp.row))
        # one trait, REML through the model
        m1 = animal_model(dm; traits = :y1, fixed = :herd, random = [:id => (:A, 1.0)],
                          ped = DataFrame(id = 1:n, sire = s, dam = d), R0 = 2.0)
        r1 = reml(m1; maxiter = 3)
        o1 = .!ismissing.(y1m)
        r1h = reml(Float64.(y1m[o1]), sparse([ones(n) H[:, 2:3]][o1, :]),
                   [RandomEffect(incidence(findall(o1), n), A1, 1.0)]; σ²e = 2.0, maxiter = 3)
        @test r1.logL ≈ r1h.logL && r1.σ²e ≈ r1h.σ²e
        @test animal_model(m1, r1).residual.σ² == r1.σ²e
    end

    @testset "single step (K = :H)" begin
        rng = Xoshiro(23)
        N, n2, nlc = 40, 20, 300
        sire = [i <= 8 ? 0 : rand(rng, 1:min(i - 1, 20)) for i = 1:N]
        dam = [i <= 8 ? 0 : rand(rng, 1:min(i - 1, 20)) for i = 1:N]
        lab = ["x$(i)" for i = 1:N]
        P = DataFrame(id = lab[end:-1:1], sire = [s == 0 ? "" : lab[s] for s in sire[end:-1:1]],
                      dam = [d == 0 ? "" : lab[d] for d in dam[end:-1:1]])
        g = collect(21:40)                                 # genotyped animals
        gt = Int8.(rand(rng, 0:2, nlc, n2))
        p = vec(sum(gt; dims = 2)) ./ 2n2
        G = grm(gt, p)
        δ = 0.05
        # H by Legarra et al. (2009), with G* = (1 - δ)G + δA₂₂
        A = nrm(sire, dam)
        u = setdiff(1:N, g)
        A22 = A[g, g]
        Gs = (1 - δ) .* G .+ δ .* A22
        D = Gs - A22
        B = A[u, g] / A22
        H = copy(A)
        H[u, u] += B * D * B'
        H[u, g] += B * D
        H[g, u] += D * B'
        H[g, g] += D
        dat = DataFrame(id = lab[11:N], y = randn(rng, N - 10), sex = rand(rng, ["F", "M"], N - 10))
        kw = (; traits = :y, fixed = :sex, ped = P, R0 = 2.0)
        m = animal_model(dat; kw..., random = [:id => (:H, 1.0)],
                         genomic = (ids = lab[g], G = G, delta = δ))
        o = [findfirst(==(l), m.levels[1]) for l in lab]  # pedigree order → model order
        @test Matrix(m.effects[1].Kinv)[o, o] ≈ inv(H)
        mr = animal_model(dat; kw..., random = [:id => ((sparse(inv(H)), lab), 1.0)])
        @test blup(m).random[1].id_y[o] ≈ blup(mr).random[1].id_y
        # with every animal genotyped and G = A, single step is pedigree BLUP
        mA = animal_model(dat; kw..., random = [:id => (:A, 1.0)])
        mH = animal_model(dat; kw..., random = [:id => (:H, 1.0)],
                          genomic = (ids = lab, G = A[:, :]))
        @test blup(mH).solutions ≈ blup(mA).solutions
        # from the genotypes: the same; APY with every genotyped animal in the core: exact
        mg = animal_model(dat; kw..., random = [:id => (:H, 1.0)],
                          genomic = (ids = lab[g], gt = gt, p = p, delta = δ))
        @test mg.effects[1].Kinv ≈ m.effects[1].Kinv
        ma = animal_model(dat; kw..., random = [:id => (:H, 1.0)],
                          genomic = (ids = lab[g], gt = gt, p = p, delta = δ, core = lab[g]))
        @test ma.effects[1].Kinv ≈ m.effects[1].Kinv
        # a smaller core, τ and ω: as RelationshipMatrices computes them
        gk = (ids = lab[g], gt = gt, p = p, delta = δ, core = lab[g[1:8]], tau = 0.9, omega = 0.7)
        mc = animal_model(dat; kw..., random = [:id => (:H, 1.0)], genomic = gk)
        oP = [findfirst(==(l), lab) for l in mc.levels[1]]
        Hc = hinv(sire, dam, G, g; delta = δ, core = 1:8, tau = 0.9, omega = 0.7)
        @test Matrix(mc.effects[1].Kinv) ≈ Matrix(Hc)[oP, oP]
        mc2 = animal_model(dat; kw..., random = [:id => (:H, 1.0)],
                           genomic = (ids = lab[g], G = G, delta = δ, core = lab[g[1:8]],
                                     tau = 0.9, omega = 0.7))
        @test mc2.effects[1].Kinv ≈ mc.effects[1].Kinv
        # matrix-free H⁻¹ (operator = true): the same BLUP as the explicit APY H⁻¹
        mo = animal_model(dat; kw..., random = [:id => (:H, 1.0)], genomic = merge(gk, (; operator = true)))
        @test mo.effects[1].Kinv isa RelationshipMatrices.HinvAPYOperator
        @test mme(mo) isa MMEOperator
        x = randn(rng, size(mc.effects[1].Kinv, 1))
        @test mo.effects[1].Kinv * x ≈ mc.effects[1].Kinv * x
        bo, bc = blup(mo; tol = 1e-12), blup(mc)
        @test bo.random[1].id_y ≈ bc.random[1].id_y rtol = 1e-8
        @test bo.fixed.estimate ≈ bc.fixed.estimate rtol = 1e-8
        mx = animal_model(dat; kw..., random = [:id => (:H, 1.0)],
                          genomic = merge(gk, (; operator = true, diag = :exact)))
        @test blup(mx; tol = 1e-12).random[1].id_y ≈ bc.random[1].id_y rtol = 1e-8
        # two traits, direct and maternal on the same operator
        d2 = DataFrame(id = lab[11:N], dam = [dam[i] == 0 ? missing : lab[dam[i]] for i in 11:N],
                       y1 = randn(rng, N - 10), y2 = randn(rng, N - 10), sex = rand(rng, ["F", "M"], N - 10))
        G0 = [1.0 0.3 0.2 0.1; 0.3 1.2 0.1 0.2; 0.2 0.1 0.8 0.2; 0.1 0.2 0.2 0.9]
        k2 = (; traits = [:y1, :y2], fixed = :sex, ped = P, R0 = [2.0 0.5; 0.5 1.5],
              random = [(:id, :dam) => (:H, G0)])
        b2o = blup(animal_model(d2; k2..., genomic = merge(gk, (; operator = true))); tol = 1e-12)
        b2c = blup(animal_model(d2; k2..., genomic = gk))
        @test Matrix(b2o.random[1][:, 2:end]) ≈ Matrix(b2c.random[1][:, 2:end]) rtol = 1e-7
        @test_throws ArgumentError blup(mo; pev = true)
        @test_throws ArgumentError reml(mo)
        @test_throws ArgumentError animal_model(dat; kw..., random = [:id => (:H, 1.0)],
                                                genomic = (ids = lab[g], G = G, operator = true))
        @test_throws ArgumentError animal_model(dat; kw..., random = [:id => (:H, 1.0)],
                                                genomic = (ids = lab[g], gt = gt, p = p, operator = true))
        @test_throws ArgumentError animal_model(dat; kw..., random = [:id => (:H, 1.0)],
                                                genomic = merge(gk, (; diag = :exact)))
        # errors
        @test_throws ArgumentError animal_model(dat; kw..., random = [:id => (:H, 1.0)])
        @test_throws ArgumentError animal_model(dat; kw..., random = [:id => (:H, 1.0)],
                                                genomic = (ids = ["nope"], G = ones(1, 1)))
        @test_throws ArgumentError animal_model(dat; kw..., random = [:id => (:H, 1.0)],
                                                genomic = (ids = lab[g], G = G, gt = gt, p = p))
        @test_throws ArgumentError animal_model(dat; kw..., random = [:id => (:H, 1.0)],
                                                genomic = (ids = lab[g], G = G, lambda = 1))
        @test_throws ArgumentError animal_model(dat; kw..., random = [:id => (:H, 1.0)],
                                                genomic = (ids = lab[g], G = G, core = ["x1"]))
        @test_throws ArgumentError animal_model(dat; kw..., random = [:id => (:H, 1.0)],
                                                genomic = (ids = lab[g], G = G, core = [lab[g[1]], lab[g[1]]]))
        @test_throws ArgumentError animal_model(dat; kw..., random = [:id => (:H, 1.0)],
                                                genomic = (ids = lab[g], G = G, gt = gt))
        @test_throws ArgumentError animal_model(dat; kw..., random = [:id => (:H, 1.0)],
                                                genomic = (ids = lab[g], gt = gt))
        @test_throws ArgumentError animal_model(dat; kw..., random = [:id => (:H, 1.0)],
                                                genomic = (ids = lab[g], G = G, maf = 0.05))
    end

    @testset "errors" begin
        P = DataFrame(id = 1:8, sire = SIRE, dam = DAM)
        d = DataFrame(id = CALF, sex = SEX, wwg = WWG, grp = SEX)
        kw = (; traits = :wwg, random = [:id => (:A, 20.0)], ped = P, R0 = 40.0)
        @test_throws ArgumentError animal_model(d; kw..., fixed = [:sex, :grp])  # confounded
        @test_throws ArgumentError animal_model(d; kw..., fixed = :nope)
        @test_throws ArgumentError animal_model(d; kw..., ped = nothing)
        @test_throws DimensionMismatch animal_model(d; kw..., random = [:id => (:A, [1.0 0; 0 1])])
        @test_throws DimensionMismatch animal_model(d; kw..., R0 = [1.0 0; 0 1])
        @test_throws ArgumentError animal_model(d; kw..., random = [:id => (:B, 1.0)])
        @test_throws ArgumentError animal_model(d; kw..., fixed = [:y9 => [:sex]])
        @test_throws ArgumentError animal_model(DataFrame(id = [9, 4], wwg = [1.0, 2.0]); kw...)
        @test_throws ArgumentError animal_model(DataFrame(id = [4], wwg = [missing]); kw...)
    end
end
