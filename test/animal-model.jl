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

@testset "animal_model: unknown parent groups" begin
    # Example 4.4 (Mrode 2014): unknown sires in group G1, unknown dams in G2;
    # every unknown parent grouped, so G1 is set to zero (confounded with the mean)
    ped44 = DataFrame(id = string.(1:8), sire = ["G1", "G1", "G1", "1", "3", "1", "4", "3"],
                      dam = ["G2", "G2", "G2", "G2", "2", "2", "5", "6"])
    d44 = DataFrame(id = string.(4:8), sex = ["M", "F", "F", "M", "M"], wwg = [4.5, 2.9, 3.9, 3.5, 5.0])
    m44 = animal_model(d44; traits = :wwg, fixed = [:sex], random = [:id => (:A, 20.0)], ped = ped44,
                       groups = ["G1", "G2"], R0 = 40.0)
    e44 = blup(m44)
    @test m44.ngroups == [1] && m44.grouplevels == [["G1", "G2"]]
    @test e44.random[1].level == string.(1:8)
    @test e44.random[1].id_wwg ≈ [-0.7671, -0.9231, -0.9630, -1.2679, -1.0991, -0.7278, -1.3384, -0.7679] atol = 1e-4
    @test e44.groups[1].level == ["G1", "G2"]
    @test e44.groups[1].id_wwg ≈ [0.0, -1.7688] atol = 1e-4
    est = Dict(r.level => r.estimate for r in eachrow(e44.fixed) if r.term == :sex)
    mean44 = only(e44.fixed.estimate[e44.fixed.term .== :mean])
    @test mean44 ≈ 4.3134 atol = 1e-4                    # F, Mrode's b̂
    @test mean44 + est["M"] ≈ 5.4581 atol = 1e-4         # M

    # Simulated: 3 groups, some unknown parents ungrouped, so no group is confounded
    rng = Xoshiro(2026)
    N, nf = 80, 16
    lab = ["a$i" for i = 1:N]
    gl = ["G1", "G2", "G3"]
    sire = Vector{String}(undef, N)
    dam = similar(sire)
    for i = 1:nf
        sire[i] = rand(rng, ["G1", "G2", ""])
        dam[i] = rand(rng, ["G2", "G3", ""])
    end
    for i = nf+1:N
        sire[i] = lab[rand(rng, 1:i-1)]
        dam[i] = rand(rng) < 0.1 ? "G3" : lab[rand(rng, 1:i-1)]
    end
    ped = DataFrame(id = lab, sire = sire, dam = dam)
    ped0 = DataFrame(id = lab, sire = [s in gl ? "" : s for s in sire], dam = [d in gl ? "" : d for d in dam])
    recs = nf+1:N
    dat = DataFrame(id = lab[recs], herd = rand(rng, ["h1", "h2", "h3"], length(recs)),
                    y1 = randn(rng, length(recs)), y2 = randn(rng, length(recs)),
                    dam = [d in gl ? missing : d for d in dam[recs]])
    dat.y2[1:7] .= NaN

    # the explicit model y = Xb + Σ_c Z_c Q g_c + Σ_c Z_c a_c + e, from the model without groups
    function explicit(m0, ncomp)
        idx = Dict(l => j for (j, l) in enumerate(m0.levels[1]))
        code(p) = p == "" ? 0 : p in gl ? -findfirst(==(p), gl) : idx[p]
        pr = Dict(r.id => r for r in eachrow(ped))
        gs = [code(pr[l].sire) for l in m0.levels[1]]
        gd = [code(pr[l].dam) for l in m0.levels[1]]
        Q = group_contributions((sire = gs, dam = gd))
        q = length(m0.levels[1])
        Z = m0.effects[1].Z
        W = hcat([Z[:, (c-1)*q+1:c*q] * Q[:, g] for g = 1:3 for c = 1:ncomp]...)
        X1 = hcat(m0.X, sparse(W))
        M = m0.residual isa Homogeneous ? mme(m0.y, X1, m0.effects; σ²e = m0.residual.σ²) :
            mme(m0.y, X1, m0.effects; Rinv = Breeding._rinv(m0.residual))
        b, us = solutions(M, solve_mme(M))
        p = size(m0.X, 2)
        ĝ = reshape(b[p+1:end], ncomp, 3)'              # groups × components
        (u = us[1] .+ Q * ĝ, g = ĝ, levels = m0.levels[1])
    end

    @testset "one trait: QP equals the explicit model" begin
        kw = (; traits = :y1, fixed = [:herd], random = [:id => (:A, 0.5)], R0 = 1.0)
        m = animal_model(dat; kw..., ped = ped, groups = gl)
        @test m.ngroups == [3]
        e = blup(m)
        x = explicit(animal_model(dat; kw..., ped = ped0), 1)
        @test e.random[1].level == x.levels
        @test e.random[1].id_y1 ≈ x.u[:, 1] atol = 1e-9
        @test e.groups[1].id_y1 ≈ x.g[:, 1] atol = 1e-9
        # the animal block of the QP A⁻¹ is A⁻¹ with groups as unknown parents
        m0 = animal_model(dat; kw..., ped = ped0)
        @test Matrix(m.effects[1].Kinv[1:N, 1:N]) ≈ Matrix(m0.effects[1].Kinv) atol = 1e-12
        # random groups approach fixed groups as γ → ∞
        er = blup(animal_model(dat; kw..., ped = ped, groups = gl, group_variance = 1e8))
        @test er.random[1].id_y1 ≈ e.random[1].id_y1 atol = 1e-5
        @test er.groups[1].id_y1 ≈ e.groups[1].id_y1 atol = 1e-5
        # and shrink towards 0 when γ is small
        es = blup(animal_model(dat; kw..., ped = ped, groups = gl, group_variance = 1e-6))
        @test maximum(abs, es.groups[1].id_y1) < 1e-4
        # groups as phantom parents in iteration on data (herds without a mean, full rank)
        idx = Dict(l => j for (j, l) in enumerate(m.levels[1]))
        pr = Dict(r.id => r for r in eachrow(ped))
        ph(p) = p == "" ? 0 : p in gl ? N + findfirst(==(p), gl) : idx[p]
        an(p) = p == "" || p in gl ? 0 : idx[p]
        lv = m.levels[1][1:N]
        F = nrm_diag((sire = [an(pr[l].sire) for l in lv], dam = [an(pr[l].dam) for l in lv])) .- 1
        hl = Dict(h => j for (j, h) in enumerate(["h1", "h2", "h3"]))
        iod = AnimalModelIOD(dat.y1, [[hl[h] for h in dat.herd]], [idx[l] for l in dat.id],
                             [ph(pr[l].sire) for l in lv], [ph(pr[l].dam) for l in lv], 2.0; F = F)
        # the QP solution (herd effects = mean + herd contrast) solves the IOD equations
        μ = only(e.fixed.estimate[e.fixed.term .== :mean])
        hb = [μ + only(e.fixed.estimate[(e.fixed.term .== :herd) .& isequal.(e.fixed.level, h)])
              for h in ["h1", "h2", "h3"]]
        xq = vcat(hb, e.random[1].id_y1, e.groups[1].id_y1)
        v = similar(xq)
        iod(v, xq)
        @test norm(v - rhs(iod)) < 1e-10 * norm(rhs(iod))
        # and Gauss–Seidel on the data reaches it, slowly along the herd–group direction
        xi, _, _ = gauss_seidel(iod; tol = 1e-14, maxiter = 200_000)
        @test xi ≈ xq atol = 1e-4
    end

    @testset "two traits, direct and maternal" begin
        G0 = [1.0 0.3 -0.2 0.0; 0.3 0.8 0.0 -0.1; -0.2 0.0 0.5 0.1; 0.0 -0.1 0.1 0.4]
        kw = (; traits = [:y1, :y2], fixed = [:herd], random = [(:id, :dam) => (:A, G0)],
              R0 = [1.0 0.2; 0.2 1.5])
        m = animal_model(dat; kw..., ped = ped, groups = gl)
        @test m.ngroups == [3]
        e = blup(m)
        x = explicit(animal_model(dat; kw..., ped = ped0), 4)
        @test e.random[1].level == x.levels
        for (j, c) in enumerate(["id_y1", "id_y2", "dam_y1", "dam_y2"])
            @test e.random[1][!, c] ≈ x.u[:, j] atol = 1e-8
            @test e.groups[1][!, c] ≈ x.g[:, j] atol = 1e-8
        end
    end

    @testset "without groups, unchanged" begin
        e = blup(animal_model(dat; traits = :y1, random = [:id => (:A, 0.5)], ped = ped0, R0 = 1.0))
        @test length(e.groups) == 1 && nrow(e.groups[1]) == 0
    end

    @testset "errors" begin
        kw = (; traits = :y1, random = [:id => (:A, 0.5)], ped = ped, R0 = 1.0)
        m = animal_model(dat; kw..., groups = gl)
        @test_throws ArgumentError reml(m)
        @test_throws ArgumentError blup(m; pev = true)
        @test_throws ArgumentError animal_model(dat; kw..., groups = String[])
        @test_throws ArgumentError animal_model(dat; kw..., groups = ["G1", "G1"])
        @test_throws ArgumentError animal_model(dat; kw..., groups = ["G1", "G2", "G3", "a1"])  # an animal
        @test_throws ArgumentError animal_model(dat; kw..., group_variance = 1.0)              # no groups
        @test_throws ArgumentError animal_model(dat; kw..., groups = gl, group_variance = 0)
        @test_throws ArgumentError animal_model(dat; kw..., groups = gl, random = [:id => 0.5])
        # a group with no descendants: not estimable as fixed, fine as random
        @test_throws ArgumentError animal_model(dat; kw..., groups = vcat(gl, "G4"))
        e4 = blup(animal_model(dat; kw..., groups = vcat(gl, "G4"), group_variance = 1.0))
        @test e4.groups[1].level == vcat(gl, "G4") && e4.groups[1].id_y1[4] == 0.0
    end
end

@testset "animal_model: random effects on some traits only" begin
    rng = Xoshiro(77)
    N, nf = 150, 20
    lab = ["b$i" for i = 1:N]
    sire = [i <= nf ? "" : lab[rand(rng, 1:nf÷2)] for i = 1:N]
    dam = [i <= nf ? "" : lab[rand(rng, nf÷2+1:nf)] for i = 1:N]
    ped = DataFrame(id = lab, sire = sire, dam = dam)
    recs = nf+1:N
    nr = length(recs)
    dat = DataFrame(id = lab[recs], herd = rand(rng, ["h1", "h2"], nr), dam = dam[recs],
                    litter = [string(dam[i], "-", sire[i]) for i in recs])
    dat.y1 = randn(rng, nr) .+ [count(==(d), dat.dam) / 10 for d in dat.dam]
    dat.y2 = randn(rng, nr) .+ 0.5 .* dat.y1
    dat.y1[1:5] .= NaN
    dat.y2[6:12] .= NaN
    G0a = [1.0 0.3; 0.3 0.8]
    R0 = [1.0 0.2; 0.2 1.2]
    spec = [:id => (:A, G0a), :dam => (:A, 0.3, :y1), :litter => (:I, 0.2, [:y2])]
    m = animal_model(dat; traits = [:y1, :y2], fixed = [:herd], random = spec, ped = ped, R0 = R0)
    @test m.components == [["id_y1", "id_y2"], ["dam_y1"], ["litter_y2"]]
    @test [size(e.G0) for e in m.effects] == [(2, 2), (1, 1), (1, 1)]

    @testset "equal to the model built by hand" begin
        # Z of a term on trait t only: records of t, the level of their column
        nobs = length(m.y)
        function zt(col, t, lv)
            idx = Dict(l => j for (j, l) in enumerate(lv))
            incidence([m.trait[k] == t ? idx[dat[m.row[k], col]] : 0 for k = 1:nobs], length(lv))
        end
        @test m.effects[2].Z == zt(:dam, 1, m.levels[2])
        @test m.effects[3].Z == zt(:litter, 2, m.levels[3])
        @test nnz(m.effects[2].Z) == count(m.trait .== 1)
        hand = [m.effects[1],
                RandomEffect([zt(:dam, 1, m.levels[2])], m.effects[1].Kinv, fill(0.3, 1, 1); name = "dam"),
                RandomEffect([zt(:litter, 2, m.levels[3])], I, fill(0.2, 1, 1); name = "litter")]
        Mh = mme(m.y, m.X, hand; Rinv = Breeding._rinv(m.residual))
        e = blup(m; pev = true)
        @test e.solutions ≈ solve_mme(Mh) atol = 1e-12
        @test names(e.random[2]) == ["level", "dam_y1", "pev_dam_y1"]
        @test names(e.random[3]) == ["level", "litter_y2", "pev_litter_y2"]
        @test e.random[2].pev_dam_y1 ≈ vec(Breeding.pev(Mh, 2)) atol = 1e-10
        r = reml(m; maxiter = 30)
        rh = reml(m.y, m.X, hand; residual = m.residual, maxiter = 30)
        @test r.logL ≈ rh.logL atol = 1e-8
        @test all(r.G0[k] ≈ rh.G0[k] for k = 1:3)
        @test isfinite(r.logL) && size(r.G0[2]) == (1, 1)
        @test size(blup(animal_model(m, r)).random[2]) == (length(m.levels[2]), 2)
    end

    @testset "separate traits equal single-trait analyses" begin
        Gd = [1.0 0.0; 0.0 0.8]
        Rd = [1.0 0.0; 0.0 1.2]
        sp2 = [:id => (:A, Gd), :litter => (:I, 0.2, :y1)]
        e2 = blup(animal_model(dat; traits = [:y1, :y2], fixed = [:herd], random = sp2, ped = ped, R0 = Rd))
        e1 = blup(animal_model(dat; traits = :y1, fixed = [:herd],
                               random = [:id => (:A, 1.0), :litter => 0.2], ped = ped, R0 = 1.0))
        eb = blup(animal_model(dat; traits = :y2, fixed = [:herd], random = [:id => (:A, 0.8)],
                               ped = ped, R0 = 1.2))
        @test e2.random[1].id_y1 ≈ e1.random[1].id_y1 atol = 1e-9
        @test e2.random[1].id_y2 ≈ eb.random[1].id_y2 atol = 1e-9
        @test e2.random[2].litter_y1 ≈ e1.random[2].litter_y1 atol = 1e-9
        @test e2.fixed.estimate ≈ vcat(e1.fixed.estimate, eb.fixed.estimate) atol = 1e-9
    end

    @testset "with unknown parent groups" begin
        gped = DataFrame(id = lab, sire = [s == "" ? "GS" : s for s in sire],
                         dam = [d == "" ? (i % 2 == 0 ? "GA" : "GB") : d for (i, d) in enumerate(dam)])
        Gd = [1.0 0.0; 0.0 0.8]
        Rd = [1.0 0.0; 0.0 1.2]
        kw = (; fixed = [:herd], ped = gped, groups = ["GS", "GA", "GB"])
        e2 = blup(animal_model(dat; kw..., traits = [:y1, :y2], R0 = Rd,
                               random = [:id => (:A, Gd), :dam => (:A, 0.3, :y1)]))
        e1 = blup(animal_model(dat; kw..., traits = :y1, R0 = 1.0,
                               random = [:id => (:A, 1.0), :dam => (:A, 0.3)]))
        @test e2.random[2].dam_y1 ≈ e1.random[2].dam_y1 atol = 1e-8
        @test e2.groups[2].dam_y1 ≈ e1.groups[2].dam_y1 atol = 1e-8
        @test e2.random[1].id_y1 ≈ e1.random[1].id_y1 atol = 1e-8
    end

    @testset "errors" begin
        kw = (; traits = [:y1, :y2], fixed = [:herd], ped = ped, R0 = R0)
        @test_throws ArgumentError animal_model(dat; kw..., random = [:dam => (:A, 0.3, :y3)])
        @test_throws ArgumentError animal_model(dat; kw..., random = [:dam => (:A, 0.3, [:y1, :y1])])
        @test_throws ArgumentError animal_model(dat; kw..., random = [:dam => (:A, 0.3, Symbol[])])
        @test_throws DimensionMismatch animal_model(dat; kw..., random = [:dam => (:A, G0a, :y1)])
        @test_throws ArgumentError animal_model(dat; kw..., random = [:dam => (:A, 0.3, :y1, 1)])
    end
end
