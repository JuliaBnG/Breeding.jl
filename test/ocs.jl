@testset "OCS and Robust OCS (Meuwissen 1997; Fogg et al. 2026)" begin
    # Example 4.1 MME solutions and prediction error covariance Ω
    m_ocs = mme(WWG, X, [a]; σ²e = 40.0)
    sol_ocs = solve_mme(m_ocs)
    _, (u_mat,) = solutions(m_ocs, sol_ocs)
    u_ebv = vec(u_mat)
    Cinv_ocs = lhs_inverse(m_ocs)
    Ω_pec = Matrix(Cinv_ocs[3:10, 3:10]) .* 40.0
    Σ_rel = nrm(DataFrame(sire = SIRE, dam = DAM))
    sex_cand = [1, 0, 1, 1, 0, 0, 1, 1]

    # Candidate PEV: mixed-model form, V form and the full inverse agree
    Γ_mme = pev_candidates(m_ocs, 1, 1:8)
    @test Γ_mme ≈ Ω_pec
    @test diag(Γ_mme) ≈ vec(pev(m_ocs, 1))
    @test issymmetric(Γ_mme)
    Γ_v = pev_candidates(Σ_rel, CALF, 1:8, Matrix(X), 40.0 / 20.0; σ²a = 20.0)
    @test Γ_v ≈ Ω_pec
    sub = [8, 2, 5]
    @test pev_candidates(m_ocs, 1, sub) ≈ Ω_pec[sub, sub]
    @test pev_candidates(Σ_rel, CALF, sub, Matrix(X), 2.0; σ²a = 20.0) ≈ Ω_pec[sub, sub]
    @test_throws ArgumentError pev_candidates(m_ocs, 1, [9])
    @test_throws ArgumentError pev_candidates(m_ocs, 1, [1]; component = 2)
    @test_throws DimensionMismatch pev_candidates(Σ_rel, CALF, sub, Matrix(X)[1:3, :], 2.0)
    r_piped = rocs(u_ebv, Σ_rel; Ω = Γ_v, sex = sex_cand, λ = 2.0, κ = 1.0, ub = 0.25)
    r_full = rocs(u_ebv, Σ_rel; Ω = Ω_pec, sex = sex_cand, λ = 2.0, κ = 1.0, ub = 0.25)
    @test r_piped.w ≈ r_full.w atol = 1e-8

    # 1. TM1997 (DataFrame and vector methods agree and satisfy constraints)
    ped_ocs = DataFrame(tmi = u_ebv, sex = sex_cand)
    c_df = TM1997(ped_ocs, Σ_rel, 0.35)
    c_vec = TM1997(u_ebv, sex_cand, Σ_rel, 0.35)
    @test c_df ≈ c_vec
    @test all(>=(-1e-12), c_df)
    @test sum(c_df[sex_cand .== 1]) ≈ 0.5 atol = 1e-10
    @test sum(c_df[sex_cand .== 0]) ≈ 0.5 atol = 1e-10
    @test c_df' * Σ_rel * c_df ≤ 0.35 + 1e-8

    # the result: a read-only vector with the flag and c'Ac
    @test c_vec isa OCSContributions && c_vec isa AbstractVector{Float64}
    @test feasible(c_vec) && c_vec.cAc ≈ dot(c_vec, Σ_rel * c_vec)
    @test 2 .* c_vec isa Vector{Float64}
    # K below the minimum coancestry: no warning, the minimum-coancestry
    # contributions (c ≥ 0, ½ per sex), flagged infeasible
    c_min = @test_logs TM1997(u_ebv, sex_cand, Σ_rel, 0.01)
    @test !feasible(c_min) && c_min.cAc > 0.01
    @test all(>=(0), c_min)
    @test sum(c_min[sex_cand .== 1]) ≈ 0.5 && sum(c_min[sex_cand .== 0]) ≈ 0.5
    # KKT of min c'Ac s.t. c ≥ 0, ½ per sex: (Ac)ᵢ equal within a sex where
    # cᵢ > 0, and not smaller where cᵢ = 0
    g = Σ_rel * c_min
    for s in (0, 1)
        pos = findall(i -> sex_cand[i] == s && c_min[i] > 1e-12, 1:8)
        zer = findall(i -> sex_cand[i] == s && c_min[i] <= 1e-12, 1:8)
        @test maximum(g[pos]) - minimum(g[pos]) < 1e-10
        @test all(g[zer] .>= g[pos[1]] - 1e-10)
    end
    # it is the cheapest of the solutions the constrained problem allows
    @test c_min.cAc <= minimum(c -> c.cAc, (TM1997(u_ebv, sex_cand, Σ_rel, K) for K in (0.3, 0.35, 0.5))) + 1e-12

    # TM1997 is the optimum of the QP: on random pedigree problems with few
    # sires, where dropping without re-admission fell short of the optimum,
    # it matches the exact QP (rocs, κ = 0, penalty bisected to c'Ac = K)
    # and satisfies the KKT conditions of the dropped candidates
    function tm_problem(rng; nf = 30, ng = 5, ncand = 40)
        sire, dam, sx = zeros(Int, nf), zeros(Int, nf), rand(rng, 0:1, nf)
        prev = collect(1:nf)
        for _ = 2:ng
            ms = filter(i -> sx[i] == 1, prev)[1:min(end, 5)]
            fs = filter(i -> sx[i] == 0, prev)
            n0 = length(sire)
            for _ = 1:ncand
                push!(sire, rand(rng, ms)); push!(dam, rand(rng, fs)); push!(sx, rand(rng, 0:1))
            end
            prev = collect((n0+1):length(sire))
        end
        Af = Matrix(nrm(DataFrame(sire = sire, dam = dam)))[prev, prev]
        s = sx[prev]
        u = randn(rng, length(prev)) .+ 0.5 .* vec(sum(Af, dims = 2)) ./ length(prev)
        return u, s, (Af + Af') / 2
    end
    function tm_exact(u, s, A, K)
        solve(λ) = rocs(u, A; Ω = zeros(length(u)), sex = s, λ = λ, tol = 1e-12, maxiter = 1000)
        r = solve(0.0)
        r.coancestry <= K && return r
        lo, hi = 0.0, 1.0
        r = solve(hi)
        while r.coancestry > K
            lo, hi = hi, 2hi
            r = solve(hi)
        end
        for _ = 1:200
            (K - r.coancestry <= 1e-11 || hi - lo <= 1e-13hi) && break
            mid = (lo + hi) / 2
            rm = solve(mid)
            rm.coancestry <= K ? ((hi, r) = (mid, rm)) : (lo = mid)
        end
        return r
    end
    rng_tm = Xoshiro(1997)
    for _ = 1:15
        u, s, A = tm_problem(rng_tm)
        kmin = rocs(zeros(length(u)), A; Ω = zeros(length(u)), sex = s, tol = 1e-12, maxiter = 1000).coancestry
        for K in kmin .* (1.001, 1.02, 1.2, 1.5)
            c = TM1997(u, s, A, K)
            ex = tm_exact(u, s, A, K)
            @test feasible(c) && c.cAc <= K * (1 + 1e-10)
            @test all(>=(0), c)
            @test sum(c[s .== 1]) ≈ 0.5 && sum(c[s .== 0]) ≈ 0.5
            @test dot(c, u) >= ex.merit - 1e-7 * abs(ex.merit)
        end
        c_inf = TM1997(u, s, A, 0.9kmin)
        @test !feasible(c_inf)
        @test c_inf.cAc ≈ kmin rtol = 1e-6
    end

    # OC_fixsex2: male optimization given fixed female contributions
    males_idx = findall(==(1), sex_cand)
    females_idx = findall(==(0), sex_cand)
    ord_idx = [males_idx; females_idx]
    c_m = OC_fixsex2(
        u_ebv[males_idx],
        Σ_rel[ord_idx, ord_idx],
        0.40,
        ones(length(females_idx)),
    )
    @test length(c_m) == length(males_idx)
    @test sum(c_m) ≈ 1.0 atol = 1e-8
    @test all(>=(-1e-12), c_m)
    @test c_m isa OCSContributions && feasible(c_m)
    A_ord = Σ_rel[ord_idx, ord_idx]
    call = [0.5 .* c_m; fill(0.5 / length(females_idx), length(females_idx))]
    @test c_m.cAc ≈ dot(call, A_ord * call) && c_m.cAc <= 0.40 + 1e-8
    # unattainable: the male contributions of minimum coancestry given the females
    c_m0 = @test_logs OC_fixsex2(u_ebv[males_idx], A_ord, 0.01, ones(length(females_idx)))
    @test !feasible(c_m0) && sum(c_m0) ≈ 1.0 && all(>=(0), c_m0)
    call0 = [0.5 .* c_m0; fill(0.5 / length(females_idx), length(females_idx))]
    gm = (A_ord * call0)[1:length(males_idx)]
    pos = findall(>(1e-12), c_m0)
    @test maximum(gm[pos]) - minimum(gm[pos]) < 1e-10
    @test all(gm[setdiff(eachindex(gm), pos)] .>= gm[pos[1]] - 1e-10)

    # OC_fixsex2 is the optimum too: random problems against the exact QP
    # (rocs with the females fixed by lb = ub, penalty bisected)
    rng_fx = Xoshiro(2026)
    for _ = 1:10
        u0, s0, A0 = tm_problem(rng_fx)
        m, f = findall(==(1), s0), findall(==(0), s0)
        o = [m; f]
        A = A0[o, o]
        u = u0[m]
        c2 = rand(rng_fx, length(f)) .* (rand(rng_fx, length(f)) .< 0.4)
        sum(c2) > 0 || continue
        n1, n2 = length(m), length(f)
        c2s = 0.5 .* c2 ./ sum(c2)
        fx(μ, λ) = rocs(μ, A; Ω = zeros(n1 + n2), sex = [trues(n1); falses(n2)], λ = λ,
            lb = [zeros(n1); c2s], ub = [ones(n1); c2s], tol = 1e-12, maxiter = 1000)
        kmin = fx(zeros(n1 + n2), 1.0).coancestry
        for K in kmin .* (1.001, 1.02, 1.2, 1.5)
            c = OC_fixsex2(u, A, K, c2)
            r = fx([u; zeros(n2)], 0.0)
            if r.coancestry > K
                lo, hi = 0.0, 1.0
                r = fx([u; zeros(n2)], hi)
                while r.coancestry > K
                    lo, hi = hi, 2hi
                    r = fx([u; zeros(n2)], hi)
                end
                for _ = 1:200
                    (K - r.coancestry <= 1e-11 || hi - lo <= 1e-13hi) && break
                    mid = (lo + hi) / 2
                    rm = fx([u; zeros(n2)], mid)
                    rm.coancestry <= K ? ((hi, r) = (mid, rm)) : (lo = mid)
                end
            end
            @test feasible(c) && c.cAc <= K * (1 + 1e-10)
            @test all(>=(0), c) && sum(c) ≈ 1.0
            @test dot(c, u) / 2 >= r.merit - 1e-7 * abs(r.merit)
        end
        @test !feasible(OC_fixsex2(u, A, 0.9kmin, c2))
    end

    # 2. Fogg et al. (2026) 4 regimes: TS (0,0), RTS (0,κ), OCS (λ,0), ROCS (λ,κ)
    r_ts = rocs(u_ebv, Σ_rel; Ω = Ω_pec, sex = sex_cand, λ = 0.0, κ = 0.0, ub = 0.25)
    r_rts = rocs(u_ebv, Σ_rel; Ω = Ω_pec, sex = sex_cand, λ = 0.0, κ = 1.0, ub = 0.25)
    r_ocs = rocs(u_ebv, Σ_rel; Ω = Ω_pec, sex = sex_cand, λ = 2.0, κ = 0.0, ub = 0.25)
    r_rocs = rocs(u_ebv, Σ_rel; Ω = Ω_pec, sex = sex_cand, λ = 2.0, κ = 1.0, ub = 0.25)

    for r in (r_ts, r_rts, r_ocs, r_rocs)
        @test r.converged
        @test sum(r.w[sex_cand .== 1]) ≈ 0.5 atol = 1e-8
        @test sum(r.w[sex_cand .== 0]) ≈ 0.5 atol = 1e-8
        @test all(-1e-12 .≤ r.w .≤ 0.25 + 1e-12)
        @test r.merit ≈ dot(r.w, u_ebv)
        @test r.coancestry ≈ dot(r.w, Σ_rel * r.w)
        @test r.std_error ≈ sqrt(dot(r.w, Ω_pec * r.w))
        @test r.objective ≈ r.merit - r.κ * r.std_error - 0.5 * r.λ * r.coancestry
    end

    # Qualitative ordering from Fogg et al. (2026) Table 2:
    # - TS maximizes expected genetic merit
    # - RTS reduces std_error relative to TS
    # - OCS reduces coancestry relative to TS
    # - ROCS reduces std_error relative to OCS and coancestry relative to RTS
    @test r_ts.merit ≥ r_rts.merit - 1e-9
    @test r_ts.merit ≥ r_ocs.merit - 1e-9
    @test r_rts.std_error < r_ts.std_error
    @test r_ocs.coancestry < r_ts.coancestry
    @test r_rocs.std_error < r_ocs.std_error
    @test r_rocs.coancestry < r_rts.coancestry

    # Tuple destructuring and vector PEV input
    w_d, obj_d, merit_d, coanc_d, se_d =
        robust_ocs(u_ebv, Σ_rel; Ω = diag(Ω_pec), sex = sex_cand, λ = 1.0, κ = 0.5)
    @test length(w_d) == 8 && isfinite(obj_d) && merit_d > 0 && coanc_d > 0 && se_d > 0
end

@testset "Large-scale OCS with the options of GENCONT-2 (ocs)" begin
    # a pedigree of 6 discrete generations of 120, parents from the previous one
    rng = Xoshiro(2026)
    nper = 120
    sire, dam = zeros(Int, nper), zeros(Int, nper)
    for g = 2:6, _ = 1:nper
        prev = (g-2)*nper+1:(g-1)*nper
        push!(sire, rand(rng, filter(isodd, collect(prev))[1:8]))
        push!(dam, rand(rng, filter(iseven, collect(prev))[1:30]))
    end
    cand = collect(length(sire)-nper+1:length(sire))
    A = nrm((sire = sire, dam = dam), cand)
    u = randn(rng, nper)
    sex = [isodd(i) ? 1 : 2 for i in cand]
    m = sex .== 1

    # KKT conditions and constraints of a solution
    function kkt_ok(r, lo, hi; tol = 1e-8)
        c = r.c
        g = u .- 2r.λ₀ .* (A * c)
        all(i -> c[i] ≥ lo[i] - 1e-12 && c[i] ≤ hi[i] + 1e-12, eachindex(c)) || return false
        for i in eachindex(c)
            gv = g[i] - r.λ[sex[i]]
            hi[i] ≤ lo[i] + 1e-12 && continue        # fixed contribution
            c[i] > lo[i] + 1e-10 && c[i] < hi[i] - 1e-10 && abs(gv) > tol && return false
            c[i] ≤ lo[i] + 1e-10 && gv > tol && return false
            c[i] ≥ hi[i] - 1e-10 && gv < -tol && return false
        end
        return true
    end
    nolo, nohi = zeros(nper), fill(Inf, nper)

    # the current average relationship as GENCONT-2: ¼(Ā₁₁ + Ā₂₂ + 2Ā₁₂),
    # within-sex means without self-relationships
    off(B) = (sum(B) - tr(B)) / (size(B, 1) * (size(B, 1) - 1))
    Ā = (off(A[m, m]) + off(A[.!m, .!m]) + 2sum(A[m, .!m]) / (count(m) * count(.!m))) / 4
    r = ocs(u, sex, A; constraint = (:deltaF, 0.01))
    @test r.Abar ≈ Ā
    @test r.K ≈ Ā + 0.02 * (1 - Ā / 2)
    @test r.feasible && r.converged
    @test r.cAc ≈ r.K rtol = 1e-10
    @test sum(r.c[m]) ≈ 0.5 && sum(r.c[.!m]) ≈ 0.5
    @test kkt_ok(r, nolo, nohi)
    @test r.gain ≈ dot(r.c, u)
    @test r.nsel == [count(>(1e-12), r.c[m]), count(>(1e-12), r.c[.!m])]

    # the same optimum as TM1997 for a given K
    t = TM1997(u, m, A, r.K)
    @test maximum(abs, r.c .- t) < 1e-9
    @test ocs(u, sex, A; constraint = (:relat, r.K)).c ≈ r.c

    # minimum relationship
    rmin = ocs(u, sex, A; constraint = :minim)
    @test rmin.cAc ≈ dot(Breeding._min_coancestry(m, A), A * Breeding._min_coancestry(m, A)) rtol = 1e-8
    @test rmin.cAc < r.cAc

    # K below the minimum: the minimum-relationship contributions, flagged
    rinf = ocs(u, sex, A; constraint = (:relat, rmin.cAc * 0.9))
    @test !rinf.feasible
    @test rinf.c ≈ rmin.c atol = 1e-9

    # K not binding: the best candidate of each sex
    rbig = ocs(u, sex, A; constraint = (:relat, 10.0))
    @test rbig.nsel == [1, 1]
    @test rbig.c[argmax(ifelse.(m, u, -Inf))] ≈ 0.5

    # maximum contributions: 5 % of a sex's offspring
    rmax = ocs(u, sex, A; constraint = (:deltaF, 0.01), cmax = 0.05)
    @test maximum(rmax.c) ≤ 0.025 + 1e-12
    @test sum(rmax.c[m]) ≈ 0.5 && sum(rmax.c[.!m]) ≈ 0.5
    @test kkt_ok(rmax, nolo, fill(0.025, nper))
    @test rmax.gain ≤ r.gain + 1e-12

    # minimum contributions: every selected candidate has at least 4 %
    rmn = ocs(u, sex, A; constraint = (:deltaF, 0.01), cmin = 0.04)
    sel = rmn.c .> 1e-12
    @test all(rmn.c[sel] .≥ 0.02 - 1e-10)
    @test rmn.cAc ≤ rmn.K * (1 + 1e-10)
    @test sum(rmn.c[m]) ≈ 0.5 && sum(rmn.c[.!m]) ≈ 0.5

    # fixed number of sires, each 1/10 of the offspring; dams optimized
    rn = ocs(u, sex, A; constraint = (:deltaF, 0.02), nsel = (10, nothing))
    @test rn.nsel[1] == 10
    @test sum(rn.c[m]) ≈ 0.5 && sum(rn.c[.!m]) ≈ 0.5
    @test rn.feasible && rn.cAc ≤ rn.K * (1 + 1e-10)
    @test all(≈(0.05), rn.c[m .& (rn.c .> 1e-12)])

    # a fixed number that cannot reach K: the minimum-relationship
    # selection of that number, flagged
    rni = ocs(u, sex, A; constraint = (:relat, rmin.cAc), nsel = (2, nothing))
    @test !rni.feasible
    @test rni.nsel[1] == 2 && all(≈(0.25), rni.c[m .& (rni.c .> 1e-12)])
    @test sum(rni.c[m]) ≈ 0.5 && sum(rni.c[.!m]) ≈ 0.5

    # previously allocated contributions and unavailable candidates
    best = sortperm(u; rev = true)
    cprev = zeros(nper)
    cprev[best[1:2]] .= 0.1                       # 10 % of their sex's offspring
    avail = trues(nper)
    avail[best[3:4]] .= false
    rp = ocs(u, sex, A; constraint = (:deltaF, 0.01), cprev = cprev, avail = avail)
    @test all(rp.c[best[1:2]] .≥ 0.05 - 1e-12)
    @test all(rp.c[best[3:4]] .== 0)
    @test sum(rp.c[m]) ≈ 0.5 && sum(rp.c[.!m]) ≈ 0.5
    @test kkt_ok(rp, cprev ./ 2, ifelse.(avail, Inf, cprev ./ 2))

    # three groups with their own shares
    grp = [i % 3 + 1 for i = 1:nper]
    r3 = ocs(u, grp, A; constraint = (:deltaF, 0.02), share = (0.5, 0.3, 0.2))
    @test [sum(r3.c[grp .== g]) for g = 1:3] ≈ [0.5, 0.3, 0.2]
    @test r3.cAc ≈ r3.K rtol = 1e-10

    @test_throws ArgumentError ocs(u, sex, A; constraint = (:foo, 1.0))
    @test_throws DimensionMismatch ocs(u, sex[1:end-1], A)
    @test_throws ArgumentError ocs(u, sex, A; cmax = 0.001)   # cannot reach ½
    @test occursin("selected", sprint(show, r))
end

@testset "ocs with overlapping generations" begin
    # yearly cohorts of 80 (odd ids male); parents of a cohort drawn among
    # the animals of the previous 3 years; candidates: the last 3 cohorts
    rng = Xoshiro(1998)
    nper, q, ny = 80, 3, 8
    sire, dam, born = zeros(Int, nper * q), zeros(Int, nper * q), repeat(1:q, inner = nper)
    for y = q+1:ny, _ = 1:nper
        pool = findall(b -> y - q ≤ b ≤ y - 1, born)
        push!(sire, rand(rng, filter(isodd, pool)[1:12]))
        push!(dam, rand(rng, filter(iseven, pool)[1:40]))
        push!(born, y)
    end
    cand = findall(b -> b > ny - q, born)
    A = nrm((sire = sire, dam = dam), cand)
    n = length(cand)
    age = ny + 1 .- born[cand]                     # 1 = youngest
    sex = [isodd(i) ? 1 : 2 for i in cand]
    u = randn(rng, n) .+ 0.3 .* (3 .- age)         # younger animals better
    avail = trues(n)
    avail[rand(rng, 1:n, 40)] .= false

    # Meuwissen and Sonesson's Eq. 7B and its gradient, from the definitions
    cls(i, s) = findall(k -> age[k] == i && sex[k] == s, 1:n)
    function avgrel(I, J)
        I == J || return sum(A[I, J]) / (length(I) * length(J))
        (sum(A[I, I]) - sum(A[i, i] for i in I)) / (length(I) * (length(I) - 1))
    end
    function eq7b(c, r)
        ra = r[1, 1] + r[1, 2]
        bs = [(i, s) for s = 1:2 for i = 1:q-1]
        J = zeros(n, length(bs))
        for (j, (i, s)) in enumerate(bs), k in cls(i, s)
            J[k, j] = 1 / length(cls(i, s))
        end
        rb = [r[i+1, s] for (i, s) in bs]
        Abb = [avgrel(cls(g...), cls(h...)) for g in bs, h in bs]
        v = ra^2 * dot(c, A * c) + 2ra * dot(c, A * J * rb) + rb' * Abb * rb
        return v, 2ra^2 .* (A * c) .+ 2ra .* (A * J * rb)
    end
    function kkt7b(res; minim = false, tol = 1e-8)
        v, ∇ = eq7b(res.c, res.r)
        g = (minim ? zeros(n) : u) .- (minim ? 1.0 : res.λ₀) .* ∇
        for i in eachindex(res.c)
            avail[i] || continue
            gv = g[i] - res.λ[sex[i]]
            res.c[i] > 1e-10 ? (abs(gv) ≤ tol || return false) : (gv ≤ tol || return false)
        end
        return true
    end

    # r from availability (GENCONT-2): each available animal used equally
    P = [count(k -> age[k] == j && sex[k] == s && avail[k], 1:n) / (2count(k -> sex[k] == s && avail[k], 1:n))
         for j = 1:q, s = 1:2]
    L = sum(j * P[j, s] for j = 1:q, s = 1:2)
    rv = [sum(P[j, s] for j = i:q) / L for i = 1:q, s = 1:2]
    G = [(j, s) for s = 1:2 for j = 1:q]
    Ā = vec(P)' * [avgrel(cls(g...), cls(h...)) for g in G, h in G] * vec(P)

    res = ocs(u, sex, A; constraint = (:deltaF, 0.01), age = age, avail = avail)
    @test res.r ≈ rv
    @test sum(res.r) ≈ 1
    @test res.Abar ≈ Ā
    @test res.K ≈ Ā + 0.02 * (1 - Ā / 2)
    @test res.feasible && res.converged
    @test res.cAc ≈ eq7b(res.c, res.r)[1]
    @test res.cAc ≈ res.K rtol = 1e-10
    @test sum(res.c[sex .== 1]) ≈ 0.5 && sum(res.c[sex .== 2]) ≈ 0.5
    @test all(res.c[.!avail] .== 0)
    @test kkt7b(res)

    # a given r: the same as :avail when it is the :avail r
    @test ocs(u, sex, A; constraint = (:deltaF, 0.01), age = age, avail = avail, r = rv).c == res.c

    # Meuwissen and Sonesson's iteration: a fixed point r = r(c)
    ri = ocs(u, sex, A; constraint = (:deltaF, 0.01), age = age, avail = avail, r = :iterate)
    @test ri.converged && ri.feasible
    Pc = [sum(ri.c[k] for k = 1:n if age[k] == j && sex[k] == s; init = 0.0) for j = 1:q, s = 1:2]
    Lc = sum(j * Pc[j, s] for j = 1:q, s = 1:2)
    @test maximum(abs, ri.r .- [sum(Pc[j, s] for j = i:q) / Lc for i = 1:q, s = 1:2]) ≤ 1e-6
    @test ri.K == res.K
    @test kkt7b(ri)

    # minimum, relationship constraint and one age class
    rm = ocs(u, sex, A; constraint = :minim, age = age, avail = avail)
    @test kkt7b(rm; minim = true)
    @test rm.cAc < res.cAc
    rr = ocs(u, sex, A; constraint = (:relat, res.cAc), age = age, avail = avail)
    @test rr.c ≈ res.c atol = 1e-9
    d = ocs(u, sex, A; constraint = (:deltaF, 0.01))
    o = ocs(u, sex, A; constraint = (:deltaF, 0.01), age = ones(Int, n))
    @test o.Abar == d.Abar && o.K == d.K && o.c ≈ d.c && o.cAc ≈ d.cAc

    @test_throws ArgumentError ocs(u, sex, A; age = age, r = :foo)
    @test_throws DimensionMismatch ocs(u, sex, A; age = age, r = ones(2, 2) ./ 4)
    @test_throws ArgumentError ocs(u, sex, A; age = age, r = fill(0.5, q, 2))
    @test_throws ArgumentError ocs(u, sex, A; age = replace(age, 3 => 0))
    @test_throws DimensionMismatch ocs(u, sex, A; age = age[1:end-1])
end
