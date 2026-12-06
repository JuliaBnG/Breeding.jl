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
