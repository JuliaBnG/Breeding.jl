# Breeding.ocs against the GENCONT-2 executable (Dagnachew & Meuwissen
# 2016), on simulated pedigrees with discrete or overlapping generations.
#
#   GENCONT2=/path/to/gencont-2 [GC2_WORK=dir] [GC2_TIMEOUT=seconds] \
#       julia --project=. validation/gencont2/validate.jl [NCAND]
#   ... validate.jl overlap [NPER] [Q]    (overlapping generations: Q yearly
#                                          cohorts of NPER candidates)
#
# GENCONT-2 is a closed-source Linux executable (github.com/theomeuwissen/
# gencont2); it is not part of this repository. Each case is written to a
# fresh directory, run there, and the contributions in the tables of its
# main output compared with ocs.
using Breeding, RelationshipMatrices, LinearAlgebra, Random, Printf

const EXE = get(ENV, "GENCONT2", "gencont-2")

# Discrete generations of `nper` animals (half males), parents drawn at
# random among `nsire` males and `ndam` females of the previous generation,
# true breeding values by Mendelian sampling (h² 0.3), EBV with accuracy ~0.7.
function simulate(rng; ngen = 6, nper = 400, nsire = 20, ndam = 100)
    sire = zeros(Int, nper)
    dam = zeros(Int, nper)
    tbv = randn(rng, nper)
    for g = 2:ngen
        prev = (g-2)*nper+1:(g-1)*nper
        males = filter(isodd, collect(prev))
        females = filter(iseven, collect(prev))
        sires = sort(males; by = i -> -tbv[i])[1:nsire]   # truncation on TBV
        dams = sort(females; by = i -> -tbv[i])[1:ndam]
        for _ = 1:nper
            s, d = rand(rng, sires), rand(rng, dams)
            push!(sire, s)
            push!(dam, d)
            push!(tbv, (tbv[s] + tbv[d]) / 2 + randn(rng) * sqrt(0.5))
        end
    end
    N = length(sire)
    cand = N-nper+1:N
    ebv = 0.7 .* tbv[cand] .+ randn(rng, nper) .* sqrt(1 - 0.49)
    return (sire = sire, dam = dam, cand = collect(cand), ebv = ebv)
end

function run_gc2(dir, sim, sex, par; cols = "id sex ebv", extra = nothing)
    mkpath(dir)
    N = length(sim.sire)
    open(joinpath(dir, "ped.txt"), "w") do io
        for i = 1:N
            println(io, i, " ", sim.sire[i], " ", sim.dam[i])
        end
    end
    open(joinpath(dir, "data.txt"), "w") do io
        for (k, i) in enumerate(sim.cand)
            x = extra === nothing ? "" : " " * join(extra[k], " ")
            println(io, i, " ", sex[k], x, " ", @sprintf("%.6f", sim.ebv[k]))
        end
    end
    open(joinpath(dir, "par.txt"), "w") do io
        println(io, "ncand ", length(sim.cand))
        println(io, "nped ", N)
        println(io, "ngroup 2")
        println(io, par)
        println(io, "data_file data.txt ", cols)
        println(io, "ped_file ped.txt")
    end
    # Intel Fortran puts large arrays on the stack: unlimited stack size
    t = @elapsed run(pipeline(Cmd(`bash -c "ulimit -s unlimited; exec timeout $(get(ENV, "GC2_TIMEOUT", "0")) \"\$0\" par.txt out.txt" $EXE`; dir = dir); stdout = joinpath(dir, "run.log"),
        stderr = joinpath(dir, "run.log")))
    out = read(joinpath(dir, "out.txt"), String)
    conv = !occursin("Do not converge", out)
    # contributions from the tables of the main output: % of the group's
    # offspring, new (%_progeny) plus previously allocated (%_Cprev).
    # (con_ebv.out is wrong when c_prev is used.)
    c = Dict{Int,Float64}()
    hdr = String[]
    for l in eachline(joinpath(dir, "out.txt"))
        f = split(l)
        isempty(f) && continue
        if f[1] == "Name"
            hdr = f
        elseif !isempty(hdr) && length(f) == length(hdr) && all(isdigit, f[1])
            v = parse(Float64, f[2]) + (hdr[3] == "%_Cprev" ? parse(Float64, f[3]) : 0.0)
            c[parse(Int, f[1])] = v / 100 / 2
        end
    end
    return (c = [get(c, i, 0.0) for i in sim.cand], conv = conv, time = t)
end

# the relationship that the constraint is on: c'Ac, or with overlapping
# generations Meuwissen and Sonesson's Eq. 7B (GENCONT-2's "Population
# Average Relationship (solution)"), computed from its definition
function eq7b(c, A, age, sex, r)
    q = size(r, 1)
    n = length(c)
    cls(i, s) = findall(k -> age[k] == i && sex[k] == s, 1:n)
    avgrel(I, J) = I == J ? (sum(A[I, I]) - sum(A[i, i] for i in I)) / (length(I) * (length(I) - 1)) :
                   sum(A[I, J]) / (length(I) * length(J))
    ra = r[1, 1] + r[1, 2]
    bs = [(i, s) for s = 1:2 for i = 1:q-1]
    J = zeros(n, length(bs))
    for (j, (i, s)) in enumerate(bs), k in cls(i, s)
        J[k, j] = 1 / length(cls(i, s))
    end
    rb = [r[i+1, s] for (i, s) in bs]
    Abb = [avgrel(cls(g...), cls(h...)) for g in bs, h in bs]
    return ra^2 * dot(c, A * c) + 2ra * dot(c, A * J * rb) + rb' * Abb * rb
end

function compare(name, sim, sex, A, kw, par; cols = "id sex ebv", extra = nothing, dir,
        rel = (c, r) -> dot(c, A * c))
    tj = @elapsed r = ocs(sim.ebv, sex, A; kw...)
    g = try
        run_gc2(joinpath(dir, name), sim, sex, par; cols = cols, extra = extra)
    catch e                                   # crashed or GC2_TIMEOUT (seconds) reached
        @printf("%-26s gain %9.5f  c'Ac %8.5f  nsel %3d  GENCONT-2 failed (%s)  t %.2f s\n",
            name, dot(r.c, sim.ebv), r.cAc, count(>(1e-9), r.c), e isa ProcessFailedException ? "exit " * string(e.procs[1].exitcode) : typeof(e), tj)
        return r, nothing
    end
    cg = g.c
    gainj, gaing = dot(r.c, sim.ebv), dot(cg, sim.ebv)
    @printf("%-26s gain %9.5f %9.5f  c'Ac %8.5f %8.5f  nsel %3d %3d  max|Δc| %.1e  %s%s  t %.2f/%.2f s\n",
        name, gainj, gaing, r.cAc, rel(cg, r), count(>(1e-9), r.c), count(>(1e-9), cg),
        maximum(abs, r.c .- cg), r.converged ? "" : "J-noconv ", g.conv ? "" : "G-noconv", tj, g.time)
    return r, cg
end

function main(ncand = 400)
    rng = Xoshiro(20261211)
    sim = simulate(rng; nper = ncand, nsire = max(10, ncand ÷ 20), ndam = max(20, ncand ÷ 4))
    sex = [isodd(i) ? 1 : 2 for i in sim.cand]
    A = nrm((sire = sim.sire, dam = sim.dam), sim.cand)
    dir = get(ENV, "GC2_WORK", mktempdir())
    println("candidates ", ncand, ", pedigree ", length(sim.sire), ", work in ", dir)
    for df in (0.05, 0.01, 0.005)
        compare("deltaF $df", sim, sex, A, (constraint = (:deltaF, df),), "constraint deltaf $df"; dir = dir)
    end
    compare("minim", sim, sex, A, (constraint = :minim,), "constraint minim"; dir = dir)
    r = ocs(sim.ebv, sex, A; constraint = (:deltaF, 0.01))
    compare("relat $(round(r.K, digits = 4))", sim, sex, A, (constraint = (:relat, round(r.K, digits = 4)),),
        "constraint relat $(round(r.K, digits = 4))"; dir = dir)
    compare("cmax 0.05", sim, sex, A, (constraint = (:deltaF, 0.01), cmax = 0.05),
        "constraint deltaf 0.01\ncmax 0.05 0.05"; dir = dir)
    compare("cmin 0.02", sim, sex, A, (constraint = (:deltaF, 0.01), cmin = 0.02),
        "constraint deltaf 0.01\ncmin 0.02 0.02"; dir = dir)
    compare("n_group 10 opt", sim, sex, A, (constraint = (:deltaF, 0.01), nsel = (10, nothing)),
        "constraint deltaf 0.01\nn_group 10 opt"; dir = dir)
    # previously allocated contributions and availability, per animal
    cprev = zeros(ncand)
    best = sortperm(sim.ebv; rev = true)
    cprev[best[1:3]] .= 0.05
    avail = trues(ncand)
    avail[best[4:6]] .= false
    compare("c_prev, avail", sim, sex, A, (constraint = (:deltaF, 0.01), cprev = cprev, avail = avail),
        "constraint deltaf 0.01"; cols = "id sex c_prev avail ebv",
        extra = [(cprev[k], Int(avail[k])) for k = 1:ncand], dir = dir)
end

# Overlapping generations: yearly cohorts of `nper` (half males); the
# parents of a cohort are the best `nsire` males and `ndam` females on TBV
# among the animals of ages 1..q. Candidates: the last q cohorts, age class
# 1 the youngest.
function simulate_ov(rng; nyear = 10, nper = 200, q = 3, nsire = 10, ndam = 50)
    sire, dam = zeros(Int, nper * q), zeros(Int, nper * q)
    tbv = randn(rng, nper * q)
    born = repeat(1:q, inner = nper)
    for y = q+1:nyear
        pool = findall(b -> y - q ≤ b ≤ y - 1, born)
        sires = sort(filter(isodd, pool); by = i -> -tbv[i])[1:nsire]
        dams = sort(filter(iseven, pool); by = i -> -tbv[i])[1:ndam]
        for _ = 1:nper
            s, d = rand(rng, sires), rand(rng, dams)
            push!(sire, s)
            push!(dam, d)
            push!(born, y)
            push!(tbv, (tbv[s] + tbv[d]) / 2 + randn(rng) * sqrt(0.5))
        end
    end
    cand = findall(b -> b > nyear - q, born)
    ebv = 0.7 .* tbv[cand] .+ randn(rng, length(cand)) .* sqrt(1 - 0.49)
    return (sire = sire, dam = dam, cand = cand, ebv = ebv, age = nyear + 1 .- born[cand])
end

function main_overlap(nper = 200, q = 3)
    rng = Xoshiro(20261215)
    sim = simulate_ov(rng; nyear = 3q + 1, nper = nper, q = q, nsire = max(10, nper ÷ 20),
        ndam = max(20, nper ÷ 4))
    n = length(sim.cand)
    sex = [isodd(i) ? 1 : 2 for i in sim.cand]
    A = nrm((sire = sim.sire, dam = sim.dam), sim.cand)
    dir = get(ENV, "GC2_WORK", mktempdir())
    println("overlapping generations: $q age classes of $nper, candidates $n, pedigree ",
        length(sim.sire), ", work in ", dir)
    rel = (c, r) -> eq7b(c, A, sim.age, sex, r.r)
    cols = "id sex age avail ebv"
    all1 = [(sim.age[k], 1) for k = 1:n]
    for df in (0.05, 0.01, 0.005)
        compare("overlap deltaF $df", sim, sex, A, (constraint = (:deltaF, df), age = sim.age),
            "overlap yes\nconstraint deltaf $df"; cols = cols, extra = all1, dir = dir, rel = rel)
    end
    r = ocs(sim.ebv, sex, A; constraint = (:deltaF, 0.01), age = sim.age)
    K = round(r.K, digits = 4)
    compare("overlap relat $K", sim, sex, A, (constraint = (:relat, K), age = sim.age),
        "overlap yes\nconstraint relat $K"; cols = cols, extra = all1, dir = dir, rel = rel)
    avail = rand(Xoshiro(1), n) .≥ 0.3                 # 30 % unavailable
    compare("overlap avail 70%", sim, sex, A, (constraint = (:deltaF, 0.01), age = sim.age, avail = avail),
        "overlap yes\nconstraint deltaf 0.01"; cols = cols,
        extra = [(sim.age[k], Int(avail[k])) for k = 1:n], dir = dir, rel = rel)
    compare("overlap minim", sim, sex, A, (constraint = :minim, age = sim.age),
        "overlap yes\nconstraint minim"; cols = cols, extra = all1, dir = dir, rel = rel)
    # Meuwissen and Sonesson's iteration of r (no GENCONT-2 counterpart)
    t = @elapsed ri = ocs(sim.ebv, sex, A; constraint = (:deltaF, 0.01), age = sim.age, r = :iterate)
    @printf("%-26s gain %9.5f  r'Ār %8.5f  nsel %3d  converged %s, %d solves  t %.2f s\n",
        "overlap r = :iterate", ri.gain, ri.cAc, count(>(1e-9), ri.c), ri.converged, ri.iterations, t)
end

if abspath(PROGRAM_FILE) == @__FILE__
    if length(ARGS) > 0 && ARGS[1] == "overlap"
        main_overlap((parse(Int, a) for a in ARGS[2:end])...)
    else
        main(length(ARGS) > 0 ? parse(Int, ARGS[1]) : 400)
    end
end
