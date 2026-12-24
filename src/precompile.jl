# Precompile workload (PrecompileTools): small fits through the paths the
# benchmarks take, so that a fresh process does not spend ~10 s compiling
# its first reml / blup. Everything here is tiny and deterministic.
using PrecompileTools: @setup_workload, @compile_workload

@setup_workload begin
    # designs fixed by construction (the RNG draws differently across Julia
    # versions); only the records are random
    rng = Random.Xoshiro(20261224)
    nf, no = 10, 60
    n = nf + no
    k = 0:no-1
    sire = [zeros(Int, nf); 1 .+ 2 .* (k .% 5)]                 # sires 1, 3, …, 9
    dam = [zeros(Int, nf); 2 .+ 2 .* ((k .÷ 5 .+ k) .% 5)]     # dams 2, …, 10, crossed with sires
    ped = DataFrame(sire = sire, dam = dam)
    ph = DataFrame(id = collect(nf+1:n), dam = dam[nf+1:end], sex = 1 .+ k .% 2, hg = 1 .+ (k .÷ 2) .% 3,
                   y = randn(rng, no), y2 = randn(rng, no))
    nr, nc = 4, 5
    row, col = repeat(1:nr, nc), repeat(1:nc, inner = nr)
    yc = randn(rng, nr * nc)
    cls = repeat(1:2, nr * nc ÷ 2)
    @compile_workload begin
        Ai = ainv(ped)
        ids = collect(1:n)
        # pedigree animal model, both parametrisations, dense and sparse back-ends
        m = animal_model(ph; traits = :y, fixed = [:sex, :hg], random = [:id => ((Ai, ids), 1.0)], R0 = 1.0)
        for param in (:cholesky, :natural), backend in (:dense, :sparse)
            r = reml(m; param, backend, maxiter = 2)
            blup(animal_model(m, r))
        end
        # correlated direct and maternal effects plus a second random term
        ph.dam_pe = copy(ph.dam)
        mm = animal_model(ph; traits = :y, fixed = [:sex, :hg],
                          random = [(:id, :dam) => ((Ai, ids), [1.0 0.1; 0.1 0.5]), :dam_pe => 0.3], R0 = 1.0)
        reml(mm; param = :cholesky, maxiter = 2)
        # multi-trait
        m2 = animal_model(ph; traits = [:y, :y2], fixed = [:sex, :hg], random = [:id => ((Ai, ids), [1.0 0.1; 0.1 1.0])],
                          R0 = [1.0 0.1; 0.1 1.0])
        blup(animal_model(m2, reml(m2; param = :cholesky, maxiter = 2)))
        # dense kernels: V-space (spectral with one record per level; general)
        Kd = Matrix(Ai)[nf+1:end, nf+1:end]
        mg = animal_model(ph; traits = :y, fixed = [:sex], random = [:id => ((Kd, ph.id), 1.0)], R0 = 1.0)
        reml(mg; param = :cholesky, maxiter = 2)
        Zg = sparse(1:no, 1:no, 1.0, no, no)
        Xg = sparse(ones(no, 1))
        reml(ph.y, Xg, [RandomEffect(Zg, Kd, 1.0), RandomEffect(Zg, Matrix(1.0I, no, no) + Kd, 0.5)];
             residual = HetClasses(ph.sex, [1.0, 1.0]), param = :cholesky, maxiter = 2)
        # field trial: AR1 × AR1 cell effect, heterogeneous residual classes
        Zc = grid_incidence(row, col, nr, nc)
        Xc = sparse(ones(nr * nc, 1))
        reml(yc, Xc, [RandomEffect(Zc, AR1xAR1(nr, nc, 0.5, 0.4), 1.0)]; σ²e = 1.0, param = :cholesky, maxiter = 2)
        reml(yc, Xc, [RandomEffect(Zc, I, 1.0)]; residual = HetClasses(cls, [1.0, 1.0]), param = :cholesky, maxiter = 2)
    end
end
