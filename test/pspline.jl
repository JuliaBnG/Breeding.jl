@testset "P-splines" begin
    # ---- B-spline basis: against the truncated-power form of Eilers and Marx
    function tp_basis(x, xl, xr, nseg, deg)
        dx = (xr - xl) / nseg
        knots = xl - deg * dx:dx:xr + deg * dx + dx / 2
        P = [(v - t)^deg * (v > t) for v in x, t in knots]
        D = Breeding._diffmat(length(knots), deg + 1) ./ (factorial(deg) * dx^deg)
        (-1)^(deg + 1) .* P * D'
    end
    x = [0.0; sort(rand(Xoshiro(3), 40)) .* 7; 7.0]
    for deg in (0, 1, 2, 3), nseg in (1, 5, 9)
        B = bspline_basis(x; nseg, degree = deg)
        @test size(B) == (length(x), nseg + deg)
        @test sum(B; dims = 2) ≈ ones(length(x))
        @test all(B .≥ -1e-14)
        @test all(count(!iszero, B[i, :]) ≤ deg + 1 for i in axes(B, 1))
        deg > 0 && @test Matrix(B) ≈ tp_basis(x, 0.0, 7.0, nseg, deg) atol = 1e-10
    end
    @test_throws ArgumentError bspline_basis([1.0, 2.0]; xl = 1.5)

    # ---- 1D mixed-model form: X β + Z u spans B θ, and Z diag(d)⁻¹ Z' = B (D'D)⁺ B'
    M = Breeding._mm_basis(x, 8, 3, 2)
    B = Matrix(bspline_basis(x; nseg = 8))
    P = Breeding._diffmat(11, 2)' * Breeding._diffmat(11, 2)
    @test M.Z * Diagonal(1 ./ M.d) * M.Z' ≈ B * pinv(P) * B'
    @test rank([M.X M.Z]) == 11
    @test rank([B M.X M.Z]) == 11
    @test M.X[:, 1] ≈ fill(1 / sqrt(11), length(x))          # constant column (SpATS scaling)
    @test M.X[:, 2] ≈ [ones(length(x)) x] * ([ones(length(x)) x] \ M.X[:, 2])   # linear in x

    # ---- 2D PS-ANOVA
    rng = Xoshiro(11)
    row, col = repeat(1.0:12, outer = 15), repeat(1.0:15, inner = 12)
    Xs, sp = pspline_2d(col, row; nseg = (6, 5), names = ("col", "row"))
    c1, c2 = 6 + 3, 5 + 3
    @test size(Xs) == (180, 3)
    @test [e.name for e in sp] == ["f(col)", "f(row)", "f(col):row", "col:f(row)", "f(col):f(row)"]
    @test [size(e.Z, 2) for e in sp] == [c1 - 2, c2 - 2, c1 - 2, c2 - 2, (c1 - 2) * (c2 - 2)]
    @test all(e -> isdiag(e.Kinv) && all(>(0), diag(e.Kinv)), sp)
    # with the intercept, fixed and random parts span the tensor-product basis
    T = Breeding._rten(Matrix(bspline_basis(row; nseg = 5)), Matrix(bspline_basis(col; nseg = 6)))
    W = [ones(180) Xs reduce(hcat, Matrix.(getfield.(sp, :Z)))]
    @test rank(W) == rank(T) == c1 * c2
    @test rank([T W]) == c1 * c2
    # nested interaction basis
    _, spn = pspline_2d(col, row; nseg = (6, 4), nest_div = (2, 2))
    @test size(spn[5].Z, 2) == (3 + 3 - 2) * (2 + 3 - 2)
    @test_throws ArgumentError pspline_2d(col, row; nseg = (6, 5), nest_div = (4, 1))

    # REML on a smooth trend plus noise: the back-ends agree, log L as dense
    f = sin.(col ./ 3) .+ 0.5 .* cos.(row ./ 2) .+ 0.05 .* col .* row ./ 10
    y = 3 .+ 2 .* f .+ 0.4 .* randn(rng, 180)
    X = [ones(180) Xs]
    fits = [reml(y, X, sp; σ²e = 0.5, param = :cholesky, tol = 1e-9, maxiter = 2000, backend)
            for backend in (:dense, :sparse)]
    @test fits[1].logL ≈ fits[2].logL rtol = 1e-9
    @test fits[1].σ²e ≈ fits[2].σ²e rtol = 1e-5
    v = [G[1] for G in fits[1].G0]
    Z = [Matrix(e.Z) for e in sp]
    V = fits[1].σ²e * I + sum(v[k] * Z[k] * inv(Matrix(sp[k].Kinv)) * Z[k]' for k in 1:5)
    # Breeding's log L omits constants; compare differences between two points
    r2 = reml(y, X, [RandomEffect(e.Z, e.Kinv, 2v[k]; name = e.name) for (k, e) in enumerate(sp)];
              σ²e = 0.8, maxiter = 0)
    V2 = 0.8I + sum(2v[k] * Z[k] * inv(Matrix(sp[k].Kinv)) * Z[k]' for k in 1:5)
    dense(V) = (Vi = inv(Symmetric(V)); XV = X' * Vi * X;
                -0.5 * (y' * (Vi - Vi * X * (XV \ (X' * Vi))) * y + logdet(Symmetric(V)) + logdet(Symmetric(XV))))
    @test fits[1].logL - r2.logL ≈ dense(V) - dense(V2) rtol = 1e-8
    @test cor(X * fits[1].solutions[1:4] + sum(Z[k] * fits[1].solutions[4 + sum(size.(Z[1:k-1], 2); init = 0) .+ (1:size(Z[k], 2))] for k in 1:5), f) > 0.95
end
