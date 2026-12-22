# P-splines (Eilers and Marx, 1996) as mixed models, and the 2D tensor-
# product P-spline surface of field trials in its PS-ANOVA form
# (Lee, Durbán and Eilers, 2013; Rodríguez-Álvarez et al., 2018, SpATS).

"""
    bspline_basis(x; nseg = 10, degree = 3, xl = minimum(x), xr = maximum(x))
        -> SparseMatrixCSC{Float64,Int}

B-spline basis on `nseg` equal segments of `[xl, xr]`, with `degree`
extra knots beyond each end (Eilers and Marx, 1996): `nseg + degree`
functions, `degree + 1` nonzero in every row, rows summing to 1.
Evaluated by the Cox–de Boor recursion; the interval is closed at `xr`.
"""
function bspline_basis(x::AbstractVector{<:Real}; nseg::Integer = 10, degree::Integer = 3,
                       xl::Real = minimum(x), xr::Real = maximum(x))
    nseg ≥ 1 && degree ≥ 0 || throw(ArgumentError("nseg must be positive and degree non-negative"))
    xr > xl || throw(ArgumentError("xr must exceed xl"))
    dx = (xr - xl) / nseg
    tol = 1e-10 * dx
    all(v -> xl - tol ≤ v ≤ xr + tol, x) || throw(ArgumentError("x outside [xl, xr]"))
    knots = [xl + k * dx for k in -degree:nseg+degree]
    n, m, p = length(x), nseg + degree, degree
    I_, J_, V_ = Int[], Int[], Float64[]
    N = zeros(p + 1)
    left, right = zeros(p), zeros(p)
    for (r, v) in enumerate(x)
        j = clamp(floor(Int, (v - xl) / dx), 0, nseg - 1)   # segment, 0-based
        i = p + 1 + j                                      # knots[i] ≤ v ≤ knots[i+1]
        N[1] = 1.0
        for k in 1:p
            left[k] = v - knots[i+1-k]
            right[k] = knots[i+k] - v
            saved = 0.0
            for s in 0:k-1
                t = N[s+1] / (right[s+1] + left[k-s])
                N[s+1] = saved + right[s+1] * t
                saved = left[k-s] * t
            end
            N[k+1] = saved
        end
        for s in 0:p
            push!(I_, r); push!(J_, j + 1 + s); push!(V_, N[s+1])
        end
    end
    sparse(I_, J_, V_, n, m)
end

# d-th order difference matrix of order m (m - d × m)
function _diffmat(m, d)
    D = Matrix{Float64}(I, m, m)
    for _ in 1:d
        D = D[2:end, :] - D[1:end-1, :]
    end
    D
end

# Mixed-model form of a 1D P-spline, B θ = X β + Z u with
# u ~ N(0, σ² diag(d)⁻¹): Z = B U_s, d the positive eigenvalues of D'D
# and U_s their eigenvectors; X = B U_n spans the polynomials of degree
# pord - 1, rotated by the eigenvectors of its centred cross-product so
# that the constant column comes first (SpATS's MM.basis, decom = 4,
# whose scaling is followed so that variance components agree with SpATS).
function _mm_basis(x, nseg, degree, pord)
    B = Matrix(bspline_basis(x; nseg, degree))
    m = size(B, 2)
    pord < m || throw(ArgumentError("pord must be less than nseg + degree"))
    E = eigen(Symmetric(_diffmat(m, pord)' * _diffmat(m, pord)))
    Un, Us = E.vectors[:, 1:pord], E.vectors[:, pord+1:end]
    d = E.values[pord+1:end]
    X = B * Un
    Xc = X .- sum(X; dims = 1) ./ size(X, 1)
    Xf = eigen(Symmetric(Xc' * Xc)).vectors           # constant direction first
    X = X * Xf
    for c in axes(X, 2)                               # deterministic signs
        k = argmax(abs.(X[:, c]))
        X[k, c] < 0 && (X[:, c] .*= -1)
    end
    Z = B * Us
    (; X, Z, d, m)
end

# row-wise Kronecker product: column (a - 1) * size(B, 2) + b is A[:, a] .* B[:, b]
_rten(A, B) = reduce(hcat, [A[:, a] .* B[:, b] for a in axes(A, 2) for b in axes(B, 2)])

"""
    pspline_2d(x1, x2; nseg = (10, 10), degree = (3, 3), pord = (2, 2),
               nest_div = (1, 1), σ² = 1.0, names = ("x1", "x2"))
        -> (X, effects)

A smooth surface ``f(x_1, x_2)`` (e.g. column and row of the plots of a
field trial) as a tensor-product P-spline in the mixed-model, PS-ANOVA
form of SpATS (Rodríguez-Álvarez et al., 2018; `PSANOVA()` in
`SpATS`). With `pord = (2, 2)`:

```math
f(x_1, x_2) = \\beta_1 x_1 + \\beta_2 x_2 + \\beta_3 x_1x_2
  + f_1(x_1) + f_2(x_2) + x_2 g_1(x_1) + x_1 g_2(x_2) + f_{12}(x_1, x_2),
```

`X` holds the fixed polynomial terms (the intercept left to the model)
and `effects` the five smooth terms, each a [`RandomEffect`](@ref) with
a diagonal ``K^{-1}`` from the eigenvalues of the difference penalties
and its own variance (started at `σ²`), so that [`reml`](@ref)
estimates the five smoothing parameters as variance components. The
interaction ``f_{12}`` uses `nseg .÷ nest_div` segments (nested bases).
The marginal B-splines have `nseg` equal segments between the smallest
and largest coordinate and are of degree `degree`; `pord` is the order
of the difference penalties.
"""
function pspline_2d(x1::AbstractVector{<:Real}, x2::AbstractVector{<:Real};
                    nseg = (10, 10), degree = (3, 3), pord = (2, 2), nest_div = (1, 1),
                    σ²::Real = 1.0, names = ("x1", "x2"))
    length(x1) == length(x2) || throw(DimensionMismatch("x1 and x2 differ in length"))
    all(k -> nseg[k] % nest_div[k] == 0, 1:2) || throw(ArgumentError("nest_div must divide nseg"))
    M1 = _mm_basis(x1, nseg[1], degree[1], pord[1])
    M2 = _mm_basis(x2, nseg[2], degree[2], pord[2])
    N1 = nest_div[1] == 1 ? M1 : _mm_basis(x1, nseg[1] ÷ nest_div[1], degree[1], pord[1])
    N2 = nest_div[2] == 1 ? M2 : _mm_basis(x2, nseg[2] ÷ nest_div[2], degree[2], pord[2])
    one1, one2 = M1.X[:, 1:1], M2.X[:, 1:1]
    lin1, lin2 = M1.X[:, 2:end], M2.X[:, 2:end]
    X = _rten(M2.X, M1.X)[:, 2:end]
    a, b = names
    terms = [("f($a)", _rten(one2, M1.Z), M1.d),
             ("f($b)", _rten(M2.Z, one1), M2.d),
             ("f($a):$b", _rten(lin2, M1.Z), repeat(M1.d, pord[2] - 1)),
             ("$a:f($b)", _rten(M2.Z, lin1), repeat(M2.d; inner = pord[1] - 1)),
             ("f($a):f($b)", _rten(N2.Z, N1.Z), vec(N1.d .+ N2.d'))]
    effects = [RandomEffect(sparse(Z), spdiagm(0 => g), σ²; name = nm) for (nm, Z, g) in terms]
    X, effects
end
