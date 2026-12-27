# Matrix-free mixed-model equations (roadmap Decision 14, step 2):
# products, block-Jacobi and sparse-Cholesky preconditioners, and PCG through `pcg`.

# v = S d for a symmetric CSC S (full storage), threaded over columns:
# v_j = S[:, j]' d.
function _symspmul!(v::AbstractVector, S::SparseMatrixCSC, d::AbstractVector)
    rv, nz = rowvals(S), nonzeros(S)
    Threads.@threads for j in 1:size(S, 2)
        acc = 0.0
        @inbounds for k in nzrange(S, j)
            acc += nz[k] * d[rv[k]]
        end
        @inbounds v[j] = acc
    end
    return v
end

# C d for the MME, with the equations in `mask` (constrained to zero) left out.
function _mme_mul!(v, m::MMEOperator, d, mask::BitVector, bufs)
    _symspmul!(v, m.lhs, d)
    for (o, (X, Y)) in zip(m.ops, bufs)
        X .= reshape(view(d, o.rng), o.q, o.m)
        mul!(Y, o.K, X)                                    # K⁻¹ X, one call for all components
        vv = reshape(view(v, o.rng), o.q, o.m)
        o.m == 1 ? (vv .+= o.Gi[1] .* Y) : mul!(vv, Y, o.Gi, 1.0, 1.0)
    end
    v[mask] .= 0.0
    return v
end

"""
    BlockJacobi

Block-Jacobi preconditioner for mixed-model equations: the inverse of
the `m × m` block of each level of every random effect with `m`
components (the level's rows of the data part plus the penalty), and of
the diagonal elsewhere. Called as `P(z, r)`, it overwrites `z` with
``\\mathbf{M}^{-1}\\mathbf{r}``; equations constrained to zero get zero.
"""
struct BlockJacobi
    dinv::Vector{Float64}                       # scalar equations; 0 where a block applies
    groups::Vector{Tuple{Int,Int,Int,Array{Float64,3}}}   # (first equation, q, m, inverses m × m × q)
end

function (P::BlockJacobi)(z::AbstractVector, r::AbstractVector)
    @. z = P.dinv * r
    for (s, q, m, B) in P.groups
        Threads.@threads for l in 1:q
            @inbounds for c in 1:m
                acc = 0.0
                for c2 in 1:m
                    acc += B[c, c2, l] * r[s+(c2-1)*q+l-1]
                end
                z[s+(c-1)*q+l-1] = acc
            end
        end
    end
    return z
end

function _block_jacobi(m::MMEOperator, mask::BitVector, kind::Symbol)
    n = length(m.rhs)
    d = Vector(diag(m.lhs))
    opd = Dict{Int,Vector{Float64}}()                       # diag(K⁻¹) of operator effects
    for (k, r) in enumerate(m.effects)
        _isop(r) && (opd[k] = Vector{Float64}(LinearAlgebra.diag(r.Kinv)))
    end
    groups = Tuple{Int,Int,Int,Array{Float64,3}}[]
    ops = Dict(o.rng => o for o in m.ops)
    for (k, r) in enumerate(m.effects)
        rng, q, nc = m.blocks[k+1], nlevels(r), ncomponents(r)
        o = get(ops, rng, nothing)
        if kind == :jacobi || nc == 1
            if o !== nothing
                for c in 1:nc
                    @views d[rng[(c-1)*q+1:c*q]] .+= o.Gi[c, c] .* opd[k]
                end
            end
            continue
        end
        B = zeros(nc, nc, q)
        s = first(rng)
        for l in 1:q, c in 1:nc, c2 in 1:nc
            i, j = s + (c - 1) * q + l - 1, s + (c2 - 1) * q + l - 1
            B[c, c2, l] = m.lhs[i, j] + (o === nothing ? 0.0 : o.Gi[c, c2] * opd[k][l])
        end
        for l in 1:q
            Bl = view(B, :, :, l)
            idx = [s + (c - 1) * q + l - 1 for c in 1:nc]
            z = mask[idx]
            for c in findall(z)                               # constrained: identity, then 0
                Bl[c, :] .= 0.0; Bl[:, c] .= 0.0; Bl[c, c] = 1.0
            end
            Bl .= inv(Symmetric(Matrix(Bl)))
            for c in findall(z)
                Bl[c, c] = 0.0
            end
        end
        push!(groups, (s, q, nc, B))
        d[rng] .= Inf                                         # dinv = 0 on block equations
    end
    dinv = [mask[i] ? 0.0 : 1 / d[i] for i in 1:n]
    any(!isfinite, dinv) && throw(ArgumentError("zero diagonal in the MME: constrain those equations with `zero`"))
    return BlockJacobi(dinv, groups)
end

"""
    CholeskyPrecond

Sparse-Cholesky preconditioner for matrix-free mixed-model equations: the
exact Cholesky factor of the same equations with a sparse matrix in place
of each operator ``\\mathbf{K}^{-1}`` (for `RelationshipMatrices.HinvAPYOperator`,
``\\mathbf{A}^{-1}`` in place of ``\\mathbf{H}^{-1}``), computed once.
Called as `P(z, r)`, it overwrites `z` with ``\\mathbf{M}^{-1}\\mathbf{r}``;
equations constrained to zero get zero.
"""
struct CholeskyPrecond{TF}
    F::TF
    mask::BitVector
end

function (P::CholeskyPrecond)(z::AbstractVector, r::AbstractVector)
    z .= P.F \ r
    z[P.mask] .= 0.0
    return z
end

# the sparse stand-in for an operator K⁻¹ in `precond = :cholesky`
_precond_kinv(K::RelationshipMatrices.HinvAPYOperator) = K.Ainv
_precond_kinv(K) = throw(ArgumentError(
    "precond = :cholesky has no sparse stand-in for an operator of type $(typeof(K)): pass `precond_kinv`"))

function _cholesky_precond(m::MMEOperator, mask::BitVector, kinv)
    n = length(m.rhs)
    I, J, V = findnz(m.lhs)
    for o in m.ops
        S = kinv(o.K)
        S isa AbstractMatrix && size(S) == (o.q, o.q) || throw(DimensionMismatch(
            "precond_kinv must return a $(o.q) × $(o.q) matrix for each operator"))
        Si, Sj, Sv = findnz(SparseMatrixCSC{Float64,Int}(S))
        f = first(o.rng) - 1
        for a in 1:o.m, c in 1:o.m
            g = o.Gi[a, c]
            g == 0 && continue
            append!(I, Si .+ (f + (a - 1) * o.q))
            append!(J, Sj .+ (f + (c - 1) * o.q))
            append!(V, g .* Sv)
        end
    end
    keep = [!(mask[i] || mask[j]) for (i, j) in zip(I, J)]   # constrained equations: identity
    mi = findall(mask)
    C = sparse([I[keep]; mi], [J[keep]; mi], [V[keep]; ones(length(mi))], n, n)
    F = try
        cholesky(Symmetric(C))
    catch e
        e isa PosDefException || rethrow()
        throw(ArgumentError("precond = :cholesky: the equations with the sparse stand-in for K⁻¹ are not positive definite"))
    end
    return CholeskyPrecond(F, mask)
end

function _precond(m::MMEOperator, mask::BitVector, precond::Symbol, precond_kinv)
    precond in (:block, :jacobi, :cholesky) ||
        throw(ArgumentError("precond must be :block, :jacobi or :cholesky"))
    precond == :cholesky && return _cholesky_precond(m, mask, something(precond_kinv, _precond_kinv))
    return _block_jacobi(m, mask, precond)
end

"""
    solve_mme(m::MMEOperator; zero = Int[], method = :pcg, precond = :block,
              precond_kinv = nothing, x0 = nothing, tol = 1e-8, maxiter = 10_000,
              criterion = :residual, info = false)

Solve matrix-free mixed-model equations by preconditioned conjugate
gradients. The stored part is multiplied with threads, and each operator
``\\mathbf{K}^{-1}`` is applied once per iteration (to all of its
components together).

- `precond = :block` (default): [`BlockJacobi`](@ref), one `m × m` block
  per level of each random effect with `m` components (e.g. direct and
  maternal effects of an animal); `:jacobi`: the diagonal; `:cholesky`:
  [`CholeskyPrecond`](@ref), the exact sparse Cholesky factor of the
  equations with a sparse stand-in for each operator ``\\mathbf{K}^{-1}``.
  For `RelationshipMatrices.HinvAPYOperator` the stand-in is
  ``\\mathbf{A}^{-1}``, so the factor covers the data and the pedigree, and
  PCG resolves the genomic part. Otherwise give `precond_kinv`, a function
  that returns a sparse symmetric matrix (of the operator's size) for each
  operator. The factor is computed once; each iteration then makes two
  sparse triangular solves. In ssGBLUP systems of a breeding-programme
  simulation (229,026 animals, 48,000 genotyped), it took 58 % fewer
  iterations and 52 % less time than `:block`.
- `zero`: equations constrained to zero (left out of the iteration).
- `x0`: starting values, e.g. the previous evaluation's solutions.
- Convergence: ``\\|b - Cx\\|/\\|b\\| <`` `tol` (`criterion = :residual`)
  or Mrode's change criterion (`:change`).

Returns the solutions, or with `info = true` the named tuple
`(x, iterations, conv, converged)`. A solve that stops at `maxiter`
without converging gives a warning.
"""
function solve_mme(
    m::MMEOperator;
    zero = Int[],
    method::Symbol = :pcg,
    precond::Symbol = :block,
    precond_kinv = nothing,
    x0 = nothing,
    tol::Real = 1e-8,
    maxiter::Integer = 10_000,
    criterion::Symbol = :residual,
    info::Bool = false,
)
    method == :pcg || throw(ArgumentError("an MMEOperator is solved by method = :pcg only"))
    precond in (:block, :jacobi, :cholesky) || throw(ArgumentError("precond must be :block, :jacobi or :cholesky"))
    n = length(m.rhs)
    mask = falses(n)
    mask[collect(Int, zero)] .= true
    P = _precond(m, mask, precond, precond_kinv)
    bufs = [(zeros(o.q, o.m), zeros(o.q, o.m)) for o in m.ops]
    A = (v, d) -> _mme_mul!(v, m, d, mask, bufs)
    b = copy(m.rhs)
    b[mask] .= 0.0
    xs = x0 === nothing ? zeros(n) : Vector{Float64}(x0)
    length(xs) == n || throw(DimensionMismatch("x0 must have length $n"))
    xs[mask] .= 0.0
    x, it, conv = pcg(A, b; M = P, x0 = xs, tol, maxiter, criterion)
    ok = conv < tol
    ok || @warn "solve_mme: PCG stopped at maxiter = $maxiter without converging (criterion $conv ≥ tol = $tol)"
    return info ? (x = x, iterations = it, conv = conv, converged = ok) : x
end

# ---------------------------------------------------------------------------
# Several systems solved together: one product per K⁻¹ and iteration.

# PCG state of one system of `solve_mme(ms::AbstractVector{<:MMEOperator})`.
mutable struct _PCGState
    mask::BitVector
    P::Any                                      # BlockJacobi or CholeskyPrecond
    b::Vector{Float64}
    x::Vector{Float64}
    xold::Vector{Float64}
    e::Vector{Float64}
    z::Vector{Float64}
    d::Vector{Float64}
    v::Vector{Float64}
    nb::Float64
    ez::Float64
    conv::Float64
    it::Int
    done::Bool
end

# v_s = C_s d_s for the active systems. The operator columns of all active
# systems that share a K⁻¹ (the same object) are gathered into one matrix and
# multiplied in one call, then added to each system as in `_mme_mul!`.
function _mme_mul_multi!(ms, st, active, Ks, bufs)
    for s in active
        _symspmul!(st[s].v, ms[s].lhs, st[s].d)
    end
    for K in Ks
        cols = [(s, o) for s in active for o in ms[s].ops if o.K === K]
        isempty(cols) && continue
        q = first(cols)[2].q
        nc = sum(o.m for (_, o) in cols)
        X, Y = get!(() -> (zeros(q, nc), zeros(q, nc)), bufs, (objectid(K), nc))
        c = 0
        for (s, o) in cols
            X[:, (c+1):(c+o.m)] .= reshape(view(st[s].d, o.rng), o.q, o.m)
            c += o.m
        end
        mul!(Y, K, X)
        c = 0
        for (s, o) in cols
            Yo = view(Y, :, (c+1):(c+o.m))
            vv = reshape(view(st[s].v, o.rng), o.q, o.m)
            o.m == 1 ? (vv .+= o.Gi[1] .* Yo) : mul!(vv, Yo, o.Gi, 1.0, 1.0)
            c += o.m
        end
    end
    for s in active
        st[s].v[st[s].mask] .= 0.0
    end
    return nothing
end

_resid(r::_PCGState) = r.nb == 0 ? norm(r.e) : norm(r.e) / r.nb

"""
    solve_mme(ms::AbstractVector{<:MMEOperator}; zero = nothing, method = :pcg,
              precond = :block, precond_kinv = nothing, x0 = nothing, tol = 1e-8,
              maxiter = 10_000, criterion = :residual, info = false)

Solve several matrix-free mixed-model equations together, e.g. the
single- and multi-trait evaluations of a breeding programme that share
one ``\\mathbf{H}^{-1}``. Each system has its own PCG iteration and
convergence test, exactly as in `solve_mme(m::MMEOperator)`; what is
shared is the product: in every iteration, the columns of all systems
still iterating that use the same ``\\mathbf{K}^{-1}`` (the same object,
`===`) are multiplied by it in one call. For an operator whose product is
limited by memory bandwidth, such as `RelationshipMatrices.HinvAPYOperator`,
a product with several columns costs little more than one. A system that
has converged drops out.

- `zero`: `nothing`, or one vector of constrained equations per system.
- `x0`: `nothing`, or one starting vector (or `nothing`) per system.
- The other keywords apply to every system. With `precond = :cholesky`,
  each system has its own factor, and the triangular solves of the
  systems still iterating run in parallel on Julia threads.

Returns a vector with one result per system, as `solve_mme(m)` would
return it. The solutions equal those of separate solves to rounding (the
order of operations inside a multi-column product of `K` may differ from
that of a one-column product).
"""
function solve_mme(
    ms::AbstractVector{<:MMEOperator};
    zero = nothing,
    method::Symbol = :pcg,
    precond::Symbol = :block,
    precond_kinv = nothing,
    x0 = nothing,
    tol::Real = 1e-8,
    maxiter::Integer = 10_000,
    criterion::Symbol = :residual,
    info::Bool = false,
)
    method == :pcg || throw(ArgumentError("an MMEOperator is solved by method = :pcg only"))
    precond in (:block, :jacobi, :cholesky) || throw(ArgumentError("precond must be :block, :jacobi or :cholesky"))
    criterion in (:residual, :change) || throw(ArgumentError("criterion must be :residual or :change"))
    ns = length(ms)
    zero === nothing || length(zero) == ns ||
        throw(DimensionMismatch("zero needs one vector per system ($ns)"))
    x0 === nothing || length(x0) == ns ||
        throw(DimensionMismatch("x0 needs one vector (or nothing) per system ($ns)"))
    st = Vector{_PCGState}(undef, ns)
    for s in 1:ns
        m = ms[s]
        n = length(m.rhs)
        mask = falses(n)
        zero === nothing || (mask[collect(Int, zero[s])] .= true)
        P = _precond(m, mask, precond, precond_kinv)
        b = copy(m.rhs)
        b[mask] .= 0.0
        xs = x0 === nothing || x0[s] === nothing ? zeros(n) : Vector{Float64}(x0[s])
        length(xs) == n || throw(DimensionMismatch("x0[$s] must have length $n"))
        xs[mask] .= 0.0
        st[s] = _PCGState(mask, P, b, xs, copy(xs), similar(xs), similar(xs), similar(xs),
                          similar(xs), norm(b), 0.0, Inf, 0, false)
    end
    Ks = unique(o -> objectid(o.K), (o for m in ms for o in m.ops))
    Ks = [o.K for o in Ks]
    bufs = Dict{Tuple{UInt,Int},Tuple{Matrix{Float64},Matrix{Float64}}}()
    # initial residuals: e = b − C x
    for r in st
        copyto!(r.d, r.x)
    end
    _mme_mul_multi!(ms, st, 1:ns, Ks, bufs)
    for r in st
        @. r.e = r.b - r.v
        r.P(r.z, r.e)
        copyto!(r.d, r.z)
        r.ez = dot(r.e, r.z)
        r.conv = _resid(r)
        r.done = r.conv < tol
    end
    while true
        active = [s for s in 1:ns if !st[s].done && st[s].it < maxiter]
        isempty(active) && break
        _mme_mul_multi!(ms, st, active, Ks, bufs)
        for s in active
            r = st[s]
            r.it += 1
            w = r.ez / dot(r.d, r.v)
            copyto!(r.xold, r.x)
            @. r.x += w * r.d
            @. r.e -= w * r.v
            r.conv = criterion == :change ? _conv(r.x, r.xold) : _resid(r)
            r.conv < tol && (r.done = true)
        end
        going = [s for s in active if !st[s].done]
        if precond == :cholesky                # one triangular solve per system, in parallel
            Threads.@threads for s in going
                st[s].P(st[s].z, st[s].e)
            end
        else                                   # BlockJacobi is threaded inside
            for s in going
                st[s].P(st[s].z, st[s].e)
            end
        end
        for s in going
            r = st[s]
            ez_new = dot(r.e, r.z)
            β = ez_new / r.ez
            r.ez = ez_new
            @. r.d = r.z + β * r.d
        end
    end
    for (s, r) in enumerate(st)
        r.done || @warn "solve_mme: system $s, PCG stopped at maxiter = $maxiter without converging (criterion $(r.conv) ≥ tol = $tol)"
    end
    return info ? [(x = r.x, iterations = r.it, conv = r.conv, converged = r.done) for r in st] :
           [r.x for r in st]
end
