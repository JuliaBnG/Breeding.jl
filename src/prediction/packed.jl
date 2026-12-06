"""
    PackedGenotypes(Z::AbstractMatrix{<:Integer}) -> PackedGenotypes

Genotype dosages `0, 1, 2` of `n` individuals (rows) at `m` SNPs
(columns), packed at 2 bits per genotype in SNP-major order: 4
individuals per byte, `cld(n, 4)` bytes per SNP (``nm/4`` bytes in all,
against ``8nm`` for a `Matrix{Float64}`). Any other value, including
`missing`, throws an `ArgumentError`; impute first. A `PackedGenotypes`
is an `AbstractMatrix{Int8}` and is read by [`bayes_snp`](@ref) without
forming a dense copy.
"""
struct PackedGenotypes <: AbstractMatrix{Int8}
    n::Int
    m::Int
    data::Matrix{UInt8}            # cld(n, 4) × m
end

function PackedGenotypes(Z::AbstractMatrix)
    n, m = size(Z)
    data = zeros(UInt8, cld(n, 4), m)
    @inbounds for i = 1:m, k = 1:n
        z = Z[k, i]
        (z isa Integer || (z isa Real && isinteger(z))) && 0 <= z <= 2 ||
            throw(ArgumentError("genotypes must be dosages 0, 1 or 2 (no missing); got $z at [$k, $i]"))
        data[(k-1)>>2+1, i] |= UInt8(z) << (2 * ((k - 1) & 3))
    end
    return PackedGenotypes(n, m, data)
end

Base.size(P::PackedGenotypes) = (P.n, P.m)
function Base.getindex(P::PackedGenotypes, k::Int, i::Int)
    @boundscheck checkbounds(P, k, i)
    return Int8((P.data[(k-1)>>2+1, i] >> (2 * ((k - 1) & 3))) & 0x03)
end

const _UNPACK4 = [ntuple(t -> Float64((b >> (2(t - 1))) & 0x03), 4) for b = 0x00:0xff]

# Dosages of SNP i as Float64 in `buf` (length n).
function _unpack!(buf::Vector{Float64}, P::PackedGenotypes, i::Int)
    n = P.n
    nfull = n >> 2
    @inbounds for w = 1:nfull
        q = _UNPACK4[P.data[w, i]+1]
        o = 4(w - 1)
        buf[o+1], buf[o+2], buf[o+3], buf[o+4] = q
    end
    @inbounds if n & 3 != 0
        q = _UNPACK4[P.data[nfull+1, i]+1]
        for t = 1:(n&3)
            buf[4nfull+t] = q[t]
        end
    end
    return buf
end

# Dosages at locus i of a phased BnGStructs.Genotype (alleles 2i − 1, 2i).
function _unpack!(buf::Vector{Float64}, G::BnGStructs.Genotype, i::Int)
    ch = G.gt.chunks
    nw = size(G.gt, 1) >> 6
    a, b = (2i - 2) * nw, (2i - 1) * nw
    n = G.nid
    @inbounds for w = 1:nw
        x, y = ch[a+w], ch[b+w]
        o = 64(w - 1)
        for t = 0:min(63, n - o - 1)
            buf[o+t+1] = Float64(((x >> t) & 1) + ((y >> t) & 1))
        end
    end
    return buf
end

_nsnp(G::BnGStructs.Genotype) = size(G, 2) ÷ 2
_nsnp(Z::AbstractMatrix) = size(Z, 2)
_nind(G::BnGStructs.Genotype) = G.nid
_nind(Z::AbstractMatrix) = size(Z, 1)

# Column access for bayes_snp: a view of a dense matrix (unchanged code
# path), or the unpacked column of packed genotypes in `buf`.
_snpcol(Z::Matrix{Float64}, i, buf) = view(Z, :, i)
_snpcol(Z, i, buf) = _unpack!(buf, Z, i)

_snpsource(Z::Union{PackedGenotypes,BnGStructs.Genotype}) = Z
_snpsource(Z::AbstractMatrix) = Matrix{Float64}(Z)

# Column sums and sums of squares; integers, so exact in any order.
function _snpsums(Z::Matrix{Float64})
    return vec(sum(Z; dims = 1)), vec(sum(abs2, Z; dims = 1))
end
function _snpsums(Z)
    m, n = _nsnp(Z), _nind(Z)
    s, s2 = zeros(m), zeros(m)
    buf = zeros(n)
    for i = 1:m
        _unpack!(buf, Z, i)
        s[i], s2[i] = sum(buf), sum(abs2, buf)
    end
    return s, s2
end

# Z * g
_snpmul(Z::Matrix{Float64}, g) = Z * g
function _snpmul(Z, g)
    out = zeros(_nind(Z))
    buf = similar(out)
    for i in eachindex(g)
        g[i] == 0 || axpy!(g[i], _unpack!(buf, Z, i), out)
    end
    return out
end
