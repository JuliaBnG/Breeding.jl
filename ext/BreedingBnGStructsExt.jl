module BreedingBnGStructsExt

# Methods of Breeding for the genotype and haplotype types of BnGStructs,
# loaded when both packages are.

using Breeding
using BnGStructs: Genotype, Haplotype
import Breeding: zpz_hap!, _unpack!, _nsnp, _nind, _snpsource

# `h.gt` pads loci (rows) to a multiple of 64; drop the padding so `ZZ` is
# `nlc × nlc`. `Genotype` pads individuals with zero bits, which add nothing.
zpz_hap!(ZZ::AbstractMatrix, h::Haplotype; kw...) =
    zpz_hap!(ZZ, view(h.gt, 1:h.nlc, :); loci = :rows, kw...)
zpz_hap!(ZZ::AbstractMatrix, g::Genotype; kw...) =
    zpz_hap!(ZZ, g.gt; loci = :cols, kw...)

# Dosages at locus i of a phased `Genotype` (alleles 2i − 1, 2i).
function _unpack!(buf::Vector{Float64}, G::Genotype, i::Int)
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

_nsnp(G::Genotype) = size(G, 2) ÷ 2
_nind(G::Genotype) = G.nid
_snpsource(G::Genotype) = G

end
