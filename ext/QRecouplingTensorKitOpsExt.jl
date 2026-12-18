module QRecouplingTensorKitOpsExt

# Two-site operators for spin chains, for SU2k, SU2q and TensorKit's own SU2Irrep. They are TensorMaps, so this needs
# TensorKit, while the sectors themselves need only TensorKitSectors. Each is diagonal in the fusion channel of the two
# sites, so it is a sum of channel projectors, and building it needs no braiding.

using TensorKit: TensorKit, Sector, Vect, ⊗, ←, blocks, Nsymbol
using QRecoupling: _sector_casimir
import QRecoupling: channel_projector, qexchange

# a spin may be given as a number or as a label of the sector
_label(::Type{I}, x) where {I<:Sector} = x isa I ? x : I(x)
_site(I, spin) = Vect[I](_label(I, spin) => 1)

"A two-site operator that is `value(c)` times the identity on each fusion channel c."
function _by_channel(value, ::Type{T}, ::Type{I}, spin) where {T<:Number,I<:Sector}
    P = _site(I, spin)
    h = zeros(T, P ⊗ P ← P ⊗ P)
    for (c, b) in blocks(h)
        v = T(value(c))
        for i in axes(b, 1)
            b[i, i] = v
        end
    end
    return h
end

function channel_projector(::Type{T}, ::Type{I}, c; spin = 1 // 2) where {T<:Number,I<:Sector}
    s, ch = _label(I, spin), _label(I, c)
    Nsymbol(s, s, ch) > 0 || throw(ArgumentError("$ch is not a channel of $s ⊗ $s"))
    return _by_channel(x -> x == ch, T, I, spin)
end
channel_projector(::Type{I}, c; spin = 1 // 2) where {I<:Sector} = channel_projector(ComplexF64, I, c; spin = spin)

function qexchange(::Type{T}, ::Type{I}; spin = 1 // 2) where {T<:Number,I<:Sector}
    Cs = _sector_casimir(_label(I, spin))
    return _by_channel(c -> (_sector_casimir(c) - 2Cs) / 2, T, I, spin)
end
qexchange(::Type{I}; spin = 1 // 2) where {I<:Sector} = qexchange(ComplexF64, I; spin = spin)

end
