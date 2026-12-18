# Stable public wrappers. Their polynomial payload is supplied by the optional Nemo extension.
"An expanded generic expression; load Nemo to construct and manipulate it."
struct XValue{P}
    rad::Vector{Int}
    num::P
    den::P
end
"An exact level value P(x)*sqrt(R(x)); the optional backend supplies its polynomials."
struct ExactX{P}
    k::Int
    p::P
    sqclass::Vector{Int}
    r::P
    rule::Union{Nothing,FactorialSum}
end
"""
    LevelXValue

A value at a level written out in x = 2cos(π/(k+2)) as `P(x)√R(x)` over one integer denominator, from
[`xform`](@ref) on an `Exact(k)` form. The polynomials are reduced below the degree of the number field, so they hold only
at this level. `QRecoupling.xpolynomial` and `QRecoupling.radicand` give their coefficients, lowest degree first.
"""
struct LevelXValue{E}
    value::E
end
"A sum of exact level values, grouped by radical class."
struct ExactXSum{P}
    k::Int
    terms::Dict{Vector{Int},P}
end
"A nested real radical expression returned by the optional algebra backend."
struct RadExpr
    rat::Rational{BigInt}
    terms::Vector{Tuple{Rational{BigInt},RadExpr}}
end
"The reason a compact square-root expression was not returned."
struct NoRadical
    k::Int
    kind::Symbol
    degree::Int
    field::Int
    limit::Int
    approx::Union{Nothing,Float64}
end

_missing_algebra(name) = throw(ArgumentError("$name requires the optional Nemo backend. Install Nemo and load it with `using Nemo`. Numerical values, `Exact()` and `Exact(k)` do not require it."))
_qfact_exactx(args...; kwargs...) = _missing_algebra(:Exact)
exact_x(args...; kwargs...) = _missing_algebra(:exact_x)
generic_value(args...; kwargs...) = _missing_algebra(:xform)
level_x_value(args...; kwargs...) = _missing_algebra(:xform)
generic_sixj(args...; kwargs...) = _missing_algebra(:generic_sixj)
"""
    radical(v; kwargs...)

A value at a level in nested square roots, where they exist. It needs Nemo: load it with `using Nemo`.
"""
radical(args...; kwargs...) = _missing_algebra(:radical)
radical_form(args...; kwargs...) = _missing_algebra(:radical_form)
radical_levels(args...; kwargs...) = _missing_algebra(:radical_levels)
has_radical_form(args...; kwargs...) = _missing_algebra(:has_radical_form)
"""
    prove_identity(lhs, rhs; kwargs...)

A proof that two expressions in x = q + 1/q agree at every q. It needs Nemo: load it with `using Nemo`.
"""
prove_identity(args...; kwargs...) = _missing_algebra(:prove_identity)
xpolynomial(args...; kwargs...) = _missing_algebra(:xpolynomial)
radicand(args...; kwargs...) = _missing_algebra(:radicand)
xvalue(rad, num) = _missing_algebra(:xvalue)
xvalue(rad, num, den) = _missing_algebra(:xvalue)
ExactXSum(k) = _missing_algebra(:ExactXSum)
function xform end

"Largest generic polynomial the display of an `XValue` writes out, and its length."
const GENERIC_MAX_DEGREE = 16
const GENERIC_MAX_CHARS = 120

_missing_tensorkit(name) = throw(ArgumentError("$name requires TensorKit or TensorKitSectors. Install one and load it with `using TensorKit`."))

"""
    SU2k(k) -> sector type

The TensorKit sector type of SU(2) at level `k`, at q = e^{iπ/(k+2)}, available once TensorKit is loaded. `SU2k(k)(j)` is the
spin `j`, with F-symbols from [`fsymbol`](@ref) and R-symbols from [`rmatrix`](@ref).

```julia
using TensorKit, QRecoupling
V = Vect[SU2k(3)](0 => 2, 1//2 => 1, 1 => 3)
```
"""
SU2k(args...) = _missing_tensorkit(:SU2k)

"""
    SU2q(q) -> sector type

The TensorKit sector type of SU(2) at real `q > 0`, available once TensorKit is loaded. It has infinitely many spins and real
F-symbols. It has no braiding, since its R-symbols are not unitary, so it supports planar tensor operations only.
"""
SU2q(args...) = _missing_tensorkit(:SU2q)

"""
    channel_projector([T = ComplexF64,] I, c; spin = 1//2) -> TensorMap

The projector of two neighbouring sites of spin `spin` onto their fusion channel `c`, for `I` one of [`SU2k`](@ref)`(k)`,
[`SU2q`](@ref)`(q)` or TensorKit's `SU2Irrep`. It needs TensorKit.

```julia
using TensorKit, MPSKit, QRecoupling
I = SU2k(3); P = Vect[I](1//2 => 1)
h = -channel_projector(I, 0)                    # the golden chain
H = InfiniteMPOHamiltonian(fill(P, 2), (1, 2) => h, (2, 3) => h)
```
"""
channel_projector(args...; kwargs...) = _missing_tensorkit(:channel_projector)

"""
    qexchange([T = ComplexF64,] I; spin = 1//2) -> TensorMap

The q-analogue of Sᵢ·Sⱼ between two sites of spin `s = spin`: (Δ(C) − C ⊗ 1 − 1 ⊗ C)/2, with C the quantum Casimir, which is
[j][j+1] on spin j. On channel c it is ([c][c+1] − 2[s][s+1])/2. For `SU2Irrep` it is Sᵢ·Sⱼ.

For spins 1/2 a chain of these is the U_q(su2)-symmetric XXZ chain of Pasquier and Saleur, with Δ = (q + 1/q)/2, shifted by
the constant 3Δ/4 − [1/2][3/2] per bond. Products such as `cos(θ) * X + sin(θ) * X * X` give bilinear–biquadratic chains.
"""
qexchange(args...; kwargs...) = _missing_tensorkit(:qexchange)

# The Casimir [j][j+1] of a spin of a TensorKit sector type with SU(2) labels. The TensorKitSectors extension defines it.
function _sector_casimir end
function numeric_value end
Base.zero(::Type{ExactX}, k) = _missing_algebra(:Exact)

"""
    numeric_value(v::ClassicalResult; bits=precision(BigFloat)) -> BigFloat

The classical exact value σ√r, rounded to `bits` bits.
"""
function numeric_value(v::ClassicalResult; bits::Integer=precision(BigFloat))
    bits > 0 || throw(ArgumentError("bits must be positive"))
    target=Int(bits)
    result=setprecision(() -> v.sign * sqrt(BigFloat(v.sq_val)), BigFloat, target+32)
    return setprecision(()->BigFloat(result),BigFloat,target)
end
function numeric_value(v::ClassicalSum; bits::Integer=precision(BigFloat))
    bits > 0 || throw(ArgumentError("bits must be positive"))
    return _sum_value(v, Int(bits))
end


"""
    psi_exponents(pairs) -> Dict{Int,Int}

Multiplicity of each `ψ_e` in `∏ₙ [n]!^{cₙ}`, from `pairs` a collection of `n => c`. Since
`[n]! = ∏_{m≤n} [m]` and `[m] = ∏_{e | 2m, e ≥ 3} ψ_e`, the multiplicity of `ψ_e` is a divisor count:
no factoring is involved.
"""
function psi_exponents(pairs)
    isempty(pairs) && return Dict{Int,Int}()
    N = maximum(Int(p.first) for p in pairs)
    N <= 0 && return Dict{Int,Int}()
    E = Dict{Int,Int}()
    # ψ_e divides [m] exactly when e divides 2m. Count those multiples in n! directly.
    for e in 3:2N
        step = iseven(e) ? e ÷ 2 : e
        v = sum(Int(c) * (Int(n) ÷ step) for (n,c) in pairs; init=0)
        iszero(v) || (E[e] = v)
    end
    return E
end

"""
Halve a ψ exponent vector into square-part exponents and odd-multiplicity indices, still symbolic, so the
square part can merge with the first term before anything is expanded.
"""
function _halve_exponents(E::Dict{Int,Int})
    half = Dict{Int,Int}(); rad = Int[]
    for e in sort!(collect(keys(E)))
        v = E[e]
        r = mod(v, 2)
        r == 1 && push!(rad, e)
        f = (v - r) ÷ 2
        iszero(f) || (half[e] = f)
    end
    return half, rad
end
