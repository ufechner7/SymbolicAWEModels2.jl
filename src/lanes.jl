# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# A number that holds one value for each of several springs, so that the processor calculates them
# at once (SIMD). It is a `Real`, so ForwardDiff differentiates with it as with a Float64.

"""How many springs [`Lanes`](@ref) holds. Eight fill an AVX-512 register, but on a Ryzen 9 7950X (Zen 4) the
Jacobian took 15 to 30 % longer with them: this processor calculates 512 bits in two halves."""
const LANES = 4

"""The values of `LANES` springs, as one number. It has only the operations that `spring_forces` needs."""
struct Lanes <: Real
    values::SIMD.Vec{LANES, Float64}
end

Lanes(x::Real) = Lanes(SIMD.Vec{LANES, Float64}(Float64(x)))
Lanes(x::Lanes) = x
"""The number with the value `f(l)` in lane `l`."""
@inline Lanes(f::Function) = Lanes(SIMD.Vec{LANES, Float64}(ntuple(f, Val(LANES))))

# No methods of `convert`: those of `Base` for numbers do the same, and own ones invalidate the compiled code of AWESolvers,
# which makes precompiling 7 s longer.
Base.promote_rule(::Type{Lanes}, ::Type{<:Union{AbstractFloat, Integer}}) = Lanes
Base.zero(::Type{Lanes}) = Lanes(0.0)
Base.one(::Type{Lanes}) = Lanes(1.0)
Base.zero(::Lanes) = zero(Lanes)
Base.one(::Lanes) = one(Lanes)
for op in (:+, :-, :*, :/)
    @eval @inline Base.$op(a::Lanes, b::Lanes) = Lanes($op(a.values, b.values))
end
for op in (:-, :sqrt, :exp, :log)
    @eval @inline Base.$op(a::Lanes) = Lanes($op(a.values))
end
@inline Base.inv(a::Lanes) = Lanes(1.0 / a.values)

"""The larger one of `x` and zero. `max` would need a single answer to `x > 0` for all lanes."""
@inline positive_part(x) = max(x, 0.0)
@inline positive_part(x::Lanes) = x * is_positive(x)
@inline positive_part(x::ForwardDiff.Dual{<:Any, Lanes}) = x * is_positive(ForwardDiff.value(x))

"""One in the lanes where `x` is positive, zero in the others."""
@inline is_positive(x::Lanes) = Lanes(SIMD.vifelse(x.values > 0.0, one(x.values), zero(x.values)))

"""The larger one of `x` and one, see [`positive_part`](@ref)."""
@inline at_least_one(x) = max(x, 1.0)
@inline at_least_one(x::Lanes) = 1.0 + positive_part(x - 1.0)
@inline at_least_one(x::ForwardDiff.Dual{<:Any, Lanes}) = 1.0 + positive_part(x - 1.0)

"""The larger one of `x` and the number `limit`, see [`positive_part`](@ref)."""
@inline at_least(x, limit) = max(x, limit)
@inline at_least(x::Lanes, limit) = limit + positive_part(x - limit)
@inline at_least(x::ForwardDiff.Dual{<:Any, Lanes}, limit) = limit + positive_part(x - limit)

"""One if `x` is positive, `otherwise` if not. Its derivative by `x` is zero."""
@inline one_if_positive(x, otherwise) = ifelse(x > 0, one(otherwise), otherwise)
@inline one_if_positive(x::Lanes, otherwise::Lanes) =
    Lanes(SIMD.vifelse(x.values > 0.0, one(x.values), otherwise.values))
@inline one_if_positive(x::ForwardDiff.Dual{<:Any, Lanes}, otherwise::Lanes) =
    one_if_positive(ForwardDiff.value(x), otherwise)
