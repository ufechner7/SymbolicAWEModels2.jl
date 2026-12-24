# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# A number that holds one value for each of several springs, so that the processor calculates them
# at once (SIMD). It is a `Real`, so ForwardDiff differentiates with it as with a Float64.

"""How many springs [`Lanes`](@ref) holds: more were not faster, even with registers for eight."""
const LANES = 4

"""The values of `LANES` springs, as one number. It has only the operations that `spring_forces` needs."""
struct Lanes <: Real
    values::SIMD.Vec{LANES, Float64}
end

Lanes(x::Real) = Lanes(SIMD.Vec{LANES, Float64}(Float64(x)))
Lanes(x::Lanes) = x
"""The number with the value `f(l)` in lane `l`."""
@inline Lanes(f::Function) = Lanes(SIMD.Vec{LANES, Float64}(ntuple(f, Val(LANES))))

Base.convert(::Type{Lanes}, x::Real) = Lanes(x)
Base.convert(::Type{Lanes}, x::Lanes) = x
Base.promote_rule(::Type{Lanes}, ::Type{<:Union{AbstractFloat, Integer}}) = Lanes
Base.zero(::Type{Lanes}) = Lanes(0.0)
Base.one(::Type{Lanes}) = Lanes(1.0)
Base.zero(::Lanes) = zero(Lanes)
Base.one(::Lanes) = one(Lanes)
for op in (:+, :-, :*, :/)
    @eval @inline Base.$op(a::Lanes, b::Lanes) = Lanes($op(a.values, b.values))
end
for op in (:-, :sqrt, :exp)
    @eval @inline Base.$op(a::Lanes) = Lanes($op(a.values))
end
@inline Base.inv(a::Lanes) = Lanes(1.0 / a.values)

"""The larger one of `x` and zero. `max` would need a single answer to `x > 0` for all lanes."""
@inline positive_part(x) = max(x, 0.0)
@inline positive_part(x::Lanes) = x * is_positive(x)
@inline positive_part(x::ForwardDiff.Dual{<:Any, Lanes}) = x * is_positive(ForwardDiff.value(x))

"""One in the lanes where `x` is positive, zero in the others."""
@inline is_positive(x::Lanes) = Lanes(SIMD.vifelse(x.values > 0.0, one(x.values), zero(x.values)))
