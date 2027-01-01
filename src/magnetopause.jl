"""
    inside_magnetopause(model, 𝐫[, t]; from = nothing) -> Bool

Whether position `𝐫` is inside the magnetopause of `model` (`T96`, `T01`, or `TS04`).
`𝐫`, `t`, and `from` work as in `model(𝐫, t; from)`; pass `at(model, t; from)` for repeated queries at one time.
"""
inside_magnetopause(model::MagneticFieldModel, 𝐫, t = nothing; from = nothing) =
    inside_magnetopause(at(model, t), 𝐫; from)

function inside_magnetopause(field::GeoCotrans.At, 𝐫; from = nothing)
    m, R = _mp(field.model, field.R)
    x, y, z = _to_gsm(𝐫, from, field.csys, R, field.t)
    return _inside(m, x, y, z)
end

const _MP = Union{T96, T01, TS04, Tilted{<:Union{T96, T01, TS04}}}
_mp(m::_MP, R) = (m, R)
_mp(m::GeoCotrans.FieldSum, Rs) = _mp(m.models, Rs, m)
_mp(::Tuple{}, ::Tuple{}, orig) = throw(ArgumentError("$orig has no magnetopause; expected T96, T01 or TS04"))
_mp(ms::Tuple, Rs::Tuple, orig) = first(ms) isa _MP ? (first(ms), first(Rs)) : _mp(Base.tail(ms), Base.tail(Rs), orig)
_mp(m, _) = throw(ArgumentError("$m has no magnetopause; expected T96, T01 or TS04"))

function _to_gsm(𝐫, from, csys, R, t)
    from_csys = GeoCotrans._pos_csys(𝐫, from, something(csys, (nothing, GeoCotrans.Cartesian3)))
    if !(R isa UniformScaling) && !isnothing(csys) && from_csys[1] == csys[1]
        return R * GeoCotrans.to_cartesian(from_csys[2], GeoCotrans._sample(𝐫))
    end
    return transform(from_csys => GSM, 𝐫, t)
end

# Tests the midpoint (σ < S₀) of the magnetopause transition layer
_inside(m::Tilted, x, y, z) = _inside(m.model, x, y, z, m.ps)
_inside(m::T96, x, y, z, ::Real = 0.0) = _sigma_t96(x, y, z, (m.pdyn / PDYN0)^0.14) < T96_S0
_inside(m::Union{T01, TS04}, x, y, z) =
    throw(ArgumentError("$(typeof(m)) magnetopause depends on dipole tilt; pass time `t` or use `Tilted(model, tilt)`"))
_inside(m::T01, x, y, z, ps::Real) = _sigma_warped(x, y, z, sin(ps), (m.pdyn / 2)^T01_C.xappa_exp, T01_C.rh0) < MP_S0
_inside(m::TS04, x, y, z, ps::Real) = _sigma_warped(x, y, z, sin(ps), (m.pdyn / 2)^TS04_C.xappa_exp, TS04_C.rh0) < MP_S0
