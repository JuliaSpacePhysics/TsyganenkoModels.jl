include("t01_consts.jl")
include("t01_funcs.jl")

function t01(x, y, z, ps, pdyn, dst, byimf, bzimf, g1 = 0.0, g2 = 0.0)
    x < -15 && @warn "T01 is invalid tailward of GSM X = −15 Earth radii" x maxlog = 1
    dst_ast = dst * 0.8 - 13.0 * sqrt(pdyn)
    return t01_extall(pdyn, dst_ast, byimf, bzimf, g1, g2, ps, x, y, z)
end

evalmodel(m::T01, x, y, z, ps::Real) = t01(x, y, z, ps, m.pdyn, m.dst, m.byimf, m.bzimf, m.g1, m.g2)
