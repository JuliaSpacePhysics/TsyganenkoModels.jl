module TsyganenkoModels

using Dates: AbstractTime
using LinearAlgebra: ×, ⋅, UniformScaling
using GeoCotrans
using GeoCotrans: MagneticFieldModel, at, transform
using StaticArrays: SVector
import GeoCotrans: evalmodel, frame
export dipole_tilt
export T89, T96, T01, TS04, TA16, IGRF
export Driven, Tilted
export inside_magnetopause

export GSM, GEO
VERSION >= v"1.11" && eval(Meta.parse("public at"))

include("dual.jl")
include("models.jl")
include("dipole.jl")
include("Birkeland_current.jl")
include("ring_current.jl")
include("tail.jl")
include("helpers.jl")
include("t89.jl")
include("t96.jl")
include("t01.jl")
include("ts04.jl")
include("ta16.jl")
include("driven.jl")
include("magnetopause.jl")

evalmodel(m::TsyganenkoModel, x, y, z, t::AbstractTime) = evalmodel(GeoCotrans.freeze(m, t), x, y, z, t)

for T in (:T89, :T96, :T01, :TS04, :TA16)
    @eval $T(nt::NamedTuple) = $T(; nt...)
end

end
