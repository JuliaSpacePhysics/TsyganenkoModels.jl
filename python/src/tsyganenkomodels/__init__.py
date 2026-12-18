"""Python wrapper for TsyganenkoModels.jl."""

from juliacall import Main as jl

# Load the Julia package
jl.seval("using TsyganenkoModels")
# JuliaCall wraps Python lists as PyList{Any} <: AbstractVector{Any}
jl.seval("""
function (m::TsyganenkoModels.TsyganenkoModel)(r::PythonCall.PyList, ps::Real)
    length(r) == 3 || throw(DimensionMismatch("expected 3 position components, got $(length(r))"))
    return m((r[1], r[2], r[3]), ps)
end
""")

# Re-export Julia functions
t89 = jl.TsyganenkoModels.t89
t96 = jl.TsyganenkoModels.t96
t01 = jl.TsyganenkoModels.t01
ts04 = jl.TsyganenkoModels.ts04
dipole_tilt = jl.TsyganenkoModels.dipole_tilt

# Model constructors/types
T89 = jl.TsyganenkoModels.T89
T96 = jl.TsyganenkoModels.T96
T01 = jl.TsyganenkoModels.T01
TS04 = jl.TsyganenkoModels.TS04
TA16 = jl.TsyganenkoModels.TA16
IGRF = jl.TsyganenkoModels.IGRF

__version__ = "0.1.0"

__all__ = [
    "t89",
    "t96",
    "t01",
    "ts04",
    "dipole_tilt",
    "T89",
    "T96",
    "T01",
    "TS04",
    "TA16",
    "IGRF",
    "__version__",
    "jl",
]
