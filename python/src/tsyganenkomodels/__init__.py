"""Python wrapper for TsyganenkoModels.jl."""

from importlib.metadata import version as _version

from juliacall import Main as jl

# Load the Julia package
jl.seval("using TsyganenkoModels")

GSM = jl.TsyganenkoModels.GSM
Tilted = jl.TsyganenkoModels.Tilted
dipole_tilt = jl.TsyganenkoModels.dipole_tilt

# Model constructors/types
T89 = jl.TsyganenkoModels.T89
T96 = jl.TsyganenkoModels.T96
T01 = jl.TsyganenkoModels.T01
TS04 = jl.TsyganenkoModels.TS04
TA16 = jl.TsyganenkoModels.TA16
IGRF = jl.TsyganenkoModels.IGRF

__version__ = _version("tsyganenkomodels-jl")

__all__ = [
    "GSM",
    "Tilted",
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
