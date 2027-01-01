# TsyganenkoModels

Modeling of Earth's Magnetosphere Using Spacecraft Magnetometer Data

## Quickstart

Configure a model once and reuse it across positions.

```julia
using Pkg; Pkg.add("TsyganenkoModels")
using TsyganenkoModels, Dates
using TsyganenkoModels: at

t = DateTime(2001, 1, 1, 2, 3, 4)
𝐫 = GSM(-5.1, 0.3, 2.8)  # Earth radii

model = T96(pdyn=2.0, dst=-87.0, byimf=2.0, bzimf=-5.0)
model(𝐫, t)  # External field [nT]

total = model + IGRF()
total(𝐫, t)  # External + internal field [nT]

model([-5.1, 0.3, 2.8], t; from = GSM)  # Plain vectors need a frame

# Reuse the same time and input frame across positions
field = at(total, t; from = GSM)
field(𝐫)
field([-4.0, 0.5, 1.0])
inside_magnetopause(field, 𝐫)  # T96, T01, TS04 (or inside_magnetopause(total, 𝐫, t))
```

A single position returns a field vector tagged with its frame: use `B.x`, `B.y`, `B.z` for components or `Vector(B)` to discard the frame.

## Models and parameters

Pass parameters by keyword as in the T96 example.

| Model | Physical features | Required | Optional |
| --- | --- | --- | --- |
| `T89` | Warped tail current sheet | `iopt` (1–7) | — |
| `T96` | Pressure-dependent magnetopause, Birkeland currents and IMF penetration | `pdyn`, `dst`, `byimf`, `bzimf` | — |
| `T01` (T02) | Dawn–dusk asymmetry and partial ring current | Same as T96 | `g1`, `g2` |
| `TS04` (TS05) | Storm-time evolution of magnetospheric current systems | Same as T96 | `w1`–`w6` |
| `TA16` | Radial basis functions with solar wind aberration when `vgse` is supplied | `pdyn`, `symhc`, `xind`, `byimf` | `vgse` |

In the Julia REPL, use `?T96`, `?TS04`, etc. for parameter definitions, units and validity limits.

### Parameters from data

`Driven(M)` sets the parameters of model `M` at each evaluation time from OMNI (requires `using CDAWeb`); see `@doc TsyganenkoModels.OMNI` for how each input is derived.

```julia
using CDAWeb
t = DateTime("2017-09-08T12:00")
(Driven(TS04) + IGRF())(𝐫, t)            # TS04 with Pdyn, SYM-H, IMF and W1–W6 at t
TsyganenkoModels.inputs(Driven(TS04), t)  # the parameters used
Driven(T96, t -> (; pdyn = 2.0, dst = -10.0, byimf = 0.0, bzimf = -2.0))  # any source: a function of time
```

For repeated evaluations, `at(Driven(TS04) + IGRF(), t)` looks up the drivers once.

For Python users, see the wrapper in [`python/`](https://github.com/JuliaSpacePhysics/TsyganenkoModels.jl/blob/main/python/README.md) (PyPI: [`tsyganenkomodels-jl`](https://pypi.org/project/tsyganenkomodels-jl/)).

## Elsewhere

- [IRBEM.jl](https://github.com/JuliaSpacePhysics/IRBEM.jl): wrapper for the IRBEM Fortran library, which supports more Tsyganenko models but may be outdated and slower than these native implementations
- [tsyganenko/empirical-models](https://geo.phys.spbu.ru/~tsyganenko/empirical-models/): original source of the Tsyganenko models in Fortran
- [tsssss/geopack](https://github.com/tsssss/geopack): Python version of geopack and Tsyganenko models
- [IDL Geopack DLM](https://korthhaus.com/idl-software/idl-geopack-dlm/)

A Julia wrapper for [`geopack`](https://github.com/tsssss/geopack) is available in the `lib/Geopack.jl` directory and can be installed with `using Pkg; Pkg.develop(url="https://github.com/JuliaSpacePhysics/TsyganenkoModels.jl", subdir="lib/Geopack.jl")`. It is mainly used for testing and benchmarking.

## Status

[![DOI](https://zenodo.org/badge/1139356853.svg)](https://doi.org/10.5281/zenodo.18435633)
[![version](https://juliahub.com/docs/General/TsyganenkoModels/stable/version.svg)](https://juliahub.com/ui/Packages/General/TsyganenkoModels)
![PyPI - Version](https://img.shields.io/pypi/v/tsyganenkomodels-jl)