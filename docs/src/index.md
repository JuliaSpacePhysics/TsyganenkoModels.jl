```@meta
CurrentModule = TsyganenkoModels
```

# TsyganenkoModels

[![DOI](https://zenodo.org/badge/1139356853.svg)](https://doi.org/10.5281/zenodo.18435633)
[![version](https://juliahub.com/docs/General/TsyganenkoModels/stable/version.svg)](https://juliahub.com/ui/Packages/General/TsyganenkoModels)

Modeling of Earth's Magnetosphere Using Spacecraft Magnetometer Data.

## Features

- Magnetic field model (native Julia implementations)
  - [x] T89: A magnetospheric magnetic field model with a warped tail current sheet
  - [x] T96: Effects of the solar wind conditions on the global magnetospheric configuration
  - [x] T01/T02: A model of the near magnetosphere with a dawn-dusk asymmetry
  - [x] TS05/TS04: a dynamical empirical model of the inner storm-time magnetosphere
  - [x] TA16: An empirical RBF model of the magnetosphere parameterized by interplanetary and ground-based drivers

!!! note "IRBEM.jl"
    [`IRBEM.jl`](https://github.com/JuliaSpacePhysics/IRBEM.jl) is a Julia wrapper for the IRBEM Fortran library that exposes magnetic field computation via `GET_FIELD_MULTI` and supports more Tsyganenko models, but may be outdated and slower than the native Julia implementations.

## Quickstart

The model interface allows you to configure a model once and use it for multiple field calculations:

```@example quickstart
using TsyganenkoModels
using Dates

# Create model configurations
model_t89 = T89(2)  # Kp ≈ 1
param = (; pdyn=2.0, dst=-87.0, byimf=2.0, bzimf=-5.0)
# pdyn: Solar wind dynamic pressure [nPa]
# dst: Dst index [nT]
# byimf: IMF By [nT]
# bzimf: IMF Bz [nT]

# Calculate fields at position
t = DateTime("1970-01-01T00:01:40")
𝐫 = [1, 2, 3]
ps = -0.533585131  # dipole tilt angle [radians]

# With a tilt, 𝐫 defaults to the model frame (GSM, or GSW for TA16 with vgse)
B_t89 = model_t89(𝐫, ps)
```

```@repl quickstart
# Compare with other models
B_t96 = T96(param)(𝐫, ps)
B_t01 = T01(param)(𝐫, ps)
B_ts04 = TS04(param)(𝐫, ps)

# With a time, specify the position frame
model_t89(GSM(𝐫), t)  # or model_t89(𝐫, t; from = GSM)

# Include Earth's internal field
total = model_t89 + IGRF()
total(GSM(𝐫), t)
```
