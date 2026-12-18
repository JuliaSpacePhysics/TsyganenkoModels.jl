# Development notes

## Architecture & invariants
- `model(r, ps)` (`src/TsyganenkoModels.jl`) dispatches to `evalmodel(m, x, y, z, ps)` in `frame(m)` (default `GSM`; `TA16` uses `GSW(vgse)`). `Driven` (`src/driven.jl`) resolves inputs *before* `GeoCotrans.freeze` binds dipole tilt because `vgse` determines `TA16`'s frame.
- Adding a model touches: `TsyganenkoModel` subtype + `evalmodel(m, x, y, z, ps::Real)`, the `NamedTuple` constructor loop in `src/TsyganenkoModels.jl` (required by `Driven`), and `python/src/tsyganenkomodels/__init__.py`.
- Shared across T96/T01/TS04: `src/helpers.jl` (`cartharm`, `_switch`, `_warped_xz`, `tilted`). Shared across T01/TS04: `dipole.jl`, `tail.jl`, `Birkeland_current.jl`, `ring_current.jl`. `src/ta16.jl` is standalone (loads `data/TA16_RBF.par` at precompile time via `include_dependency`).
- `t01_consts.jl` and `ts04_consts.jl` map named fields to Fortran array indices—the same index can mean different parameters across the two fits.
- `src/dual.jl` replaces Fortran finite-difference Jacobians in `Birkeland_current.jl` and `ring_current.jl`. Covers only ops those kernels use and assumes `Float64`-promoted inputs; exact derivatives cause `~1e-6` diffs vs `geopack`.
- Pure driver/gap-fill kernels live in `src/driven.jl` so they test offline; OMNI fetching and per-day caches live in `ext/TsyganenkoModelsCDAWebExt.jl`. Deliberate divergences from Tsyganenko's archived driver files are documented in `@doc TsyganenkoModels.OMNI`.

## Roadmap
- [ ] TA15: forecasting model driven by optimal solar-wind coupling functions
- [ ] Tsyganenko & Mukai (2003): central plasma sheet ion parameters (10–50 RE)
