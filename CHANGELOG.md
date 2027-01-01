# Changelog

## Unreleased

### Added

- `inside_magnetopause(model, 𝐫, t)` for `T96`, `T01` and `TS04`.

## 0.2.0

### Changed

- **Breaking** GeoCotrans 0.4 requires a frame. For plain vectors, use `model(GSM(𝐫), t)` or `model(𝐫, t; from = GSM)`. Use `GSM` and `GEO` in place of `GSM()` and `GEO()`.
- Replace `model(x, y, z, t)` with `model(GSM(x, y, z), t)` for GSM coordinates.
- Single-position calls return a `FrameVector`. Access components as `B.x`, `B.y`, `B.z` or use `Vector(B)` for array operations.

### Removed

- **Breaking** `model(𝐫, ps)` and `at(model, ps)` for numeric dipole tilt. Use `Tilted(model, ps)(GSM(𝐫))` for a known tilt in radians.
- `TsyIGRF(model)`. Use `model + IGRF()`. Replace `TsyIGRF()` with `T89(3) + IGRF()`.
- `getcsys(model)`. Use `GeoCotrans.frame(model)` for a fixed frame or `GeoCotrans.frame(GeoCotrans.at(model, t))` for a driven model.
- Julia and Python exports `t89`, `t96`, `t01`, `ts04`. Use `T89(iopt)(GSM(𝐫), t)` for a time.
