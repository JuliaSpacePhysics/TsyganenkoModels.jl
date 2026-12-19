# Changelog

## 0.2.0

### Changed

- **Breaking** GeoCotrans 0.4 requires a frame for time-based calls, e.g. `model(GSM(𝐫), t)` or `model(𝐫, t; from = GSM)`. Use `GSM` and `GEO` in place of `GSM()` and `GEO()`.
- Single-position calls, including `model(𝐫, ps)`, return a `FrameVector`. Access components as `B.x`, `B.y`, `B.z` or use `Vector(B)` for array operations.

### Removed

- `TsyIGRF(model)`. Use `model + IGRF()`. Replace `TsyIGRF()` with `T89(3) + IGRF()`.
- `getcsys(model)`. Use `GeoCotrans.frame(model)` for a fixed frame or `GeoCotrans.frame(GeoCotrans.at(model, t))` for a driven model.
- Julia and Python exports `t89`, `t96`, `t01`, `ts04`. Call the model directly, e.g. `T89(iopt)(𝐫, ps)`.
