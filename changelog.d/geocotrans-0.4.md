### Changed

- **Breaking** GeoCotrans 0.4 requires a frame for time-based calls, e.g. `model(GSM(𝐫), t)` or `model(𝐫, t; from = GSM)`. Single positions return a `FrameVector`.

### Removed

- `TsyIGRF(model)`. Use `model + IGRF()`. Replace `TsyIGRF()` with `T89(3) + IGRF()`.
- `getcsys(model)`. Use `GeoCotrans.frame(model)`.
