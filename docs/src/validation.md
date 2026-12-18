# Comparison with [`geopack`](https://github.com/tsssss/geopack)

```@example comparison
using TsyganenkoModels
using GeoCotrans
using Test
using Geopack
using Dates

t = DateTime("1970-01-01T00:01:40")
𝐫 = [1, 2, 3]

# using geopack
xgsm, ygsm, zgsm = 𝐫
opt = 2
ut = datetime2unix(t)
ps = Geopack.recalc(ut)
db_py = Geopack.t89(opt, ps, xgsm, ygsm, zgsm)

# using TsyganenkoModels
db_jl = T89(opt)(𝐫, ps)

@test db_py ≈ Vector(db_jl)
```

## Model Result Comparison

```@example comparison
# T01 model comparison
pdyn = 2.0   # Solar wind dynamic pressure [nPa]
dst = -87.0  # Dst index [nT]
byimf = 2.0  # IMF By [nT]
bzimf = -5.0 # IMF Bz [nT]
g1 = 0.0
g2 = 0.0
parmod = [pdyn, dst, byimf, bzimf, g1, g2]

db_t96_py = Geopack.t96(parmod, ps, xgsm, ygsm, zgsm)
db_t96_jl = T96(; pdyn, dst, byimf, bzimf)(𝐫, ps)
@test Vector(db_t96_jl) ≈ db_t96_py rtol = 1e-6

db_t01_py = Geopack.t01(parmod, ps, xgsm, ygsm, zgsm)
db_t01_jl = T01(; pdyn, dst, byimf, bzimf)(𝐫, ps)

@test Vector(db_t01_jl) ≈ db_t01_py rtol = 1e-6
```

The internal magnetic field could be computed using `IGRF()` from [`GeoCotrans`](https://github.com/JuliaSpacePhysics/GeoCotrans.jl).

Here we verify the result with `igrf_gsm` from `Geopack`.

```@repl comparison
using GeoCotrans

b0_py = Geopack.igrf_gsm(xgsm, ygsm, zgsm)
b0_jl = IGRF()(GSM(𝐫), t)
@test Vector(b0_jl) ≈ b0_py rtol = 1e-5
```

## Performance Benchmarks

```@repl comparison
using Chairmarks
@b TsyganenkoModels.T89(2)($𝐫, $ps)
@b Geopack.t89(2, $ps, $𝐫...)
@b TsyganenkoModels.T96($pdyn, $dst, $byimf, $bzimf)($𝐫, $ps), Geopack.t96([$pdyn, $dst, $byimf, $bzimf, 0, 0], $ps, $𝐫...)
@b TsyganenkoModels.T01(; pdyn, dst, byimf, bzimf)($𝐫, $ps), Geopack.t01([pdyn, dst, byimf, bzimf, 0, 0], $ps, $𝐫...)

@b IGRF()(GSM($𝐫), t)
@b Geopack.igrf_gsm($𝐫...)
```
