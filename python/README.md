# TsyganenkoModels

Python wrapper for [TsyganenkoModels.jl](https://github.com/JuliaSpacePhysics/TsyganenkoModels.jl) - evaluate Tsyganenko external magnetic field models from Python.

## Installation

```bash
pip install tsyganenkomodels-jl
```

The Julia package installs automatically on first use.

## Usage

```python
import tsyganenkomodels as tm
import datetime

# Compute the dipole tilt angle (radians)
ps = tm.dipole_tilt(datetime.datetime(2001, 1, 1, 2, 3, 4))

# Instantiate a model and evaluate GSM field (nT)
model = tm.T96(pdyn=2.0, dst=-87.0, byimf=2.0, bzimf=-5.0)
b = model([-5.1, 0.3, 2.8], ps)
print(b.x, b.y, b.z)
```

See the [Julia model constructors](https://JuliaSpacePhysics.github.io/TsyganenkoModels.jl/stable/api/) for parameters and units.
