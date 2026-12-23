# CalciumSpike.jl

[![CI](https://github.com/JuliaSNN/CalciumSpike.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/JuliaSNN/CalciumSpike.jl/actions/workflows/CI.yml)
[![codecov](https://codecov.io/gh/JuliaSNN/CalciumSpike.jl/graph/badge.svg)](https://codecov.io/gh/JuliaSNN/CalciumSpike.jl)
[![Docs (stable)](https://img.shields.io/badge/docs-stable-blue.svg)](https://juliasnn.github.io/CalciumSpike.jl/stable/)
[![Docs (dev)](https://img.shields.io/badge/docs-dev-blue.svg)](https://juliasnn.github.io/CalciumSpike.jl/dev/)

Simulate calcium-imaging fluorescence from spike trains and estimate firing
rates back from ΔF/F traces. The forward model is the physiological model of
[Deneux et al. 2016](https://doi.org/10.1038/ncomms12190) (calcium decay,
saturating indicator, baseline drift, measurement noise); the inverse step is an
analytical deconvolution followed by Gaussian smoothing. The package works with
spike trains from [SNNModels.jl](https://github.com/JuliaSNN/SNNModels.jl)
simulations and can compare the result with the MLspike MATLAB toolbox.

## Installation

The package is not registered in the General registry yet. Install it from
GitHub:

```julia norun
using Pkg
Pkg.add(url = "https://github.com/JuliaSNN/CalciumSpike.jl", rev = "v0.2.0")
```

## Example

Times are in milliseconds and rates in kHz, as in SNNModels.jl; the constants
`ms`, `s` and `Hz` convert from the usual units.

```julia
using CalciumSpike
using CalciumSpike: ms, s, Hz
using Random

# a 5 Hz Poisson spike train over 30 s (spike times in ms)
spikes = cumsum(200ms .* randexp(Xoshiro(1), 150))
spikes = spikes[spikes .< 30s]

# forward model: fluorescence sampled at 50 Hz
model = CaModel(τ = 0.8s, A = 0.05, g = 0.01, σ = 0.01)
trace = calcium_trace(spikes, 50Hz, (0s, 30s); params = model, seed = 1)

# inverse: ΔF/F, then deconvolution and smoothing
dff, t = delta_f_over_f(trace.t, trace.F)
rate = calcium_postprocess(dff, t, CaPostProcess(τ = 0.8s, A = 0.05))
```

`rate` is the estimated activity on the time axis `t`. Pass a vector of spike
trains to `calcium_trace` to simulate a population. Plotting functions are
available after loading a Makie backend; the MLspike interface needs MATLAB
and MATLAB.jl (see the documentation).

The `scripts/` folder holds the analysis scripts used during development
(parameter fits, comparison with MLspike); they are not part of the package
and some need MATLAB or extra packages.

## Development with AI assistance

Parts of this package (code, tests and documentation) were developed with the
assistance of an AI coding tool (Claude, Anthropic). The author's review of all code and of this README
comes before the package is registered; the author is responsible for the content.
