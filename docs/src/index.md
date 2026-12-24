# CalciumSpike.jl

CalciumSpike.jl simulates calcium-imaging fluorescence from spike trains and
estimates the time course of the activity from ΔF/F traces, so that spike-inference methods
can be tested against a known ground truth.

The forward model is the physiological model of
[Deneux et al. 2016](https://doi.org/10.1038/ncomms12190) (Nat Commun 7:12190).
The inverse step is an analytical deconvolution under a single-exponential
calcium kernel, followed by Gaussian smoothing. A Julia interface to the MATLAB
MLspike toolbox allows a direct comparison of the two approaches.

## Features

- Physiological forward model: calcium dynamics, indicator binding with Hill
  nonlinearity and saturation, Brownian baseline drift, measurement noise
  ([Biophysical Forward Model](@ref))
- ΔF/F, analytical deconvolution and smoothing ([Signal Post-Processing](@ref))
- Comparison of the biophysical model with a double-exponential kernel and with
  the ground-truth firing rate ([Model Comparison](@ref))
- Noise-corrected correlations across trials ([Noise Correction](@ref))
- MLspike integration through MATLAB.jl, as a package extension
  ([MLSpike Integration](@ref))
- Makie plotting helpers, as a package extension ([Visualization](@ref))

## Installation

The package is not registered in the General registry yet. Install it from
GitHub:

```julia norun
using Pkg
Pkg.add(url = "https://github.com/JuliaSNN/CalciumSpike.jl", rev = "v0.2.0")
```

## Units

Times are in milliseconds and rates in kHz, the convention of
[SNNModels.jl](https://github.com/JuliaSNN/SNNModels.jl). The constants `ms`,
`s` and `Hz` are available with `using CalciumSpike: ms, s, Hz`, so that
`30s == 30_000` and `50Hz == 0.05`.

## Quick start

```julia
using CalciumSpike
using CalciumSpike: ms, s, Hz
using Random

# Forward model with OGB-1-like parameters and mild saturation and noise
params = CaModel(τ = 0.81s, A = 0.052, g = 0.01, σ = 0.02)

# Poisson spike train at 10 Hz for 30 s (spike times in ms)
spiketimes = cumsum(100ms .* randexp(Xoshiro(42), 300))
spiketimes = spiketimes[spiketimes .< 30s]

# Fluorescence sampled at 50 Hz; `seed` makes the noise reproducible
trace = calcium_trace(spiketimes, 50Hz, (0s, 30s); params, seed = 1)
# trace.t, trace.F, trace.c, trace.B

# ΔF/F, then deconvolution and smoothing
pp = CaPostProcess(τ = 0.81s, A = 0.052, σsmooth = 100ms)
dff, t = delta_f_over_f(trace.t, trace.F)
dec = calcium_postprocess(dff, t, pp)

length(dec) == length(t)
```

`dec` is in kHz at the times `t` of the imaging frames. It follows the time course of the
firing rate; its mean is lower than the firing rate unless the baseline `F0` is known
(see [Baseline of a neuron with tonic activity](@ref)).

For a population, pass a vector of spike trains; the result is a vector of
traces and their common time axis:

```julia
trains = [spiketimes, spiketimes[1:2:end]]
Fs, t = calcium_trace(trains, 50Hz, (0s, 30s); params, seed = 1)
dffs, _ = delta_f_over_f(t, Fs)
decs = calcium_postprocess(dffs, t, pp)
```

## Scripts

The `scripts/` folder of the repository contains the analysis scripts used
during development. They are not part of the package and are not run by the
tests; several need MATLAB, CairoMakie, DrWatson or other packages that
are not dependencies of CalciumSpike.

| Script | Description |
|--------|-------------|
| `scripts/CalciumProcs/one_spike_example.jl` | Spike raster and calcium traces of a few neurons (MATLAB) |
| `scripts/CalciumProcs/biophysical_forward_model.jl` | Synthetic trace and MLspike autocalibration (MATLAB) |
| `scripts/CalciumProcs/MLSpikes.jl` | MLspike spike estimation on synthetic data (MATLAB) |
| `scripts/CalciumProcs/Ca_convolution.jl` | Firing rate and burstiness sweep, deconvolution vs. MLspike (MATLAB) |
| `scripts/CalciumProcs/noise_correction.jl` | Noise-corrected vs. raw correlation on synthetic data |
| `scripts/CalciumProcs/MLSpike_deconvolution_comparison/parameter_exp.jl` | Sensitivity to noise, smoothing, saturation and firing rate |
| `scripts/CalciumProcs/MLSpike_deconvolution_comparison/retrieve_spikes.jl` | `plot_comparison` demo |
| `scripts/GCaMP6s/gcamp6fit.jl` | Fit of the model to the GCaMP6s data of Chen et al. 2013 |
| `scripts/GCaMP6s/debug_sigma_leakage.jl` | Leakage of Gaussian smoothing across epoch boundaries |
| `scripts/DeconvolutionVerification/verify_matlab_pipeline.jl` | Julia vs. MATLAB deconvolution pipeline (MATLAB) |

## Building the documentation

```sh
julia --project=docs -e 'using Pkg; Pkg.develop(path = pwd()); Pkg.instantiate()'
julia --project=docs docs/make.jl
```
