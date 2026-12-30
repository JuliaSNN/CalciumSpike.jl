# Signal Post-Processing

Standard pipeline for converting raw fluorescence to an estimate of the time course of the firing rate.

```@meta
CurrentModule = CalciumSpike
```

## Method

### Baseline estimation (`delta_f_over_f`)

A causal running median over a window ``W`` (default 3 s) is applied to the raw
trace; the 20th percentile of the resulting trajectory is taken as a single
scalar baseline ``F_0``:

```math
\tilde{F}(t) = \operatorname{median}_{s \in [t-W,\, t]} F(s)
\qquad
F_0 = Q_{0.20}\!\bigl(\tilde{F}\bigr)
```

ΔF/F follows:

```math
\frac{\Delta F}{F}(t) = \frac{F(t) - F_0}{F_0}
```

This matches the MATLAB pipeline in
`scripts/GCaMP6s/CalciumImagingPipeline_Deconvolve.m` (`fn_filt` running
median, then 20th-percentile F0) and is more robust than a simple mean over a
fixed warm-up window.

### Baseline of a neuron with tonic activity

The 20th percentile is the resting fluorescence only if the neuron is silent for a
good part of the recording. At 5 spikes/s and ``\tau = 0.8`` s the calcium of one spike
has not decayed when the next one comes, the trace never returns to rest, and the
estimated ``F_0`` includes this constant part. The deconvolved rate is then too low by a
constant and has negative values. Mean rate obtained from Poisson spike
trains (300 s, no noise, `τ = 0.8s`, `A = 0.05`, 50 Hz):

| true rate (Hz) | F0 estimated (default) | F0 known (`F0 = 1`) |
|---:|---:|---:|
| 0.2 | 0.2 | 0.2 |
| 1.0 | 0.6 | 1.0 |
| 2.0 | 0.7 | 2.0 |
| 5.0 | 0.9 | 5.0 |
| 10.0 | 1.1 | 10.0 |
| 20.0 | 1.3 | 20.0 |

The time course is not affected: ``F_0`` enters as a factor and an offset, so the
correlation with the true firing rate is the same for any baseline. The mean of the result is
not a firing rate, and it cannot be compared between neurons with different rates. When the
resting fluorescence is known, as in a simulation, pass it:

```julia
using CalciumSpike
using CalciumSpike: ms, s, Hz

trace = calcium_trace(collect(100.0:200:30_000), 50Hz, (0s, 30s))   # 5 spikes/s, F0 = 1
dff, t = delta_f_over_f(trace.t, trace.F; F0 = 1)
rate = calcium_postprocess(dff, t, CaPostProcess(τ = 0.81s, A = 0.052))
sum(rate) / length(rate) / Hz      # 5 spikes/s
```

### Deconvolution

Analytical deconvolution under the single-exponential assumption recovers an
estimated firing rate ``r(t)`` (kHz) directly from the ΔF/F signal:

```math
r(t) \approx \frac{1}{A}\!\left(\frac{d(\Delta F/F)}{dt} + \frac{\Delta F/F}{\tau}\right)
```

### Smoothing (`gaussian_smooth`)

A Gaussian kernel with width ``\sigma_\text{smooth}`` suppresses differentiation noise.
The kernel can be **symmetric** (default), **causal** (`skewed=:left`, uses only past
samples — no lookahead, no leakage), or **anti-causal** (`skewed=:right`).
The causal kernel matches `gaussianfilter(..., causal=1)` in
`scripts/GCaMP6s/gaussianfilter.m`. `gaussian_smooth(xs, x, σ; skewed = :none)`
is defined in SNNModels.jl and re-exported by CalciumSpike; `xs` is the
sampling grid (only its step is used) and `σ` is in the units of `xs`.

The derivative is the difference between a frame and the next one: the value at frame `k` is the
activity between the frames `k` and `k + 1`.

## API

```@autodocs
Modules = [CalciumSpike]
Order   = [:type, :function]
Filter  = t -> nameof(t) in (:CaPostProcess, :delta_f_over_f,
                              :deconvolve_df_f, :calcium_postprocess)
```
