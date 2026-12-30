# Biophysical Forward Model

Implementation of the calcium fluorescence forward model from
Deneux et al. 2016 (Nat Commun 7:12190).

```@meta
CurrentModule = CalciumSpike
```

## Model equations

Normalized intracellular calcium ``c(t)`` (0 at rest, +1 per spike) is driven
by the spike input ``s(t) = \sum_i \delta(t - t_i)`` and decays with time
constant ``\tau``:

```math
\frac{dc}{dt} = s(t) - \frac{c(t)}{\tau}
```

The fraction of indicator bound to calcium, ``p(t)``, relaxes with time
constant ``\tau_r`` towards a Hill function of the calcium increment, with
saturation ``g``, cooperativity ``n`` and resting offset ``c_0``:

```math
\frac{dp}{dt} = \frac{1}{\tau_r}\left(f(c) - p\right), \qquad
f(c) = \frac{(c_0 + c)^n - c_0^n}{1 + g\left((c_0 + c)^n - c_0^n\right)}
```

With ``\tau_r = 0`` the binding is instantaneous, ``p = f(c)``.

The baseline ``B(t)`` is a Brownian drift:

```math
dB = \eta \, dW(t)
```

and the measured fluorescence is

```math
F(t) = B(t)\left(1 + A\,p(t)\right) + \sigma\,\varepsilon(t)
```

With ``n = 1``, ``c_0 = 0`` and ``\tau_r = 0`` this is the original model of
Deneux et al. 2016, ``F = B\,(1 + A c / (1 + g c)) + \sigma\varepsilon``;
setting also ``g = 0`` and ``\eta = 0`` gives the linear convolution limit.

All times are in ms and rates in kHz (SNNModels.jl units). The model is integrated on a 1 ms
grid (`params.dt`) and read at the imaging frames.

## Time axis and noise of the frames

The frames are at ``t_0, t_0 + 1/f, \ldots`` up to the end of the interval, for one spike train and for a
population. The sample `F[k]` is the fluorescence at the time `t[k]`; a spike acts at the end of its
integration step, at most `params.dt` late. The same times are used for the ground-truth firing
rate in [`biophysical_calcium`](@ref), [`run_comparison`](@ref) and [`ca_fr_correlation`](@ref).

The measurement noise is drawn once per frame, after the noiseless fluorescence has been read at the
frame times: its standard deviation is ``\sigma`` at every frame and for every sampling rate, and
two frames are independent. The baseline drift is a process in time and is integrated on the
`params.dt` grid.

## Randomness and reproducibility

By default `calcium_trace` is random: the baseline drift (`η > 0`) and the
measurement noise (`σ > 0`) come from the global RNG, so each call gives a new
noise realisation (`Random.seed!` before the call makes it repeatable).

To opt in to bit-for-bit reproducibility pass an integer `seed`:

```julia
using CalciumSpike
using CalciumSpike: ms, s, Hz

params = CaModel(σ = 0.02, η = 1e-4)
spikes = [Float32[100, 450, 2000], Float32[300, 1200]]
Fs, t = calcium_trace(spikes, 50Hz, (0s, 3s); params, seed = 42)
Fs2, _ = calcium_trace(spikes, 50Hz, (0s, 3s); params, seed = 42)
Fs == Fs2
```

The call builds a local `Random.Xoshiro(42)` and uses it for all of its noise,
so the same spikes, `params` and `seed` give identical output regardless of the
global RNG state, earlier calls, or the number of threads. For a vector of
spike trains the neurons are processed serially from that one stream; within
one seed every call with the same spike input gives the same noise realisation
(common random numbers across perturbation conditions). `seed` and `rng` are
mutually exclusive. `biophysical_calcium(...; seed)` seeds the calcium noise
only, not the Poisson spike trains, and `generate_synthetic_data(...; seed)`
seeds the synthetic data.

## API

```@autodocs
Modules = [CalciumSpike]
Order   = [:type, :function]
Filter  = t -> nameof(t) in (:CaModel, :calcium_trace, :bin_spikes, :calcium_dynamics,
                              :indicator_dynamics, :baseline_drift, :fluorescence,
                              :gcamp6_kernel)
```
