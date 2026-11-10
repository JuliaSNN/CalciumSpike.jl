# CalciumSpike changelog

## 0.1.0

First registered release. The version numbers 1.0.0 and 1.1.0 below were used
in the repository before registration and were never registered in the General
registry; the registered series starts at 0.1.0.

Changes with respect to the unregistered 1.1.0:

- `calcium_trace` accepts spike times of any real type (`Vector{Float64}`,
  `Vector{Float32}`, integers, and vectors of these), defaults to
  `params = CaModel()` (the former default `Ca_params` was undefined), uses
  `params.dt` as its integration step and supports intervals that do not start
  at 0.
- `deconvolve_df_f(F, frame_rate, τ, A)` accepts any real numbers and converts
  them to the floating-point type of `F`; `calcium_postprocess` and
  `delta_f_over_f` accept any real vectors. The path `calcium_trace` →
  `delta_f_over_f` → `calcium_postprocess` works with Float32 and Float64 data.
- Bug fix, changes results when `η > 0`: `baseline_drift` returned white noise
  around `F0` instead of a Brownian baseline (a vectorised loop over a
  sequential recurrence). Traces with `η = 0` are unchanged, bit for bit.
- Bug fixes: `bin_spikes` out-of-bounds write when `(t1 - t0) / dt` is not an
  integer; `ca_fr_correlation` (wrong keyword, undefined name, mismatched
  sampling grids), `run_comparison` (destructured the vector returned by
  `calcium_postprocess`), `evaluate_deconvolution` (iterated over all matrix
  elements instead of rows), `generate_synthetic_data` (division by zero when
  `num_signals > num_classes`), `spatial_map_plot!` (Makie layout calls and an
  undefined `savefig`), keyword arguments of `plot_spike_detection` and
  `evaluate_MLspike`.
- Makie plotting moved to the `CalciumSpikeMakieExt` package extension;
  Makie is a weak dependency. Requires, LoopVectorization, Parameters and
  Logging are no longer dependencies.
- Documented units: times in ms and rates in kHz (SNNModels.jl convention);
  `ms`, `s` and `Hz` can be imported from CalciumSpike.
- SNNModels compat `1.8.1, 2` (the lower bound was 1.7.2, which lacks the
  `gaussian_smooth` method used here).
- Test suite covering the public API, the code blocks of the README and of the
  documentation, Aqua.jl and JET.jl; CI with coverage; documentation deployed
  to https://juliasnn.github.io/CalciumSpike.jl.

## 1.1.0 (unregistered)

New opt-in feature; no change for code that does not use it.

- `calcium_trace` (both the `Vector{Float32}` and `Vector{Vector{Float32}}` methods) takes `seed = nothing`. The default
  stays random: noise comes from the global RNG, fresh at every call, as in 1.0.0. With `seed::Integer` the call builds a
  local `Random.Xoshiro(seed)` and draws all its noise from it, so equal spikes, `params` and `seed` give bitwise-identical
  output independent of the global RNG state, earlier calls and thread count. The vector method draws neuron by neuron,
  serially, from that single stream (common random numbers across conditions that share the spike input). `rng` and `seed`
  together is an `ArgumentError`. The `rng` default is now `nothing` (meaning the global RNG) instead of `Random.GLOBAL_RNG`.
- `generate_synthetic_data` takes `rng` and `seed` (default: global RNG, as before).
- `biophysical_calcium` takes `seed`: seeds the calcium noise per neuron (derived from a local stream, thread-independent).
  The Poisson spike trains of the `SNNModels` simulation are not seeded by it.
- `CaModel` is unchanged: the seed is a keyword of the calls, not a model parameter, so positional constructors and saved
  parameters keep working.
- Compat widened to `SNNModels = "1.7.2, 2"`.
- First test suite (`test/runtests.jl`) covering the seed behaviour; GitHub Actions CI testing against SNNModels 1.9
  and 2; TagBot workflow.

## 1.0.0 (unregistered)

Initial version.
