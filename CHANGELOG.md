# CalciumSpike changelog

## 0.2.0

All changes since 0.1.0 (commit ee5ce9c, the version used before this release;
its `Project.toml` said 1.1.0).

### Changes of results

- `baseline_drift` returned white noise around `F0` instead of a Brownian
  baseline (a vectorised loop over a sequential recurrence). Traces with
  `η > 0` change; traces with `η = 0` are unchanged bit for bit.
- `calcium_postprocess` and `delta_f_over_f` read the sampling step of the time
  axis as its mean step, in `Float64`, not as the difference of the first two
  samples. In a `Float32` axis far from 0 those two samples are rounded to the
  spacing of `Float32` there (0.25 ms at 2100 s, 8 ms at 24 h): at 24 h the
  step read was 16 ms instead of 20 ms and the deconvolution used a frame rate
  25 % wrong. Axes near 0 give the same values as before.

### Other changes

- `calcium_trace` accepts spike times and intervals of any real type
  (`Float32`, `Float64`, integers, and vectors of these); `Float64` times are
  binned exactly at 600 s, 2100 s and 24 h. `Float32` times are rounded to the
  spacing of `Float32` at their time, which moves spikes into the neighbouring
  1 ms bin (2 % of the spikes at 600 s, 4 % at 2100 s, 88 % at 24 h).
- `deconvolve_df_f(F, frame_rate, τ, A)` accepts a frame rate, `τ` and `A` of
  different real types and converts them to the floating-point type of `F`.
- `bin_spikes` reads the step `dt` as its decimal value in `Float64` (`0.1f0` is 0.1) and bins in `Float64`;
  with a `Float32` step such as 0.1 ms the bins shifted by up to 13 bins at 24 h. Results for `dt = 1 ms` are unchanged.
- `calcium_trace(spikes, sampling_rate, interval)` without `params` works: the
  default is `CaModel()` (the former default `Ca_params` was undefined).
- SNNModels compat `2.6.3` (from `1.7.2, 2`), the latest version of SNNModels;
  the CI matrix tests Julia 1.12 and the latest release against SNNModels 2.6.3
  and the latest 2.x.
- Tests of the time handling at 0 s, 600 s, 2100 s and 24 h
  (`test/time_handling.jl`).

- `calcium_trace` accepts spike times of any real type (`Vector{Float64}`,
  `Vector{Float32}`, integers, and vectors of these), defaults to
  `params = CaModel()` (the former default `Ca_params` was undefined), uses
  `params.dt` as its integration step and supports intervals that do not start
  at 0.
- `deconvolve_df_f(F, frame_rate, τ, A)` accepts any real numbers and converts
  them to the floating-point type of `F`; `calcium_postprocess` and
  `delta_f_over_f` accept any real vectors. The path `calcium_trace` →
  `delta_f_over_f` → `calcium_postprocess` works with Float32 and Float64 data.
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
- Test suite covering the public API, the code blocks of the README and of the
  documentation, Aqua.jl and JET.jl; CI with coverage; documentation deployed
  to https://juliasnn.github.io/CalciumSpike.jl.

## 0.1.0

State of commit ee5ce9c (tag `v0.1.0`), before the changes listed above; its
`Project.toml` said 1.1.0. It contains the entries 1.1.0 and 1.0.0 below.

## 1.1.0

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

## 1.0.0

Initial version.
