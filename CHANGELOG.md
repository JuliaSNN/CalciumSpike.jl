# CalciumSpike changelog

## Unreleased

### Changes of results

- `calcium_trace`: the measurement noise is drawn once per imaging frame, with standard deviation `σ`.
  It was drawn on the integration grid and interpolated, which averaged two draws at the frames between two
  grid points: the noise had standard deviation 0.85 `σ` at 30 Hz, and in the population method it
  went from `σ` at the start of the trace to 0.71 `σ` in the middle. Every noisy trace changes, also
  with the same `seed`. (changes results)
- `calcium_trace`: one time axis for one train and for a population, `t0, t0 + 1/sampling_rate, ...`
  up to `t1`, with every sample at the time it represents. The single-train axis was one integration step
  late and started at `t0 + dt`; the population axis was stretched by one step over the
  interval. With `dt = 1 ms` samples move by up to 1 ms, with `dt = 20 ms` by 20 ms. The single-train output has
  one more sample, and `B` one more value. (changes results)
- `biophysical_calcium`, `run_comparison`, `ca_fr_correlation`: firing rate and fluorescence are paired
  at the same times. The fluorescence was paired with the rate `1/sr - dt` later (19 ms at 50 Hz). For
  Poisson neurons at 5 Hz the mean `dec_corr` goes from 0.65 to 0.60. The
  axis starts at 0, not at `1/sr`. (changes results)
- `bin_spikes`: a spike on a bin edge up to rounding belongs to the bin that starts there. With
  `dt = 0.1` 30 % of the bins were empty and 30 % had two spikes for a train with one spike per bin. Results with
  `dt = 1 ms` and spike times that are multiples of 0.125 ms do not change. (changes results)
- Breaking: `noise_correction` returns a `Matrix{Union{Missing, Float32}}`. A pair is `missing` when the
  correction is undefined: a reliability that is zero, negative or `NaN`, or a correction factor below 0.05.
  The product of two negative reliabilities passed the threshold, and pairs of pure noise had large values; the pairs
  below the threshold were 0, the value of two reliable units with unrelated responses. The other pairs do not change.
  Code that uses the matrix has to handle `missing` (`skipmissing`, pairwise deletion). In synthetic
  data (60 units, 50 samples, 10 trials, noise four times the signal) 28 % of the pairs are missing, and the
  correlation of the matrix with the true signal correlations is 0.80 on the defined pairs; it was 0.70 with the
  previous values. (changes results)

### Errors in place of silent results

- Firing rates (`input_rate`, `spike_rate`) above 1 kHz and sampling rates faster than the integration step are an
  `ArgumentError`: rates are in kHz (`10Hz`), and `10` was read as 10000 spikes/s.
- `noise_correction` with `n_group = 1` or more groups than trials is an `ArgumentError`; it returned `NaN`.
- `evaluate_deconvolution` and `MLSpike_params` refuse unknown keyword arguments, which were ignored.
- `biophysical_calcium` without `params_post` returns `dec = nothing` and `dec_corr = nothing`, not
  uninitialised memory.
- `delta_f_over_f` with a trace and a time axis of different lengths is a `DimensionMismatch`.

### Other changes

- `delta_f_over_f` takes `F0`, a known baseline. The documentation gives the bias of the estimated baseline for
  neurons with tonic activity: 5 spikes/s are estimated as 0.9.
- `neuron_coords` and `compute_spatial_map` take any matrix of points, also a view.
- `evaluate_deconvolution` takes `τ`, the time constant of the kernel of the true rate.
- `biophysical_calcium`, `run_comparison` and `ca_fr_correlation` accept sampling rates whose frame does not divide the
  duration (30 Hz, 7 Hz).
- `plot_comparison`: the ΔF/F panel is drawn in seconds, as its axis says; ΔF/F is labelled as a fraction and the
  deconvolved activity in 1/s. `plot_spike_detection` shows the MLspike fit of the neuron `neuron_index`, not of the first.
- MATLAB extension: `MLspike_estimate` passes its `dt` and `saturation` to the autocalibration, `autocalibration` uses
  its `saturation`, and `spike_estimate` uses the parameters it receives, not those of the last call of
  `estimation_params`. (changes results for `dt` other than 0.02 s and `saturation` other than 0.1)
- Documentation of the units of all rates (kHz).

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
