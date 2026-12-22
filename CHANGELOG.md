# CalciumSpike changelog

## Unreleased

- `calcium_trace` accepts spike times of `Float32` or `Float64` (any `AbstractVector{<:Real}` or vector of them); with `Float32`
  times (windows of 1 s, 1 ms bins) 2 % of the spikes fall in the neighbouring bin at 600 s, 4 % at 2100 s and 88 % at 24 h,
  the rounding being that of the `Float32` spike time; `Float64` times are binned exactly.
- `calcium_postprocess` and `delta_f_over_f` read the sampling step of the time axis as its mean step in `Float64`, not as the
  difference of the first two samples. In a `Float32` axis at 24 h those two samples are 8 ms apart at best: the step read was
  16 ms instead of 20 ms, the rebuilt axis had 1875 samples instead of 1500, and the deconvolution used a frame rate 25 % wrong.
  `deconvolve_df_f` accepts a frame rate, `τ` and `A` of different real types.
- First `test/` directory: time handling at 0 s, 600 s, 2100 s and 24 h.
