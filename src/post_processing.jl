
# Step (ms) of a regularly sampled time axis, as the mean step over the whole axis in Float64.
# The difference of the first two samples is not used: in a Float32 axis far from 0 the two samples
# are rounded to the spacing of Float32 at that time (0.25 ms at 2100 s, 8 ms at 24 h).
function _sample_step(t::AbstractVector{<:Real})
    length(t) >= 2 || throw(ArgumentError("a time axis needs at least two samples, got $(length(t))"))
    return (Float64(t[end]) - Float64(t[1])) / (length(t) - 1)
end

"""
    CaPostProcess

Parameters for the full ΔF/F → deconvolution → smoothing pipeline.

Times in ms (SNNModels.jl units).

# Fields
- `τ = 2s`: calcium decay time constant for deconvolution
- `A = 1`: ΔF/F amplitude per spike; divides `(dF/dt + F/τ)` in [`deconvolve_df_f`](@ref)
  (`A = 1` gives the activity in units of ΔF/F per unit time, as in the MATLAB pipeline of
  `scripts/GCaMP6s/CalciumImagingPipeline_Deconvolve.m`)
- `σnoise = 0.1`: expected measurement noise standard deviation (not used by
  [`calcium_postprocess`](@ref))
- `σsmooth = 100ms`: width of the Gaussian smoothing kernel applied after deconvolution
- `skewed = :none`: smoothing kernel shape, `:none` (symmetric), `:left` (causal, past only)
  or `:right` (anti-causal)
- `baseline_window = 3000ms`: running-median window for the F0 estimate of
  [`delta_f_over_f`](@ref) (not used by [`calcium_postprocess`](@ref))

See also [`calcium_postprocess`](@ref), [`deconvolve_df_f`](@ref), [`delta_f_over_f`](@ref).
"""
CaPostProcess

@kwdef struct CaPostProcess
    τ::Float32              = 2.0s
    A::Float32              = 1.0
    σnoise::Float32         = 0.1
    σsmooth::Float32        = 100ms
    skewed::Symbol          = :none
    baseline_window::Float32 = 3000ms
end

"""
    delta_f_over_f(t, F; F0=nothing, baseline_window=3000ms, q=0.2) -> (ΔF/F, t)
    delta_f_over_f(t, Fs::AbstractVector{<:AbstractVector}; kwargs...) -> (Vector of ΔF/F, t)

Compute ΔF/F = (F - F0) / F0 from a raw fluorescence trace.

The baseline F0 is one number per trace. By default it is estimated from the trace: a causal running
median over `baseline_window` ms, then the `q`-th quantile of the medians.
This is the method of the MATLAB pipeline in `scripts/GCaMP6s/CalciumImagingPipeline_Deconvolve.m`
(`fn_filt`, then `prctile`). Pass `F0` when the resting fluorescence is known.

!!! warning "The estimated baseline contains the tonic activity"
    The estimate is the resting fluorescence only if the neuron is silent for a good part of the
    recording. For a neuron that fires all the time the calcium does not return to rest between the
    spikes, the estimate of F0 includes this constant part, and the rate obtained by deconvolution is
    too low, with negative values. Poisson spike trains of 300 s, no noise, `τ = 0.8s`,
    `A = 0.05`, sampled at 50 Hz; mean rate returned by [`calcium_postprocess`](@ref):

    | true rate (Hz) | F0 estimated (default) | F0 known (`F0 = 1`) |
    |---:|---:|---:|
    | 0.2 | 0.2 | 0.2 |
    | 1.0 | 0.6 | 1.0 |
    | 2.0 | 0.7 | 2.0 |
    | 5.0 | 0.9 | 5.0 |
    | 10.0 | 1.1 | 10.0 |
    | 20.0 | 1.3 | 20.0 |

    The estimated baseline gives the variations of the rate around a level that is not known, and the
    correlation with the true rate does not depend on it (F0 is a factor and an offset). Do not read
    the mean of the result as a firing rate, nor compare it between neurons with different rates,
    unless `F0` is known.

# Arguments
- `t`: time axis in ms; its step is read as the mean step of the whole axis, in `Float64`
- `F`: raw fluorescence vector, same length as `t`
- `F0`: known baseline, a positive number; for several traces also a vector with one value per trace.
  `baseline_window` and `q` are then not used. Default `nothing`: estimated from `F`
- `baseline_window`: running-median window in ms (default 3000 ms = 3 s)
- `q`: quantile for F0 estimate (default 0.20 = 20th percentile)

# Returns
- `(ΔF/F, t)`: `Float32` ΔF/F and the original time axis

See also [`calcium_postprocess`](@ref).
"""
function delta_f_over_f(t::AbstractVector, F::AbstractVector{<:Real}; F0=nothing, baseline_window=3000f0, q=0.20f0)
    length(t) == length(F) || throw(DimensionMismatch("the time axis has $(length(t)) samples and the trace $(length(F))"))
    baseline = isnothing(F0) ? _estimate_baseline(t, F, baseline_window, q) : _check_baseline(F0)
    return Float32.(@. (F - baseline) / baseline), t
end

function delta_f_over_f(t::AbstractVector, Fs::AbstractVector{<:AbstractVector{<:Real}}; F0=nothing, baseline_window=3000f0, q=0.20f0)
    baselines = F0 isa AbstractVector ? F0 : fill(F0, length(Fs))
    length(baselines) == length(Fs) || throw(DimensionMismatch("$(length(baselines)) values of `F0` for $(length(Fs)) traces"))
    return tmap((F, f0) -> delta_f_over_f(t, F; F0=f0, baseline_window, q)[1], Fs, baselines), t
end

# Quantile `q` of the causal running median of the trace
function _estimate_baseline(t, F, baseline_window, q)
    w = max(1, round(Int, baseline_window / _sample_step(t)))
    medians = [median(@view F[max(1, i - w + 1):i]) for i in eachindex(F)]
    return quantile(Float64.(medians), Float64(q))
end

function _check_baseline(F0)
    F0 isa Real && isfinite(F0) && F0 > 0 || throw(ArgumentError("the baseline `F0` must be a positive number, got $F0"))
    return Float64(F0)
end



"""
    deconvolve_df_f(F, frame_rate, τ, A=0.2) -> Vector

Analytically deconvolve a ΔF/F trace to recover an estimated firing rate,
assuming single-exponential calcium dynamics with decay `τ` and amplitude `A`:

    r(t) ≈ (dF/dt + F/τ) / A

The time derivative is computed as a forward difference; the last sample is
padded with zero. No smoothing is applied; call `gaussian_smooth` (SNNModels.jl)
afterwards if needed.

`frame_rate`, `τ` and `A` can be any real numbers; they are converted to the
floating-point element type of `F`, which is also the element type of the
result.

# Arguments
- `F`: ΔF/F trace
- `frame_rate`: imaging frame rate (kHz in SNNModels.jl units, i.e. `1 / frame interval in ms`)
- `τ`: calcium decay time constant (ms), in the same time unit as `1 / frame_rate`
- `A`: ΔF/F per spike (default 0.2)

See also [`calcium_postprocess`](@ref), `gaussian_smooth` (SNNModels.jl).
"""
function deconvolve_df_f(F::AbstractVector{<:Real}, frame_rate::Real, τ::Real, A::Real=0.2)
    T = float(eltype(F))
    dt = T(1 / frame_rate)
    τT = T(τ)
    AT = T(A)
    dF = vcat(diff(F), zero(T))
    return @. (dF / dt + F / τT) / AT
end


"""
    calcium_postprocess(signal, r, params::CaPostProcess) -> Vector
    calcium_postprocess(signals::AbstractVector{<:AbstractVector}, r, params::CaPostProcess) -> Vector{Vector}

Deconvolve and smooth a ΔF/F trace in one step:
1. [`deconvolve_df_f`](@ref) with `params.τ` and `params.A`, frame rate `1 / δT`, where `δT` is the mean step of `r`
   (`(r[end] - r[1]) / (length(r) - 1)`, in `Float64`)
2. `gaussian_smooth` (SNNModels.jl) with width `params.σsmooth` and shape `params.skewed`

# Arguments
- `signal`: ΔF/F trace, for example from [`delta_f_over_f`](@ref)
- `r`: its uniformly sampled time axis (ms)
- `params`: a [`CaPostProcess`](@ref)

# Returns
- the deconvolved and smoothed activity, same length as `signal` (one vector per
  trace for the vector-of-traces method)

See also [`deconvolve_df_f`](@ref), `gaussian_smooth` (SNNModels.jl).
"""
function calcium_postprocess(fluo::AbstractVector{<:Real}, r::AbstractVector, params::CaPostProcess)
    δT = _sample_step(r)
    r = range(Float64(r[1]); step = δT, length = length(r))
    dec_exp = deconvolve_df_f(fluo, 1/δT, params.τ, params.A)
    dec_exp = gaussian_smooth(r, dec_exp, params.σsmooth; skewed=params.skewed)
    return dec_exp
end

function calcium_postprocess(fluos::AbstractVector{<:AbstractVector{<:Real}}, r::AbstractVector, params::CaPostProcess)
    tmap(fluo->calcium_postprocess(fluo, r, params), fluos)
end



export calcium_postprocess, gaussian_smooth, deconvolve_df_f, delta_f_over_f, CaPostProcess
