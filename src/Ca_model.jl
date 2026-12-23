# Forward model of calcium fluorescence from spike trains, following the
# physiological model of Deneux et al. 2016 (eq. 17), as used by MLspike:
#
#     dc/dt = -c(t) / τ + s(t)
#     dp/dt = (1/τr) * ( ((c0+c)^n - c0^n) / (1 + g*((c0+c)^n - c0^n)) - p )
#     dB/dt = η dW(t)
#     F(t)  = B(t) * (1 + A * p(t)) + σ ε(t)
#
# Deneux, T., Kaszas, A., Szalay, G., Katona, G., Lakner, T., Grinvald, A.,
# Rózsa, B., & Vanzetta, I. (2016). Nature Communications, 7, 12190.
# doi:10.1038/ncomms12190

"""
    CaModel(; τ, τr, A, g, F0, η, σ, n, c0, dt)

Parameters of the Deneux et al. 2016 calcium forward model (eq. 17):

    dc/dt = -c(t)/τ + s(t)
    dp/dt = (1/τr) * (f(c) - p),   f(c) = ((c0+c)^n - c0^n) / (1 + g*((c0+c)^n - c0^n))
    dB    = η dW(t)
    F(t)  = B(t) * (1 + A*p(t)) + σ ε(t)

`c` is normalized calcium (0 at rest, +1 per spike), `p` the indicator-bound
fraction, `B` the drifting baseline and `F` the measured fluorescence. With
`n = 1`, `c0 = 0`, `τr = 0` the model reduces to the original saturating form
`F = B * (1 + A*c/(1 + g*c)) + σε`.

Times are in ms (SNNModels.jl units). Defaults follow the OGB-1 population
means of Deneux et al. 2016 (`τ = 0.81 s`, `A = 0.052`); saturation, drift
and noise default to zero.

# Fields
- `τ = 0.81s`: calcium decay time constant.
- `τr = 0`: indicator binding time constant; `τr = 0` means instantaneous
  binding, `p = f(c)`.
- `A = 0.052`: relative fluorescence increase per spike (ΔF/F₀).
- `g = 0`: saturation (inverse of the spike count at half dye saturation);
  `g = 0` disables saturation.
- `F0 = 1`: resting baseline fluorescence.
- `η = 0`: baseline Brownian drift amplitude.
- `σ = 0`: standard deviation of the white measurement noise.
- `n = 1`: Hill coefficient of the fluorescence-calcium curve.
- `c0 = 0`: resting calcium offset (normalized units).
- `dt = 1ms`: integration step of the forward model.
"""
@kwdef struct CaModel
    τ::Float32  = 0.81s
    τr::Float32 = 0.0s
    A::Float32  = 0.052
    g::Float32  = 0.0
    F0::Float32 = 1.0
    η::Float32  = 0.0
    σ::Float32  = 0.0
    n::Float32  = 1.0
    c0::Float32 = 0.0
    dt::Float32 = 1ms
end

# Decimal value of a time step as a Float64: `0.1f0` is the number 0.1, not 0.10000000149...
_decimal_step(dt::Float32) = parse(Float64, string(dt))
_decimal_step(dt::Real) = Float64(dt)

"""
    bin_spikes(spiketimes, dt, interval) -> Vector{Int}

Discretize a spike train onto a regular time grid of step `dt` over
`interval = (t0, t1)`; `dt` is read as its decimal value (`0.1f0` is 0.1) and the binning
is done in `Float64`. Returns per-bin spike counts. Spikes outside the
interval are ignored. Implements the Dirac-sum input `s(t) = Σᵢ δ(t - tᵢ)`
integrated over each bin.
"""
function bin_spikes(spiketimes::AbstractVector, dt::Real, interval)
    # all arithmetic in Float64, with the step read as its decimal value: far from 0 a Float32
    # step such as 0.1f0 (0.100000001...) would shift the bins by whole bins (13 at 24 h)
    step = _decimal_step(dt)
    t0, t1 = Float64(interval[1]), Float64(interval[end])
    n = Int(round((t1 - t0) / step))
    counts = zeros(Int, n)
    @inbounds for ts in spiketimes
        (ts < t0 || ts >= t1) && continue
        k = Int(floor((Float64(ts) - t0) / step)) + 1
        k > n && continue   # last partial bin when (t1 - t0) / dt is not an integer
        counts[k] += 1
    end
    return counts
end

"""
    calcium_dynamics(spikes_binned, params) -> Vector{Float32}

Integrate the normalized calcium ODE `dc/dt = -c/τ + s(t)` using exact
exponential decay between bins:

    c[i] = c[i-1] * exp(-dt/τ) + spikes[i-1]

This is the pure single-exponential form of the Deneux et al. 2016 model
(eq. 17, calcium line). The indicator binding rise time `τr` is handled
by the separate state variable `p` in [`indicator_dynamics`](@ref); it
does NOT appear here.
"""
function calcium_dynamics(spikes_binned::T, params::CaModel) where {T<:AbstractVector}
    @unpack τ, dt = params
    n = length(spikes_binned)
    c = zeros(Float32, n)
    decay = exp(-dt / τ) |> Float32
    @inbounds @simd for i in 2:n
        c[i] = c[i-1] * decay + spikes_binned[i-1]
    end
    return c
end

"""
    indicator_dynamics(c, params) -> Vector{Float32}

Compute the fraction of indicator bound to calcium `p(t)` from the
normalized calcium trace `c(t)`, following Deneux et al. 2016 eq. 17:

    dp/dt = (1/τr) * ( f(c) - p )

with the Hill-transformed calcium *increment* (note: increment, not raw
power)

    f(c) = ((c0 + c)^n - c0^n) / (1 + g * ((c0 + c)^n - c0^n))

The ODE is integrated with the exact-step formula for piecewise-constant
input over each bin of width `dt`:

    p[i] = p[i-1] * exp(-dt/τr) + (1 - exp(-dt/τr)) * f(c[i-1])

When `τr ≤ 0` the binding is treated as instantaneous and the ODE
collapses to the algebraic limit `p[i] = f(c[i])` evaluated at each
sample (no filtering).

Limit check: with `n = 1, c0 = 0, τr = 0`, we have
`f(c) = c / (1 + g*c)` (since `(0+c)^1 - 0^1 = c`), and `p = f(c)`
pointwise, so the observation equation in [`fluorescence`](@ref) reduces
to `F = B * (1 + A * c / (1 + g*c))`, the original Michaelis-Menten form.
"""
function indicator_dynamics(c::T, params::CaModel) where {T<:AbstractVector}
    @unpack A, g, n, c0, τr, dt = params
    N = length(c)
    p = zeros(Float32, N)

    # Hill-transformed calcium increment (Deneux numerator)
    function f(ci)
        x = (c0 + ci)^n - c0^n
        x / (1 + g * x)
    end

    if τr <= 0
        # instantaneous binding: p = f(c) at each step
        @inbounds for i in 1:N
            p[i] = f(c[i])
        end
    else
        decay = exp(-dt / τr)
        @inbounds for i in 2:N
            p[i] = p[i-1] * decay + (1 - decay) * f(c[i-1])
        end
    end
    return p
end

"""
    baseline_drift(n, params::CaModel; rng=Random.default_rng()) -> Vector{Float32}

Generate a discretized Brownian-drift baseline `B(t)` of length `n` starting
at `params.F0`, with increment `η * sqrt(dt) * randn(rng)` per step. When
`η = 0` the baseline is constant at `F0` and no random numbers are drawn.
"""
function baseline_drift(n::Int, params::CaModel; rng::AbstractRNG=Random.default_rng())
    @unpack dt, η, F0 = params
    B = fill(float(F0), n)
    η == 0 && return B
    step_sd = η * sqrt(dt)
    increments = randn(rng, n)
    # sequential recurrence: each step depends on the previous one
    @inbounds for i in 2:n
        B[i] = B[i-1] + step_sd * increments[i]
    end
    return B
end

"""
    fluorescence(c, B, params; rng) -> Vector{Float32}

Apply the Deneux et al. 2016 (eq. 17) observation equation. The Hill
nonlinearity is *not* applied here; it is already absorbed into the
indicator-binding state `p(t)`, which is computed internally by
[`indicator_dynamics`](@ref). The observation is therefore linear in `p`:

    F = B * (1 + A * p) + σ ε

where `p = indicator_dynamics(c, params)`.

Limit check: with `τr = 0, n = 1, c0 = 0`, `indicator_dynamics`
returns `p = c / (1 + g*c)` pointwise, so

    F = B * (1 + A * c / (1 + g*c)) + σ ε,

the original Michaelis-Menten form. Setting `n > 1` and `c0 > 0`
introduces sigmoidal cooperativity and history dependence (the operating
point sits on the rising limb so accumulated calcium amplifies subsequent
ΔF; see Demas et al. 2021). Setting `τr > 0` adds an indicator-binding
rise time, low-pass filtering `f(c)` with time constant `τr`.

The measurement noise draws `length(c)` normal numbers from `rng`, also when
`σ = 0`.
"""
function fluorescence(c::AbstractVector, B::AbstractVector, params::CaModel; rng::AbstractRNG=Random.default_rng())
    @unpack A, σ = params
    nn = length(c)
    p = indicator_dynamics(c, params)
    F = similar(c, promote_type(eltype(c), eltype(B), Float32))
    random_number = randn(rng, nn)
    @inbounds for i in 1:nn
        F[i] = B[i] * (1 + A * p[i]) + σ * random_number[i]
    end
    return F
end

# Resolve the RNG used for all noise of one `calcium_trace` call.
# `seed === nothing` keeps the historical behaviour (`rng`, default global RNG);
# an integer `seed` builds a fresh local `Xoshiro`, independent of global state.
function _noise_rng(rng, seed)
    if seed === nothing
        return rng === nothing ? Random.default_rng() : rng
    end
    rng === nothing || throw(ArgumentError("pass either `rng` or `seed` to calcium_trace, not both"))
    seed isa Integer || throw(ArgumentError("`seed` must be an Integer or nothing, got $(typeof(seed))"))
    return Random.Xoshiro(seed)
end

"""
    calcium_trace(spiketimes::AbstractVector{<:Real}, sampling_rate, interval;
                  params=CaModel(), rng=nothing, seed=nothing) -> (; t, F, c, B)

Simulate a fluorescence trace from one spike train with the Deneux et al. 2016
forward model (see [`CaModel`](@ref)).

Units follow SNNModels.jl: spike times and `interval = (t0, t1)` in ms,
`sampling_rate` in kHz (`50Hz == 0.05`). Spike times can be any real type.

Steps:
1. Bin the spikes on the `params.dt` grid ([`bin_spikes`](@ref)).
2. Integrate normalized calcium `c(t)` ([`calcium_dynamics`](@ref)).
3. Generate the baseline `B(t)` ([`baseline_drift`](@ref)).
4. Apply the observation equation ([`fluorescence`](@ref)).
5. Resample `c` and `F` linearly at `sampling_rate`.

Returns a NamedTuple with the output time axis `t`, the fluorescence `F` and
the calcium `c` (both sampled on `t`), and the baseline `B` on the `params.dt`
grid.

# Randomness and reproducibility
By default the noise (baseline drift when `η > 0`, measurement noise; `σ`
scales it) comes from the global RNG, so every call returns a new noise
realisation and `Random.seed!` before the call makes it repeatable.

- `seed::Integer`: build a local `Random.Xoshiro(seed)` for all noise of the
  call. Identical inputs and `seed` give bitwise-identical output,
  independent of the global RNG state, of earlier calls and of the number of
  threads; the global RNG is not touched.
- `rng::AbstractRNG`: use an RNG you manage yourself.

Passing both `rng` and `seed` throws an `ArgumentError`. With `η = 0` and
`σ = 0` the output is deterministic.
"""
function calcium_trace(spiketimes::AbstractVector{<:Real}, sampling_rate::Real, interval;
                      params::CaModel = CaModel(), rng = nothing, seed = nothing)
    rng = _noise_rng(rng, seed)
    t0, t1 = interval[1], interval[end]
    # the forward model runs on the fine `params.dt` grid to avoid aliasing,
    # then is resampled at `sampling_rate`
    dt = params.dt
    binned = bin_spikes(spiketimes, dt, interval)
    c = calcium_dynamics(binned, params)
    B = baseline_drift(length(c), params; rng=rng)
    F = fluorescence(c, B, params; rng=rng)
    t = range(t0 + dt, step = dt, length = length(c))
    tsr = t[1]:1/sampling_rate:t[end]
    c = Itp.scale(Itp.interpolate(c, Itp.BSpline(Itp.Linear())), t)(tsr)
    F = Itp.scale(Itp.interpolate(F, Itp.BSpline(Itp.Linear())), t)(tsr)
    return (t=tsr, F=F, c=c, B=B)
end

"""
    calcium_trace(spiketimes::AbstractVector{<:AbstractVector{<:Real}}, sampling_rate, interval;
                  params=CaModel(), rng=nothing, seed=nothing) -> (Fs, t)

Simulate one fluorescence trace per spike train (for example the
`spiketimes` of an SNNModels.jl population). Units and noise options as in the
single-train method.

Returns `(Fs, t)`: the vector of fluorescence traces and their common time
axis, which starts at `interval[1]`.

# Randomness and reproducibility
Default: noise from the global RNG, new at every call.

With `seed::Integer` one local `Random.Xoshiro(seed)` is built and the
neurons are processed serially, in order, each drawing from that single
stream. The result does not depend on the number of threads, on the global
RNG state or on earlier calls, and neuron `k` gets the same noise in every
call with the same `seed` and spike input, so perturbed conditions share
common random numbers. Changing the number or the order of the neurons, or
`η` (drift draws are skipped when `η = 0`), changes the noise of the later
neurons. `rng` and `seed` are mutually exclusive (`ArgumentError`).
"""
function calcium_trace(spiketimes::AbstractVector{<:AbstractVector{<:Real}}, sampling_rate::Real, interval;
        params::CaModel = CaModel(), rng = nothing, seed = nothing)
    rng = _noise_rng(rng, seed)
    t0, t1 = interval[1], interval[end]
    dt = params.dt
    t = t0:dt:t1
    tsr = t[1]:1/sampling_rate:t[end]
    # serial map on purpose: one RNG stream drawn in neuron order keeps seeded runs independent of thread count
    Fs = map(spiketimes) do spiketime
        binned = bin_spikes(spiketime, dt, interval)
        c = calcium_dynamics(binned, params)
        B = baseline_drift(length(c), params; rng=rng)
        F = fluorescence(c, B, params; rng=rng)
        tF = range(t[1], stop=t[end], length=length(F))
        Itp.scale(Itp.interpolate(F, Itp.BSpline(Itp.Linear())), tF)(tsr)
    end
    return Fs, tsr
end

"""
    gcamp6_kernel(;τr, τd, interval) -> Vector{Float32}

Generate a discretized gCaMP6s kernel of the form `g(t) = (exp(-t/τd) - exp(-t/τr))`
normalized to unit integral. `interval` is used to determine the kernel time axis and bin width. The kernel is truncated at `kernel_length = (τr + τd) * 10` to ensure it captures the full decay while avoiding unnecessary computation of negligible tails.
"""
function gcamp6_kernel(;τr=100ms, τd=2s, interval, kwargs...)
    kernel_length = (τr+τd) * 10  # Length of the kernel in ms
    bin_width = step(interval) # kernel window in ms
    kernel_time = Float32.(0.0:bin_width:kernel_length)
    τr = Float32(τr)
    τd = Float32(τd)
    gcamp6_kernel = [(exp(-t / τd)) - exp(-t / τr) for t in kernel_time]
    gcamp6_kernel ./= bin_width * sum(gcamp6_kernel)
    return gcamp6_kernel
end



export calcium_trace, CaModel, bin_spikes, calcium_dynamics, indicator_dynamics, baseline_drift, fluorescence, gcamp6_kernel
