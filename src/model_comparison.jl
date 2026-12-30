"""
    ca_fr_correlation(spike_rate, params_model, params_post; sim_time=40s, sr=50Hz, n_samples=10)
        -> NamedTuple

Estimate how faithfully a calcium fluorescence readout tracks firing rate by
simulating `n_samples` independent Poisson spike trains, converting each to
ΔF/F via [`calcium_trace`](@ref) and via a double-exponential gCaMP6 kernel,
then correlating each deconvolved signal with the ground-truth firing rate.

# Arguments
- `spike_rate`: target firing rate in kHz (`10Hz` for 10 spikes/s)
- `params_model::CaModel`: calcium forward-model parameters
- `params_post::CaPostProcess`: post-processing parameters for the
  deconvolution step (e.g. `CaPostProcess(σsmooth=100ms)` for the Gaussian
  smoothing kernel width applied to deconvolved traces)
- `sim_time=40s`: total simulation duration
- `sr=50Hz`: calcium imaging sampling rate in kHz
- `n_samples=10`: number of independent trials to average over

# Returns
- `(calcium, double_exp, cross)`: mean Pearson correlations of the
  deconvolved calcium trace, deconvolved double-exponential trace, and their
  mutual cross-correlation, each averaged across trials

The rate and the two fluorescence signals are read at the same times, the frames of
[`calcium_trace`](@ref). The firing rate is the SNNModels.jl `firing_rate` with its default causal kernel
(alpha function, 25 ms).

See also [`calcium_postprocess`](@ref), [`calcium_trace`](@ref).
"""
function ca_fr_correlation(spike_rate::Real,
    params_model::CaModel,
    params_post::CaPostProcess;
    sim_time::Real=40s,
    sr::Real=50Hz,
    n_samples::Int = 10
    )

    _check_firing_rate(spike_rate)
    # Generate Poisson spike train
    n1 = PoissonParameter(spike_rate)
    pop = Population(n1, N=n_samples)
    model = compose(pop, silent=true)
    monitor!(pop, :fire)
    sim!(model, sim_time)
    interval = (0s, get_time(model))
    grid = _frame_times(sr, interval, params_model.dt)     # the time axis of `calcium_trace`
    correlation = tmap(1:n_samples) do s
        # Compute ground-truth firing rate
        fr, r_fr = firing_rate(pop, grid, neurons=s)
        gcamp, r_gcamp = firing_rate(pop, grid, kernel = gcamp6_kernel, τr = 100ms, τd = 2000ms, neurons=s)
        ca = calcium_trace(spiketimes(pop)[s], sr, interval; params = params_model)
        
        # Convert to ΔF/F
        signal, r_signal = delta_f_over_f(ca.t, ca.F, q=0.08)
        signal_doubleexp, r_double = delta_f_over_f(r_gcamp, gcamp(1, r_gcamp), q=0.08)
        
        # Apply smoothing and deconvolution
        dec_signal = calcium_postprocess(signal, r_signal, params_post)
        dec_doubleexp = calcium_postprocess(signal_doubleexp, r_double, params_post)

        # Compute correlation with ground truth
        [cor(dec_signal, fr(1, r_fr)), cor(dec_doubleexp, fr(1, r_double)), cor(dec_signal, dec_doubleexp)]
    end 
    corr_calcium = mean([c[1] for c in correlation])
    corr_doubleexp = mean([c[2] for c in correlation])
    corr_cross = mean([c[3] for c in correlation])

    return (calcium=corr_calcium, double_exp=corr_doubleexp, cross=corr_cross)
end


"""
    run_comparison(params_model::CaModel, input_rate::Real, params_post::CaPostProcess) -> NamedTuple

Run a single-neuron simulation and compute ΔF/F traces from both the
double-exponential gCaMP6 kernel and the Deneux et al. 2016 calcium forward
model, then deconvolve both. Used internally by [`plot_comparison`](@ref).

# Arguments
- `params_model`: [`CaModel`](@ref) parameters for the forward model
- `input_rate`: Poisson firing rate in kHz (`10Hz` for 10 spikes/s)
- `params_post`: [`CaPostProcess`](@ref) parameters for post-processing


# Returns
NamedTuple with fields:
- `double_exp`: `(signal, r, dec)` — ΔF/F, time axis, deconvolved trace (double-exp kernel)
- `gcamp`: `(signal, r, dec)` — ΔF/F, time axis, deconvolved trace (Deneux forward model)
- `fr`: `(signal, r)` — ground-truth firing rate (Hz, i.e. spikes/s) and time axis
- `spikes`: spike times (ms)

The three time axes are the same: the frames of [`calcium_trace`](@ref), from 0 to `sim_time`.

See also [`ca_fr_correlation`](@ref), [`plot_comparison`](@ref).
"""
function run_comparison(params_model::CaModel, input_rate::Real, params_post::Union{CaPostProcess, Nothing} = nothing; sim_time=40s, sr=50Hz,  β=0,)
    _check_firing_rate(input_rate)
    pop = Population(N=100,SNNModels.InhomogeneousPoissonParam(r0 = input_rate; β, τ=10ms))
    model = compose(;pop, silent=true)
    monitor!(pop, :fire)
    sim!(model, sim_time)

    interval = (0s, get_time(model))
    grid = _frame_times(sr, interval, params_model.dt)     # the time axis of `calcium_trace`
    fr, r_fr = firing_rate(pop, grid, neurons=1)
    spikes = spiketimes(model.pop)[1]

    # Compute double-exponential kernel response and Deneux forward model response
    double_exp, r = firing_rate(pop, grid, pop_average=true, kernel = gcamp6_kernel, τr = 100ms, τd = 2s, neurons=1)
    gcamp = calcium_trace(spikes, sr, (interval[1], interval[end]), params=params_model);

    # Convert to ΔF/F
    signal_doubleexp, r_double = delta_f_over_f(r, double_exp)
    signal_mlspike, r_mlspike = delta_f_over_f(gcamp.t, gcamp.F)

    # Apply smoothing and deconvolution
    if !isnothing(params_post)
        dec_doubleexp = calcium_postprocess(signal_doubleexp, r_double, params_post)
        dec_mlspike = calcium_postprocess(signal_mlspike, r_mlspike, params_post)
    else
        dec_doubleexp, r_double = nothing, r_double
        dec_mlspike, r_mlspike = nothing, r_mlspike
    end

    return (
        double_exp=(;signal=signal_doubleexp, r=r_double, dec=dec_doubleexp, fluo=double_exp, t=r), 
        gcamp=(signal=signal_mlspike, r=r_mlspike, dec=dec_mlspike, fluo=gcamp.F, t=gcamp.t), 
        fr=(signal=fr(1, r_fr), r=r_fr),
        spikes
        )
end

"""
    biophysical_calcium(params_model, input_rate, params_post; sim_time=40s, sr=50Hz, β=0, N=100, seed=nothing) -> NamedTuple

Simulate a population of `N` independent Poisson neurons, generate per-neuron
calcium traces with the Deneux et al. 2016 forward model, and optionally
deconvolve each trace.

# Arguments
- `params_model::CaModel`: forward-model parameters
- `input_rate`: mean firing rate in kHz (`10Hz` for 10 spikes/s)
- `params_post::CaPostProcess`: post-processing parameters (pass `nothing` to skip deconvolution)
- `N=100`: population size
- `β=0`: burstiness parameter for the inhomogeneous Poisson process
- `seed=nothing`: opt-in seed for the calcium noise only. With an integer, each neuron's trace noise is seeded from a local stream (see [`calcium_trace`](@ref)), independent of thread count and global RNG. The Poisson spike trains come from the `SNNModels` simulation and are NOT seeded by this keyword.

# Returns
NamedTuple with fields:
- `gcamp`: `(signal, r, dec, fluo, t, dec_corr)` — per-neuron ΔF/F, time axis,
  deconvolved traces, raw fluorescence, and per-neuron correlation with ground truth.
  `dec` and `dec_corr` are `nothing` without `params_post`; `t` is the same axis as `r`
- `fr`: `(signal, r)` — firing rate (Hz, i.e. spikes/s) as a neurons × time matrix, and time axis
- `spikes`: spike times for all neurons

Rate and fluorescence are read at the same times, the frames of [`calcium_trace`](@ref), from 0 to
`sim_time`. The baseline chosen by [`delta_f_over_f`](@ref) changes `signal` and `dec` by a factor
and an offset, which do not enter in `dec_corr`.

See also [`run_comparison`](@ref), [`evaluate_deconvolution`](@ref).
"""
function biophysical_calcium(params_model::CaModel, input_rate::Real, params_post::Union{CaPostProcess, Nothing} = nothing; sim_time=40s, sr=50Hz,  β=0, N=100, seed=nothing)
    _check_firing_rate(input_rate)
    seed === nothing || seed isa Integer || throw(ArgumentError("`seed` must be an Integer or nothing"))
    pop = Population(N=N,SNNModels.InhomogeneousPoissonParam(r0 = input_rate; β, τ=10ms))
    model = compose(;pop, silent=true)
    monitor!(pop, :fire)
    sim!(model, sim_time)

    interval = (0s, get_time(model))
    t = _frame_times(sr, interval, params_model.dt)        # the time axis of `calcium_trace`
    fr, _ = firing_rate(pop, t)
    spikes = spiketimes(model.pop)

    deconvolve = !isnothing(params_post)
    Fs = Vector{Vector{Float64}}(undef, N)
    signals = Vector{Vector{Float64}}(undef, N)
    decs = deconvolve ? Vector{Vector{Float64}}(undef, N) : nothing
    dec_corrs = deconvolve ? Vector{Float64}(undef, N) : nothing

    # one calcium-noise seed per neuron, drawn serially from a local stream, so seeded results do not depend on thread scheduling
    neuron_seeds = seed === nothing ? fill(nothing, N) : rand(Random.Xoshiro(seed), UInt64, N)

    Threads.@threads for n in 1:N
        Fs[n] = calcium_trace(spikes[n], sr, interval; params=params_model, seed=neuron_seeds[n]).F
        signals[n], _ = delta_f_over_f(t, Fs[n])
        if deconvolve
            decs[n] = calcium_postprocess(signals[n], t, params_post)
            dec_corrs[n] = cor(decs[n], fr(n, t))
        end
    end

    return (
        gcamp=(signal=signals, r=t, dec=decs, fluo=Fs, t=t, dec_corr=dec_corrs), 
        fr=(signal=fr(1:N, t), r=t),
        spikes
        )
end

"""
    isi_beta(input_rate, β; sim_time=40s, N=100) -> Float64

Return the mean inter-spike interval coefficient of variation (ISI-CV) for a
population of `N` inhomogeneous Poisson neurons driven at `input_rate` (kHz: `10Hz` for
10 spikes/s) with burstiness parameter `β`. ISI-CV = 1 for a Poisson process; higher values
indicate bursty firing.

See also [`biophysical_calcium`](@ref), [`run_comparison`](@ref).
"""
function isi_beta(input_rate::Real, β::Real; sim_time=40s, N=100)
    _check_firing_rate(input_rate)
    pop = Population(N=N,SNNModels.InhomogeneousPoissonParam(r0 = input_rate; β, τ=10ms))
    model = compose(;pop, silent=true)
    monitor!(pop, :fire)
    sim!(model, sim_time)
    spikes = spiketimes(model.pop)
    return SNNModels.ISI_CV(spikes) |> mean
end


"""
    evaluate_deconvolution(spikes, deconvolution, t; τ=100ms) -> Vector{Float64}

Compare a deconvolved signal against the ground-truth firing rate. Computes
Pearson correlation per neuron between each row of `deconvolution` and the
corresponding smoothed firing rate derived from `spikes`.

# Arguments
- `spikes`: ground-truth spike times (vector of vectors, one per neuron)
- `deconvolution`: matrix of deconvolved activity (neurons × time)
- `t`: common time axis, a range in ms
- `τ=100ms`: time constant of the causal alpha kernel that smooths the spikes into the firing rate

# Returns
- Vector of per-neuron Pearson correlations

See also [`evaluate_MLspike`](@ref), [`biophysical_calcium`](@ref).
"""
function evaluate_deconvolution(spikes, deconvolution, t; τ=100ms)
    fr_true, _ = firing_rate(spikes, t; interpolate=false, τ)
    return map(axes(deconvolution, 1)) do i
        cor(deconvolution[i, :], fr_true[i, :])
    end
end


export ca_fr_correlation, run_comparison,  biophysical_calcium, evaluate_deconvolution, isi_beta
