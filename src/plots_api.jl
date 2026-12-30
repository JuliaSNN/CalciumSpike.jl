# Makie plotting API: methods are defined in ext/CalciumSpikeMakieExt.jl and become
# available once Makie (or a Makie backend such as CairoMakie) is loaded.

"""
    plot_comparison(params, input_rate, params_post=CaPostProcess()) -> Figure

Run the double-exponential vs. BioPhysical model forward-model comparison via
`run_comparison` and produce a four-panel figure:

1. ΔF/F overlay — double-exp vs. BioPhysical model traces (Pearson r in title)
2. Deconvolved activity overlay — double-exp vs. BioPhysical model vs. ground truth
3. Correlation matrix heatmap (3×3, NaN below diagonal)

Returns the figure (nothing is saved to disk).

# Arguments
- `params`: forward-model parameter struct passed to `run_comparison`
- `input_rate`: ground-truth firing rate used to drive `run_comparison`, in kHz (`10Hz` for 10 spikes/s)
- `params_post`: post-processing parameters for the deconvolution step
  (default `CaPostProcess()`); `dec` fields are `nothing` if you pass `nothing`
  here, which would break the deconvolved-activity panel below, so keep a
  real `CaPostProcess` unless you customise the plotting to match

See also [`plot_gCamp_and_deconvolution!`](@ref), [`plot_correlation_heatmaps`](@ref).

Requires Makie (or a Makie backend) to be loaded.
"""
function plot_comparison end

"""
    plot_correlation_heatmaps(x_data, y_data, corr_calcium, corr_doubleexp, corr_cross;
                              x_label, y_label, subtitle, 
                              x_scale=log10, y_scale=log10)

Create a 3-panel heatmap figure showing correlations between three signal processing approaches.

# Arguments
- `x_data`: Vector of x-axis values (e.g., saturation g or noise σ)
- `y_data`: Vector of y-axis values (e.g., firing rate or smoothing kernel)
- `corr_calcium`: 2D matrix of correlations (ground truth vs. calcium model)
- `corr_doubleexp`: 2D matrix of correlations (ground truth vs. double-exponential)
- `corr_cross`: 2D matrix of cross-correlations (calcium vs. double-exp)
- `x_label::String`: Label for x-axis
- `y_label::String`: Label for y-axis
- `subtitle::String`: Subtitle describing fixed parameters
- `x_scale`: Scale function for x-axis (default: log10; use nothing for linear)
- `y_scale`: Scale function for y-axis (default: log10; use nothing for linear)

# Returns
- `fig::Figure`: CairoMakie figure displaying all three heatmaps

Requires Makie (or a Makie backend) to be loaded.
"""
function plot_correlation_heatmaps end

"""
    plot_gCamp_and_deconvolution!(layout, r, spikes, signal, dec_exp, title)

Populate a Makie `GridLayout` with a three-axis overlay panel:
- Bottom axis (left): deconvolved activity `dec_exp` vs. time `r`
- Overlay axis (right): ΔF/F `signal` on a right-side y-axis
- Spike raster axis: spike times as scatter markers at y = 0.1

Axes share the same x range (`extrema(r)`); decorations are hidden on the
raster and right axes to avoid clutter. A legend is placed in column 2 of
`layout`.

# Arguments
- `layout`: target `GridLayout` (or figure position)
- `r`: time axis vector (ms; drawn in seconds)
- `spikes`: spike-time vector (ms; drawn in seconds)
- `signal`: ΔF/F fluorescence trace, as a fraction of the baseline
- `dec_exp`: deconvolved activity trace (1/ms, as [`calcium_postprocess`](@ref) returns it; drawn in 1/s)
- `title::String`: axis title

# Returns
- `signal`: the fluorescence trace (passthrough)

See also [`plot_comparison`](@ref).

Requires Makie (or a Makie backend) to be loaded.
"""
function plot_gCamp_and_deconvolution! end

"""
    plot_spike_raster!(ax, spikes, estimate=nothing) -> ax

Draw spike times as arrows on `ax`. Native spikes are drawn in the default
color; estimated spikes (if provided) are drawn in dark red at `y + 0.5`.

# Arguments
- `ax`: Makie `Axis`
- `spikes`: ground-truth spike times (vector of vectors, one per neuron)
- `estimate`: optional estimated spike times in the same format

See also [`plot_spike_detection`](@ref).

Requires Makie (or a Makie backend) to be loaded.
"""
function plot_spike_raster! end

"""
    plot_spike_detection(original, results; neuron_index=1, kwargs...) -> Figure

Produce a four-panel diagnostic figure comparing MLSpike and deconvolution
against ground truth for a single neuron:

1. Raw fluorescence with MLSpike fit and estimated drift
2. Spike raster (true vs. estimated)
3. MLSpike estimated vs. true firing rate (zoomed, 50–80 s)
4. Deconvolution vs. true firing rate (zoomed, 50–80 s)

# Arguments
- `original`: output from [`biophysical_calcium`](@ref) containing `fluo`, `spikes`, `t`
- `results`: output from [`biophysical_calcium`](@ref) containing `gcamp.dec`, `gcamp.dec_corr`
- `neuron_index=1`: which neuron to highlight in panels 1, 3, 4
- `kwargs...`: forwarded to [`MLspike_estimate`](@ref)

See also [`plot_comparison`](@ref), [`plot_spike_raster!`](@ref).

Requires Makie (or a Makie backend) to be loaded.
"""
function plot_spike_detection end

"""
    spatial_map_plot!(fig, activity_dict, ordered_keys, x_range, y_range; kwargs...)

Generic contourf grid: rows = `ordered_keys`, cols = time windows in each activity array.

# Keyword arguments
- `row_labels`: label per row (default: `string.(ordered_keys)`)
- `col_labels`: header label per column at row 0 (optional)
- `x_axis_label`, `y_axis_label`, `row_group_label`: axis labels
- `last_row_xticks`: xticks tuple applied to last row axes only (optional)
- `folder`, `filename`: both required to save

Requires Makie (or a Makie backend) to be loaded.
"""
function spatial_map_plot! end

export plot_comparison, plot_correlation_heatmaps, plot_gCamp_and_deconvolution!, plot_spike_raster!,
       plot_spike_detection, spatial_map_plot!
