# Visualization

Makie-based plotting helpers for fluorescence traces and spike inference results.

```@meta
CurrentModule = CalciumSpike
```

!!! note "Package extension"
    The plotting functions are implemented in the `CalciumSpikeMakieExt`
    package extension, which is loaded when Makie or a Makie backend is loaded
    (for example `using CairoMakie`).

```julia
using CalciumSpike, Makie

fig = Figure()
ax = Axis(fig[1, 1])
plot_spike_raster!(ax, [Float32[100, 900, 1500], Float32[400, 1200]])
fig
```

## Functions

```@autodocs
Modules = [CalciumSpike]
Order   = [:function]
Filter  = t -> nameof(t) in (:plot_comparison, :plot_correlation_heatmaps,
                              Symbol("plot_gCamp_and_deconvolution!"),
                              Symbol("plot_spike_raster!"),
                              :plot_spike_detection, Symbol("spatial_map_plot!"))
```
