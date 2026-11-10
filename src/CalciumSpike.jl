"""
    CalciumSpike

Simulate calcium fluorescence traces from spike trains with the Deneux et al.
2016 physiological forward model, deconvolve ΔF/F traces, and compare
spike-inference approaches against ground truth.

Times follow the SNNModels.jl convention: milliseconds, with rates in kHz. The
unit constants `ms`, `s` and `Hz` can be imported with
`using CalciumSpike: ms, s, Hz`.

Core exports: [`CaModel`](@ref), [`calcium_trace`](@ref),
[`CaPostProcess`](@ref), [`delta_f_over_f`](@ref),
[`calcium_postprocess`](@ref).

MATLAB-backed functions (`activate_MLSpike`, `spike_estimate`, ...) live in
the `CalciumSpikeMATLABExt` package extension and are available once
MATLAB.jl is loaded. Makie plotting functions live in `CalciumSpikeMakieExt`
and are available once Makie (or a Makie backend) is loaded.
"""
module CalciumSpike

using Random
using Statistics
using ThreadTools
import Interpolations as Itp
using UnPack

using SNNModels
import SNNModels: ms, s, Hz

include("Ca_model.jl")
include("post_processing.jl")
include("model_comparison.jl")
include("noise_correction.jl")
include("spatial_map.jl")
include("MLSpike_api.jl")
include("plots_api.jl")

end # module CalciumSpike
