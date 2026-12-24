# Model Comparison

Population-level simulation routines for benchmarking spike-inference approaches.

```@meta
CurrentModule = CalciumSpike
```

## Workflow

```
spike train
    ├─── CaModel (Deneux 2016) ──► ΔF/F ──► deconvolution ──► Pearson r
    └─── double-exp gCaMP6    ──► ΔF/F ──► deconvolution ──► Pearson r
                                                                    │
                                                         ground-truth firing rate
```

Rates are given in kHz (`10Hz`), and a plain number of Hz is refused. Both approaches are compared against the ground-truth firing rate using Pearson
correlation, at the times of the imaging frames. The `β` parameter of the inhomogeneous Poisson model controls
firing irregularity; use [`isi_beta`](@ref) to measure the resulting ISI-CV.

## Example

```julia
using CalciumSpike
using CalciumSpike: ms, s, Hz

# correlation of the deconvolved traces with the ground-truth rate,
# averaged over 2 Poisson neurons firing at 10 Hz for 5 s
ρ = ca_fr_correlation(10Hz, CaModel(σ = 0.01), CaPostProcess(); sim_time = 5s, n_samples = 2)
ρ.calcium, ρ.double_exp, ρ.cross
```

## Functions

```@autodocs
Modules = [CalciumSpike]
Order   = [:function]
Filter  = t -> t in (ca_fr_correlation, run_comparison, biophysical_calcium, evaluate_deconvolution, isi_beta)
```
