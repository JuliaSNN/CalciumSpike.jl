# Noise Correction

Trial-averaged population correlation analysis with noise-correlation correction.

```@meta
CurrentModule = CalciumSpike
```

## Method

The trials of each neuron are averaged in `n_group` blocks. For a pair ``(i, j)`` the raw
correlation ``\rho_0`` is the mean correlation over all pairs of blocks, one of each neuron. The
reliability ``r_i`` is the mean correlation between the different blocks of the same neuron: 1 without
trial-to-trial noise, 0 for a neuron whose response does not repeat. The corrected correlation is

```math
\rho_{ij} = \frac{\rho_0}{\sqrt{r_i \, r_j}}
```

The estimate of a small reliability can be negative, and the correction is then not defined. A pair is
`missing` when ``r_i \le 0`` or ``r_j \le 0``, or when ``\sqrt{r_i r_j} < 0.05``. It is not 0, which is the
value of two reliable neurons with unrelated responses. The diagonal is 1 for every neuron.

``\rho_{ij}`` is a ratio of estimates and is not bounded by 1. Values with ``|\rho_{ij}| > 1`` are
returned as they are; many of them mean that there are too few trials or samples for the correction.

## Example

```julia
using CalciumSpike

# 20 units, 50 samples, 10 trials; units share one of 4 underlying signals
data = generate_synthetic_data(20, 50, 10; num_signals = 4, noise_level = 1.0, seed = 1)
ρ = noise_correction(data; n_group = 2)
size(ρ) == (20, 20)

# mean over the pairs that are defined, and the fraction of missing pairs
using Statistics
off_diagonal = [ρ[i, j] for i in 1:20 for j in 1:i-1]
mean(skipmissing(off_diagonal)), count(ismissing, off_diagonal) / length(off_diagonal)
```

Two matrices, for example of two brain areas, are compared on the pairs defined in both
(see [`noise_correction`](@ref)).

## Functions

```@autodocs
Modules = [CalciumSpike]
Order   = [:function]
Filter  = t -> t in (split_mean, generate_synthetic_data, noise_correction)
```
