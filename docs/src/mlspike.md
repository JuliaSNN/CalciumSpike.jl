# MLSpike Integration

Julia interface to the MATLAB MLSpike toolbox (Deneux et al. 2016).

```@meta
CurrentModule = CalciumSpike
```

!!! warning "Package extension"
    The MLSpike functions are implemented in the `CalciumSpikeMATLABExt`
    package extension, which is loaded when MATLAB.jl is loaded
    (`using MATLAB`, before or after `using CalciumSpike`). Without MATLAB.jl
    the functions exist but have no methods. The examples on this page are not
    run by the test suite because they need a MATLAB installation.

## Requirements

- MATLAB version ≤ 2022
- Optimization Toolbox
- Statistics and Machine Learning Toolbox
- Signal Processing Toolbox
- [spikes](https://github.com/MLspike/spikes) library
- [brick](https://github.com/thomasdeneux/brick) library

## Setup

```julia norun
import MATLAB
using CalciumSpike

activate_MLSpike("/path/to/mlspike_root/")
```

The root directory must contain `spikes/` and `brick/` subdirectories.

## Pipeline

```
autocalibration(calcium)          # estimate a, tau, sigma from data
    └─► estimation_params(...)    # build MATLAB parameter struct
            └─► spike_estimate(calcium, par)   # infer spike times
```

Or use the high-level wrapper:

```julia norun
result = MLspike_estimate(calcium)
# result.spikest, result.fit, result.drift
```

## Functions

```@autodocs
Modules = [CalciumSpike]
Order   = [:function]
Filter  = t -> nameof(t) in (:activate_MLSpike, :generate_spike_train, :spk_calcium,
                              :MLSpike_params, :autocalibration, :estimation_params, :spike_estimate,
                              :MLspike_estimate, :evaluate_MLspike)
```
