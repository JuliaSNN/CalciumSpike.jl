"""
    neuron_coords(points, neurons) -> (xs, ys)

Return the x and y coordinates of `neurons` from `points`, given either as a
matrix with x, y columns or as a vector of `(x, y)` tuples.
"""
function neuron_coords(points, neurons)
    if points isa AbstractMatrix
        points[neurons, 1], points[neurons, 2]
    else
        [p[1] for p in points][neurons], [p[2] for p in points][neurons]
    end
end

"""
    compute_spatial_map(; activity, baseline_activity, entries, time_indices, neurons, points, kwargs...)
        -> Dict{Symbol, Array{Float32, 3}}

Compute z-scored spatial activity maps (via `SNNModels.spatial_activity`) for
groups of recordings, relative to their mean across groups.

# Keyword arguments
- `activity`: indexable collection of neurons × time matrices (one per recording key)
- `baseline_activity`: neurons × time matrix used for the z-score mean and std
- `entries`: `Dict` mapping a group name (`Symbol`) to the recording keys averaged in that group
- `time_indices`: time windows passed to `SNNModels.spatial_activity` as `T`
- `neurons`: indices into `points`
- `points`: spatial positions (`Matrix` with x, y columns or vector of tuples)
- `kwargs...`: forwarded to `SNNModels.spatial_activity`
"""
function compute_spatial_map(;activity, baseline_activity, entries, time_indices, neurons, points, kwargs...)
    results = Dict{Symbol, Array{Float32, 3}}()
    isempty(entries) && return results
    _m = mean(baseline_activity, dims = 2)[:, 1]
    _s = std(baseline_activity,  dims = 2)[:, 1]
    xs, ys = neuron_coords(points, neurons)

    map(keys(entries) |> collect) do entry
        recording_keys = entries[entry]
        _activity = mean([activity[kk] for kk in recording_keys])
        _activity = clamp.((_activity .- _m) ./ (_s), -10, 10)
        _activity[isnan.(_activity)] .= 0.0
        results[entry], _, _ = SNNModels.spatial_activity(
                (xs, ys),
                _activity[neurons, :];
                kwargs...,
                T = time_indices,
            )
    end
    mean_act = mean(values(results))
    for key in keys(results)
        results[key] .-= mean_act
    end
    return results
end

export compute_spatial_map, neuron_coords
