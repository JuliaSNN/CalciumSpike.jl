using Test, Random, Statistics, CalciumSpike

@testset "spatial maps" begin
    pts = [0.05 0.05; 0.15 0.05; 0.05 0.15; 0.15 0.15]
    @test neuron_coords(pts, [1, 4]) == ([0.05, 0.15], [0.05, 0.15])
    @test neuron_coords([(0.05, 0.05), (0.15, 0.15)], [2]) == ([0.15], [0.15])

    @test neuron_coords(view(pts, :, 1:2), [1, 4]) == ([0.05, 0.15], [0.05, 0.15])     # any matrix type

    rng = Xoshiro(1)
    activity = Dict(:r1 => rand(rng, 4, 20), :r2 => rand(rng, 4, 20), :r3 => rand(rng, 4, 20))
    entries = Dict(:a => [:r1, :r2], :b => [:r3])
    maps = compute_spatial_map(; activity, baseline_activity = rand(rng, 4, 20), entries,
                               time_indices = [1:10, 11:20], neurons = 1:4, points = pts,
                               N = 2, grid_size = (x = [0, 0.2], y = [0, 0.2]))
    @test Set(keys(maps)) == Set([:a, :b])
    @test size(maps[:a]) == (2, 2, 2)
    @test maps[:a] ≈ -maps[:b]          # maps are relative to the mean over groups
    @test isempty(compute_spatial_map(; activity, baseline_activity = rand(4, 20),
                                      entries = Dict{Symbol, Vector{Symbol}}(), time_indices = [1:10],
                                      neurons = 1:4, points = pts, N = 2))
end
