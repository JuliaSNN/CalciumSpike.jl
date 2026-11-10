using Test, CalciumSpike
using CalciumSpike: ms, s, Hz
using Makie

@testset "Makie extension" begin
    @test Base.get_extension(CalciumSpike, :CalciumSpikeMakieExt) !== nothing

    fig = plot_correlation_heatmaps([1.0, 2.0, 4.0], [1.0, 10.0], rand(3, 2), rand(3, 2), rand(3, 2);
                                    x_label = "x", y_label = "y", subtitle = "test")
    @test fig isa Figure

    fig = Figure()
    ax = Axis(fig[1, 1])
    @test plot_spike_raster!(ax, [Float32[100, 900], Float32[400]], [Float32[120], Float32[]]) === ax

    fig = plot_comparison(CaModel(σ = 0.01), 10Hz, CaPostProcess())
    @test fig isa Figure

    maps = Dict(:a => rand(Float32, 5, 4, 2), :b => rand(Float32, 5, 4, 2))
    fig = spatial_map_plot!(Figure(), maps, [:a, :b], 1:5, 1:4; col_labels = ["t1", "t2"])
    @test fig isa Figure
end
