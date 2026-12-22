# Tests of the time handling of CalciumSpike: spike times and time axes far from 0.
# The windows are placed at 0 s, 600 s, 2100 s (above 2^21 ms, where Float32 is coarser than
# 0.25 ms) and 24 h, without running a simulation, by shifting the times.
using CalciumSpike
using SNNModels
using Random
using Test
SNNModels.@load_units

const OFFSETS_S = (0.0, 600.0, 2100.0, 86400.0)

@testset "CalciumSpike times" begin
    @testset "bin_spikes at $(off_s) s" for off_s in OFFSETS_S
        off = off_s * 1000
        rng = MersenneTwister(1)
        k = rand(rng, 0:99_999, 20_000)              # spike at off + k/100 ms (0.01 ms grid)
        times = off .+ k ./ 100
        expected = zeros(Int, 1000)                  # exact bin: integer division, 1 ms bins
        for kk in k
            expected[kk ÷ 100 + 1] += 1
        end
        counts = CalciumSpike.bin_spikes(times, 1.0, (off, off + 1000.0))
        @test counts == expected
        # Float32 input is accepted; it can only be as exact as its own rounding
        counts32 = CalciumSpike.bin_spikes(Float32.(times), 1.0, (off, off + 1000.0))
        off_s <= 600 && @test sum(abs.(counts32 .- expected)) <= 0.05 * length(k)
    end

    @testset "calcium_trace accepts Float64 spike times" begin
        params = CaModel()
        spikes64 = [500.0, 2000.25, 7000.5]
        trace64 = calcium_trace(spikes64, 50Hz, (0.0, 10_000.0); params)
        trace32 = calcium_trace(Float32.(spikes64), 50Hz, (0.0f0, 10_000.0f0); params)
        @test trace64.F ≈ trace32.F
        trains = calcium_trace([spikes64, spikes64 .+ 1], 50Hz, (0.0, 10_000.0); params)
        @test length(trains[1]) == 2 && length(trains[1][1]) == length(trains[2])
    end

    @testset "time axis at $(off_s) s" for off_s in OFFSETS_S
        n = 1500
        step_ms = 100 / 3                              # 30 Hz imaging: 33.33 ms, not a Float32 multiple
        t64 = off_s * 1000 .+ step_ms .* (0:(n - 1))
        t32 = Float32.(t64)                            # the axis of a Float32 record
        fluo = 1 .+ 0.2 .* sin.(2π .* (0:(n - 1)) ./ 90)
        post = CaPostProcess()

        reference = calcium_postprocess(fluo, collect(t64), post)
        dec32 = calcium_postprocess(fluo, t32, post)
        @test length(dec32) == n
        # the frame rate behind the deconvolution is the mean step of the axis: within the rounding
        # of the Float32 axis, 1e-3 of a step (the spacing of Float32 at 24 h is 8 ms)
        @test isapprox(dec32, reference; rtol = 5e-3, atol = 5e-3 * maximum(abs, reference))
        @test CalciumSpike._sample_step(t32) ≈ step_ms rtol = 1e-3

        dff32, _ = delta_f_over_f(t32, fluo)
        dff64, _ = delta_f_over_f(collect(t64), fluo)
        @test dff32 ≈ dff64
    end

    @testset "_sample_step" begin
        @test CalciumSpike._sample_step(0:20.0:100) == 20.0
        @test_throws ArgumentError CalciumSpike._sample_step([1.0])
    end
end
