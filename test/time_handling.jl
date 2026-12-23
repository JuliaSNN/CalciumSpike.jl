# Time handling: spike times and time axes far from 0 (0 s, 600 s, 2100 s, 24 h).
# The windows are placed far from 0 by shifting the times, without running a simulation.
using Test, Random, CalciumSpike
using CalciumSpike: ms, s, Hz

const OFFSETS_S = (0.0, 600.0, 2100.0, 86400.0)

@testset "time handling" begin
    @testset "bin_spikes at $(off_s) s" for off_s in OFFSETS_S
        off = off_s * 1000
        rng = MersenneTwister(1)
        k = rand(rng, 0:99_999, 20_000)              # spike at off + k/100 ms (0.01 ms grid)
        times = off .+ k ./ 100
        expected = zeros(Int, 1000)                  # exact bin: integer division, 1 ms bins
        for kk in k
            expected[kk ÷ 100 + 1] += 1
        end
        @test bin_spikes(times, 1.0, (off, off + 1000.0)) == expected
        # Float32 input is accepted; it can only be as exact as its own rounding
        counts32 = bin_spikes(Float32.(times), 1.0, (off, off + 1000.0))
        off_s <= 600 && @test sum(abs.(counts32 .- expected)) <= 0.05 * length(k)
    end

    @testset "bin_spikes with a partial last bin" begin
        # (t1 - t0) / dt not an integer: no out-of-bounds write, whatever the offset
        for off in (0.0, 2.1e6, 8.64e7), t1 in (10.3, 10.4, 10.49, 10.5, 10.6)
            counts = bin_spikes([off + 10.45, off + 10.3, off + 0.2], 1.0, (off, off + t1))
            @test length(counts) == round(Int, t1)
            @test counts[1] == 1
        end
    end

    @testset "calcium_trace without params" begin
        # the default is CaModel(); it used to refer to an undefined name
        spikes = [500.0, 2000.25, 7000.5]
        @test calcium_trace(spikes, 50Hz, (0.0, 10_000.0)).F ≈
              calcium_trace(spikes, 50Hz, (0.0, 10_000.0); params = CaModel()).F
        Fs, t = calcium_trace([spikes, spikes .+ 1], 50Hz, (0.0, 10_000.0))
        @test length(Fs) == 2 && length(Fs[1]) == length(t)
    end

    @testset "calcium_trace accepts Float64 and Float32 spike times" begin
        params = CaModel()
        spikes64 = [500.0, 2000.25, 7000.5]
        trace64 = calcium_trace(spikes64, 50Hz, (0.0, 10_000.0); params)
        trace32 = calcium_trace(Float32.(spikes64), 50Hz, (0.0f0, 10_000.0f0); params)
        @test trace64.F ≈ trace32.F
        trains = calcium_trace([spikes64, spikes64 .+ 1], 50Hz, (0.0, 10_000.0); params)
        @test length(trains[1]) == 2 && length(trains[1][1]) == length(trains[2])
    end

    @testset "calcium_trace transient at $(off_s) s" for off_s in OFFSETS_S
        off = off_s * 1000
        spike = off + 3000.25
        tr = calcium_trace([spike], 50Hz, (off, off + 8000.0); params = CaModel(τ = 0.8s, A = 0.05))
        # the peak is the first output sample after the spike (the model integrates one bin later)
        @test 0 < tr.t[argmax(tr.F)] - spike <= 25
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

    @testset "deconvolve_df_f with mixed real types" begin
        F = Float32[0, 1, 0.5]
        @test deconvolve_df_f(F, 0.05f0, 2000, 0.2) ≈ deconvolve_df_f(F, 0.05, 2000.0, 0.2f0)
        @test eltype(deconvolve_df_f(F, 1//20, 2000f0, 1)) == Float32
    end
end
