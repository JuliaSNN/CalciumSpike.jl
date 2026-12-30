using Test, Random, Statistics, CalciumSpike
using CalciumSpike: ms, s, Hz

@testset "post-processing" begin
    @testset "delta_f_over_f" begin
        t = 0:20.0:10_000
        F = fill(2.0, length(t))
        dff, t2 = delta_f_over_f(t, F)
        @test t2 === t
        @test eltype(dff) == Float32
        @test all(iszero, dff)
        F[200:210] .= 3.0                      # short transient: baseline stays at 2
        dff, _ = delta_f_over_f(t, F)
        @test dff[205] ≈ 0.5
        dffs, _ = delta_f_over_f(t, [F, 2F])
        @test dffs[1] ≈ dffs[2]
    end

    @testset "known baseline" begin
        # tonic firing: with the true F0 the deconvolution returns the rate, with the estimated one less
        spikes = collect(50.0:200:60_000)                         # 5 spikes/s, regular
        tr = calcium_trace(spikes, 50Hz, (0s, 60s); params = CaModel(τ = 0.8s, A = 0.05, F0 = 3))
        pp = CaPostProcess(τ = 0.8s, A = 0.05)
        rate(dff) = sum(calcium_postprocess(dff, tr.t, pp)) / length(tr.t) / Hz
        @test rate(delta_f_over_f(tr.t, tr.F; F0 = 3)[1]) ≈ 5 rtol = 0.02
        @test rate(delta_f_over_f(tr.t, tr.F)[1]) < 2.5
        # one value, or one value per trace
        both, _ = delta_f_over_f(tr.t, [tr.F, 2tr.F]; F0 = [3, 6])
        @test both[1] ≈ both[2]
        @test delta_f_over_f(tr.t, [tr.F]; F0 = 3)[1][1] == both[1]
        # the correlation with any other signal does not depend on the baseline
        x = randn(Xoshiro(1), length(tr.t))
        @test cor(delta_f_over_f(tr.t, tr.F)[1], x) ≈ cor(both[1], x) atol = 1e-4
        for F0 in (0, -1, NaN)
            @test_throws ArgumentError delta_f_over_f(tr.t, tr.F; F0)
        end
        @test_throws DimensionMismatch delta_f_over_f(tr.t, [tr.F, tr.F]; F0 = [1])
        @test_throws DimensionMismatch delta_f_over_f(tr.t, tr.F[1:end-1])
    end

    @testset "deconvolve_df_f" begin
        # exponential decay with time constant τ deconvolves to (almost) zero
        τ = 500.0; dt = 20.0
        tt = 0:dt:5000
        F = exp.(-tt ./ τ)
        r = deconvolve_df_f(F, 1 / dt, τ, 1.0)
        @test maximum(abs, r[1:end-1]) < 0.05 * maximum(F) / τ * 10
        # forward difference, zero-padded last sample, scaled by 1/A
        @test deconvolve_df_f([0.0, 1.0, 1.0], 1.0, 1.0, 0.5) == [2.0, 2.0, 2.0]
        # mixed argument types: converted to the float type of F
        r32 = deconvolve_df_f(Float32[0, 1, 0.5], 0.05, 2000, 0.2)
        @test eltype(r32) == Float32
        @test r32 ≈ deconvolve_df_f([0.0, 1.0, 0.5], 0.05, 2000.0, 0.2)
        @test eltype(deconvolve_df_f([0, 1, 2], 1, 2)) == Float64
    end

    @testset "calcium_postprocess" begin
        pp = CaPostProcess(τ = 0.8s, A = 0.05, σsmooth = 100ms)
        t = 0f0:20f0:10_000f0
        x = Float32.(sin.(t ./ 300) .+ 1)
        dec = calcium_postprocess(x, t, pp)
        expected = gaussian_smooth(t, deconvolve_df_f(x, 1 / step(t), pp.τ, pp.A), pp.σsmooth; skewed = pp.skewed)
        @test dec ≈ expected
        @test length(dec) == length(x)
        @test calcium_postprocess(Float64.(x), collect(Float64, t), pp) ≈ dec rtol = 1e-4
        @test calcium_postprocess([x, 2x], t, pp)[2] ≈ 2dec
        causal = calcium_postprocess(x, t, CaPostProcess(skewed = :left))
        @test length(causal) == length(x)
    end

    @testset "forward model to deconvolution" begin
        # one isolated spike: the deconvolved activity peaks near the spike time
        model = CaModel(τ = 0.8s, A = 0.05)
        tr = calcium_trace([3000.0], 50Hz, (0s, 8s); params = model)
        dff, t = delta_f_over_f(tr.t, tr.F)
        dec = calcium_postprocess(dff, t, CaPostProcess(τ = model.τ, A = model.A, σsmooth = 50ms))
        @test abs(t[argmax(dec)] - 3000) <= 60
        # Float32 traces end to end
        tr32 = calcium_trace(Float32[3000], 50Hz, (0s, 8s); params = model)
        dff32, t32 = delta_f_over_f(tr32.t, Float32.(tr32.F))
        @test eltype(calcium_postprocess(dff32, t32, CaPostProcess())) == Float32
    end
end
