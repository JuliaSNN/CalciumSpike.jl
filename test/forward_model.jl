using Test, Random, CalciumSpike
using CalciumSpike: ms, s, Hz

@testset "forward model" begin
    @testset "units" begin
        @test ms == 1 && s == 1000 && Hz ≈ 1 / 1000
    end

    @testset "bin_spikes" begin
        counts = bin_spikes([0.5, 0.7, 2.2, 9.99, 10.0, -1.0], 1.0, (0.0, 10.0))
        @test length(counts) == 10
        @test counts[1] == 2 && counts[3] == 1 && counts[10] == 1
        @test sum(counts) == 4                      # 10.0 and -1.0 are outside [t0, t1)
        # non-integer number of bins: the partial last bin is dropped, no out-of-bounds write
        @test sum(bin_spikes([10.3], 1.0, (0.0, 10.4))) == 0
        @test bin_spikes(Float32[1.5], 1, (1, 3)) == [1, 0]
        @test bin_spikes(Float64[], 1.0, (0.0, 5.0)) == zeros(Int, 5)
        # a Float32 step is read as its decimal value: dt = 0.1f0 is exact at 24 h (spikes at 0.1 ms multiples + 0.03)
        for off in (0.0, 2.1e6, 8.64e7)
            ks = [0, 1, 7, 99, 1234, 5000, 9999]
            spikes = off .+ 0.1 .* ks .+ 0.03
            expected = zeros(Int, 10_000); expected[ks .+ 1] .= 1
            @test bin_spikes(spikes, 0.1f0, (off, off + 1000.0)) == expected
            @test bin_spikes(spikes, 0.1, (off, off + 1000.0)) == expected
        end
    end

    @testset "calcium_dynamics" begin
        p = CaModel(τ = 100ms)
        binned = zeros(Int, 500); binned[10] = 1
        c = calcium_dynamics(binned, p)
        @test eltype(c) == Float32
        @test all(iszero, c[1:10])
        @test c[11] ≈ 1
        @test c[111] ≈ exp(-100ms / p.τ) rtol = 1e-4   # one time constant later
        @test issorted(c[11:end]; rev = true)
    end

    @testset "indicator_dynamics" begin
        c = Float32.(range(0, 5; length = 50))
        p = CaModel(g = 0.2)                      # τr = 0, n = 1, c0 = 0
        @test indicator_dynamics(c, p) ≈ c ./ (1 .+ 0.2f0 .* c)
        hill = CaModel(n = 2, c0 = 0.5)
        @test indicator_dynamics(c, hill) ≈ (0.5f0 .+ c) .^ 2 .- 0.25f0
        # finite binding time: p lags behind f(c) and approaches it for a constant input
        slow = CaModel(τr = 20ms)
        step_c = vcat(zeros(Float32, 5), ones(Float32, 400))
        ps = indicator_dynamics(step_c, slow)
        @test ps[7] < 0.2
        @test ps[end] ≈ 1 atol = 1e-3
    end

    @testset "baseline_drift" begin
        @test baseline_drift(100, CaModel(F0 = 2.0)) == fill(2.0f0, 100)
        p = CaModel(η = 0.1)
        B = baseline_drift(1000, p; rng = Xoshiro(3))
        z = randn(Xoshiro(3), 1000)
        Bref = 1 .+ p.η * sqrt(p.dt) .* cumsum([0.0; z[2:end]])
        @test B ≈ Bref rtol = 1e-5                 # Brownian: cumulative sum of the increments
    end

    @testset "fluorescence" begin
        c = Float32[0, 1, 2, 3]
        B = fill(1.0f0, 4)
        p = CaModel(A = 0.1, g = 0.5)
        @test fluorescence(c, B, p) ≈ 1 .+ 0.1f0 .* c ./ (1 .+ 0.5f0 .* c)
        noisy = CaModel(σ = 0.1)
        @test fluorescence(c, B, noisy; rng = Xoshiro(1)) == fluorescence(c, B, noisy; rng = Xoshiro(1))
    end

    @testset "calcium_trace, one train" begin
        spikes = [500.0, 1500.0, 1520.0]
        tr = calcium_trace(spikes, 50Hz, (0s, 4s))            # default params
        @test keys(tr) == (:t, :F, :c, :B)
        @test step(tr.t) ≈ 20ms
        @test length(tr.t) == length(tr.F) == length(tr.c)
        @test length(tr.B) == 4001                            # start of the 4000 steps, and the end
        @test all(==(1), tr.F[tr.t .< 500])                   # no noise, flat before the first spike
        @test maximum(tr.F) > 1 + CaModel().A                 # two close spikes add up
        # any real spike-time type gives the same trace
        @test calcium_trace(Float32.(spikes), 50Hz, (0s, 4s)).F == tr.F
        @test calcium_trace([500, 1500, 1520], 50Hz, (0, 4000)).F ≈ tr.F
        @test calcium_trace(spikes, 0.05, (0.0, 4000.0)).F == tr.F
        # interval not starting at zero
        late = calcium_trace(spikes, 50Hz, (1s, 4s))
        @test first(late.t) == 1s && last(late.t) == 4s
        @test length(late.F) == length(late.t)
        @test_throws ArgumentError calcium_trace(spikes, 50Hz, (0s, 4s); seed = 1, rng = Xoshiro(1))
    end

    @testset "calcium_trace, population" begin
        trains = [[500.0, 1500.0], Float64[], [2000.0]]
        Fs, t = calcium_trace(trains, 50Hz, (0s, 4s); params = CaModel(σ = 0.01), seed = 3)
        @test length(Fs) == 3
        @test all(length(F) == length(t) for F in Fs)
        @test first(t) == 0 && last(t) == 4s
        Fs32, _ = calcium_trace([Float32.(x) for x in trains], 50Hz, (0s, 4s); params = CaModel(σ = 0.01), seed = 3)
        @test Fs32 == Fs
    end

    @testset "gcamp6_kernel" begin
        grid = 0:1ms:10s
        k = gcamp6_kernel(; interval = grid)
        @test eltype(k) == Float32
        @test sum(k) * step(grid) ≈ 1 rtol = 1e-4
        @test argmax(k) > 1                                     # rises, then decays
    end
end
