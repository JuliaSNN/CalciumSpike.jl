# Measurement noise and time axis of the forward model, against values known without the model.
using Test, Random, Statistics, CalciumSpike
using CalciumSpike: ms, s, Hz

# fluorescence of one isolated spike, solved by hand (g = 0, τr = 0, F0 = 1)
exact_fluorescence(t, spike, m) = t < spike ? 1.0 : 1 + m.A * exp(-(t - spike) / m.τ)
first_response(F, t; threshold) = t[findfirst(>(threshold), F)]

@testset "measurement noise" begin
    σ = 0.02
    model = CaModel(σ = σ)

    @testset "sd σ at every sample, $(1000rate) Hz" for rate in (50Hz, 30Hz, 7Hz)
        Fs, t = calcium_trace([Float64[] for _ in 1:40], rate, (0s, 600s); params = model, seed = 1)
        one = calcium_trace(Float64[], rate, (0s, 600s); params = model, seed = 1)
        L = length(t)
        # relative sampling error of a standard deviation over m samples: 1 / sqrt(2m)
        for range in (1:L÷20, L÷2-L÷40:L÷2+L÷40, L-L÷20:L)
            x = reduce(vcat, [F[range] for F in Fs]) .- 1
            @test std(x) ≈ σ rtol = 4 / sqrt(2length(x))
        end
        @test std(one.F) ≈ σ rtol = 4 / sqrt(2L)
        # white: neighbouring samples are uncorrelated
        @test abs(mean(cor(F[1:end-1], F[2:end]) for F in Fs)) < 4 / sqrt(40L)
        @test abs(cor(Fs[1], Fs[2])) < 4 / sqrt(L)
    end

    @testset "neuron k does not depend on the later neurons" begin
        noisy = CaModel(σ = σ, η = 1e-3)
        trains = [collect(100.0k:700:9000) for k in 1:5]
        all5, _ = calcium_trace(trains, 30Hz, (0s, 10s); params = noisy, seed = 3)
        first2, _ = calcium_trace(trains[1:2], 30Hz, (0s, 10s); params = noisy, seed = 3)
        @test first2 == all5[1:2]
        # the first neuron of a population is the single train with the same seed
        @test calcium_trace(trains[1], 30Hz, (0s, 10s); params = noisy, seed = 3).F == all5[1]
    end
end

@testset "time axis" begin
    @testset "single and population method, dt = $dt, $(1000rate) Hz" for dt in (0.1, 1.0, 5.0, 20.0), rate in (50Hz, 30Hz)
        spike = 1000.0
        m = CaModel(τ = 800, A = 1, dt = dt)
        one = calcium_trace([spike], rate, (0.0, 3000.0); params = m)
        Fs, t = calcium_trace([[spike], [spike + 500]], rate, (0.0, 3000.0); params = m)
        @test collect(one.t) == collect(t)
        @test one.F == Fs[1]
        @test first(t) == 0
        @test length(t) == floor(Int, 3000 * 1000rate / 1000 + 1e-3) + 1
        # the response starts at the first frame after the spike, up to one step of the model
        @test 0 <= first_response(one.F, one.t; threshold = 1.001) - spike <= 1 / rate + dt
        # every frame has the value the model has at its label: a spike acts at the end of its step,
        # so the error is at most the decay over one step
        after = findall(>(spike + dt), t)
        @test maximum(abs(one.F[k] - exact_fluorescence(t[k], spike, m)) for k in after) <= 1.05 * dt / 800
        @test all(==(1), one.F[t .<= spike])
    end

    @testset "last frame at the end of the interval" begin
        tr = calcium_trace([1500.0], 50Hz, (1s, 4s))
        @test first(tr.t) == 1000 && last(tr.t) == 4000
        @test tr.F[end] ≈ exact_fluorescence(4000, 1500, CaModel()) rtol = 1e-4
        # frames that do not divide the interval
        @test last(calcium_trace([1500.0], 30Hz, (0, 5010)).t) ≈ 5000 rtol = 1e-6
    end
end

@testset "rate and fluorescence at the same times" begin
    # N neurons at a low rate, noiseless: compare with the exact sum of exponentials at the labels
    m = CaModel(τ = 800, A = 0.05)
    exact(spikes, t) = 1 + m.A * sum(exp(-(t - x) / m.τ) for x in spikes if x < t; init = 0.0)
    Random.seed!(1)
    r = biophysical_calcium(m, 5Hz, CaPostProcess(τ = 800, A = 0.05); sim_time = 10s, N = 5)
    @test r.gcamp.t == r.gcamp.r == r.fr.r
    # a spike acts up to dt = 1 ms late; an axis one frame off gives an error of about 0.05
    @test maximum(abs(r.gcamp.fluo[n][k] - exact(r.spikes[n], t)) for n in 1:5 for (k, t) in enumerate(r.gcamp.t)
                  if all(x -> abs(x - t) > 1, r.spikes[n])) < 1e-3
    # the rate returned next to it is the rate at the same labels
    rate, _ = CalciumSpike.firing_rate(r.spikes, r.gcamp.t; interpolate = false)
    @test r.fr.signal ≈ rate
    one = run_comparison(m, 5Hz; sim_time = 5s)
    @test one.gcamp.t == one.double_exp.t == one.fr.r

    @testset "frame rates that do not divide the duration" begin
        for (sr, T) in ((50Hz, 5000.0), (30Hz, 5010.0), (29.97Hz, 5000.0), (7Hz, 5010.0))
            ρ = ca_fr_correlation(10Hz, CaModel(), CaPostProcess(); sim_time = T, sr, n_samples = 2)
            @test all(isfinite, values(ρ))
            b = biophysical_calcium(CaModel(), 10Hz, CaPostProcess(); sim_time = T, sr, N = 2)
            @test all(length(x) == length(b.gcamp.t) for x in b.gcamp.dec)
            @test length(run_comparison(CaModel(), 10Hz, CaPostProcess(); sim_time = T, sr).gcamp.dec) == length(b.gcamp.t)
        end
    end
end

@testset "spikes on the edges of the bins" begin
    # spikes of a simulation with dt = 0.1 ms: one spike in each bin
    ks = 0:9999
    for t0 in (0.0, 600e3, 8.64e7)
        @test all(==(1), bin_spikes(t0 .+ ks ./ 10, 0.1, (t0, t0 + 1000)))
        @test all(==(1), bin_spikes(t0 .+ 0.1 .* ks, 0.1f0, (t0, t0 + 1000)))
    end
    @test all(==(1), bin_spikes(Float32.((0:999) ./ 10), 0.1f0, (0.0, 100.0)))
    # a spike on the start of the interval up to rounding is in the first bin, never before it
    for t0 in (600e3, 8.64e7), below in 0:20
        spike = t0 - below * eps(t0)
        @test bin_spikes([spike], 0.1, (t0, t0 + 1)) in ([1; zeros(Int, 9)], zeros(Int, 10))
    end
    # inside the bins nothing moves
    @test bin_spikes([0.0999, 0.1001, 0.15], 0.1, (0.0, 0.3)) == [1, 2, 0]
    @test bin_spikes([0.3], 0.1, (0.0, 0.3)) == [0, 0, 0]
end

@testset "units and keywords" begin
    pp = CaPostProcess()
    # rates are in kHz: a plain number of Hz is refused
    @test_throws "10Hz" biophysical_calcium(CaModel(), 10; sim_time = 1s, N = 2)
    @test_throws ArgumentError run_comparison(CaModel(), 10; sim_time = 1s)
    @test_throws ArgumentError ca_fr_correlation(10, CaModel(), pp; sim_time = 1s)
    @test_throws ArgumentError isi_beta(10, 0; sim_time = 1s)
    @test_throws ArgumentError isi_beta(-1Hz, 0; sim_time = 1s)
    @test_throws ArgumentError calcium_trace([1.0], 50, (0s, 1s))
    @test_throws ArgumentError calcium_trace([[1.0]], 50, (0s, 1s))
    # the rate asked for is the rate obtained: 100 neurons, 10 s at 10 Hz give 10000 ± 100 spikes
    Random.seed!(2)
    r = biophysical_calcium(CaModel(), 10Hz; sim_time = 10s, N = 100)
    @test sum(length, r.spikes) ≈ 10_000 rtol = 0.1
    # no deconvolution asked for: nothing is returned
    @test r.gcamp.dec === nothing && r.gcamp.dec_corr === nothing

    spikes = [sort(rand(Xoshiro(i), 100) .* 10000) for i in 1:3]
    dec, t = rand(Xoshiro(1), 3, 500), 20:20.0:10000
    @test_throws MethodError evaluate_deconvolution(spikes, dec, t; no_such_option = 1)
    @test evaluate_deconvolution(spikes, dec, t; τ = 25ms) != evaluate_deconvolution(spikes, dec, t)
end
