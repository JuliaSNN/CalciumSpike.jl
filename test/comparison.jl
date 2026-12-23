using Test, Random, Statistics, CalciumSpike
using CalciumSpike: ms, s, Hz

# small, short simulations: these functions drive SNNModels Poisson populations
@testset "model comparison" begin
    pm = CaModel(σ = 0.01)
    pp = CaPostProcess()

    @testset "ca_fr_correlation" begin
        ρ = ca_fr_correlation(10Hz, pm, pp; sim_time = 5s, n_samples = 2)
        @test keys(ρ) == (:calcium, :double_exp, :cross)
        @test all(x -> -1 <= x <= 1, values(ρ))
        @test ρ.cross > 0.5
    end

    @testset "run_comparison" begin
        Random.seed!(1)                              # the Poisson input and the noise are random; seed 1 gives a typical correlation (0.80, threshold 0.5)
        res = run_comparison(pm, 10Hz, pp; sim_time = 5s)
        @test keys(res) == (:double_exp, :gcamp, :fr, :spikes)
        n = length(res.gcamp.signal)
        @test length(res.gcamp.dec) == n == length(res.double_exp.dec) == length(res.fr.signal)
        @test cor(res.gcamp.dec, res.double_exp.dec) > 0.5
        raw = run_comparison(pm, 10Hz; sim_time = 5s)
        @test raw.gcamp.dec === nothing
    end

    @testset "biophysical_calcium" begin
        b = biophysical_calcium(pm, 10Hz, pp; sim_time = 5s, N = 3, seed = 1)
        @test length(b.gcamp.dec) == 3 == length(b.spikes)
        @test all(length(x) == length(b.gcamp.r) for x in b.gcamp.dec)
        @test all(x -> 0 < x <= 1, b.gcamp.dec_corr)
        @test_throws ArgumentError biophysical_calcium(pm, 10Hz, pp; sim_time = 1s, N = 1, seed = 1.5)

        dec = reduce(vcat, permutedims.(b.gcamp.dec))
        ρ = evaluate_deconvolution(b.spikes, dec, b.gcamp.r)
        @test length(ρ) == 3
        @test all(isfinite, ρ)
    end

    @testset "isi_beta" begin
        cv = isi_beta(20Hz, 0; sim_time = 10s, N = 20)
        @test 0.7 < cv < 1.3            # Poisson-like firing
    end
end
