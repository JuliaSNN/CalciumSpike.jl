using Test, Random, Statistics, CalciumSpike

@testset "noise correction" begin
    @testset "split_mean" begin
        data = Float32[1 2 3 4 5 6 7; 10 20 30 40 50 60 70]
        @test split_mean(data, 3) == Float32[1.5 3.5 5.5; 15 35 55]   # last column dropped
        @test split_mean(data, 1) == Float32[4; 40;;]
    end

    @testset "generate_synthetic_data" begin
        d = generate_synthetic_data(6, 8, 4; num_signals = 3, seed = 1)
        @test size(d) == (6, 8, 4) && eltype(d) == Float32
        # classes sharing a signal have the same mean across trials, up to noise
        quiet = generate_synthetic_data(6, 50, 200; num_signals = 3, noise_level = 0.1, seed = 2)
        m = dropdims(sum(quiet; dims = 3); dims = 3) ./ 200
        @test maximum(abs, m[1, :] .- m[2, :]) < 0.05
        @test maximum(abs, m[1, :] .- m[3, :]) > 0.5
        # more signals than classes no longer divides by zero
        @test size(generate_synthetic_data(3, 5, 2; num_signals = 10, seed = 1)) == (3, 5, 2)
        @test all(iszero, generate_synthetic_data(2, 3, 2; num_signals = 0, noise_level = 0, seed = 1))
    end

    @testset "noise_correction" begin
        d = generate_synthetic_data(8, 40, 10; num_signals = 2, noise_level = 0.5, seed = 4)
        ρ = noise_correction(d; n_group = 2)
        # the type does not depend on the data: no pair is missing here
        @test ρ isa Matrix{Union{Missing, Float32}} && !any(ismissing, ρ)
        @test size(ρ) == (8, 8)
        @test ρ ≈ ρ'
        @test all(ρ[i, i] == 1 for i in 1:8)
        # units 1-4 share a signal, 5-8 another: within-group correlation is higher
        @test minimum(ρ[1:4, 1:4]) > maximum(abs, ρ[1:4, 5:8])
    end

    @testset "units without a repeatable response" begin
        # independent pure noise: the reliabilities are around 0, half of them negative
        for i in 1:200
            d = randn(Xoshiro(i), Float32, 2, 20, 10)
            blocks = [split_mean(d[u, :, :], 5) for u in 1:2]
            pairs = [(a, b) for a in 1:5 for b in 1:5 if a != b]
            reliability = [mean(cor(x[:, a], x[:, b]) for (a, b) in pairs) for x in blocks]
            raw = mean(cor(blocks[1][:, a], blocks[2][:, b]) for a in 1:5 for b in 1:5)
            ρ = noise_correction(d; n_group = 5)[1, 2]
            if minimum(reliability) <= 0 || sqrt(prod(reliability)) < 0.05
                @test ismissing(ρ)
            else
                @test ρ ≈ raw / sqrt(prod(reliability)) rtol = 1e-3
            end
        end
        # a unit with constant activity has no reliability
        d = generate_synthetic_data(3, 40, 10; num_signals = 1, noise_level = 0.5, seed = 4)
        d[2, :, :] .= 1
        ρ = noise_correction(d; n_group = 2)
        @test all(ismissing, (ρ[2, 1], ρ[1, 2], ρ[2, 3], ρ[3, 2]))
        @test all(ρ[i, i] == 1 for i in 1:3)
        @test ρ[1, 3] > 0.9
    end

    @testset "corrected value of a known correlation" begin
        # two signals with correlation 0.6, noise twice as large as the signal: the raw correlation
        # of the blocks is attenuated, the corrected one is 0.6
        rng = Xoshiro(1)
        a, z = randn(rng, 2000), randn(rng, 2000)
        signals = (a, 0.6a + 0.8z)
        d = Float32[signals[u][i] + 2randn(rng) for u in 1:2, i in 1:2000, _ in 1:10]
        @test noise_correction(d; n_group = 5)[1, 2] ≈ 0.6 atol = 0.05
    end

    @testset "number of groups" begin
        d = randn(Xoshiro(1), Float32, 3, 50, 10)
        @test_throws ArgumentError noise_correction(d; n_group = 1)
        @test_throws ArgumentError noise_correction(d; n_group = 11)
    end
end
