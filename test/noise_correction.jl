using Test, Random, CalciumSpike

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
        @test size(ρ) == (8, 8)
        @test ρ ≈ ρ'
        @test all(ρ[i, i] == 1 for i in 1:8)
        # units 1-4 share a signal, 5-8 another: within-group correlation is higher
        @test minimum(ρ[1:4, 1:4]) > maximum(abs, ρ[1:4, 5:8])
    end
end
