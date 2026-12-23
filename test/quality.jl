using Test, CalciumSpike
using Aqua, JET

@testset "code quality" begin
    @testset "Aqua" begin
        Aqua.test_all(CalciumSpike)
    end
    @testset "JET" begin
        JET.test_package(CalciumSpike; target_modules = (CalciumSpike,))
    end
end
