using Test

# each file runs in its own module, so global names do not leak between files
function run_testfile(file)
    m = Module(Symbol("Test_", splitext(file)[1]))
    Base.include(m, joinpath(@__DIR__, file))
    return nothing
end

@testset "CalciumSpike" begin
    run_testfile("forward_model.jl")
    run_testfile("seed.jl")
    run_testfile("time_handling.jl")
    run_testfile("noise_and_time_axis.jl")
    run_testfile("postprocessing.jl")
    run_testfile("noise_correction.jl")
    run_testfile("comparison.jl")
    run_testfile("spatial_map.jl")
    run_testfile("makie_ext.jl")
    run_testfile("doc_examples.jl")
    run_testfile("quality.jl")
    run_testfile("matlab_ext.jl")          # last: it defines the methods of the MATLAB extension
end
