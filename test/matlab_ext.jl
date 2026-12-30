# The MATLAB extension with a stand-in for MATLAB.jl: `mat"..."` records the command and the Julia values
# given to it, and returns fixed estimates. It tests which values reach MATLAB, not the MATLAB code.
using Test, CalciumSpike

module FakeMATLAB
    export @mat_str
    const calls = Vector{Tuple{String, Dict{Symbol, Any}}}()
    const outputs = Dict{Symbol, Any}(
        :aest => 0.07, :tauest => 0.9, :sigmaest => 0.01, :param => Dict("a" => 0.07), :pcal => Dict("dt" => 0.02),
        :spikest => reshape(Any[[0.1 0.2], [0.3 0.4]], 1, 2), :fit => Any[[1.0], [2.0]], :drift => Any[[1.0], [2.0]])
    macro mat_str(code)
        names = unique(Symbol(m[1]) for m in eachmatch(r"\$([\p{L}_][\p{L}\d_]*)", code))
        values = [:(given[$(QuoteNode(n))] = $(esc(n))) for n in names]
        results = [:($(esc(n)) = outputs[$(QuoteNode(n))]) for n in names if haskey(outputs, n)]
        return quote
            given = Dict{Symbol, Any}()
            $(values...)
            push!(calls, ($code, given))
            $(results...)
            nothing
        end
    end
end

# the extension module, with `using MATLAB` replaced
use_fake(ex) = ex == :(using MATLAB) ? :(using ..FakeMATLAB) : ex isa Expr ? Expr(ex.head, map(use_fake, ex.args)...) : ex
Base.include(use_fake, @__MODULE__, joinpath(pkgdir(CalciumSpike), "ext", "CalciumSpikeMATLABExt.jl"))

last_call(text) = FakeMATLAB.calls[findlast(c -> occursin(text, c[1]), FakeMATLAB.calls)]
quiet(f) = Base.CoreLogging.with_logger(f, Base.CoreLogging.NullLogger())

@testset "MATLAB extension, values given to MATLAB" begin
    traces = [rand(100), rand(100)]
    quiet(() -> MLspike_estimate(traces; dt = 0.033, saturation = 0.05, drift_parameter = 0.02))
    code, given = last_call("spk_autocalibration")
    @test given[:dt] == 0.033 && given[:saturation] == 0.05
    @test occursin("pax.saturation = \$saturation", code)
    code, given = last_call("tps_mlspikes")
    @test given[:dt] == 0.033 && given[:saturation] == 0.05 && given[:drift_parameter] == 0.02
    @test given[:tau] == 0.9 && given[:a] == 0.07 && given[:sigma] == 0.01

    # the parameters of the argument are used, not the variable left in the MATLAB workspace
    mine = Dict("a" => 0.3)
    result = quiet(() -> spike_estimate(traces, mine))
    code, given = last_call("spk_est(")
    @test given[:par] === mine
    @test occursin("spk_est(\$calcium_mat, \$par)", code)
    @test result.spikest ≈ [[100, 200], [300, 400]]              # from seconds to ms

    @test_throws MethodError MLSpike_params(; sigma = 0.1)
    quiet(() -> MLSpike_params(; dt = 0.05))
    @test last_call("spk_calcium('par')")[2][:dt] == 0.05
end
