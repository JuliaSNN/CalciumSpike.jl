# Run the Julia code blocks of README.md and docs/src/*.md.
#
# Every fenced block whose info string starts with `julia` is run, except blocks
# marked `julia norun` (installation lines, MATLAB examples). The blocks of one
# file are concatenated in order, written to a fresh temporary folder and run
# there in a new module, so a page is tested the way a reader would run it.
using Test

const ROOT = dirname(@__DIR__)
const DOC_FILES = [joinpath(ROOT, "README.md");
                   sort(filter(endswith(".md"), readdir(joinpath(ROOT, "docs", "src"); join = true)))]

function julia_blocks(path)
    blocks = String[]
    lines = readlines(path)
    i = 1
    while i <= length(lines)
        open_fence = match(r"^\s*(`{3,})\s*(.*?)\s*$", lines[i])
        if open_fence === nothing
            i += 1
            continue
        end
        fence, info = open_fence.captures[1], split(open_fence.captures[2])
        j = i + 1
        while j <= length(lines) && match(Regex("^\\s*`{$(length(fence)),}\\s*\$"), lines[j]) === nothing
            j += 1
        end
        if !isempty(info) && first(info) == "julia" && !("norun" in info)
            push!(blocks, join(lines[i+1:j-1], "\n"))
        end
        i = j + 1
    end
    return blocks
end

function run_in_sandbox(name, code)
    sandbox = mktempdir()
    script = joinpath(sandbox, name * ".jl")
    write(script, code)
    cd(sandbox) do
        Base.include(Module(Symbol("Example_", name)), script)
    end
    return true
end

@testset "documentation examples" begin
    counts = Dict(basename(f) => length(julia_blocks(f)) for f in DOC_FILES)
    # the pages with the usage examples must keep at least one tested block
    @test counts["README.md"] >= 1
    @test counts["index.md"] >= 1
    for file in DOC_FILES
        blocks = julia_blocks(file)
        isempty(blocks) && continue
        name = replace(relpath(file, ROOT), r"[^A-Za-z0-9]" => "_")
        @testset "$(relpath(file, ROOT)) ($(length(blocks)) blocks)" begin
            @test run_in_sandbox(name, join(blocks, "\n\n"))
        end
    end
end
