using Documenter, CalciumSpike

pages = [
    "Home"             => "index.md",
    "Forward Model"    => "forward_model.md",
    "Post-Processing"  => "postprocessing.md",
    "Model Comparison" => "comparison.md",
    "Noise Correction" => "noise_correction.md",
    "MLSpike"          => "mlspike.md",
    "Visualization"    => "visualization.md",
    "Other functions"  => "api.md",
]

makedocs(
    sitename = "CalciumSpike.jl",
    authors  = "Alessio Quaresima",
    modules  = [CalciumSpike],
    repo     = Remotes.GitHub("JuliaSNN", "CalciumSpike.jl"),
    doctest  = true,
    format   = Documenter.HTML(prettyurls = get(ENV, "CI", nothing) == "true",
                               edit_link = "main",
                               canonical = "https://juliasnn.github.io/CalciumSpike.jl/stable/"),
    pages    = pages,
)

deploydocs(repo = "github.com/JuliaSNN/CalciumSpike.jl.git", devbranch = "main", push_preview = false)
