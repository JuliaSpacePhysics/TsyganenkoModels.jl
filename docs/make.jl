using TsyganenkoModels
using Documenter

DocMeta.setdocmeta!(TsyganenkoModels, :DocTestSetup, :(using TsyganenkoModels); recursive=true)

# Home is README.md with its quickstart evaluated
# Other blocks stay static: they install packages or download OMNI data.
let readme = read(joinpath(@__DIR__, "..", "README.md"), String)
    quickstart = r"(?<=\n)(## Quickstart\n[^`]*)```julia\n"
    occursin(quickstart, readme) || error("README.md has no quickstart block to evaluate")
    readme = replace(readme, quickstart => s"\1```@repl quickstart\n")
    write(joinpath(@__DIR__, "src", "index.md"), "```@meta\nEditURL = \"../../README.md\"\n```\n\n", readme)
end

makedocs(;
    modules=[TsyganenkoModels],
    authors="Beforerr <zzj956959688@gmail.com> and contributors",
    sitename="TsyganenkoModels.jl",
    format=Documenter.HTML(;
        canonical="https://JuliaSpacePhysics.github.io/TsyganenkoModels.jl",
        edit_link="main",
        assets=String[],
    ),
    pages=[
        "Home" => "index.md",
        "Validation" => "validation.md",
        "API" => "api.md",
    ],
)

deploydocs(;
    repo="github.com/JuliaSpacePhysics/TsyganenkoModels.jl",
    push_preview = true
)
