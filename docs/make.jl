using TsyganenkoModels
using JuliaSpacePhysicsDocs

build_docs(
    TsyganenkoModels;
    pages = [
        "Home" => "index.md",
        "Validation" => "validation.md",
        "API" => "api.md",
    ],
)
