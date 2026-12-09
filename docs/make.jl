using DifferentialGamesBaseSolvers
using Documenter

DocMeta.setdocmeta!(DifferentialGamesBaseSolvers, :DocTestSetup, :(using DifferentialGamesBaseSolvers); recursive=true)

makedocs(;
    modules=[DifferentialGamesBaseSolvers],
    authors="BennetOutland <bennet.outland@pm.me> and contributors",
    sitename="DifferentialGamesBaseSolvers.jl",
    format=Documenter.HTML(;
        canonical="https://JuliaDifferentialGames.github.io/DifferentialGamesBaseSolvers.jl",
        edit_link="main",
        assets=String[],
    ),
    pages=[
        "Home" => "index.md",
    ],
    # The API reference for this package lives in the DifferentialGames.jl umbrella
    # docs; this site is only a landing page (same setting as DifferentialGamesBase).
    checkdocs=:none,
)

deploydocs(;
    repo="github.com/JuliaDifferentialGames/DifferentialGamesBaseSolvers.jl",
    devbranch="main",
)
