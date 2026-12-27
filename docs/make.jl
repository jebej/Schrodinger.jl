using Documenter, DocumenterCodeBlocks, Schrodinger, LinearAlgebra, SparseArrays, PyPlot

DocMeta.setdocmeta!(Schrodinger, :DocTestSetup, :(using Schrodinger, LinearAlgebra, SparseArrays); recursive = true)

makedocs(
    sitename = "Schrodinger.jl",
    authors = "Jérémy Béjanin",
    modules = [Schrodinger],
    format = Documenter.HTML(edit_link = "master"),
    linkcheck = true,
    warnonly = [:missing_docs, :cross_references, :linkcheck, :doctest],
    plugins = [
        CodeBlocks(),
    ],
    pages = [
        "Home" => "index.md",
        "Manual" => [
            "man/gettingstarted.md",
            "man/quantumobjects.md",
            "man/working.md",
            "man/dynamics.md",
        ],
        "Examples" => [
            "examples/driven_TLS.md",
            "examples/DRAG.md",
        ],
        "API" => [
            "api/quobj.md",
            "api/states.md",
            "api/operators.md",
            "api/functions.md",
        ],
    ],
)

deploydocs(
    repo = "github.com/jebej/Schrodinger.jl.git",
    devbranch = "master",
)
