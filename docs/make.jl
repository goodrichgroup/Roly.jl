using Documenter
using Roly

makedocs(; sitename="Roly.jl",
         modules=[Roly],
         pages=["Home" => "index.md",
                "Getting started" => "workflow.md",
                "Tilings" => "tilings.md",
                "Particle species" => "species.md",
                "API reference" => "api.md",
                "Developer documentation" => ["Overview" => "dev/index.md",
                                              "Graph encodings and symmetry" => "dev/encoding.md",
                                              "Orientation and twists" => "dev/orientation.md",
                                              "Bounded and unbounded rules" => "dev/growth.md",
                                              "Saving and loading" => "dev/io.md",
                                              "Internal API" => "dev/api.md"]],
         format=Documenter.HTML(; prettyurls=get(ENV, "CI", nothing) == "true"),
         checkdocs=:none)

deploydocs(; repo="github.com/goodrichgroup/Roly.jl.git",
           devbranch="main",
           push_preview=true)
