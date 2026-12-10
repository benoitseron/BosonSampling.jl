using Documenter, BosonSampling

ENV["GKSwstype"] = "100" # GR draws plots without a display

DocMeta.setdocmeta!(BosonSampling, :DocTestSetup, :(using BosonSampling); recursive=true)

makedocs(
    source = "./src/",
    sitename = "BosonSampling.jl",
    repo = Remotes.GitHub("benoitseron", "BosonSampling.jl"),
    modules = [BosonSampling],
    authors = "Benoit Seron, Antoine Restivo",
    format = Documenter.HTML(prettyurls=false, sidebar_sitename=false, edit_link="main"),
    doctest = false,
    pages = [
        "Home" => "index.md",
        "Conventions" => "conventions.md",
        "Tutorials" => Any[
                "Installation" => "tutorial/installation.md",
                "Basic usage" => "tutorial/basic_usage.md",
                "Implementing new models" => "tutorial/user_defined_models.md",
                "Samplers" => "tutorial/boson_samplers.md",
                "Loss" => "tutorial/loss.md",
                "Partitions" => "tutorial/partitions.md",
                "Bunching" => "tutorial/bunching.md",
                "Certification" => "tutorial/certification.md",
                "Gram-matrix tomography" => "tutorial/gram_tomography.md",
                "Optimization" => "tutorial/optimization.md",
                "Counting statistics" => "tutorial/compute_distr.md",
                "Circuits" => "tutorial/circuits.md",
                "Loops" => "tutorial/loops.md",
                "Permanent conjectures" => "tutorial/permanent_conjectures.md",
                "Python API" => "tutorial/python_API.md"],
        "Benchmarks" => "benchmarks/bench.md",
        "API" => Any[
            "Types" => Any[
                "Mode occupations" => "types/mode_occupation.md",
                "Inputs" => "types/input.md",
                "Sources and distinguishability" => "types/sources.md",
                "Events" => "types/events.md",
                "Interferometers" => "types/interferometers.md",
                "Circuits and loss" => "types/circuits.md",
                "Loops" => "types/loops.md",
                "Measurements" => "types/measurements.md",
                "Partitions" => "types/partitions.md",
                "Type utilities" => "types/type_functions.md"],
            "Functions" => Any[
                "Certification" => "functions/bayesian.md",
                "Bunching" => "functions/bunching.md",
                "Distributions" => "functions/distributions.md",
                "Experimental data" => "functions/experiments.md",
                "Gaussian states" => "functions/gaussian.md",
                "Gram-matrix tomography" => "functions/gram_tomography.md",
                "Partitions" => "functions/partitions.md",
                "Permanents" => "functions/permanents.md",
                "Permanent conjectures" => "functions/permanent_conjectures.md",
                "Tools" => "functions/proba_tools.md",
                "Samplers" => "functions/samplers.md",
                "Scattering" => "functions/scattering.md",
                "Special matrices" => "functions/special_matrices.md",
                "Visualization" => "functions/visualize.md"]
                ]
    ]
)

deploydocs(
    repo = "github.com/benoitseron/BosonSampling.jl.git",
    target = "build",
    branch = "gh-pages",
    versions = ["stable" => "v^", "v#.#"],
    devbranch = "main",
)
