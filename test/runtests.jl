using Test
using PhyloNetworks, PhyloCoalSimulations, SNaQ, PhyloCLRT
using Random, LinearAlgebra, Distributions, Distributed

include("helpers.jl")

# Run one test file inside its own testset, printing progress messages.
function run_testfile(name::String, file::String)
    @testset "$name" begin
        println("Running tests: $name ($file)")
        include(file)
        println("  done: $name")
    end
end

println("Starting PhyloCLRT test suite")
@testset "PhyloCLRT" begin
    for (name, file) in [
        "Densities, derivatives, and CDFs" => "test_densities.jl",
        "Observed CFs" => "test_cfs.jl",
        "Hessian" => "test_hessian.jl",
        "Jacobian" => "test_jacobian.jl",
        "Displayed trees" => "test_displayedtrees.jl",
        "Hypothesis tests" => "test_hypothesis_tests.jl",
        "Information criteria" => "test_information_criteria.jl",
        "Smoothed densities (generated code)" => "test_smoothing_split.jl",
        "In-place derivatives" => "test_inplace_derivatives.jl",
        "Compiled QT likelihood" => "test_compiled_qt.jl",
        "Gene tree t-distributions" => "test_gene_tree_t_distributions.jl",
        "Parametric bootstrap" => "test_parametric_bootstrap.jl",
        "Model selection" => "test_model_selection.jl",
    ]
        run_testfile(name, file)
    end
end
println("Finished PhyloCLRT test suite")
