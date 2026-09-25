using Test
using PhyloNetworks, PhyloCoalSimulations, SNaQ, PhyloCLRT
using Random, LinearAlgebra, Distributions

include("helpers.jl")

@testset "PhyloCLRT" begin
    @testset "Densities, derivatives, and CDFs" begin include("test_densities.jl") end
    @testset "Observed CFs" begin include("test_cfs.jl") end
    @testset "Hessian" begin include("test_hessian.jl") end
    @testset "Jacobian" begin include("test_jacobian.jl") end
    @testset "Displayed trees" begin include("test_displayedtrees.jl") end
    @testset "Hypothesis tests" begin include("test_hypothesis_tests.jl") end
    @testset "Smoothed densities (generated code)" begin include("test_smoothing_split.jl") end
    @testset "Smoothed derivatives (in-place)" begin include("test_smoothing_inplace.jl") end
end
