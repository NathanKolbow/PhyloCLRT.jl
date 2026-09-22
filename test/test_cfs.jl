# `gts2CFs`: observed CF matrix from gene trees

Random.seed!(1)
net = generate_network(6, 1, 1.0, 0.3)

@testset "single gene tree gives one-hot rows" begin
    gt = simulatecoalescent(net, 1, 1)
    q = gts2CFs(gt)
    @test size(q) == (binomial(6, 4), 3)
    @test all(sort(row) == [0.0, 0.0, 1.0] for row in eachrow(q))
end

@testset "many gene trees match expected CFs in the same row order" begin
    # `computeHessian` and SNaQ's likelihood pair rows of `gts2CFs` with the
    # equations from `findquartetequations`, so the quartet orders must agree.
    gts = simulatecoalescent(net, 3000, 1)
    q = gts2CFs(gts)
    @test all(0.0 .<= q .<= 1.0)
    @test all(isapprox.(sum(q, dims=2), 1.0))

    eCFs = SNaQ.computeexpectedCFmatrix(net)
    @test size(eCFs) == size(q)
    @test maximum(abs.(q .- eCFs)) < 0.05
end
