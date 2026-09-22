# `alldisplayedtrees` always returns 2^h trees

@testset "h = $nhyb" for nhyb in 0:2
    Random.seed!(3 + nhyb)
    net = generate_network(6, nhyb, 1.0, 0.3)
    trees = PhyloCLRT.alldisplayedtrees(net, 0.0)
    @test length(trees) == 2^nhyb
    @test all(t -> t.numhybrids == 0, trees)
    @test all(t -> sort(tiplabels(t)) == sort(tiplabels(net)), trees)
end
