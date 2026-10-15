# Test statistics built from the variability matrix J and sensitivity matrix `sens` (= -H).
# Under a correctly specified likelihood J = H, so composite-likelihood corrections
# reduce to the classic results: CLIC → AIC-style penalty of p, and the cLR weights
# (eigenvalues of J H⁻¹) are all 1, i.e. 2Δℓ ~ χ²_p.

A = [2.0 0.5 0.1; 0.5 1.5 0.3; 0.1 0.3 3.0]   # a non-identity positive-definite H
p = size(A, 1)
sens = -A
logf1, logf0 = -100.0, -103.0
stat = 2 * (logf1 - logf0)

@testset "CLICstatistic" begin
    @test PhyloCLRT.CLICstatistic(A, sens, logf1) ≈ -logf1 + p
    # A rank-deficient sensitivity matrix: the null direction is dropped
    Asing = Matrix(Diagonal([2.0, 3.0, 0.0]))
    @test PhyloCLRT.CLICstatistic(Asing, -Asing, logf1) ≈ -logf1 + 2
end


# --- AIC / BIC / qAIC / qBIC --------------------------------------------------

@testset "AIC and BIC" begin
    LL = -100.0
    @test PhyloCLRT.AIC(LL, 5) ≈ 2 * 5 + 200.0
    @test PhyloCLRT.BIC(LL, 50, 5) ≈ 5 * log(50) + 200.0
    # more parameters → larger penalty at equal likelihood
    @test PhyloCLRT.AIC(LL, 6) > PhyloCLRT.AIC(LL, 5)
    @test PhyloCLRT.BIC(LL, 50, 6) > PhyloCLRT.BIC(LL, 50, 5)
    # BIC penalizes more than AIC once ngt > exp(2) ≈ 7.4
    @test PhyloCLRT.BIC(LL, 100, 5) > PhyloCLRT.AIC(LL, 5)
    @test PhyloCLRT.BIC(LL, 5, 5) < PhyloCLRT.AIC(LL, 5)
    # better likelihood → smaller criterion
    @test PhyloCLRT.AIC(-90.0, 5) < PhyloCLRT.AIC(LL, 5)
end

@testset "qAIC and qBIC" begin
    for nhyb in 0:2
        Random.seed!(50 + nhyb)
        net = generate_network(6, nhyb, 1.0, 0.3)
        eqns = SNaQ.findquartetequations(net)[1]
        k = PhyloCLRT.eqparcount(eqns)
        @test k == PhyloCLRT.eqparcount(net) == PhyloCLRT.Ψ(net)
        @test k == length(PhyloCLRT.eqpars(eqns))
        LL = -250.0
        @test PhyloCLRT.qAIC(LL, eqns) ≈ PhyloCLRT.AIC(LL, k)
        @test PhyloCLRT.qBIC(LL, eqns, 200) ≈ PhyloCLRT.BIC(LL, 200, k)
    end
    # a hybrid adds parameters
    Random.seed!(50)
    k0 = PhyloCLRT.eqparcount(generate_network(6, 0, 1.0, 0.3))
    Random.seed!(51)
    k1 = PhyloCLRT.eqparcount(generate_network(6, 1, 1.0, 0.3))
    @test k1 > k0
end
