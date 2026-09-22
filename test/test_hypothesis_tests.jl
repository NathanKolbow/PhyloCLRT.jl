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

@testset "cLRI" begin
    grad = [0.3, -0.2, 0.5]
    res = cLRI(A, sens, grad, logf1, logf0)
    @test res.test_statistic ≈ stat
    @test res.pvalue ≈ ccdf(Chisq(p), stat)
    @test res.adjusted_test_statistic ≈ stat / p
end

@testset "cw" begin
    Random.seed!(4)
    res = cw(A, sens, logf1, logf0)
    @test res.test_statistic ≈ stat
    @test res.ν ≈ ones(p)
    @test res.pvalue ≈ ccdf(Chisq(p), stat) atol=0.005
end

@testset "cLR, cLR1, cLR2 reduce to χ²_p when J = H" begin
    # Reference: sanity-check the expected answer when H = I, where the formulas agree.
    I3 = Matrix{Float64}(I, p, p)
    @test cLR1(I3, -I3, logf1, logf0) ≈ ccdf(Chisq(p), stat)
    @test cLR2(I3, -I3, logf1, logf0) ≈ ccdf(Chisq(p), stat)

    # With a non-identity H these weight by eig(H·inv(G)) = eig(H²J⁻¹H) instead of
    # eig(J H⁻¹) (their `G` is already the inverse Godambe matrix), so they do not
    # reduce to χ²_p. Marked broken until src/hypothesis-tests.jl is fixed.
    @test_broken cLR1(A, sens, logf1, logf0) ≈ ccdf(Chisq(p), stat)
    @test_broken cLR2(A, sens, logf1, logf0) ≈ ccdf(Chisq(p), stat)
    Random.seed!(5)
    @test_broken isapprox(cLR(A, sens, logf1, logf0; pvalue_nsim=200_000), ccdf(Chisq(p), stat); atol=0.005)
end
