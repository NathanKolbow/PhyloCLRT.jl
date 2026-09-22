# `computeHessian` returns ∂²CL/∂θ² / nquartets, where CL = Σ_q Σ_k oCF_qk log(eCF_qk).

"""
Composite log-likelihood from SNaQ's expected CFs, with the same clamping as `computeHessian`.
"""
function cl(eqns, params, oCFs, ρ)
    total = 0.0
    for (q, qdata) in enumerate(eqns)
        e1, e2 = SNaQ.computeexpectedCF(qdata, params, ρ)
        eCFs = max.([e1, e2, 1.0 - e1 - e2], 1e-5)
        total += sum(oCFs[q, k] * log(eCFs[k]) for k = 1:3)
    end
    return total
end

"""
Central finite-difference Hessian of `cl`.
"""
function fdhessian(eqns, params, oCFs, ρ; h=1e-4)
    np = length(params)
    H = zeros(np, np)
    for i = 1:np, j = 1:np
        f(di, dj) = begin
            p = copy(params); p[i] += di; p[j] += dj
            cl(eqns, p, oCFs, ρ)
        end
        H[i, j] = (f(h, h) - f(h, -h) - f(-h, h) + f(-h, -h)) / (4h^2)
    end
    return H
end

@testset "tree and networks, ρ = $ρ" for (ntaxa, nhyb) in [(5, 0), (6, 1), (6, 2)], ρ in [0.0, 0.5]
    Random.seed!(10ntaxa + nhyb)
    net = generate_network(ntaxa, nhyb, 1.0, 0.3)
    oCFs = gts2CFs(simulatecoalescent(net, 200, 1))
    eqns, _, params, _ = SNaQ.findquartetequations(net)

    H = PhyloCLRT.computeHessian(net, eqns, oCFs, ρ)
    @test size(H) == (length(params), length(params))
    @test all(isfinite, H)
    @test H ≈ H'
    @test isapprox(H, fdhessian(eqns, params, oCFs, ρ) / length(eqns); rtol=1e-4, atol=1e-6)

    # Zygote's reference implementation only models independent inheritance (ρ = 0)
    if ρ == 0.0
        Hz = PhyloCLRT.ZygoteHessian(eqns, oCFs, params) / length(eqns)
        @test isapprox(H, Hz; rtol=1e-8, atol=1e-10)
    end
end

@testset "quadsplitprobability_second_derivative, α = $α" for α in [Inf, 1.0, 0.0]
    h = 1e-6
    for type = 1:4, γ in [0.1, 0.3, 0.5]
        fd = (SNaQ.quadsplitprobabilitygradient(type, γ + h, α) -
              SNaQ.quadsplitprobabilitygradient(type, γ - h, α)) / (2h)
        @test PhyloCLRT.quadsplitprobability_second_derivative(type, γ, α) ≈ fd atol=1e-6
    end
end
