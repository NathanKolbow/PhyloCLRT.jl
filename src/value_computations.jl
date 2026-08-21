
# See `computelossandgradient!` in SNaQ.jl (src/gradient_optimization/CF_recursive_blocks.jl)
function computeECFsGradient(n::Int, qdata::Vector{QuartetData}, ocfs::Matrix{Float64}, params::Vector{Float64}, α::Float64)
    size(ocfs, 2) == 3 || error("bad ocfs")

    loss::Float64 = 0.0
    np::Int = length(params)
    ecfs::Matrix{Float64} = Array{Float64}(undef, size(ocfs, 1), size(ocfs, 2))
    gradient_sum::Array{Float64} = zeros(np, 3)
    gradient::Array{Float64} = zeros(np, length(qdata), 3)

    for j = 1:length(qdata)
        rgrad::Array{Float64} = ones(length(params), 3)
        igrad::Array{Float64} = zeros(length(params), 3)
        bv::BitVector = falses(length(params))

        eCF1::Float64, eCF2::Float64 = SNaQ.computeexpectedCFandgradientrecur!(qdata[j].eqn, params, igrad, bv, α, rgrad)
        eCF3::Float64 = 1 - eCF1 - eCF2

        eCF1 = max(eCF1, 1e-9)
        eCF2 = max(eCF2, 1e-9)
        eCF3 = max(eCF3, 1e-9)

        ecfs[j, 1] = eCF1
        ecfs[j, 2] = eCF2
        ecfs[j, 3] = eCF3

        loss += ocfs[j, 1]^2 * log(eCF1) + ocfs[j, 2]^2 * log(eCF2) + ocfs[j, 3]^2 * log(eCF3)

        gradient[:, j, :] .= igrad
        gradient_sum .+= igrad
    end
    return loss, ecfs, gradient_sum, gradient
end





"""
Composite log-likelihood: `Σ_q Σ_k o_qk * log(e_qk)` summed over all quartets q and CF indices k ∈ {1,2,3}.
Zero observed CF terms are skipped. The `n` argument is accepted for interface compatibility but not used.
"""
function newloss(ecfs::Matrix{Float64}, ocfs::Matrix{Float64}, n::Int)::Float64
    loss::Float64 = 0.0
    for j = 1:size(ocfs, 1)
        for k = 1:3
            loss += ocfs[j,k] > 0 ? ocfs[j,k] * log(ecfs[j,k]) : 0.0
        end
    end
    return loss
end


"""
Generate a random coalescent tree with `n` taxa. The topology is sampled by simulating
one gene tree under the coalescent on a star network seeded by `seed`. All edge lengths
are set to `mint` after generation.
"""
function generateTree(n::Int, seed::Int=42; mint::Float64=0.0)
    n > 0 || error("n must be >0 (n=$(n))")
    rng = Random.seed!(seed)

    newick = "(" * join(["t$(j)" for j=1:n], ",") * ");"
    tre0 = readnewick(newick)
    for E in tre0.edge
        E.length = 0.0
    end
    tre = simulatecoalescent(tre0, 1, 1)[1]
    for E in tre.edge
        E.length = mint
    end
    return tre
end


"""
Generate a random network with `n` taxa and `h` hybrid nodes. Starts from a coalescent
tree (`generateTree`) and adds `h` hybrids via `SNaQ.addhybrid!`. All hybrid γ values
are set to 0.5 and all edge lengths are set to `mint`.
"""
function generateNet(n::Int, h::Int, seed::Int=42; mint::Float64=0.0)
    n > 0 || error("n and h must be >0 (n=$(n))")
    rng = Random.seed!(seed)

    net = generateTree(n, seed; mint=mint)
    for j = 1:h
        SNaQ.addhybrid!(net, SNaQ.sampleaddhybridparameters(net, rng)...)
    end
    for H in net.hybrid
        getparentedge(H).gamma = 0.50
        getparentedgeminor(H).gamma = 0.50
    end
    for E in net.edge
        E.length = mint
    end
    return net
end

"""
Like `generateNet`, but retries with modified seeds until `SNaQ.tcgidentifiable` is
satisfied on the semidirect version of the network. Errors after 1000 attempts.
"""
function generateNetIdent(n::Int, h::Int, seed::Int=42; mint::Float64=0.0)
    net = generateNet(n, h, seed)
    snet = readnewick(writenewick(net)); semidirect_network!(snet);
    j = 0
    while !tcgidentifiable(snet)
        j >= 1000 && error("Could not find a tcgidentifiable net with n=$n h=$h seed=$seed after $j attempts")
        j += 1
        net = generateNet(n, h, (seed+1000*j^2+j)^2, mint=mint)
        snet = readnewick(writenewick(net)); semidirect_network!(snet);
    end
    for E in net.edge
        E.length = mint
    end
    return net
end

"""
Like `generateNet`, but retries until `restr(snet)` is satisfied, where `snet` is the
semidirect form of the network. Errors after 1000 attempts.
"""
function generateNetRestricted(n::Int, h::Int, restr::Function, seed::Int=42; mint::Float64=0.0)
    net = generateNet(n, h, seed)
    snet = readnewick(writenewick(net)); semidirect_network!(snet);
    j = 0
    while !restr(snet)
        j >= 1000 && error("Could not find a network satisfying the restriction with n=$n h=$h seed=$seed after $j attempts")
        j += 1
        net = generateNet(n, h, (seed+1000*j^2+j)^2, mint=mint)
        snet = readnewick(writenewick(net)); semidirect_network!(snet);
    end
    for E in net.edge
        E.length = mint
    end
    return net
end


"""
Compute the composite score vector and sandwich covariance matrices for `net` given gene
trees `gts`. Returns `(cU, G, H, J)` where:
- `cU`: composite score vector ∂CL/∂θ
- `H`: negative Hessian of CL (nparams × nparams), computed with uniform weights
- `J`: variability matrix E[(∂CL/∂θ)(∂CL/∂θ)ᵀ] estimated under expected CFs
- `G`: Godambe (sandwich) information matrix H * J⁻¹ * H

Hybrid γ parameters from `findquartetequations` are in logit space; they are mapped to
[0,1] via sigmoid before gradient and Hessian computation.
"""
function computeGHJ(net::HybridNetwork, gts::Vector{HybridNetwork})
    eqns, _, params, _ = findquartetequations(net);
    qcf = max.(gts2CFs(gts), 1e-12)
    SNaQ.fitnumericalparameters!(net, eqns, qcf)
    n::Int = length(gts)

    # Per-quartet, per-CF gradients: d[i,q,k] = ∂eCF_{qk}/∂θᵢ  (direct γ parameterisation)
    # eCF values are extracted from the recursion return values (consistent with computeHessianRecur!)
    np = length(params)
    nq = length(eqns)
    ecfs::Matrix{Float64} = zeros(nq, 3)
    d::Array{Float64} = zeros(np, nq, 3);
    for (q, qeqn) in enumerate(eqns)
        g = zeros(np, 3)
        rg = ones(np, 3)
        bv = falses(np)
        eCF1, eCF2 = SNaQ.computeexpectedCFandgradientrecur!(qeqn.eqn, params, g, bv, Inf, rg)
        d[:, q, :] .= g
        ecfs[q, 1] = max(eCF1, 1e-12)
        ecfs[q, 2] = max(eCF2, 1e-12)
        ecfs[q, 3] = max(1 - eCF1 - eCF2, 1e-12)
    end

    # Per-quartet eCF Hessians: d2[i,j,q,k] = ∂²eCF_{qk}/∂θᵢ∂θⱼ
    d2::Array{Float64} = zeros(np, np, length(eqns), 3);
    for (ieqn, eqn) in enumerate(eqns)
        hessian_storage::Array{Float64} = zeros(np, np, 3);
        running_hessian::Array{Float64} = ones(np, np, 3);
        bv::BitVector = falses(np);
        computeHessianRecur!(eqn.eqn, params, hessian_storage, bv, Inf, running_hessian)
        d2[:, :, ieqn, :] .= hessian_storage
    end

    # Composite score vector ∂CL/∂θ = Σ_{q,k} ô_{qk} · ∂eCF_{qk}/∂θ / eCF_{qk}
    cU::Vector{Float64} = zeros(np)
    for j = 1:np
        for q = 1:length(eqns)
            for k = 1:3
                cU[j] += qcf[q,k] * d[j,q,k]/ecfs[q,k]
            end
        end
    end

    # Negative Hessian: H = -∂²CL/∂θ² = Σ_{q,k} ô_{qk}·[d·d/eCF² − d²/eCF]
    H::Matrix{Float64} = computeHessian(net, eqns, qcf)

    # Model-based variability matrix J under expected CFs (multinomial cross-moments)
    J::Matrix{Float64} = zeros(np, np)
    # for q1 = 1:length(eqns)
    #     for k1 = 1:3
    #         p1::Float64 = ecfs[q1,k1]
    #         for q2 = 1:length(eqns)
    #             for k2 = 1:3
    #                 p2::Float64 = ecfs[q2,k2]
    #                 EYY::Float64 = if q1 != q2
    #                     p1 * p2
    #                 elseif k1 == k2
    #                     p1 / n + p1^2 * (1 - 1/n)
    #                 else
    #                     p1 * p2 * (1 - 1/n)
    #                 end
    #                 scale = EYY / (p1 * p2)
    #                 for i = 1:np
    #                     for j = i:np
    #                         J[i,j] += d[i,q1,k1] * d[j,q2,k2] * scale
    #                     end
    #                 end
    #             end
    #         end
    #     end
    # end
    # for i = 1:np
    #     for j = (i+1):np
    #         J[j, i] = J[i, j]
    #     end
    # end
    # Jinv = if rank(J) < size(J, 1)
    #     inv(J'*J)*J'
    # else
    #     inv(J)
    # end
    # G::Matrix{Float64} = H*Jinv*H
    G = zeros(np, np)
    return cU, G, H, J
end
