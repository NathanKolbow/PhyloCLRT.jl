
# eqn is the data objects that store the equation to compute the expected concordance factors
# obsCFs are the observed concordance factors (input data)
struct Datum
    eqn::SNaQ.RecursiveCFEquation
    obsCFs::Vector{Float64}
end

# Recursively computes the expected concordance factor of a given equation for parameters θ
function computeExpectedCFRecur(curr_eq::SNaQ.RecursiveCFEquation, qidx::Int, θ)
    if curr_eq.division_H == -1
        # Treelike
        expsum = exp(-sum(θ[j] for j in curr_eq.coal_edges; init=0.0))
        if qidx == curr_eq.which_coal
            return 1 - 2/3 * expsum
        else
            return 1/3 * expsum
        end
    elseif length(curr_eq.divisions) == 2
        # Hybrid with 2-way split
        # curr_eq.can_coalesce_here is NEVER true when length(div) == 2
        return θ[curr_eq.division_H] * computeExpectedCFRecur(curr_eq.divisions[1], qidx, θ) +
            (1.0 - θ[curr_eq.division_H]) * computeExpectedCFRecur(curr_eq.divisions[2], qidx, θ)
    else
        # Hybrid with 4-way split
        γ = θ[curr_eq.division_H]
        early_coal_exp_sum = exp(-sum(θ[j] for j in curr_eq.coal_edges; init=0.0))
        splitprobs = early_coal_exp_sum * (
            γ^2 * computeExpectedCFRecur(curr_eq.divisions[1], qidx, θ) +
            (1.0 - γ)^2 * computeExpectedCFRecur(curr_eq.divisions[2], qidx, θ) +
            (1.0 - γ)*γ * computeExpectedCFRecur(curr_eq.divisions[3], qidx, θ) +
            (1.0 - γ)*γ * computeExpectedCFRecur(curr_eq.divisions[4], qidx, θ)
        )

        if qidx == curr_eq.which_coal
            return (1 - early_coal_exp_sum) + splitprobs
        else
            return splitprobs
        end
    end
end

# Computes the contribution to the total loss made by datum `d`
function contribution(d::Datum, θ)
    return sum(d.obsCFs[qidx] * log(computeExpectedCFRecur(d.eqn, qidx, θ) / d.obsCFs[qidx]) for qidx=1:3)
end


# Functions for computing the loss (composite log likelihood) with Zygote
function ZygoteLoss(eqns::Vector{SNaQ.QuartetData}, obsCF::Matrix{Float64}, θ)
    data = [Datum(eq.eqn, max.(r, 1e-12)) for (eq, r) in zip(eqns, eachrow(obsCF))]
    return sum(contribution(d, θ) for d in data)
end
ZygoteLoss(net::HybridNetwork, obsCF::Matrix{Float64}, θ) = ZygoteLoss(SNaQ.findquartetequations(net)[1], obsCF, θ)

# Functions for computing the gradient of the loss with Zygote
function ZygoteGradient(eqns::Vector{SNaQ.QuartetData}, obsCF::Matrix{Float64}, θ)
    data = [Datum(eq.eqn, max.(r, 1e-12)) for (eq, r) in zip(eqns, eachrow(obsCF))]
    f = t -> sum(contribution(dat, t) for dat in data)
    return Zygote.gradient(f, θ)
end
function ZygoteGradient(net::HybridNetwork, gts::Vector{HybridNetwork})
    eqs, _, params, _ = SNaQ.findquartetequations(net);
    q = gts2CFs(gts);
    return ZygoteGradient(eqs, q, params)
end
ZygoteGradient(net::HybridNetwork, obsCF::Matrix{Float64}, θ) = ZygoteGradient(SNaQ.findquartetequations(net)[1], obsCF, θ)

"""
Hessian of the composite log-likelihood w.r.t. `θ`, computed via Zygote automatic
differentiation. Uses the KL-divergence form `Σ o_qk * log(e_qk / o_qk)`.
Returns an (nparams × nparams) matrix.
"""
function ZygoteHessian(eqns::Vector{SNaQ.QuartetData}, obsCF::Matrix{Float64}, θ)
    data = [Datum(eq.eqn, max.(r, 1e-12)) for (eq, r) in zip(eqns, eachrow(obsCF))]
    f = t -> sum(contribution(dat, t) for dat in data)
    return Zygote.hessian(f, θ)
end
function ZygoteHessian(net::HybridNetwork, gts::Vector{HybridNetwork})
    eqs, _, params, _ = SNaQ.findquartetequations(net);
    q = gts2CFs(gts);
    return ZygoteHessian(eqs, q, params)
end
ZygoteHessian(net::HybridNetwork, obsCF::Matrix{Float64}, θ) = ZygoteHessian(SNaQ.findquartetequations(net)[1], obsCF, θ)

"""
Outer product approximation of the variability matrix: returns `J' * J` where `J` is
the Jacobian of the composite log-likelihood contributions w.r.t. `θ`, computed via
Zygote. The result is an (nparams × nparams) matrix.
"""
function ZygoteJacobian(eqns::Vector{SNaQ.QuartetData}, obsCF::Matrix{Float64}, θ)
    data = [Datum(eq.eqn, max.(r, 1e-12)) for (eq, r) in zip(eqns, eachrow(obsCF))]
    f = t -> sum(contribution(dat, t) for dat in data)
    J = Zygote.jacobian(f, θ)[1]
    return J' * J
end
function ZygoteJacobian(net::HybridNetwork, gts::Vector{HybridNetwork})
    eqs, _, params, _ = SNaQ.findquartetequations(net);
    q = gts2CFs(gts);
    return ZygoteJacobian(eqs, q, params)
end
ZygoteJacobian(net::HybridNetwork, obsCF::Matrix{Float64}, θ) = ZygoteJacobian(SNaQ.findquartetequations(net)[1], obsCF, θ)

"""
Convert a vector of gene trees to an observed concordance factor matrix (nquartets × 3).
Counts quartets via `countquartetsintrees`, then extracts the CF matrix via SNaQ's
`gatherCFmatrix`. Suppresses SNaQ's stdout during `readtableCF`.
"""
function gts2CFs(gts::Vector{HybridNetwork})
    q, t = countquartetsintrees(gts; showprogressbar=false);
    og_stdout = stdout
    redirect_stdout(devnull)
    try
        return SNaQ.gatherCFmatrix(readtableCF(DataFrame(tablequartetCF(q, t))))
    catch e
        rethrow(e)
    finally
        redirect_stdout(og_stdout)
    end
end
