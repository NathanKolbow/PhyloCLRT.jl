# Pace et al. 2011
# https://www.jstor.org/stable/24309265


"""
Composite Wald-Pearson test. Returns `(test_statistic, pvalue, ν)` where:
- `test_statistic` = `2 * (L1 - L0)`, the composite likelihood ratio statistic
- `pvalue`: Monte Carlo p-value under the weighted chi-squared null, with weights `ν`
- `ν`: eigenvalues of `inv((H⁻¹)_ψψ) * (G⁻¹)_ψψ`, restricted to the ψ-block of
  hybrid γ parameters (indices where `idxobjmap` maps to a `PhyloNetworks.Node`)

Returns `(0.0, 1.0)` immediately if H0 and H1 have the same number of parameters.
"""
function cwtest(tdat::TestData; pvalue_nsim::Int=100_000)
    cwP = 2 * (tdat.H1.loss - tdat.H0.loss)
    H = tdat.H0.H;

    # Deal with rank deficiency
    F = qr(H, ColumnNorm())
    r = rank(H)
    keep = sort(F.p[1:r])
    H = H[keep, keep];

    J = tdat.H0.J;
    J = J[keep, keep];
    ν_a = if size(H, 1) != rank(H)
        real.(eigen(J * (inv(H'*H)*H')).values)
    else
        real.(eigen(J * inv(H)).values)
    end

    count = 0
    for _ = 1:pvalue_nsim
        count += sum(ν * randn()^2 for ν in ν_a; init=0.0) >= cwP
    end
    return (test_statistic = cwP, pvalue = count / pvalue_nsim, ν = ν_a)
end



function trueCLL(net::HybridNetwork, oCFs::Matrix{Float64}, ngt::Int64)
	loss::Float64 = 0.0
	oCFs *= ngt;
	ecfs = SNaQ.computeexpectedCFs(net)

	for i in axes(ecfs, 1)
		for q = 1:3
			oCFs[i, q] == 0 && continue
			loss += log(ecfs[i, q]) * oCFs[i, q]
		end
	end
	return loss / ngt
end


function cwPtest(tdat::TestData; pvalue_nsim::Int=100_000)
    # size(tdat.H1.J) != size(tdat.H0.J) || error("") # return (test_statistic = 0.0, pvalue = 1.0)

    ### Deal with rank deficiency
    H = tdat.H1.H;
    J = tdat.H1.J;

    F = qr(H, ColumnNorm())
    r = rank(H)
    keep = sort(F.p[1:r])
    F = qr(J, ColumnNorm())
    r = rank(J)
    keep = intersect(keep, sort(F.p[1:r]))

    H = H[keep, keep];
    J = J[keep, keep];
    ### Deal with rank deficiency

    G = if rank(J) == size(J, 1)
        H * inv(J) * H
    else
        H * (inv(J'*J)*J') * H
    end

    idxobjmap = SNaQ.gatheroptimizationinfo(tdat.H1.topology)[3];
    ψidx = findall(ii -> typeof(idxobjmap[ii]) <: PhyloNetworks.Node, collect(keys(idxobjmap)))
    ψidx = collect(keys(idxobjmap))[ψidx]

    # ψidx is in terms of original indices, but we may have reduced the size of our matrices
    # above when dealing with rank deficiency. So, we need to re-map things here.
    ψidx = [findfirst(ki -> keep[ki] == ψi, eachindex(keep)) for ψi in ψidx]

    H1ψψ = inv(H)[ψidx, ψidx]
    G1ψψ = inv(G)[ψidx, ψidx]

    cwP = 2 * (tdat.H1.loss - tdat.H0.loss)
    # cwP = 2 * (trueCLL(tdat.H1.topology, tdat.oCFs, tdat.ngt) - trueCLL(tdat.H0.topology, tdat.oCFs, tdat.ngt))
    ν_a = real.(eigen(inv(H1ψψ) * G1ψψ).values)

    count = 0
    for _ = 1:pvalue_nsim
        count += sum(ν * randn()^2 for ν in ν_a; init=0.0) >= cwP
    end
    return (test_statistic = cwP, pvalue = count / pvalue_nsim, ν = ν_a)
end

import PhyloNetworks: Node, Edge;
"""
Score-based variant of the composite Wald test.

**NOTE**: This test is degenerate as currently implemented. The score vector `cU` is
evaluated at the H1 MLE, where `cU ≈ 0` by definition (the MLE is an optimum). The
formula `cwPu / denominator` then evaluates to `0/0`, giving `pvalue = 1.0` always.
The correct implementation would evaluate the H1 score at the H0 optimum (θ̂₀, ψ=0),
but this requires re-computing the gradient at a different parameter point.
Returns `(test_statistic, pvalue)`.
"""
function cwPINVtest(tdat::TestData)
    size(tdat.H1.J) != size(tdat.H0.J) || return (test_statistic = 0.0, pvalue = 1.0)

    eqns = SNaQ.findquartetequations(tdat.H1.topology)[1];
    params = SNaQ.gatherparams(tdat.H1.topology);

    # BUG: cU is computed at the H1 MLE, where the gradient is ≈0 by construction.
    # A correct score test would evaluate the H1 gradient at the H0 optimum.
    cU = fill(0.0, length(params))
    SNaQ.computelossandgradient!(eqns, params, cU, tdat.oCFs, Inf)
    G = tdat.H1.H*inv(tdat.H1.J)*tdat.H1.H

    idxobjmap = SNaQ.gatheroptimizationinfo(tdat.H1.topology)[3];
    function is_new_parameter(param::Union{Node,Edge})::Bool
        typeof(param) <: Node && return true
        param.hybrid && !param.ismajor && getchild(param).hybrid && return true
        return false
    end

    ψidx = findall(ii -> is_new_parameter(idxobjmap[ii]), collect(keys(idxobjmap)))
    ψidx = collect(keys(idxobjmap))[ψidx]

    cwP = 2 * (tdat.H1.loss - tdat.H0.loss)
    denom = cU[ψidx]' * tdat.H1.H[ψidx, ψidx] * cU[ψidx]
    abs(denom) < 1e-12 && return (test_statistic = 0.0, pvalue = 1.0)  # degenerate case
    cwPu = cU[ψidx]' * tdat.H1.H[ψidx, ψidx] * inv(G[ψidx, ψidx]) * tdat.H1.H[ψidx, ψidx] * cU[ψidx]
    cwP_INV = cwPu / denom * cwP

    return (test_statistic = cwP_INV, pvalue = 1 - cdf(Chisq(length(ψidx)), cwP_INV))
end
