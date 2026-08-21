# Theory from Varin et al. 2005
# https://doi.org/10.1093/biomet/92.3.519

"""
Compute the CLIC statistic for `net` given gene trees `gts`. Calls `fitnumericalparameters!`
in place, then returns `CL + tr(J * H⁻¹)` where CL is the composite log-likelihood,
J is the variability matrix, and H is the negative Hessian.
"""
function CLICstatistic(net::HybridNetwork, gts::Vector{HybridNetwork})
    gtcfs = gts2CFs(gts);
    eqns = SNaQ.findquartetequations(net)[1];
    cl = SNaQ.fitnumericalparameters!(net, eqns, gtcfs; maxeval=Int(1e8))
    params1 = SNaQ.gatherparams(net);
    params1 .= max.(params1, 1e-12)
    
    J = compute_Jacobian(net, eqns, gts);
    H = .-computeHessian(net, eqns, gts);
    return -cl + tr(J * inv(H))
end

"""
CLIC statistic computed from pre-computed `HypothesisData`: `loss + tr(J * H⁻¹)`.
"""
function CLICstatistic(dat::HypothesisData)::Float64
    H = dat.H;
    J = dat.J;

    # Deal with rank deficiency
    F = qr(H, ColumnNorm())
    r = rank(H)
    keep = sort(F.p[1:r])
    H = H[keep, keep];
    J = J[keep, keep];
    try
        return -dat.loss + tr(J * inv(H))
    catch
        return -dat.loss + tr(J * (inv(H'*H)*H'))
    end
end

"""
Returns whether H0 is *rejected*, i.e. `true` if H1 is preferred,
`false` if H0 is preferred.
"""
function CLICtest(tdat::TestData)::Bool
    return CLICstatistic(tdat.H1) > CLICstatistic(tdat.H0)
end

function CLICtest_onlyH1(tdat::TestData)::Bool
    ### Deal with rank deficiency
    H = tdat.H1.H;
    J = tdat.H1.J;

    F = qr(H, ColumnNorm())
    r = rank(H)
    keep = sort(F.p[1:r])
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
    ψidx = keep[findall(j -> keep[j] ∈ ψidx, eachindex(keep))]

    H1ψψ = inv(H)[ψidx, ψidx]
    G1ψψ = inv(G)[ψidx, ψidx]

    adder = tr(inv(H1ψψ) * G1ψψ)

    H0stat = tdat.H0.loss
    H1stat = tdat.H1.loss - adder

    return H1stat > H0stat
end

# CLIC stat but only operating over the hybrids
function CLICstatisticψ(dat::HypothesisData)::Float64
    if dat.topology.numhybrids == 0 return dat.loss end

    ### Deal with rank deficiency
    H = dat.H;
    J = dat.J;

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

    idxobjmap = SNaQ.gatheroptimizationinfo(dat.topology)[3];
    ψidx = findall(ii -> typeof(idxobjmap[ii]) <: PhyloNetworks.Node, collect(keys(idxobjmap)))
    ψidx = collect(keys(idxobjmap))[ψidx]

    # ψidx is in terms of original indices, but we may have reduced the size of our matrices
    # above when dealing with rank deficiency. So, we need to re-map things here.
    ψidx = [findfirst(ki -> keep[ki] == ψi, eachindex(keep)) for ψi in ψidx]

    H1ψψ = inv(H)[ψidx, ψidx]
    G1ψψ = inv(G)[ψidx, ψidx]

    adder = tr(inv(H1ψψ) * G1ψψ)

    H1stat = dat.loss - adder
    return H1stat
end

# CLIC stat but only operating over the hybrids AND edges
# incident to hybrids
function CLICstatisticψψ(dat::HypothesisData)::Float64
    if dat.topology.numhybrids == 0 return dat.loss end

    ### Deal with rank deficiency
    H = dat.H;
    J = dat.J;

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

    idxobjmap = SNaQ.gatheroptimizationinfo(dat.topology)[3];
    ψidx = findall(ii -> typeof(idxobjmap[ii]) <: PhyloNetworks.Node, collect(keys(idxobjmap)))
    ψidx = collect(keys(idxobjmap))[ψidx]

    # ψidx is in terms of original indices, but we may have reduced the size of our matrices
    # above when dealing with rank deficiency. So, we need to re-map things here.
    ψidx = [findfirst(ki -> keep[ki] == ψi, eachindex(keep)) for ψi in ψidx]

    H1ψψ = inv(H)[ψidx, ψidx]
    G1ψψ = inv(G)[ψidx, ψidx]

    adder = tr(inv(H1ψψ) * G1ψψ)

    H1stat = dat.loss - adder
    return H1stat
end

function CLICexample()
    tnet = generateNet(10, 1, 3);
    ftre = majortree(tnet);
    gts = simulatecoalescent(ftre, 1000, 1);
    SNaQ.semidirectnetwork!(tnet);
    SNaQ.semidirectnetwork!(ftre);
    tnet_clic = CLICstatistic(tnet, gts)
    ftre_clic = CLICstatistic(ftre, gts)
    ftre_clic > tnet_clic   # maximizer wins
end
