# Wasserman, L., Ramdas, A., & Balakrishnan, S. (2020). Universal inference.
# Proceedings of the National Academy of Sciences, 117(29), 16880–16890.
# https://doi.org/10.1073/pnas.1922664117


"""
Cross-fit likelihood ratio test (Wasserman et al. 2020, PNAS). Returns the average
rejection threshold α̂ over 10 random quartet splits. Values near 0 indicate strong
evidence for H1; values near 1 indicate no evidence against H0.
"""
function universalTest(tdat::TestData)::Float64
    return mean(universalTest1run(tdat) for _ in 1:10)
end

"""
Single run of the cross-fit likelihood ratio test. Randomly splits quartets into Q0 and
Q1 (each at least 20 quartets). Fits H1 on Q1, fits the collapsed-γ H0 on Q0, then
evaluates both on Q0 to form ratio Un; repeats with sets swapped for Unswap. Returns
`min(1, 1/Wn)` where `Wn = (Un + Unswap) / 2`.
"""
function universalTest1run(tdat::TestData)::Float64
    error("need to re-evaluate the paper and fix this code")
    gts = [readnewick(gtn) for gtn in tdat.gtnewicks];

    randI = sample(20:(size(tdat.oCFs, 1)-20))
    gt0 = sample(1:length(gts), Int64(floor(length(gts) / 2.0)), replace=false)
    gt1 = setdiff(1:length(gts), gt0)
    Q0 = gts2CFs(gts[gt0]);
    Q1 = gts2CFs(gts[gt1]);

    H1net = SNaQ.deepcopynetwork(tdat.H1.topology);
    H0net = SNaQ.deepcopynetwork(H1net);
    for H in H0net.hybrid
        getparentedge(H).gamma = 1.0
        getparentedgeminor(H).gamma = 0.0
    end
    H0eqns = SNaQ.findquartetequations(H0net)[1];
    H1eqns = SNaQ.findquartetequations(H1net)[1];

    SNaQ.fitnumericalparameters!(H1net, H1eqns[Q1], tdat.oCFs[Q1, :], 0.0)
    p1hat(qi) = SNaQ.computeloss(H1eqns[[qi]], SNaQ.gatherparams(H1net), tdat.oCFs[[qi], :], 0.0)
    SNaQ.optimize_bls_staticγ!(H0net, H0eqns[Q0], tdat.oCFs[Q0, :], 0.0)
    p0hat(qi) = SNaQ.computeloss(H0eqns[[qi]], SNaQ.gatherparams(H0net), tdat.oCFs[[qi], :], 0.0)

    Un = prod(p1hat(qi) / p0hat(qi) for qi in Q0)

    # Now the swapped version
    SNaQ.fitnumericalparameters!(H1net, H1eqns[Q0], tdat.oCFs[Q0, :], 0.0)
    p1hatswap(qi) = SNaQ.computeloss(H1eqns[[qi]], SNaQ.gatherparams(H1net), tdat.oCFs[[qi], :], 0.0)
    SNaQ.optimize_bls_staticγ!(H0net, H0eqns[Q1], tdat.oCFs[Q1, :], 0.0)
    p0hatswap(qi) = SNaQ.computeloss(H0eqns[[qi]], SNaQ.gatherparams(H0net), tdat.oCFs[[qi], :], 0.0)

    Unswap = prod(p1hatswap(qi) / p0hatswap(qi) for qi in Q1)

    Wn = (Un + Unswap) / 2.0
    rejectα = min(1.0, 1 / Wn)
    return rejectα
end

