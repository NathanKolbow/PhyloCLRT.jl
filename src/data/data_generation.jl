
hyptestdataexists(truthspace::String, inferH1space::String, inferH0space::String, ntaxa::Int, nhyb::Int, seed::Int, ngt::Int, mint::Float64, whichtrue::Int=0) =
    isfile(joinpath(@__DIR__, "saves", "truth$(truthspace)-inferH1$(inferH1space)-inferH0$(inferH0space)", "n$(ntaxa)h$(nhyb)", "z$(seed)-ngt$(ngt)-mint$(mint)-which$(whichtrue).jld2"))


function oneshotToHmax(ntaxa::Int, trueh::Int, hmax::Int, ngt::Int, mint::Float64, seed::Int; τ::Float64=0.0)
    filepath = if τ == 0.0
        joinpath(@__DIR__,
            "saves",
            "progressive-hmax",
            "n$(ntaxa)h$(trueh)max$(hmax)ngt$(ngt)mint$(mint)z$(seed).dat"
        )
    else
        joinpath(@__DIR__,
            "saves",
            "progressive-hmax",
            "n$(ntaxa)h$(trueh)max$(hmax)ngt$(ngt)mint$(mint)z$(seed)tau$(τ).dat"
        )
    end
    if isfile("$filepath.hypdat")
        return Vector{HypothesisData}(load("$filepath.hypdat")["hypdats"]), load("$filepath.ocf")["oCFs"], load("$filepath.gts")["gts"]
    end
    
    truenet = generateNetRestricted(ntaxa, trueh, SNaQ.tcgidentifiable, seed; mint=mint)
    gts = simulatecoalescent(truenet, ngt, 1);
    oCFs = gts2CFs(gts);
    hypdats = Vector{HypothesisData}()

    for nhyb = 0:hmax
        startnet = nhyb == 0 ? majortree(truenet) : SNaQ.deepcopynetwork(
            nhyb <= trueh ? truenet : hypdats[length(hypdats)].topology
        );

        if nhyb <= trueh
            # Greedy removal of hybrid edges to find the best net
            for j = 1:(startnet.numhybrids - nhyb)
                bestproposal = nothing
                for j in eachindex(startnet.hybrid)
                    prop = SNaQ.deepcopynetwork(startnet)
                    SNaQ.removehybrid!(prop, prop.hybrid[j], true)
                    SNaQ.semidirectnetwork!(prop)
                    SNaQ.fitnumericalparameters!(prop, oCFs)
                    if isnothing(bestproposal) || SNaQscore(prop) > SNaQscore(bestproposal)
                        bestproposal = prop
                    end
                end
                startnet = bestproposal
            end
            SNaQ.fitnumericalparameters!(startnet, oCFs)
        else
            # We have to do an actual search
            startnet = multisearch(startnet, oCFs, nhyb; runs=5*startnet.numtaxa, seed=rand(Int), maxequivPLs=startnet.numtaxa, restrictions=SNaQ.tcgidentifiable, filename="", preopt=false, probST=0.0)[1];
        end
        push!(hypdats, getHypothData(startnet, oCFs, gts, nhyb, SNaQ.tcgidentifiable))
    end

    isdir(dirname(filepath)) || mkdir(dirname(filepath))
    # @save "$filepath.hypdat" hypdats
    # @save "$filepath.ocf" oCFs
    # @save "$filepath.gts" gts
    return hypdats, oCFs, gts
end


"""
Infer and return a `HypothesisData` for a single model class. Runs `multisearch`
from `startnet` with up to `nhyb` hybrids subject to `restr`, optimizes branch
lengths, and computes J (per-quartet outer products) and H (via Zygote).
"""
function getHypothData(startnet::HybridNetwork, oCFs::Matrix{Float64}, gts::Vector{HybridNetwork}, nhyb::Int, restr::Function)
    SNaQ.fitnumericalparameters!(startnet, oCFs)
    SNaQ.semidirectnetwork!(startnet)
    for E in startnet.edge E.length = max(0.0, E.length) end

    eqns, _, params, _ = SNaQ.findquartetequations(startnet);
    eCFs = SNaQ.computeexpectedCFs(startnet);

    J = compute_Jacobian(startnet, eqns, gts)

    ls = []
    for j in axes(oCFs, 1)
        push!(ls, (oCFs[j, 1] == 0.0 ? 0.0 : oCFs[j, 1] * log(eCFs[j, 1])))
        push!(ls, (oCFs[j, 2] == 0.0 ? 0.0 : oCFs[j, 2] * log(eCFs[j, 2])))
        push!(ls, (oCFs[j, 3] == 0.0 ? 0.0 : oCFs[j, 3] * log(eCFs[j, 3])))
    end

    H = computeHessian(startnet, eqns, gts2CFs(gts));
    return HypothesisData(startnet, eCFs, SNaQscore(startnet), J, H, ls)
end


"""
Generate (or load from cache) a `TestData` for one simulation trial. Generates a true
network or tree, simulates `ngt` gene trees, runs SNaQ topology search for both H0 and
H1, computes J and H, and saves to `data/saves/` as JLD2. Subsequent calls with the
same arguments return the cached result immediately.

Arguments:
- `truthspace`, `inferH1space`, `inferH0space`: model space strings (see `parsespace`)
- `ntaxa`, `nhyb`: taxon count and hybrid count for the true network
- `seed`: random seed for network and gene tree generation
- `ngt`: number of gene trees to simulate
- `mint`: minimum edge length
- `whichtrue`: 0 to simulate from H0 (tree), 1 to simulate from H1 (network)
"""
function hyptestdata(truthspace::String, inferH1space::String, inferH0space::String, ntaxa::Int, nhyb::Int, seed::Int, ngt::Int, mint::Float64, whichtrue::Int=0; verbose::Bool=false, τ::Float64=0.0)
    # Setup the restrictions for each space
    inferH1restrictions::Function = parsespace(inferH1space)
    inferH0restrictions::Function = parsespace(inferH0space)
    truthrestrictions::Function = parsespace(truthspace)

    filepath = joinpath(@__DIR__, "saves", "truth$(truthspace)-inferH1$(inferH1space)-inferH0$(inferH0space)", "n$(ntaxa)h$(nhyb)", "z$(seed)-ngt$(ngt)-mint$(mint)-which$(whichtrue)")
    if τ == 0.0
        filepath = "$(filepath).jld2"
    else
        filepath = "$(filepath)-tau$(τ).jld2"
    end

    if !isdir(joinpath(@__DIR__, "saves", "truth$(truthspace)-inferH1$(inferH1space)-inferH0$(inferH0space)", "n$(ntaxa)h$(nhyb)"))
        mkpath(joinpath(@__DIR__, "saves", "truth$(truthspace)-inferH1$(inferH1space)-inferH0$(inferH0space)", "n$(ntaxa)h$(nhyb)"))
    end
    if isfile(filepath)
        return load(filepath)["tdat"]
    end
    
    if verbose
        @info "Generating gene tree data."
    end

    H1net = generateNetRestricted(ntaxa, nhyb, truthrestrictions, seed; mint=mint)
    H0net = majortree(H1net);
    gts = simulatecoalescent(whichtrue == 0 ? H0net : H1net, ngt, 1)
    
    # Missingness
    if τ > 0.0
        τ < 1.0 || error("τ must be in [0, 1] (τ = $τ)")
        nremove = Int64(floor(ntaxa * τ))
        verbose && @info "Removing $(nremove) of $(ntaxa) tips from each gene tree (τ = $τ)."
        for gt in gts
            toremove = sample(tiplabels(gt), nremove, replace=false)
            for L in toremove
                so = stdout
                se = stderr
                try
                    redirect_stdout(devnull)
                    redirect_stderr(devnull)
                    deleteleaf!(gt, L)
                finally
                    redirect_stdout(so)
                    redirect_stderr(se)
                end
            end
        end
    end

    oCFs = gts2CFs(gts)
    oCFs = max.(1e-12, oCFs)

    # Both searches have `nhyb` as max hybs because any further restrictions should be
    # coming from the `inferspace` argument
    H1net = SNaQ.multisearch(H1net, oCFs, nhyb; filename="", runs=100, seed=rand(Int), maxequivPLs=5, restrictions=inferH1restrictions, probST=0.0)[1];
    SNaQ.fitnumericalparameters!(H0net, oCFs; maxeval=Int(1e8)); #SNaQ.multisearch(H0net, oCFs, nhyb; filename="", runs=100, seed=rand(Int), maxequivPLs=15, restrictions=inferH0restrictions)[1];
    for E in vcat(H1net.edge, H0net.edge) E.length = max(0.0, E.length) end

    eqns, _, params, _ = SNaQ.findquartetequations(H1net);
    H1_eCFs = SNaQ.computeexpectedCFs(H1net)
    H1_eCFs .= max.(H1_eCFs, 0.0)
    J1 = compute_Jacobian(H1net, eqns, gts)
    
    eqns, _, params, _ = SNaQ.findquartetequations(H0net);
    H0_eCFs = SNaQ.computeexpectedCFs(H0net)
    H0_eCFs .= max.(H0_eCFs, 0.0)
    J0 = compute_Jacobian(H0net, eqns, gts)

    H1_ls = []
    H0_ls = []
    for j in axes(oCFs, 1)
        push!(H1_ls, (oCFs[j, 1] == 0.0 ? 0.0 : oCFs[j, 1] * log(H1_eCFs[j, 1])))
        push!(H1_ls, (oCFs[j, 2] == 0.0 ? 0.0 : oCFs[j, 2] * log(H1_eCFs[j, 2])))
        push!(H1_ls, (oCFs[j, 3] == 0.0 ? 0.0 : oCFs[j, 3] * log(H1_eCFs[j, 3])))

        push!(H0_ls, (oCFs[j, 1] == 0.0 ? 0.0 : oCFs[j, 1] * log(H0_eCFs[j, 1])))
        push!(H0_ls, (oCFs[j, 2] == 0.0 ? 0.0 : oCFs[j, 2] * log(H0_eCFs[j, 2])))
        push!(H0_ls, (oCFs[j, 3] == 0.0 ? 0.0 : oCFs[j, 3] * log(H0_eCFs[j, 3])))
    end

    H0_H = computeHessian(H0net, SNaQ.findquartetequations(H0net)[1], oCFs)
    H1_H = computeHessian(H1net, SNaQ.findquartetequations(H1net)[1], oCFs)
    H0 = HypothesisData(H0net, H0_eCFs, SNaQscore(H0net), J0, H0_H, H0_ls)
    H1 = HypothesisData(H1net, H1_eCFs, SNaQscore(H1net), J1, H1_H, H1_ls)
    tdat = TestData(H0, H1, whichtrue, oCFs, [writenewick(gt) for gt in gts], ngt)
    # @save filepath tdat
    return tdat
end

"""
Convert a model space string to a restriction function used by `multisearch`.
Valid values: `"TCG"` (SNaQ default), `"tree"` (0 hybrids), `"1hyb"` (≤1 hybrid),
`"level1"` (level-1 networks), `"level2"` (level-2 networks).
"""
function parsespace(space::String)::Function
    if space == "TCG"
        return SNaQ.tcgidentifiable
    elseif space == "tree"
        return (net) -> net.numhybrids == 0
    elseif space == "1hyb"
        return (net) -> net.numhybrids <= 1
    elseif space == "level1"
        return (net) -> SNaQ.getlevel(net) <= 1 && SNaQ.tcgidentifiable(net)
    elseif space == "level2"
        return (net) -> SNaQ.getlevel(net) <= 2 && SNaQ.tcgidentifiable(net)
    else
        error("model space \"$(space)\" not recognized")
    end
end


"""
Generate the full cached dataset by sweeping over nhyb ∈ {1,2}, ntaxa ∈ {8,9,10},
seeds 1:100, ngt ∈ {50,250,1000}, mint ∈ {0.1,0.25,0.5,1.5}, and whichtrue ∈ {0,1}.
Skips trials whose JLD2 cache already exists. Write any non-empty content to
`data/data-stopfile` to halt the loop gracefully between iterations.
"""
function generateBaseData()
    for nhyb in [1, 2]
        for ntaxa in [8, 9, 10]
            for z in 1:100
                for ngt in [50, 250, 1_000]
                    for mint in [0.1, 0.25, 0.5, 1.5]
                        for whichtrue in [0, 1]
                            if readlines(joinpath(@__DIR__, "data-stopfile")) != String[]
                                @error "Quitting b/c of data-stopfile"
                                return
                            end

                            if hyptestdataexists("TCG", "TCG", "tree", ntaxa, nhyb, z, ngt, mint, whichtrue)
                                continue
                            else
                                try
                                    print("\rh=$(nhyb) n=$(ntaxa) z=$(z) ngt=$(ngt) mint=$(mint)      ")
                                    hyptestdata("TCG", "TCG", "tree", ntaxa, nhyb, z, ngt, mint, whichtrue)
                                catch
                                end
                            end
                        end
                    end
                end
            end
        end
    end
end