
function simt_ab_cd(t1::Float64, t2::Float64)::Tuple{Float64, Int64}
	probs = [
		(1-exp(-t1)) * (1-exp(-t2)),
		1/3*(1-exp(-t1)) * exp(-t2),	# has the extra 2E(1)
		2/3*(1-exp(-t1)) * exp(-t2),
		1/3*exp(-t1) * (1-exp(-t2)),	# has the extra 2E(1)
		2/3*exp(-t1) * (1-exp(-t2)),
		1/3*exp(-t1-t2),				# has the extra 2E(1)
		2/3*exp(-t1-t2)
	]
	cutoffs = cumsum(probs)
	r = rand()
	i = findfirst(i -> r < cutoffs[i], eachindex(cutoffs))
	sim_t, Q = if i == 1
		(t1 - rB(1.0, t1)) + (t2 - rB(1.0, t2)) + 2*rE(1), 1
	elseif i == 2
		(t1 - rB(1.0, t1)) + rE(3) + 2*rE(1), 1
	elseif i == 3
		(t1 - rB(1.0, t1)) + rE(3), 1
	elseif i == 4
		(t2 - rB(1.0, t2)) + rE(3) + 2*rE(1), 1
	elseif i == 5
		(t2 - rB(1.0, t2)) + rE(3), 1
	elseif i == 6
		rE(3) + 2*rE(1), Int64(ceil(rand() * 3))
	else
		rE(3), Int64(ceil(rand() * 3))
	end
	return sim_t, Q
end


function simt_ab_c_d(t1::Float64, t2::Float64)::Tuple{Float64, Int64}
	probs = [
		(1-exp(-t1)) * (1-exp(-t2)),
		1/3*(1-exp(-t1)) * exp(-t2),	# has the extra 2E(1)
		2/3*(1-exp(-t1)) * exp(-t2),
		# 3 => 3
		exp(-t1) * 1/3 * exp(-3*t2),	# extra 2E(1)
		exp(-t1) * 2/3 * exp(-3*t2),
		# 3 => 2
		exp(-t1) * 1/3 * 3/2*(exp(-t2)-exp(-3*t2)),	# extra 2E(1)
		exp(-t1) * 2/3 * 3/2*(exp(-t2)-exp(-3*t2)),
		# 3 => 1
		exp(-t1) * (1-3/2*exp(-t2)+1/2*exp(-3*t2))
	]
	cutoffs = cumsum(probs)
	r = rand()
	i = findfirst(i -> r < cutoffs[i], eachindex(cutoffs))
	sim_t, Q = if i == 1
		(t1 - rB(1.0, t1)) + rB(1.0, t2), 1
	elseif i == 2
		(t1 - rB(1.0, t1)) + t2 + rE(3) + 2*rE(1), 1
	elseif i == 3
		(t1 - rB(1.0, t1)) + t2 + rE(3), 1
	elseif i == 4
		rE(3) + 2*rE(1), Int64(ceil(rand() * 3))
	elseif i == 5
		rE(3), Int64(ceil(rand() * 3))
	elseif i == 6
		# 2.0 works ????
		(t2 - rB(2.0, t2)) + rE(3) + 2*rE(1), Int64(ceil(rand() * 3))
	elseif i == 7
		# 2.0 works ????
		(t2 - rB(2.0, t2)) + rE(3), Int64(ceil(rand() * 3))
	else
		rB31t(t2), Int64(ceil(rand() * 3))
	end
	return sim_t, Q
end


"""
If the quartet is the ab|cd type, the Bool in the return will be false, else
if it is ab|c|d the Bool will be true.

The Vector{String} will be one guaranteed pair of siblings, so if ab|cd it could
be [a,b] or [c,d], but if ab|c|d it will only be [a,b].
"""
function get_qtype_t1_t2(qtre::HybridNetwork)::Tuple{Vector{String}, Bool, Vector{Edge}, Vector{Edge}}
	# 1. Figure out which taxa are siblings
	ns = qtre.node[findall(n -> length(n.edge) == 3, qtre.node)]
	sibleaves = [InPhyNet.getLeavesUnderEdge(getparentedge(n)) for n in ns]
	sib1, sib2 = sibleaves[findfirst(sp -> length(sp) == 2, sibleaves)]

	# 2. Figure out if this is ab|cd or ab|c|d
	root = getroot(qtre)

    a = sib1
    b = sib2
    c, d = [l for l in qtre.leaf if l != sib1 && l != sib2]

    path_cd = SNaQ.findtreelikemrcapath(c, d)					# used to determine ab|cd or ab|c|d
	path_ab = SNaQ.findtreelikemrcapath(a, b)					# used to differentiate t1
	path_aroot = SNaQ.findtreelikemrcapath(a, root)				# and t2 edges

	if any(e -> getparent(e) == root, path_cd)	# ab|c|d
		t2_edges = intersect(path_aroot, path_cd)
		t1_edges = symdiff(
			vcat(intersect(path_ab, path_aroot), t2_edges),
			path_aroot
		)

		return (sort([a.name, b.name]), true, t1_edges, t2_edges)
	else	# ab|cd
		path_aroot = SNaQ.findtreelikemrcapath(a, root)
		path_droot = SNaQ.findtreelikemrcapath(d, root)

		t1_edges = intersect(symdiff(path_ab, path_aroot), path_aroot)
		t2_edges = intersect(symdiff(path_cd, path_droot), path_droot)

		return (sort([a.name, b.name]), false, t1_edges, t2_edges)
	end
end


"""
Given the information that we have (sibs a 2-vector of leaf names that are siblings and
taxa a 4-vector of leaf names in the quartet), we can surmise the "primary quartet",
i.e. ab|cd that is most common, but we don't know the order of the other two (e.g.
we cannot distinguish ac|bd and ad|bc). The non-primary quartets have equal probability,
though, so it doesn't matter.
"""
function get_Q_remap(sibs::Vector{String}, taxa::Vector{String})::NTuple{3,Int64}
	if sibs == taxa[[1,2]]
		return (1,2,3)
	elseif sibs == taxa[[1,3]]
		return (2,1,3)
	elseif sibs == taxa[[1,4]]
		return (3,1,2)
	elseif sibs == taxa[[2,3]]
		return (3,1,2)
	elseif sibs == taxa[[2,4]]
		return (2,3,1)
	else
		return (1,3,2)
	end
end


function simulate_expected_bls(tre::HybridNetwork, ngt::Int64)::Matrix{Vector{Float64}}
	tEsim = Matrix{Vector{Float64}}(undef, binomial(tre.numtaxa, 4), 3);
	ts=[1,2,3,4];
	taxa = sort(tiplabels(tre));
	# tre_trims = [];
	for i = 1:size(tEsim, 1)
		tEsim[i, 1] = Float64[]; tEsim[i, 2] = Float64[]; tEsim[i, 3] = Float64[];

		qtre = SNaQ.deepcopynetwork(tre)
		for t in tiplabels(qtre)
			if !(t ∈ taxa[ts])
				PhyloNetworks.deleteleaf!(qtre, t; nofuse=true, simplify=true, unroot=false, multgammas=false, keeporiginalroot=true)
			end
		end

		# Right now the root could be at the top of a string of trivial edges, which will cause issues later
		PhyloNetworks.deleteaboveLSA!(qtre)

		# push!(tre_trims, qtre)

		sibs, is_ab_c_d, t1, t2 = get_qtype_t1_t2(qtre)
		Qremap = get_Q_remap(sibs, taxa[ts])

		for _ = 1:ngt
			simt, simQ = if is_ab_c_d
				simt_ab_c_d(t1, t2)
			else
				simt_ab_cd(t1, t2)
			end
			simQ = Qremap[simQ]
			push!(tEsim[i, simQ], simt)
		end

		SNaQ.incrtaxaidx!(ts)
	end
	return tEsim
end


function gather_quartet_distributions(tre::HybridNetwork)::Vector{QTSingleQuartetDistribution}
	distns = Vector{QTSingleQuartetDistribution}();
	ts=[1,2,3,4];
	taxa = sort(tiplabels(tre));
	for i = 1:binomial(tre.numtaxa, 4)
		qtre = SNaQ.deepcopynetwork(tre)
		for t in tiplabels(qtre)
			if !(t ∈ taxa[ts])
				PhyloNetworks.deleteleaf!(qtre, t; nofuse=true, simplify=true, unroot=false, multgammas=false, keeporiginalroot=true)
			end
		end

		# Right now the root could be at the top of a string of trivial edges, which will cause issues later
		PhyloNetworks.deleteaboveLSA!(qtre)

		sibs, is_ab_c_d, t1_edges, t2_edges = get_qtype_t1_t2(qtre)
		Qremap = get_Q_remap(sibs, taxa[ts])

		push!(distns, QTSingleQuartetDistribution(!is_ab_c_d, Qremap[1], [e.number for e in t1_edges], [e.number for e in t2_edges]))
		SNaQ.incrtaxaidx!(ts);
	end
	return distns
end

function gathermixturedistributions(net::HybridNetwork)
	SNaQ.gatheroptimizationinfo(net);	# just makes sure edge and node numbers
										# are set properly b/c we use them as keys later

	dtres, hybtuples = get_displayed_trees_and_hybrid_combinations(net);
	numbermap = getnumbermap(net);

	qdists = [gather_quartet_distributions(n) for n in dtres]
	concat_distns = Array{QTDistribution}(undef, length(qdists[1]))
	for i in eachindex(concat_distns)
		concat_distns[i] = QTDistribution(
			[qd[i] for qd in qdists],
			hybtuples,
			numbermap
		)
	end
	return concat_distns
end

gathertdistributions(net::HybridNetwork) =
	TDistribution.(gathermixturedistributions(net));

### This implementation would be faster but for some reason doesn't work (very hard to find bug)
# function gathermixturedistributions(net::HybridNetwork)
# 	numbermap = getnumbermap(net);
# 	distns = Vector{QTDistribution}();
# 	ts = [1, 2, 3, 4];
# 	taxa = sort(tiplabels(net));

# 	for i = 1:binomial(net.numtaxa, 4)
# 		qnet = getsubnet(net, taxa[ts])
# 		PhyloNetworks.deleteaboveLSA!(qnet)

# 		push!(distns, get_qnet_mixture_distribution(qnet, numbermap))
# 		SNaQ.incrtaxaidx!(ts);
# 	end
# 	return distns
# end

# function getsubnet(n::HybridNetwork, tax::Vector{String})::HybridNetwork
# 	length(tax) == 4 || error("tax is not of length 4")
# 	n = SNaQ.deepcopynetwork(n);
# 	for Lname in tiplabels(n)
# 		Lname in tax || PhyloNetworks.deleteleaf!(n, Lname; nofuse=true, simplify=true, unroot=false, multgammas=false, keeporiginalroot=true)
# 	end
# 	return n
# end

# function get_qnet_mixture_distribution(qnet::HybridNetwork, numbermap::Dict)::QTDistribution
# 	dtres, hybtuples = get_displayed_trees_and_hybrid_combinations(qnet);
	
# 	dists = Array{QTSingleQuartetDistribution}(undef, length(dtres));
# 	for i in eachindex(dtres)
# 		PhyloNetworks.deleteaboveLSA!(dtres[i])
# 		sibs, is_ab_c_d, t1_edges, t2_edges = get_qtype_t1_t2(dtres[i])
# 		Qremap = get_Q_remap(sibs, sort(tiplabels(qnet)))

# 		dists[i] = QTSingleQuartetDistribution(!is_ab_c_d, Qremap[1], [e.number for e in t1_edges], [e.number for e in t2_edges])
# 	end

# 	return QTDistribution(
# 		dists,
# 		hybtuples,
# 		numbermap
# 	)
# end


"""
Takes as input a network `net` with either 0 hybrids or the
restriction that each hybrid node have at most 1 descendant child.
This restriction is what allows us to look at displayed trees
instead of parental trees: the coalescent history of networks of
this type are fully determined by their displayed trees (this is
not the case for generic networks, or even most very simple networks).

Developer note: we gather displayed trees with our own code 

Returns a named Tuple with the following values:
- `dtres::Vector{HybridNetwork}`: the displayed trees of `net`
- `hybsettings::Vector{Vector{Tuple{PhyloNetworks.Node,Bool}}}`:
	this is a vector of vectors of `Tuple` objects used by `QTDistribution`
	to keep track of whether the major or minor edge of each hybrid edge is
	being traversed to obtain the displayed tree. This is used to compute
	the probability of each displayed tree (the product of the gammas)
	and the first and second derivatives of that probability (first and
	second derivatives of the product of the gammas, w.r.t. any given gamma
	parameter).
"""
function get_displayed_trees_and_hybrid_combinations(net::HybridNetwork)
	if net.numhybrids == 0
		return (dtres = HybridNetwork[net], hybsettings=Vector{Tuple{Node,Bool}}[])
	end

	Hs = net.hybrid;
	γs = [getparentedgeminor(H).gamma for H in Hs];
	Hmaj = trues(length(Hs))
	
	dtres = alldisplayedtrees(net, -1.0; nofuse=true, unroot=false, multgammas=true, keeporiginalroot=true)
	length(dtres) == 2^length(Hs) || error("Expected $(2^length(Hs)) displayed trees, found $(length(dtres)) instead $(writenewick(net; round=true)).")

	probs = zeros(2^length(Hs))
	hybsettings = Array{Vector{Tuple{Node, Bool}}}(undef, length(probs))
	
	for i in eachindex(probs)
		p::Float64 = 1.0
		hybsetting = Array{Tuple{Node, Bool}}(undef, length(Hs))
		for iH in eachindex(Hs)
			p *= Hmaj[iH] ? 1.0 - γs[iH] : γs[iH]
			hybsetting[iH] = (Hs[iH], Hmaj[iH])
		end
		probs[i] = p
		hybsettings[i] = hybsetting

		# Increment the Hmaj bits
		i == length(probs) && continue
		i = findlast(Hmaj)
		Hmaj[i] = false
		Hmaj[(i+1):end] .= true
	end

	return (dtres=dtres, hybsettings=hybsettings)
end


"""
Maps the number of an object (`Edge` or `Node`) to a `Tuple`
containing the object itself in the network and the relevant
parameter index for optimization purposes. We use numbers here
instead of indices because we need to be able to know what the
`Edge` / `Node` numbers in displayed trees are referring to
in the network.
"""
function getnumbermap(net::HybridNetwork)::Dict{Int64, Tuple{Union{Node,Edge}, Int64}}
	idxobjmap = SNaQ.gatheroptimizationinfo(net, true)[3];
	return Dict{Int64, Tuple{Union{Node,Edge}, Int64}}(
		idxobjmap[k].number => (idxobjmap[k], k) for k in keys(idxobjmap)
	)
end


function gather_quartets(tre::HybridNetwork)::Vector{HybridNetwork}
	ts=[1,2,3,4];
	taxa = sort(tiplabels(tre));
	tres = Vector{HybridNetwork}();
	for i = 1:size(tD, 1)
		qtre = SNaQ.deepcopynetwork(tre)
		for t in tiplabels(qtre)
			if !(t ∈ taxa[ts])
				PhyloNetworks.deleteleaf!(qtre, t; nofuse=true, simplify=true, unroot=false, multgammas=false, keeporiginalroot=true)
			end
		end

		# Right now the root could be at the top of a string of trivial edges, which will cause issues later
		PhyloNetworks.deleteaboveLSA!(qtre)
		push!(tres, qtre)
		SNaQ.incrtaxaidx!(ts);
	end
	return tres
end


"""
Returns `Tuple{Int64, Float64}` where the `Int64` is the
quartet index, and `Float64` is the branch length.
"""
function draw(qtdist::QTDistribution; atol::Float64=1e-8)::Tuple{Int64, Float64}
	r = rand();
	p1 = fQ(qtdist, 1); p2 = fQ(qtdist, 2);
	whichQ = if r < p1
		1
	elseif r < p1 + p2
		2
	else
		3
	end

	return (whichQ, draw(TGivenQDistribution(qtdist, whichQ), atol=atol))
end

function draw(tgqdist::TGivenQDistribution; atol::Float64=1e-8)::Float64
	rcrit = rand();
	root_equation(x::Float64) = Distributions.cdf(tgqdist, x) - rcrit
	try
		return find_zero(root_equation, (0., 100.); atol=atol)
	catch e
		@error "Failed to draw from $(tgqdist): root equation is $(root_equation(0.0)) at 0 and $(root_equation(100.0)) at 100 (u = $rcrit)"
		rethrow(e)
	end
end

function draw(qtdist::QTDistribution, samples::Int64; atol::Float64=1e-8)::Array{Vector{Float64}}
	samples >= 1 || error("`samples` must be at least 1.")
	vals = Array{Vector{Float64}}(undef, 3)

	p1 = fQ(qtdist, 1); p2 = fQ(qtdist, 2);
	rqs = rand(samples);
	nq1 = sum(rqs .<= p1)
	nq3 = sum(rqs .> p1 + p2)
	nq2 = samples - nq1 - nq3

	vals[1] = Array{Float64}(undef, nq1)
	vals[2] = Array{Float64}(undef, nq2)
	vals[3] = Array{Float64}(undef, nq3)

	tgqdist1 = TGivenQDistribution(qtdist, 1)
	for i = 1:nq1
		vals[1][i] = draw(tgqdist1, atol=atol)
	end
	tgqdist2 = TGivenQDistribution(qtdist, 2)
	for i = 1:nq2
		vals[2][i] = draw(tgqdist2, atol=atol)
	end
	tgqdist3 = TGivenQDistribution(qtdist, 3)
	for i = 1:nq3
		vals[3][i] = draw(tgqdist3, atol=atol)
	end

	return vals
end
