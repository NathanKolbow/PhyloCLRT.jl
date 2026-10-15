
# `taxa` must be sorted. Rows of the result correspond to the quartets of `taxa`.
function observedtdistribution(gts::Vector{HybridNetwork}; taxa::Vector{String}=alltaxa(gts))::Matrix{Vector{Float64}}
	uqtax = taxa
	tmat =Matrix{Vector{Float64}}(undef, binomial(length(uqtax), 4), 3)
	for i in eachindex(tmat)
		tmat[i] = Float64[]
	end

	for gt in gts
		append_t_distribution!(gt, uqtax, tmat)
	end
	return tmat
end

# All gene trees use the same `taxa` so that their rows line up even when some are missing taxa
genetreeobservedtdistributions(gts::Vector{HybridNetwork}; taxa::Vector{String}=alltaxa(gts))::Vector{Matrix{Vector{Float64}}} =
	[observedtdistribution(HybridNetwork[gt]; taxa=taxa) for gt in gts]

alltaxa(gts::Vector{HybridNetwork})::Vector{String} = sort(unique(reduce(vcat, [tiplabels(gt) for gt in gts])))

function marginalizetD(tD::Matrix{Vector{Float64}})::Matrix{Float64}
	ngt = length(tD[1, 1]) + length(tD[1, 2]) + length(tD[1, 3])
	ts::Matrix{Float64} = Matrix{Float64}(undef, size(tD, 1), ngt)
	for i in axes(tD, 1)
		j = 0
		for q = 1:3
			for t in tD[i, q]
				j += 1
				ts[i, j] = t
			end
		end
	end
	return ts
end

function append_t_distribution!(gt::HybridNetwork, alltax::Vector{String}, tmat::Matrix{Vector{Float64}})
	gttax = sort(tiplabels(gt))

	gttax_to_alltax = [findfirst(gt -> alltax[i] == gt, gttax) for i in eachindex(alltax)];
	parammap::Dict{Int64, Int64} = Dict([E.number => j for (j, E) in enumerate(gt.edge)])
	reverse_parammap::Dict{Int64, PhyloNetworks.Edge} = Dict([j => E for (j, E) in enumerate(gt.edge)])

	ts = Int64[1,2,3,4];
	for i = 1:binomial(length(alltax), 4)
		if any(t -> isnothing(gttax_to_alltax[t]), ts)
			SNaQ.incrtaxaidx!(ts)
			continue
		end

		cfeq = SNaQ.trytreelikequartet(gt, alltax[ts], parammap).eqn
		edges = [reverse_parammap[ce] for ce in cfeq.coal_edges]

		any(e -> e.length < 0, edges) && error("??")

		edge_ts = [E.length for E in edges]
		push!(tmat[i, cfeq.which_coal], sum(edge_ts; init=0.0))

		SNaQ.incrtaxaidx!(ts)
	end
end




# Edge length distributions depend on the location of the root, so to implement this
# we would need to fork SNaQ.jl (treechild-galled) and create a custom
# RootedRecursiveCFEquation (mainly editing the `trytreelikequartet` function)
# where each quartet has additional information:
# - Type of quartet ((a,b),(c,d)) or (((a,b),c),d)
# - ab_edges, cd_edges (instead of coal_edges), b/c when root matters it also matters
#   which edges only (a,b) can coalesce during, which only (c,d) can coalesce during,
#   and so on.

# Does the expectation of the edge length distributions depend on the root?
