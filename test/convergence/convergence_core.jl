# Shared code for `generate_data.jl` and `runconvergence.jl`. Loaded on every worker process.

using PhyloCLRT, PhyloNetworks, PhyloCoalSimulations, SNaQ, Random, Distributed

include(joinpath(@__DIR__, "cases.jl"))

const CONV_DATA_DIR = joinpath(@__DIR__, "data")
const CONV_MAXEVAL = 1000	# the package default in `clrtest`, `icscore`, etc.

convdataset(name::String) = CONV_DATASETS[findfirst(d -> d.name == name, CONV_DATASETS)]
convcase(name::String) = CONV_CASES[findfirst(c -> c.name == name, CONV_CASES)]

gtsfile(dataset) = joinpath(CONV_DATA_DIR, "$(dataset.name)_gts.tre")
startsfile(case) = joinpath(CONV_DATA_DIR, "$(case.name)_starts.tre")

# Starts are stored in this order: the true parameters, the default start, then the random starts.
startlabels(case) = vcat(["truth", "default"], ["random$i" for i in 1:case.nrandom])

# The true parameters of `case`, i.e. the generating network, placed into `case.fit` if they differ
function truthnet(case)::HybridNetwork
	dataset = convdataset(case.data)
	truenet = readnewick(CONV_NETS[dataset.net])
	case.fit == dataset.net && return truenet
	embedded = PhyloCLRT.embednull(truenet, readnewick(CONV_NETS[case.fit]))
	isnothing(embedded) && error("$(case.fit) does not contain $(dataset.net) (case $(case.name))")
	return embedded
end

function loaddata(case)
	gts = readmultinewick(gtsfile(convdataset(case.data)))
	return PhyloCLRT.GeneTreeData(gts, sort(tiplabels(gts[1])))
end

loadstart(case, i::Int)::HybridNetwork = readnewick(readlines(startsfile(case))[i])

# Optimization bounds of each model (`optimizeparameters∇!` for :QT and :T, SNaQ for :Q)
function parambounds(model::Symbol, isγ::Bool)::Tuple{Float64, Float64}
	model == :Q && return (0.0, isγ ? 1.0 : 25.0)
	return (0.0000001, isγ ? 0.9999999 : 25.0)
end

# Parameters of `net` in optimization order, and which of them are γs
function optparams(net::HybridNetwork)
	_, _, idxobjmap, params, _, _, _ = SNaQ.gatheroptimizationinfo(net, false)
	isγ = [idxobjmap[i] isa PhyloNetworks.Node for i in eachindex(params)]
	return params, isγ
end

# Largest gradient entry per gene tree, ignoring components that point out of the feasible box
function maxprojectedgradient(fit)::Float64
	g = PhyloCLRT.∇logf(fit)
	x, isγ = optparams(fit.net)
	pg = 0.0
	for i in eachindex(g)
		lb, ub = parambounds(fit.model, isγ[i])
		gi = if x[i] <= lb + 1e-6
			max(g[i], 0.0)
		elseif x[i] >= ub - 1e-6
			max(-g[i], 0.0)
		else
			abs(g[i])
		end
		pg = max(pg, gi)
	end
	return pg / length(fit.data.gts)
end

function convfit(case, start::HybridNetwork, data)
	seconds = @elapsed fit = PhyloCLRT.fitmodel(HybridNetwork[start], data; model=case.model, maxeval=CONV_MAXEVAL)
	return fit, seconds
end

# Phase 1: one fit of `case` from its `i`th start
function runstart(item::Tuple{String, Int})
	case = convcase(item[1])
	i = item[2]
	data = loaddata(case)
	fit, seconds = convfit(case, loadstart(case, i), data)
	params, isγ = optparams(fit.net)
	inbounds = all(parambounds(case.model, isγ[j])[1] <= params[j] <= parambounds(case.model, isγ[j])[2] for j in eachindex(params))
	return (case=case.name, model=String(case.model), start=startlabels(case)[i], loglik=fit.loglik,
		seconds=seconds, inbounds=inbounds, params=join(params, ";"), newick=writenewick(fit.net))
end

# Phase 2: checks at the best fit of `case`, given as a newick string
function runcheck(item::Tuple{String, String})
	case = convcase(item[1])
	data = loaddata(case)
	best = readnewick(item[2])

	fit = PhyloCLRT.ModelFit(best, data, case.model, 0.0, 1.0)
	pg = maxprojectedgradient(fit)
	refit, restartseconds = convfit(case, best, data)
	truthLL = PhyloCLRT._objective(truthnet(case), data, case.model, 0.0, 1.0)
	return (case=case.name, ngt=length(data.gts), npar=PhyloCLRT.npar(fit), truthloglik=truthLL,
		bestloglik_reeval=fit.loglik, restartloglik=refit.loglik, restartseconds=restartseconds, maxprojgrad=pg)
end

# The marginal model uses `@threads :static`, which errors while any other `@threads` loop is running,
# so its items run first, one at a time in the calling task (each is threaded internally).
runsserially(item::Tuple) = convcase(item[1]).model == :T

# Uses worker processes when there are any, and threads otherwise. Results are in the order of `items`.
function convmap(f, items::Vector)
	nprocs() > 1 && return pmap(f, items)
	Threads.nthreads() == 1 && return map(f, items)
	results = Vector{Any}(undef, length(items))
	for i in eachindex(items)
		runsserially(items[i]) && (results[i] = f(items[i]))
	end
	tasks = Dict(i => Threads.@spawn(f(items[i])) for i in eachindex(items) if !runsserially(items[i]))
	for (i, task) in tasks
		results[i] = fetch(task)
	end
	return identity.(results)
end
