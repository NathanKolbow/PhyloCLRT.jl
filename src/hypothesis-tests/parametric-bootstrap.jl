# Parametric bootstrap for the composite likelihood tests and information criteria.
# Gene trees are simulated whole (not quartet by quartet) under the fitted H0 so that
# dependence between quartets within a gene tree, the γ = 0 boundary, and the
# unidentified hybrid edge lengths at γ = 0 are all accounted for.
#
# Davison & Hinkley (1997). Bootstrap Methods and their Application, ch. 4.
# Beran (1988). Prepivoting test statistics. JASA 83(403), 687–697.


"""
Gene trees along with their observed summaries (t-distributions for the QT and T models, concordance
factors for the Q model), which are shared by the H0 and H1 fits. Each summary is only computed
the first time it is asked for. Per-gene-tree summaries are needed for J and H.
"""
mutable struct GeneTreeData
	gts::Vector{HybridNetwork}
	taxa::Vector{String}
	tD::Union{Nothing, Matrix{Vector{Float64}}}
	tDs::Union{Nothing, Vector{Matrix{Vector{Float64}}}}
	cf::Union{Nothing, Matrix{Float64}}
	cfs::Union{Nothing, Vector{Matrix{Float64}}}
end
GeneTreeData(gts::Vector{HybridNetwork}, taxa::Vector{String}) = GeneTreeData(gts, taxa, nothing, nothing, nothing, nothing)

function observedtD(data::GeneTreeData)
	isnothing(data.tD) && (data.tD = observedtdistribution(data.gts; taxa=data.taxa))
	return data.tD
end

function genetreetDs(data::GeneTreeData)
	if isnothing(data.tDs)
		data.tDs = genetreeobservedtdistributions(data.gts; taxa=data.taxa)
	end
	return data.tDs
end

function observedCFs(data::GeneTreeData)
	if isnothing(data.cf)
		cf = gts2CFs(data.gts)
		size(cf, 1) == binomial(length(data.taxa), 4) ||
			throw(ArgumentError("The gene trees do not contain every quartet of the taxa, which the Q model requires."))
		data.cf = cf
	end
	return data.cf
end

genetreeCFs(data::GeneTreeData) = (isnothing(data.cfs) && (data.cfs = [gts2CFs([gt]) for gt in data.gts]); data.cfs)


"""
A network fit to `data` under the QT (`model=:QT`), T (`model=:T`), or Q (`model=:Q`) model, with
smoothing `ϵ` for QT and T and inheritance correlation `ρ` for Q. `loglik` is the maximized objective
(for H1 this can be H0's value, see `_fitH1`). The gradient, sensitivity, and variability are at `net`
and are computed the first time they are asked for. `dists` is only used by QT and T, and `eqns` by Q.
"""
mutable struct ModelFit
	net::HybridNetwork
	data::GeneTreeData
	model::Symbol
	ϵ::Float64
	ρ::Float64
	dists::Vector{QTDistribution}
	eqns::Vector{QuartetData}
	loglik::Float64
	grad::Union{Nothing, Vector{Float64}}
	sens::Union{Nothing, Matrix{Float64}}
	var::Union{Nothing, Matrix{Float64}}
end
function ModelFit(net::HybridNetwork, data::GeneTreeData, model::Symbol, ϵ::Float64, ρ::Float64=1.0)
	if model == :Q
		eqns = findquartetequations(net)[1]
		return ModelFit(net, data, model, ϵ, ρ, QTDistribution[], eqns, _qobjective(eqns, net, data, ρ), nothing, nothing, nothing)
	end
	ds = gathermixturedistributions(net)
	return ModelFit(net, data, model, ϵ, ρ, ds, QuartetData[], _objective(ds, data, model, ϵ), nothing, nothing, nothing)
end

function _objective(ds::Vector{QTDistribution}, data::GeneTreeData, model::Symbol, ϵ::Float64)::Float64
	tD = observedtD(data)
	if model == :QT
		return ϵ == 0.0 ? logf(ds, tD) : smoothlogf(ds, tD, ϵ)
	end
	mds, mts = TDistribution.(ds), marginalizetD(tD)
	return ϵ == 0.0 ? logf(mds, mts) : smoothlogf(mds, mts, ϵ)
end

# Composite log-likelihood of the observed CFs, n * Σ_q Σ_k ô_qk log e_qk. SNaQ's loss is this less n * Σ ô log ô.
function _qobjective(eqns::Vector{QuartetData}, net::HybridNetwork, data::GeneTreeData, ρ::Float64)::Float64
	cf = observedCFs(data)
	params = SNaQ.gatherparams(net)
	score = SNaQ.computelossandgradient!(eqns, params, zeros(length(params)), cf, rhotoalpha(ρ))
	return length(data.gts) * (score + sum(o -> o > 0.0 ? o * log(o) : 0.0, cf))
end

# The objective at `net` as-is, without any fitting
_objective(net::HybridNetwork, data::GeneTreeData, model::Symbol, ϵ::Float64, ρ::Float64)::Float64 =
	model == :Q ? _qobjective(findquartetequations(net)[1], net, data, ρ) : _objective(gathermixturedistributions(net), data, model, ϵ)

npar(fit::ModelFit)::Int = fit.model == :Q ? SNaQ.countoptimizationparams(fit.net) : length(fit.dists[1].numbermap)
logf(fit::ModelFit)::Float64 = fit.loglik

function ∇logf(fit::ModelFit)::Vector{Float64}
	if isnothing(fit.grad)
		fit.grad = if fit.model == :Q
			params = SNaQ.gatherparams(fit.net)
			grad = zeros(length(params))
			SNaQ.computelossandgradient!(fit.eqns, params, grad, observedCFs(fit.data), rhotoalpha(fit.ρ))
			length(fit.data.gts) .* grad
		elseif fit.model == :QT
			tD = observedtD(fit.data)
			fit.ϵ == 0.0 ? ∇logf(fit.dists, tD) : smooth∇logf(fit.dists, tD, fit.ϵ)
		else
			mds, mts = TDistribution.(fit.dists), marginalizetD(observedtD(fit.data))
			fit.ϵ == 0.0 ? ∇logf(mds, mts) : smooth∇logf(mds, mts, fit.ϵ)
		end
	end
	return fit.grad
end

# For Q, `computeHessian` and `compute_Jacobian_1gt` both divide by the number of quartets,
# so J and H have the same scale, which is all that the tests and ICs depend on.
function sensitivity(fit::ModelFit)::Matrix{Float64}
	if isnothing(fit.sens)
		if fit.model == :Q
			fit.sens = computeHessian(fit.net, fit.eqns, observedCFs(fit.data), fit.ρ)
		else
			ds = fit.model == :QT ? fit.dists : TDistribution.(fit.dists)
			tDs = genetreetDs(fit.data)
			fit.sens = fit.ϵ == 0.0 ? sensitivity(ds, tDs) : smoothsensitivity(ds, tDs, fit.ϵ)
		end
	end
	return fit.sens
end

function variability(fit::ModelFit)::Matrix{Float64}
	if isnothing(fit.var)
		if fit.model == :Q
			cfs = genetreeCFs(fit.data)
			np = SNaQ.countoptimizationparams(fit.net)
			J = zeros(np, np)
			for cf in cfs
				J .+= compute_Jacobian_1gt(fit.net, fit.eqns, cf, fit.ρ)
			end
			fit.var = J ./ (length(cfs) - 1)
		else
			ds = fit.model == :QT ? fit.dists : TDistribution.(fit.dists)
			tDs = genetreetDs(fit.data)
			fit.var = fit.ϵ == 0.0 ? variability(ds, tDs) : smoothvariability(ds, tDs, fit.ϵ)
		end
	end
	return fit.var
end


"""
Fits the numerical parameters of a copy of each network in `starts` to `data` and
returns the `ModelFit` with the highest objective. The root and topology are never changed.
"""
function fitmodel(starts::Vector{HybridNetwork}, data::GeneTreeData; model::Symbol=:QT, ϵ::Float64=0.0, maxeval::Int=1000, ρ::Float64=1.0)::ModelFit
	best::Union{Nothing, ModelFit} = nothing
	for start in starts
		net = SNaQ.deepcopynetwork(start)
		if model == :Q
			SNaQ.fitnumericalparameters!(net, findquartetequations(net)[1], observedCFs(data), ρ; maxeval=maxeval)
		elseif model == :QT
			optimizeparameters∇!(net, observedtD(data), ϵ; maxeval=maxeval, verbose=false)
		else
			optimizetparameters∇!(net, observedtD(data), ϵ; maxeval=maxeval, verbose=false)
		end
		fit = ModelFit(net, data, model, ϵ, ρ)
		if isnothing(best) || fit.loglik > best.loglik
			best = fit
		end
	end
	return best
end


"""
Returns a copy of `H1` whose parameters give the same likelihood as `H0`, i.e. `H0`'s
branch lengths and γs placed into `H1` with the extra hybrids' minor γs set to 0.
Returns `nothing` if no set of `H1`'s hybrids can be removed to recover `H0` (with the same root).

Edges are matched by their hardwired cluster. Removing a hybrid leaves chains of
edges with the same cluster in `H1`, so each `H0` edge length is split evenly along its chain.
"""
function embednull(H0::HybridNetwork, H1::HybridNetwork)::Union{Nothing, HybridNetwork}
	taxa = sort(tiplabels(H1))
	sort(tiplabels(H0)) == taxa || return nothing
	nextra = H1.numhybrids - H0.numhybrids
	nextra >= 0 || return nothing

	H0edges = Dict(_clusterkey(E, taxa) => E for E in H0.edge)
	length(H0edges) == length(H0.edge) || return nothing

	for mask in 0:(2^H1.numhybrids - 1)
		count_ones(mask) == nextra || continue
		extra = [i for i in 1:H1.numhybrids if (mask >> (i-1)) & 1 == 1]

		# Copies keep edge numbers, which is how we map edges of `R` back to `net`
		net = SNaQ.deepcopynetwork(H1)
		R = SNaQ.deepcopynetwork(H1)
		minors = [getparentedgeminor(R.hybrid[i]) for i in extra]
		try
			for E in minors
				PhyloNetworks.deletehybridedge!(R, E, true, false, false, false, true)
			end
		catch
			continue
		end

		chains = Dict{Tuple{Vector{Bool}, Bool, Bool}, Vector{Int}}()
		for E in R.edge
			push!(get!(chains, _clusterkey(E, taxa), Int[]), E.number)
		end
		Set(keys(chains)) == Set(keys(H0edges)) || continue

		netedges = Dict(E.number => E for E in net.edge)
		for (key, nums) in chains
			E0 = H0edges[key]
			E0.length < 0.0 && continue	# missing lengths (e.g. external edges) don't matter
			for num in nums
				netedges[num].length = E0.length / length(nums)
			end
		end
		Redges = Dict(E.number => E for E in R.edge)
		for (i, H) in enumerate(net.hybrid)
			γ = i in extra ? 0.0 : H0edges[_clusterkey(Redges[getparentedgeminor(H).number], taxa)].gamma
			getparentedgeminor(H).gamma = γ
			getparentedge(H).gamma = 1.0 - γ
		end
		return net
	end
	return nothing
end
_clusterkey(E::Edge, taxa::Vector{String}) = (PhyloNetworks.hardwiredcluster(E, taxa), E.hybrid, E.ismajor)


"""
Returns a copy of `net` with its edges directed from its current root if that root is valid,
otherwise rooted on the first edge that yields a valid rooting (e.g. quartet-model networks
are semi-directed). The copy is always marked as rooted, which `net` may not be (SNaQ output).
"""
function _rooted(net::HybridNetwork)::HybridNetwork
	try
		curr = SNaQ.deepcopynetwork(net)
		directedges!(curr)
		return curr
	catch
	end
	for i in eachindex(net.edge)
		curr = SNaQ.deepcopynetwork(net)
		try
			rootonedge!(curr, curr.edge[i])
			directedges!(curr)
			return curr
		catch
			continue
		end
	end
	throw(ArgumentError("Could not find a valid rooting of the network."))
end


"""
Simulates one gene tree per gene tree in `gts` under `H0`, pruning each simulated
gene tree to the taxa in its counterpart in `gts` so that missing data is reproduced.
`ρ` is the inheritance correlation; the QT model assumes fully dependent inheritance (ρ = 1).
"""
function simulatenull(rng::AbstractRNG, H0::HybridNetwork, gts::Vector{HybridNetwork}; ρ::Float64=1.0)::Vector{HybridNetwork}
	sim = SNaQ.deepcopynetwork(H0)
	for E in sim.edge E.length = max(E.length, 0.0) end	# external edges are stored as -1
	simgts = simulatecoalescent(rng, _rooted(sim), length(gts), 1; inheritancecorrelation=ρ)
	for (simgt, gt) in zip(simgts, gts)
		gttaxa = Set(tiplabels(gt))
		for name in tiplabels(simgt)
			name in gttaxa || deleteleaf!(simgt, name)
		end
	end
	return simgts
end


"""
A statistic `f(fit0::ModelFit, fit1::ModelFit)::Float64` to be bootstrapped.
`kind` is `:pvalue` (small values are extreme), `:ic` (an IC difference where
values > 0 prefer H1), or `:statistic` (large values are extreme).
"""
struct BootstrapStatistic
	name::Symbol
	f::Function
	kind::Symbol
end
BootstrapStatistic(name::Symbol, f::Function) = BootstrapStatistic(name, f, :statistic)
largerisextreme(s::BootstrapStatistic) = s.kind != :pvalue

const BOOTSTRAP_STATISTICS = BootstrapStatistic[
	BootstrapStatistic(:cLR, (f0, f1) -> 2 * (f1.loglik - f0.loglik), :statistic),
	BootstrapStatistic(:cLR_pvalue, (f0, f1) -> cLR(variability(f1), sensitivity(f1), f1.loglik, f0.loglik), :pvalue),
	BootstrapStatistic(:cLR1, (f0, f1) -> cLR1(variability(f1), sensitivity(f1), f1.loglik, f0.loglik), :pvalue),
	BootstrapStatistic(:cLR2, (f0, f1) -> cLR2(variability(f1), sensitivity(f1), f1.loglik, f0.loglik), :pvalue),
	BootstrapStatistic(:cw, (f0, f1) -> cw(variability(f1), sensitivity(f1), f1.loglik, f0.loglik).pvalue, :pvalue),
	BootstrapStatistic(:cwP, (f0, f1) -> cwP(f1.net, variability(f1), sensitivity(f1), f1.loglik, f0.loglik).pvalue, :pvalue),
	BootstrapStatistic(:cLRI, (f0, f1) -> cLRI(variability(f1), sensitivity(f1), ∇logf(f1), f1.loglik, f0.loglik).pvalue, :pvalue),
	BootstrapStatistic(:CLIC, (f0, f1) ->
		CLICstatistic(variability(f0), sensitivity(f0), f0.loglik) - CLICstatistic(variability(f1), sensitivity(f1), f1.loglik), :ic),
	BootstrapStatistic(:AIC, (f0, f1) -> AIC(f0.loglik, npar(f0)) - AIC(f1.loglik, npar(f1)), :ic),
	BootstrapStatistic(:BIC, (f0, f1) -> BIC(f0.loglik, length(f0.data.gts), npar(f0)) - BIC(f1.loglik, length(f1.data.gts), npar(f1)), :ic),
	BootstrapStatistic(:qAIC, (f0, f1) -> qAIC(f0.loglik, findquartetequations(f0.net)[1]) - qAIC(f1.loglik, findquartetequations(f1.net)[1]), :ic),
	BootstrapStatistic(:qBIC, (f0, f1) -> qBIC(f0.loglik, findquartetequations(f0.net)[1], length(f0.data.gts)) - qBIC(f1.loglik, findquartetequations(f1.net)[1], length(f1.data.gts)), :ic)
]

function _getstatistic(stat::Symbol)::BootstrapStatistic
	i = findfirst(s -> s.name == stat, BOOTSTRAP_STATISTICS)
	isnothing(i) && throw(ArgumentError("Unknown statistic :$stat. Options: $(join([s.name for s in BOOTSTRAP_STATISTICS], ", "))."))
	return BOOTSTRAP_STATISTICS[i]
end

# Some statistics (cLR, cw, cwP) draw from the global RNG, so each evaluation gets its
# own task with a seed taken from `rng` to keep results reproducible.
function _evaluate(s::BootstrapStatistic, fit0::ModelFit, fit1::ModelFit, seed::UInt64)::Float64
	try
		return Float64(fetch(@async (Random.seed!(seed); s.f(fit0, fit1))))
	catch e
		_isinterrupt(e) && rethrow(e)
		return NaN
	end
end
_isinterrupt(e) = e isa InterruptException || (e isa TaskFailedException && e.task.result isa InterruptException)


# H1 is fit from both `H1start` and from H0's fit placed into H1. The optimizer keeps γ above
# a small lower bound, so if H0's fit (γ = 0, which is in H1's parameter space) is better, then
# `loglik` is set to its value. `net` is left at the optimizer's γ, where J and H are defined.
function _fitH1(fit0::ModelFit, H1start::HybridNetwork, data::GeneTreeData, nested::Bool; model::Symbol=:QT, ϵ::Float64=0.0, maxeval::Int=1000, ρ::Float64=1.0)::ModelFit
	embedded = nested ? embednull(fit0.net, H1start) : nothing
	if isnothing(embedded)
		return fitmodel(HybridNetwork[H1start], data; model=model, ϵ=ϵ, maxeval=maxeval, ρ=ρ)
	end
	fit = fitmodel(HybridNetwork[H1start, embedded], data; model=model, ϵ=ϵ, maxeval=maxeval, ρ=ρ)
	fit.loglik = max(fit.loglik, _objective(embedded, data, model, ϵ, ρ))
	return fit
end

# One bootstrap replicate: returns (statistics, whether 2Δℓ < 0, error message or nothing)
function _replicate(seed::UInt64, stats::Vector{BootstrapStatistic}, H0::HybridNetwork, H1::HybridNetwork,
	gts::Vector{HybridNetwork}, taxa::Vector{String}, nested::Bool, fitargs::NamedTuple, ρ::Float64)

	rng = Xoshiro(seed)
	try
		data = GeneTreeData(simulatenull(rng, H0, gts; ρ=ρ), taxa)
		fit0 = fitmodel(HybridNetwork[H0], data; fitargs...)
		fit1 = _fitH1(fit0, H1, data, nested; fitargs...)
		negative = fit1.loglik < fit0.loglik - 1e-6 * max(1.0, abs(fit0.loglik))
		return [_evaluate(s, fit0, fit1, rand(rng, UInt64)) for s in stats], negative, nothing
	catch e
		_isinterrupt(e) && rethrow(e)
		return fill(NaN, length(stats)), false, sprint(showerror, e)
	end
end

function _bootstrapcore(stats::Vector{BootstrapStatistic}, H0::HybridNetwork, H1::HybridNetwork, gts::Vector{HybridNetwork};
	B::Int=999, model::Symbol=:QT, ϵ::Float64=0.0, maxeval::Int=1000, ρ::Float64=1.0, α::Float64=0.05, rng::AbstractRNG=Random.default_rng(), verbose::Bool=false)

	model in (:QT, :T, :Q) || throw(ArgumentError("`model` must be :QT, :T, or :Q (got :$model)."))
	model == :Q && ϵ != 0.0 && throw(ArgumentError("`ϵ` smooths the QT and T densities, so model=:Q requires ϵ=0."))
	B >= 1 || throw(ArgumentError("`B` must be at least 1."))
	taxa = sort(tiplabels(H1))
	sort(tiplabels(H0)) == taxa || throw(ArgumentError("H0 and H1 must have the same taxa."))
	all(gt -> issubset(tiplabels(gt), taxa), gts) || throw(ArgumentError("Gene trees have taxa that are not in H0 and H1."))
	model in (:T, :Q) && any(gt -> length(tiplabels(gt)) != length(taxa), gts) &&
		throw(ArgumentError("model=:$model requires every gene tree to have every taxon."))
	fitargs = (model=model, ϵ=ϵ, maxeval=maxeval, ρ=ρ)

	# Fit both models to the observed data in the same way they are fit to each replicate
	verbose && print("Fitting H0 and H1 to the observed data...")
	data = GeneTreeData(gts, taxa)
	fit0 = fitmodel(HybridNetwork[H0], data; fitargs...)
	embedded = embednull(fit0.net, H1)
	nested = !isnothing(embedded) &&
		isapprox(_objective(embedded, data, model, ϵ, ρ), fit0.loglik; rtol=1e-8, atol=1e-8)
	nested || @warn "H0 could not be embedded in H1 (same root, H1 with some hybrids removed). " *
		"H1 will only be fit from its own starting values, so 2Δℓ may be negative."
	fit1 = _fitH1(fit0, H1, data, nested; fitargs...)
	tobs = [_evaluate(s, fit0, fit1, rand(rng, UInt64)) for s in stats]
	verbose && println(" done.")

	# Each replicate gets its own seed, so results don't depend on the number of workers
	verbose && print("Running $B bootstrap replicates on $(nworkers()) worker$(nworkers() == 1 ? "" : "s")...")
	H0net, H1net = fit0.net, fit1.net
	reps = pmap(CachingPool(workers()), rand(rng, UInt64, B)) do seed
		_replicate(seed, stats, H0net, H1net, gts, taxa, nested, fitargs, ρ)
	end
	verbose && println(" done.")

	tB = stack(first.(reps); dims=1)
	nnegative = count(r -> r[2], reps)
	errors = filter(!isnothing, last.(reps))
	isempty(errors) || @warn "$(length(errors)) / $B bootstrap replicates failed. First error: $(errors[1])"
	nnegative > 0 && @warn "2Δℓ < 0 in $nnegative / $B bootstrap replicates."

	results = [_summarize(stats[j], tobs[j], tB[:, j]; α=α) for j in eachindex(stats)]
	return results, fit0, fit1, nested, nnegative
end

"""
p-value is (1 + #{replicates at least as extreme as observed}) / (1 + #{successful replicates}).
`pvalue_upper` counts failed replicates as extreme. `rejection_rate_under_H0` is how often the
un-bootstrapped test rejects at level `α` (`:pvalue`) or the IC prefers H1 (`:ic`) under the fitted H0.
"""
function _summarize(s::BootstrapStatistic, tobs::Float64, tB::Vector{Float64}; α::Float64=0.05)
	ok = filter(!isnan, tB)
	nfailed = length(tB) - length(ok)
	k = largerisextreme(s) ? count(>=(tobs), ok) : count(<=(tobs), ok)
	pvalue = isnan(tobs) ? NaN : (1 + k) / (1 + length(ok))
	rate = s.kind == :pvalue ? mean(ok .<= α) : s.kind == :ic ? mean(ok .> 0.0) : NaN
	return (
		test_statistic = tobs,
		pvalue = pvalue,
		pvalue_upper = isnan(tobs) ? NaN : (1 + k + nfailed) / (1 + length(tB)),
		mcse = length(ok) == 0 ? NaN : sqrt(pvalue * (1 - pvalue) / length(ok)),
		rejection_rate_under_H0 = length(ok) == 0 ? NaN : rate,
		bootstrap_statistics = tB,
		nfailed = nfailed
	)
end


"""
	parametricbootstrap(stat, H0, H1, gts; B=999, model=:QT, ϵ=0.0, maxeval=1000, ρ=1.0, α=0.05, rng=Random.default_rng(), verbose=false)

Parametric bootstrap test of `H0` against `H1` with gene trees `gts`. `H0` and `H1` must be
rooted the same way, and `H0` should be `H1` with some hybrids removed. Both are refit to `gts`
(starting from their current parameters), then `B` sets of gene trees are simulated under the
fitted `H0` and both models are refit to each.

`model` is `:QT` (joint), `:T` (marginal), or `:Q` (quartet CFs only, as in SNaQ). `:T` and `:Q`
need every gene tree to have every taxon, and `:Q` needs `ϵ=0`. `ρ` is the inheritance
correlation used to simulate gene trees, and also in the expected CFs of the Q model.

Replicates are run with `pmap`, so they are spread across any workers added with `addprocs`
(which need `@everywhere using PhyloCLRT`, and custom statistics defined `@everywhere`).

`stat` is the name of a built-in statistic (see `BOOTSTRAP_STATISTICS`), a `BootstrapStatistic`,
or a function `(fit0::ModelFit, fit1::ModelFit) -> Float64` where larger values are more extreme.
"""
function parametricbootstrap(stat::BootstrapStatistic, H0::HybridNetwork, H1::HybridNetwork, gts::Vector{HybridNetwork}; kwargs...)
	results, _, _, nested, nnegative = _bootstrapcore([stat], H0, H1, gts; kwargs...)
	return merge(results[1], (nested = nested, nnegative = nnegative))
end
parametricbootstrap(stat::Symbol, H0::HybridNetwork, H1::HybridNetwork, gts::Vector{HybridNetwork}; kwargs...) =
	parametricbootstrap(_getstatistic(stat), H0, H1, gts; kwargs...)
parametricbootstrap(stat::Function, H0::HybridNetwork, H1::HybridNetwork, gts::Vector{HybridNetwork}; kwargs...) =
	parametricbootstrap(BootstrapStatistic(:custom, stat), H0, H1, gts; kwargs...)


"""
	parametricbootstrapall(H0, H1, gts; statistics=BOOTSTRAP_STATISTICS, kwargs...)

Same as [`parametricbootstrap`](@ref) but for every statistic in `statistics`, all
computed on the same bootstrap replicates. Returns a `DataFrame` with one row per statistic.

Since AIC and BIC differences are 2Δℓ shifted by a constant, their p-values are the same
as that of `:cLR`, and `:cw` and `:cLR_pvalue` are the same test.
"""
function parametricbootstrapall(H0::HybridNetwork, H1::HybridNetwork, gts::Vector{HybridNetwork};
	statistics::Vector{BootstrapStatistic}=BOOTSTRAP_STATISTICS, kwargs...)

	results, fit0, fit1, nested, nnegative = _bootstrapcore(statistics, H0, H1, gts; kwargs...)
	table = DataFrame(
		statistic = [s.name for s in statistics],
		test_statistic = [r.test_statistic for r in results],
		pvalue = [r.pvalue for r in results],
		pvalue_upper = [r.pvalue_upper for r in results],
		mcse = [r.mcse for r in results],
		rejection_rate_under_H0 = [r.rejection_rate_under_H0 for r in results],
		nfailed = [r.nfailed for r in results]
	)
	return (
		table = table,
		bootstrap_statistics = Dict(s.name => r.bootstrap_statistics for (s, r) in zip(statistics, results)),
		H0fit = fit0,
		H1fit = fit1,
		nested = nested,
		nnegative = nnegative
	)
end
