# Vuong's (1989) non-nested likelihood ratio test from per-gene-tree composite log-likelihoods.
# Under the null that A and B are equally close to the truth, the standardized sum of the
# per-gene-tree differences ℓB - ℓA is asymptotically standard normal.

# Per-gene-tree composite log-likelihoods (up to a constant shared by A and B) of `fit`
function _genetreeloglik(fit::ModelFit)::Vector{Float64}
	if fit.model == :Q
		x = SNaQ.gatherparams(fit.net)
		α = rhotoalpha(fit.ρ)
		return [SNaQ.computelossandgradient!(fit.eqns, x, zeros(length(x)), cf, α) for cf in genetreeCFs(fit.data)]
	end
	ϵ = fit.ϵ
	if fit.model == :QT
		return [ϵ == 0.0 ? logf(fit.dists, tD) : smoothlogf(fit.dists, tD, ϵ) for tD in genetreetDs(fit.data)]
	end
	tds = TDistribution.(fit.dists)
	return [ϵ == 0.0 ? logf(tds, marginalizetD(tD)) : smoothlogf(tds, marginalizetD(tD), ϵ) for tD in genetreetDs(fit.data)]
end

"""
	vuongnonnested([model,] A, B, gts; ρ=1.0, ϵ=0.0, maxeval=1000)

Vuong's non-nested test of network `A` against network `B` using gene trees `gts`, which need not
be nested. `model` is `:quartet` (the default), `:marginal`, `:joint`, or `:all`, as in
[`clrtest`](@ref). Both networks' numerical parameters are fit to `gts` first.

Returns a named tuple with `statistic` (the standardized sum of the per-gene-tree composite
log-likelihood differences, asymptotically standard normal when `A` and `B` fit equally well),
`pvalue` (one-sided, small when `B` fits better than `A`), and the maximized log-likelihoods
`loglikA` and `loglikB`. With `model=:all`, a named tuple of these with fields `quartet`,
`marginal`, and `joint`.
"""
function vuongnonnested(model::Symbol, A::HybridNetwork, B::HybridNetwork, gts::Vector{HybridNetwork};
	ρ::Float64=1.0, ϵ::Float64=0.0, maxeval::Int=1000)

	return _bymodel(model, ϵ) do m, ϵm
		taxa = _checkinputs([A, B], gts, m, ϵm)
		data = GeneTreeData(gts, taxa)
		fitA = fitmodel(HybridNetwork[A], data; model=m, ϵ=ϵm, maxeval=maxeval, ρ=ρ)
		fitB = fitmodel(HybridNetwork[B], data; model=m, ϵ=ϵm, maxeval=maxeval, ρ=ρ)
		vuongnonnested(fitA, fitB)
	end
end
vuongnonnested(A::HybridNetwork, B::HybridNetwork, gts::Vector{HybridNetwork}; kwargs...) =
	vuongnonnested(:quartet, A, B, gts; kwargs...)

function vuongnonnested(fitA::ModelFit, fitB::ModelFit)
	fitA.model == fitB.model || throw(ArgumentError("Both fits must use the same model."))
	fitA.ϵ == fitB.ϵ || throw(ArgumentError("Both fits must use the same ϵ."))
	d = _genetreeloglik(fitB) .- _genetreeloglik(fitA)
	statistic = sum(d) / sqrt(length(d) * var(d))
	return (statistic = statistic, pvalue = ccdf(Normal(), statistic), loglikA = fitA.loglik, loglikB = fitB.loglik)
end
