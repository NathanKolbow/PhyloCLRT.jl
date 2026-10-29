# User-facing model comparison: single tests, information criteria, and model selection
# over several networks. All networks must be rooted, have the same taxa, and are only
# refit numerically (their topologies and roots are never changed).

"Tests available in [`clrtest`](@ref)."
const CL_TESTS = (:cLR, :cLRγ, :cLR1, :cLR2, :cLRI, :ESCLRT, :VuongNonNested)

"Tests in [`CL_TESTS`](@ref) that do not assume `H0` is nested in `H1`."
const NONNESTED_TESTS = (:ESCLRT, :VuongNonNested)

"Tests run by default in [`sequentialselection`](@ref)."
const DEFAULT_TESTS = (:cLR, :cLRγ, :VuongNonNested, :ESCLRT)

"Information criteria available in [`icscore`](@ref)."
const INFORMATION_CRITERIA = (:AIC, :BIC, :CLIC, :AICΨ, :BICΨ)


# Internal model names: :Q (quartet), :T (marginal), :QT (joint)
const MODEL_LABELS = (quartet = :Q, marginal = :T, joint = :QT)

function _models(model::Symbol)::Vector{Symbol}
	model in (:q, :Q, :quartet) && return [:Q]
	model in (:m, :M, :marginal) && return [:T]
	model in (:j, :J, :joint) && return [:QT]
	model == :all && return [:Q, :T, :QT]
	throw(ArgumentError("`model` must be :quartet, :marginal, :joint, or :all (got :$model)."))
end

# Runs `f(m, ϵ)` for the requested model(s); with `:all`, returns a named tuple with one entry per model
function _bymodel(f::Function, model::Symbol, ϵ::Float64)
	ms = _models(model)
	run(m) = f(m, m == :Q ? 0.0 : ϵ)
	model == :all || return run(ms[1])
	return NamedTuple{keys(MODEL_LABELS)}(Tuple(run(m) for m in ms))
end

function _checkinputs(nets::Vector{HybridNetwork}, gts::Vector{HybridNetwork}, model::Symbol, ϵ::Float64)::Vector{String}
	model in (:QT, :T, :Q) || throw(ArgumentError("`model` must be :QT, :T, or :Q (got :$model)."))
	model == :Q && ϵ != 0.0 && throw(ArgumentError("`ϵ` smooths the QT and T densities, so model=:Q requires ϵ=0."))
	taxa = sort(tiplabels(nets[end]))
	all(net -> sort(tiplabels(net)) == taxa, nets) || throw(ArgumentError("All networks must have the same taxa."))
	all(gt -> issubset(tiplabels(gt), taxa), gts) || throw(ArgumentError("Gene trees have taxa that are not in the networks."))
	model in (:T, :Q) && any(gt -> length(tiplabels(gt)) != length(taxa), gts) &&
		throw(ArgumentError("model=:$model requires every gene tree to have every taxon."))
	return taxa
end

# Fits H1 given H0's fit, starting from H0's parameters when H0 is nested in H1
function _fitalternative(fit0::ModelFit, H1::HybridNetwork, data::GeneTreeData; warn::Bool=true, fitargs...)
	embedded = embednull(fit0.net, H1)
	nested = !isnothing(embedded) &&
		isapprox(_objective(embedded, data, fit0.model, fit0.ϵ, fit0.ρ), fit0.loglik; rtol=1e-8, atol=1e-8)
	(nested || !warn) || @warn "H0 could not be embedded in H1 (same root, H1 with some hybrids removed). " *
		"H1 will only be fit from its own starting values, so 2Δℓ may be negative."
	return _fitH1(fit0, H1, data, nested; fitargs...), nested
end

function _cltest(test::Symbol, fit0::ModelFit, fit1::ModelFit; nsim::Int=20_000, rng::AbstractRNG=Random.default_rng())
	J, H = variability(fit1), sensitivity(fit1)
	ℓ1, ℓ0 = fit1.loglik, fit0.loglik
	statistic = 2 * (ℓ1 - ℓ0)
	if test == :cLR
		pvalue = cLR(J, H, ℓ1, ℓ0)
	elseif test == :cLR1
		pvalue = cLR1(J, H, ℓ1, ℓ0)
	elseif test == :cLR2
		pvalue = cLR2(J, H, ℓ1, ℓ0)
	elseif test == :cLRγ
		r = cLRγ(fit1.net, J, H, ℓ1, ℓ0)
		statistic, pvalue = r.test_statistic, r.pvalue
	elseif test == :cLRI
		r = cLRI(J, H, ∇logf(fit1), ℓ1, ℓ0)
		statistic, pvalue = r.test_statistic, r.pvalue
	elseif test == :ESCLRT
		r = stratifiedclrt(fit0, fit1; nsim=nsim, rng=rng)
		pvalue = r.pvalue
	elseif test == :VuongNonNested
		r = vuongnonnested(fit0, fit1)
		statistic, pvalue = r.statistic, r.pvalue
	else
		throw(ArgumentError("Unknown test :$test. Options: $(join(CL_TESTS, ", "))."))
	end
	return (test = test, statistic = statistic, pvalue = pvalue)
end

function _icvalue(ic::Symbol, fit::ModelFit)::Float64
	n = length(fit.data.gts)
	if ic == :AIC
		return AIC(fit.loglik, npar(fit))
	elseif ic == :BIC
		return BIC(fit.loglik, n, npar(fit))
	elseif ic == :CLIC
		return 2 * CLICstatistic(variability(fit), sensitivity(fit), fit.loglik)
	elseif ic == :AICΨ
		return AICΨ(fit.loglik, findquartetequations(fit.net)[1])
	elseif ic == :BICΨ
		return BICΨ(fit.loglik, findquartetequations(fit.net)[1], n)
	end
	throw(ArgumentError("Unknown information criterion :$ic. Options: $(join(INFORMATION_CRITERIA, ", "))."))
end


"""
	clrtest(model, test, H0, H1, gts; ϵ=0.0, maxeval=1000, ρ=1.0)

Composite likelihood ratio test of the rooted network `H0` against `H1` using gene trees `gts`.
`H0` should be `H1` with some hybrids removed, and both must have the same root and taxa. Both
networks' numerical parameters are fit to `gts` first.

`model` is the composite likelihood used: `:quartet` (quartet concordance factors only, as in SNaQ),
`:marginal` (branch lengths only), `:joint` (concordance factors and branch lengths), or `:all` to
run the test under all three. `:quartet` and `:marginal` need every gene tree to have every taxon.
`test` is one of `:cLR`, `:cLRγ`, `:cLR1`, `:cLR2`, `:cLRI`, `:ESCLRT` (equation-stratified CLRT, see
[`stratifiedclrt`](@ref)), or `:VuongNonNested` (see [`vuongnonnested`](@ref)); the last two do not need
`H0` to be nested in `H1`. `ϵ` smooths the marginal and joint densities, `ρ` is the inheritance correlation
of the quartet model, and `nsim` and `rng` are the simulation size and generator of `:ESCLRT`.

Returns a named tuple with the `test`, its `statistic` (2Δℓ for `:cLR`, `:cLR1`, `:cLR2`, and `:ESCLRT`),
`pvalue`, the maximized composite log-likelihoods `loglik0` and `loglik1`, and whether `nested`
(`H0` could be embedded in `H1`). With `model=:all`, a named tuple of these with fields
`quartet`, `marginal`, and `joint`.
"""
clrtest(model::Symbol, test::Symbol, H0::HybridNetwork, H1::HybridNetwork, gts::Vector{HybridNetwork};
	ϵ::Float64=0.0, kwargs...) =
	_bymodel((m, e) -> _clrtest(test, H0, H1, gts; model=m, ϵ=e, kwargs...), model, ϵ)

function _clrtest(test::Symbol, H0::HybridNetwork, H1::HybridNetwork, gts::Vector{HybridNetwork};
	model::Symbol=:QT, ϵ::Float64=0.0, maxeval::Int=1000, ρ::Float64=1.0, nsim::Int=20_000, rng::AbstractRNG=Random.default_rng())

	test in CL_TESTS || throw(ArgumentError("Unknown test :$test. Options: $(join(CL_TESTS, ", "))."))
	taxa = _checkinputs([H0, H1], gts, model, ϵ)
	data = GeneTreeData(gts, taxa)
	fitargs = (model=model, ϵ=ϵ, maxeval=maxeval, ρ=ρ)
	fit0 = fitmodel(HybridNetwork[H0], data; fitargs...)
	fit1, nested = _fitalternative(fit0, H1, data; warn=!(test in NONNESTED_TESTS), fitargs...)
	return merge(_cltest(test, fit0, fit1; nsim=nsim, rng=rng), (loglik0 = fit0.loglik, loglik1 = fit1.loglik, nested = nested))
end


"""
	icscore(model, ic, net, gts; ϵ=0.0, maxeval=1000, ρ=1.0)

Information criterion score of the rooted network `net` for gene trees `gts`; lower is better.
The numerical parameters of `net` are fit to `gts` first (`net` itself is not modified).

`ic` is one of `:AIC`, `:BIC`, `:CLIC`, `:AICΨ`, or `:BICΨ`. `:CLIC` is `-2ℓ + 2 tr(J H⁻¹)` for composite
log-likelihood `ℓ`, so it is on the same scale as `:AIC`. `model` is `:quartet`, `:marginal`,
`:joint`, or `:all`, as in [`clrtest`](@ref); with `:all`, a named tuple of scores with fields
`quartet`, `marginal`, and `joint`.
"""
icscore(model::Symbol, ic::Symbol, net::HybridNetwork, gts::Vector{HybridNetwork}; ϵ::Float64=0.0, kwargs...) =
	_bymodel((m, e) -> _icscore(ic, net, gts; model=m, ϵ=e, kwargs...), model, ϵ)

function _icscore(ic::Symbol, net::HybridNetwork, gts::Vector{HybridNetwork};
	model::Symbol=:QT, ϵ::Float64=0.0, maxeval::Int=1000, ρ::Float64=1.0)::Float64

	ic in INFORMATION_CRITERIA || throw(ArgumentError("Unknown information criterion :$ic. Options: $(join(INFORMATION_CRITERIA, ", "))."))
	taxa = _checkinputs([net], gts, model, ϵ)
	fit = fitmodel(HybridNetwork[net], GeneTreeData(gts, taxa); model=model, ϵ=ϵ, maxeval=maxeval, ρ=ρ)
	return _icvalue(ic, fit)
end


function _labels(nets::Vector{HybridNetwork}, labels::Nothing)
	hs = [net.numhybrids for net in nets]
	return allunique(hs) ? ["h=$h" for h in hs] : ["net$i" for i in eachindex(nets)]
end
function _labels(nets::Vector{HybridNetwork}, labels::Vector{String})
	length(labels) == length(nets) || throw(ArgumentError("`labels` must have one entry per network."))
	return labels
end

_fmt(x::Real; digits::Int=2) = isnan(x) ? "NA" : string(round(x; digits=digits))
_fmtp(p::Real) = isnan(p) ? "NA" : p < 0.001 ? "<0.001" : @sprintf("%.3f", p)

function _printtable(header::Vector{String}, rows::Vector{Vector{String}})
	widths = [maximum(length, [header[j]; [r[j] for r in rows]]) for j in eachindex(header)]
	line(cells) = join((j == 1 ? rpad(c, widths[j]) : lpad(c, widths[j]) for (j, c) in enumerate(cells)), "  ")
	println(line(header))
	println(repeat("-", sum(widths) + 2 * (length(widths) - 1)))
	foreach(r -> println(line(r)), rows)
end

_modelname(model::Symbol) = string(first(k for (k, v) in pairs(MODEL_LABELS) if v == model))


"""
	sequentialselection(model, nets, gts; tests=DEFAULT_TESTS, α=0.05, labels=nothing, ϵ=0.0, maxeval=1000, ρ=1.0, nsim=20_000, rng=Random.default_rng(), verbose=true)

Sequential model selection with composite likelihood ratio tests. `nets` are rooted networks of
increasing complexity, each (ideally) nested in the next. Each network is tested against the next one
in `nets` using every test in `tests` (see [`clrtest`](@ref)); for each test, the selected network is the
first one that is not rejected in favor of its successor at level `α`, or the last network if all are
rejected. A test that fails (`NaN` p-value) stops the sequence at that network.

`model` is `:quartet`, `:marginal`, `:joint`, or `:all`, as in [`clrtest`](@ref). A table of the
comparisons is printed for each model unless `verbose=false`.

Returns a named tuple with `table` (a `DataFrame` with one row per comparison), `selected` (the index
in `nets` selected by each test), `labels`, and the network `fits`. With `model=:all`, a named tuple of
these with fields `quartet`, `marginal`, and `joint`.
"""
sequentialselection(model::Symbol, nets::Vector{HybridNetwork}, gts::Vector{HybridNetwork}; ϵ::Float64=0.0, kwargs...) =
	_bymodel((m, e) -> _sequentialselection(nets, gts; model=m, ϵ=e, kwargs...), model, ϵ)

function _sequentialselection(nets::Vector{HybridNetwork}, gts::Vector{HybridNetwork};
	tests=DEFAULT_TESTS, α::Float64=0.05, labels::Union{Nothing, Vector{String}}=nothing,
	model::Symbol=:QT, ϵ::Float64=0.0, maxeval::Int=1000, ρ::Float64=1.0, nsim::Int=20_000,
	rng::AbstractRNG=Random.default_rng(), verbose::Bool=true)

	n = length(nets)
	n >= 2 || throw(ArgumentError("At least two networks are required."))
	tests = collect(Symbol, tests)
	all(t -> t in CL_TESTS, tests) || throw(ArgumentError("Unknown test. Options: $(join(CL_TESTS, ", "))."))
	taxa = _checkinputs(nets, gts, model, ϵ)
	labels = _labels(nets, labels)

	data = GeneTreeData(gts, taxa)
	fitargs = (model=model, ϵ=ϵ, maxeval=maxeval, ρ=ρ)
	fits = Vector{ModelFit}(undef, n)
	fits[1] = fitmodel(HybridNetwork[nets[1]], data; fitargs...)
	nested = Vector{Bool}(undef, n - 1)
	pvalues = fill(NaN, n - 1, length(tests))
	for i in 1:(n - 1)
		fits[i + 1], nested[i] = _fitalternative(fits[i], nets[i + 1], data; warn=!all(t -> t in NONNESTED_TESTS, tests), fitargs...)
		for (j, t) in enumerate(tests)
			try
				pvalues[i, j] = _cltest(t, fits[i], fits[i + 1]; nsim=nsim, rng=rng).pvalue
			catch e
				_isinterrupt(e) && rethrow(e)
				@warn "Test :$t failed for $(labels[i]) vs $(labels[i + 1]): $(sprint(showerror, e))"
			end
		end
	end

	selected = [something(findfirst(p -> !(p < α), pvalues[:, j]), n) for j in eachindex(tests)]
	table = DataFrame(
		H0 = labels[1:(end - 1)], H1 = labels[2:end],
		loglik0 = [fits[i].loglik for i in 1:(n - 1)], loglik1 = [fits[i + 1].loglik for i in 1:(n - 1)],
		twoDeltaLL = [2 * (fits[i + 1].loglik - fits[i].loglik) for i in 1:(n - 1)],
		nested = nested
	)
	for (j, t) in enumerate(tests)
		table[!, t] = pvalues[:, j]
	end

	if verbose
		println("Sequential model selection: $(_modelname(model)) model, $(length(gts)) gene trees, α = $α")
		println()
		header = ["H0 vs H1", "2Δℓ", string.(tests)...]
		rows = [[string(labels[i], " vs ", labels[i + 1]), _fmt(table.twoDeltaLL[i]), _fmtp.(pvalues[i, :])...] for i in 1:(n - 1)]
		_printtable(header, rows)
		println("\nP-values are shown for each test. Selected network by test:")
		for (j, t) in enumerate(tests)
			println("  ", rpad(string(t), maximum(length ∘ string, tests)), "  ", labels[selected[j]])
		end
		all(nested) || println("\nWarning: not every network is nested in the next, so some 2Δℓ may be negative.")
	end

	return (table = table, selected = NamedTuple{Tuple(tests)}(Tuple(selected)), labels = labels, fits = fits)
end


"""
	icselection(model, nets, gts; ics=INFORMATION_CRITERIA, labels=nothing, ϵ=0.0, maxeval=1000, ρ=1.0, verbose=true)

Model selection among the rooted networks `nets` (in any order, with any topologies) using the
information criteria `ics` (see [`icscore`](@ref)). Each network is fit to `gts`, and the one with the
lowest score is selected for each criterion.

`model` is `:quartet`, `:marginal`, `:joint`, or `:all`, as in [`clrtest`](@ref). A table of scores is
printed for each model unless `verbose=false`; the best score for each criterion is marked with `*`.

Returns a named tuple with `table` (a `DataFrame` with one row per network), `selected` (the index
in `nets` selected by each criterion), `labels`, and the network `fits`. With `model=:all`, a named tuple
of these with fields `quartet`, `marginal`, and `joint`.
"""
icselection(model::Symbol, nets::Vector{HybridNetwork}, gts::Vector{HybridNetwork}; ϵ::Float64=0.0, kwargs...) =
	_bymodel((m, e) -> _icselection(nets, gts; model=m, ϵ=e, kwargs...), model, ϵ)

function _icselection(nets::Vector{HybridNetwork}, gts::Vector{HybridNetwork};
	ics=INFORMATION_CRITERIA, labels::Union{Nothing, Vector{String}}=nothing,
	model::Symbol=:QT, ϵ::Float64=0.0, maxeval::Int=1000, ρ::Float64=1.0, verbose::Bool=true)

	n = length(nets)
	n >= 1 || throw(ArgumentError("At least one network is required."))
	ics = collect(Symbol, ics)
	all(ic -> ic in INFORMATION_CRITERIA, ics) || throw(ArgumentError("Unknown information criterion. Options: $(join(INFORMATION_CRITERIA, ", "))."))
	taxa = _checkinputs(nets, gts, model, ϵ)
	labels = _labels(nets, labels)

	data = GeneTreeData(gts, taxa)
	fits = [fitmodel(HybridNetwork[net], data; model=model, ϵ=ϵ, maxeval=maxeval, ρ=ρ) for net in nets]
	scores = [_icvalue(ic, fit) for fit in fits, ic in ics]
	selected = [argmin(scores[:, j]) for j in eachindex(ics)]

	table = DataFrame(
		network = labels, hybrids = [net.numhybrids for net in nets],
		nparams = npar.(fits), loglik = [fit.loglik for fit in fits]
	)
	for (j, ic) in enumerate(ics)
		table[!, ic] = scores[:, j]
	end

	if verbose
		println("Information criterion model selection: $(_modelname(model)) model, $(length(gts)) gene trees")
		println()
		header = ["network", "hybrids", "params", "loglik", string.(ics)...]
		rows = [[labels[i], string(table.hybrids[i]), string(table.nparams[i]), _fmt(table.loglik[i]),
			[_fmt(scores[i, j]) * (selected[j] == i ? "*" : " ") for j in eachindex(ics)]...] for i in 1:n]
		_printtable(header, rows)
		println("\n* marks the lowest score (best model) for each criterion.")
	end

	return (table = table, selected = NamedTuple{Tuple(ics)}(Tuple(selected)), labels = labels, fits = fits)
end
