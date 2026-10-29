# Equation-stratified composite likelihood ratio test (quartet model) for networks that need not
# be nested. Each quartet's CF equation has an image in the CF simplex that is either a segment
# from the star (1/3, 1/3, 1/3) to a vertex (tree-like and 3-cycle quartets: the two minor CFs are
# identically equal) or a wedge between two such segments (4-cycle quartets). Comparing the images
# of A's and B's equations quartet by quartet sorts the quartets into strata:
#   concordant (same image), nested (a segment inside a wedge), and crossing (images that only
#   meet at the star, or at a single segment).
# A and B can only both be correct where every crossing quartet sits on the intersection of its
# two images, which is reached by setting the A-specific (B-specific) parameters to their
# boundary: lengths of edges whose split is not in the other network go to 0, and γ of hybrids
# with no counterpart in the other network goes to 0. That common submodel is the "meet". For the
# null "A is correct", the meet is least favourable: away from it, 2(ℓB - ℓA) → -∞. At the meet,
# 2(ℓB - ℓA) ≈ QB - QA, where QX is the cone-constrained (boundary parameters ≥ 0) quadratic form
# of X's efficient score for its own boundary parameters. The joint law of the two efficient
# scores comes from the per-gene-tree scores of both networks on the same gene trees, so the
# dependence between quartets and between A and B is kept. Shared parameters are profiled out of
# both efficient scores, so concordant quartets cancel.


"""
Image class of a quartet CF equation in the CF simplex, found by evaluating it at `nrand` random
parameter values: `(:segment, k)` if the two CFs other than `k` are always equal (tree-like and
3-cycle quartets) and `(:wedge, k)` otherwise, where `k` is then the CF index that is always
smallest (the topology displayed by neither tree of the 4-cycle).
"""
function _imageclass(eqn::QuartetData, iom, rng::AbstractRNG, ρ::Float64; nrand::Int=5)
	np = length(iom)
	issegment = true
	majors, smallest = Int[], Int[]
	for _ in 1:nrand
		x = [typeof(iom[j]) <: Node ? 0.05 + 0.4 * rand(rng) : 0.05 + 2.0 * rand(rng) for j in 1:np]
		e1, e2 = SNaQ.computeexpectedCF(eqn, x, ρ)
		e = [e1, e2, 1.0 - e1 - e2]
		k = argmax(e)
		others = setdiff(1:3, k)
		issegment &= isapprox(e[others[1]], e[others[2]]; atol=1e-10)
		push!(majors, k)
		push!(smallest, argmin(e))
	end
	issegment && allequal(majors) && return (:segment, majors[1])
	allequal(smallest) && return (:wedge, smallest[1])
	return (:other, 0)
end

"""
Stratum of a quartet given the image classes `a` and `b` of its equations in two networks:
`:concordant` (same image), `:nested` (a segment inside a wedge that contains it), or
`:crossing` (images that only meet at the star or at a single segment).
"""
function _stratum(a, b)::Symbol
	a == b && return :concordant
	(a[1] == :other || b[1] == :other) && return :crossing
	if a[1] != b[1]
		seg, wedge = a[1] == :segment ? (a, b) : (b, a)
		return seg[2] != wedge[2] ? :nested : :crossing
	end
	return :crossing
end

"""
	quartetstrata(A, B; ρ=1.0, rng=Xoshiro(0))

Concordant / nested / crossing stratum of every quartet for networks `A` and `B` (same taxa),
from the images of their CF equations. Returns a vector of symbols in the quartet order of
`findquartetequations`, along with the image classes in each network.
"""
function quartetstrata(A::HybridNetwork, B::HybridNetwork; ρ::Float64=1.0, rng::AbstractRNG=Xoshiro(0))
	eqA, _, _, iomA = findquartetequations(A)
	eqB, _, _, iomB = findquartetequations(B)
	all(i -> Set(eqA[i].q_taxa) == Set(eqB[i].q_taxa), eachindex(eqA)) || error("Quartet orders differ between A and B.")
	ca = [_imageclass(q, iomA, rng, ρ) for q in eqA]
	cb = [_imageclass(q, iomB, rng, ρ) for q in eqB]
	return (strata = [_stratum(a, b) for (a, b) in zip(ca, cb)], classA = ca, classB = cb)
end


# Taxa below `node`, following only the hybrid edges in `chosen` (one parent edge per hybrid)
function _desc(node::Node, chosen::Set{Int})::Set{String}
	node.leaf && return Set([node.name])
	s = Set{String}()
	for e in node.edge
		getparent(e) === node || continue
		e.hybrid && !(e.number in chosen) && continue
		union!(s, _desc(getchild(e), chosen))
	end
	return s
end

# The split of the taxa (as a sorted vector, normalised to the side without `taxa[1]`)
function _split(s::Set{String}, taxa::Vector{String})::Vector{String}
	taxa[1] in s && (s = setdiff(Set(taxa), s))
	return sort(collect(s))
end
_nontrivial(s::Vector{String}, taxa::Vector{String}) = 2 <= length(s) <= length(taxa) - 2
# The joint and marginal models depend on the root, so their edges are compared by rooted clade
_rootedclade(s::Set{String}) = sort(collect(s))
_nontrivialrooted(s::Vector{String}, taxa::Vector{String}) = 2 <= length(s) < length(taxa)

# Where the hybrid clade `R` attaches through parent edge `pe`: the partition of the other taxa
# into the clade sister to `R` and the rest. Unordered, so it does not depend on the root.
function _attachment(pe::Edge, R::Set{String}, chosen::Set{Int}, taxa::Vector{String})
	p = getparent(pe)
	X1 = Set{String}()
	for e in p.edge
		(getparent(e) === p && e !== pe) || continue
		e.hybrid && !(e.number in chosen) && continue
		union!(X1, _desc(getchild(e), chosen))
	end
	setdiff!(X1, R)
	X2 = setdiff(setdiff(Set(taxa), R), X1)
	return sort([sort(collect(X1)), sort(collect(X2))])
end

# Hybrid "events": the clade below each hybrid and where it attaches through each of its parents
function _hybridevents(net::HybridNetwork, taxa::Vector{String})
	major = Set(getparentedge(H).number for H in net.hybrid)
	return map(net.hybrid) do H
		R = _desc(H, major)
		pmaj, pmin = getparentedge(H), getparentedgeminor(H)
		amaj, amin = _attachment(pmaj, R, major, taxa), _attachment(pmin, R, major, taxa)
		(node = H, R = sort(collect(R)), attach = Set([amaj, amin]), edges = Dict(amaj => pmaj, amin => pmin))
	end
end

"""
Parameters of `A` (indices into `A`'s `findquartetequations` parameter vector) that must sit at
their lower boundary for `A` to coincide with `B`: γ of each hybrid of `A` with no matching
hybrid in `B` (same clade attached in the same two places), and the length of each edge of `A`
whose split in `A`'s reduced tree is not a split of `B`'s. The reduced tree of a network keeps
the major parent of unmatched hybrids and, for matched hybrids, the same parent in both networks.
With `rooted=true` (joint and marginal models) edges are compared by the rooted clade below them
instead of by split.
"""
function _meetpins(A::HybridNetwork, B::HybridNetwork, iomA; rooted::Bool=false)
	taxa = sort(tiplabels(A))
	cluster(o, choice) = rooted ? _rootedclade(_desc(getchild(o), choice)) : _split(_desc(getchild(o), choice), taxa)
	informative(s) = rooted ? _nontrivialrooted(s, taxa) : _nontrivial(s, taxa)
	evA, evB = _hybridevents(A, taxa), _hybridevents(B, taxa)
	matchedA = Dict{Int, Any}()	# A hybrid number => attachment used in the reduced trees
	choiceA, choiceB = Set{Int}(), Set{Int}()
	usedB = Set{Int}()
	for a in evA
		j = findfirst(b -> !(b.node.number in usedB) && b.R == a.R && b.attach == a.attach, evB)
		if isnothing(j)
			push!(choiceA, getparentedge(a.node).number)
			continue
		end
		b = evB[j]
		push!(usedB, b.node.number)
		att = minimum(collect(a.attach))
		matchedA[a.node.number] = att
		push!(choiceA, a.edges[att].number)
		push!(choiceB, b.edges[att].number)
	end
	for b in evB
		b.node.number in usedB || push!(choiceB, getparentedge(b.node).number)
	end

	splitsB = Set{Vector{String}}()
	for e in B.edge
		e.hybrid && !(e.number in choiceB) && continue
		s = cluster(e, choiceB)
		informative(s) && push!(splitsB, s)
	end

	pins = Int[]
	for j in 1:length(iomA)
		o = iomA[j]
		if typeof(o) <: Node
			haskey(matchedA, o.number) || push!(pins, j)
		elseif !o.hybrid || o.number in choiceA
			s = cluster(o, choiceA)
			informative(s) && !(s in splitsB) && push!(pins, j)
		end
	end
	return pins
end


"""
Fits the parameters of a copy of `fit.net` to `fit.data` under the quartet model with the
parameters in `pins` fixed at 0, starting from `fit.net`'s values. Returns the network, its
parameter vector, and the composite log-likelihood (on the same scale as `fit.loglik`).
"""
function _fitpinned(fit::ModelFit, pins::Vector{Int}; maxeval::Int=1000)
	net = SNaQ.deepcopynetwork(fit.net)
	eqns, _, x0, iom = findquartetequations(net)
	cf = observedCFs(fit.data)
	α = rhotoalpha(fit.ρ)
	np = length(x0)
	free = setdiff(1:np, pins)
	x = copy(x0)
	x[pins] .= 0.0
	ub = [typeof(iom[j]) <: Node ? 1.0 : 25.0 for j in 1:np]
	if !isempty(free)
		full(xf) = (y = copy(x); y[free] .= xf; y)
		g = zeros(np)
		opt = NLopt.Opt(NLopt.LD_LBFGS, length(free))
		opt.maxeval = maxeval
		opt.ftol_rel = opt.ftol_abs = opt.xtol_rel = opt.xtol_abs = 1e-12
		opt.lower_bounds = zeros(length(free))
		opt.upper_bounds = ub[free]
		NLopt.max_objective!(opt, (xf, grad) -> begin
			v = SNaQ.computelossandgradient!(eqns, full(xf), g, cf, α)
			length(grad) > 0 && (grad .= g[free])
			v
		end)
		start = clamp.(x[free], 1e-5, ub[free] .- 1e-5)
		_, xf, _ = NLopt.optimize(opt, start)
		x = full(xf)
	end
	SNaQ.setX!(net, x, iom)
	score = SNaQ.computelossandgradient!(eqns, x, zeros(np), cf, α)
	ll = length(fit.data.gts) * (score + sum(o -> o > 0.0 ? o * log(o) : 0.0, cf))
	return net, eqns, x, ll
end

# Expected CFs (quartets × 3) of `eqns` at parameters `x`
function _expectedcfs(eqns::Vector{QuartetData}, x::Vector{Float64}, ρ::Float64)::Matrix{Float64}
	e = zeros(length(eqns), 3)
	for (q, eqn) in enumerate(eqns)
		e1, e2 = SNaQ.computeexpectedCF(eqn, x, ρ)
		e[q, :] .= (e1, e2, 1.0 - e1 - e2)
	end
	return e
end

"""
Per-gene-tree efficient scores (gene trees × pins) of the parameters `pins` at parameters `x`,
with the other parameters profiled out using the expected information, and the efficient
information for `pins` per gene tree. Parameters the CFs do not depend on at `x` (e.g. the edges
of a hybrid with γ = 0) are dropped.
"""
function _efficientscores(net::HybridNetwork, eqns::Vector{QuartetData}, x::Vector{Float64}, pins::Vector{Int}, data::GeneTreeData, ρ::Float64)
	α = rhotoalpha(ρ)
	cfs = genetreeCFs(data)
	np = length(x)
	S = zeros(length(cfs), np)
	g = zeros(np)
	for (i, cf) in enumerate(cfs)
		SNaQ.computelossandgradient!(eqns, x, g, cf, α)
		S[i, :] .= g
	end
	return _project(S, _expectedinformation(eqns, x, ρ), pins)
end

"""
Expected information per gene tree at parameters `x`, Σ_q Σ_k ∇e_qk ∇e_qk′ / e_qk: the observed
information with the observed CFs replaced by their expectations e_qk, so that its Σ_k ∇²e_qk term
vanishes (Σ_k e_qk = 1). It is positive semidefinite and needs no second derivatives, while the
observed information (`computeHessian`) can be indefinite near the boundary, where the meet is.
For one quartet and a one-hot CF row, SNaQ's gradient Σ_k q_k ∇e_qk / e_qk is ∇log e_qk.
"""
function _expectedinformation(eqns::Vector{QuartetData}, x::Vector{Float64}, ρ::Float64)::Matrix{Float64}
	α = rhotoalpha(ρ)
	e = _expectedcfs(eqns, x, ρ)
	I = zeros(length(x), length(x))
	g = zeros(length(x))
	onehot = zeros(1, 3)
	for q in eachindex(eqns), k in 1:3
		fill!(onehot, 0.0)
		onehot[1, k] = 1.0
		SNaQ.computelossandgradient!(eqns[q:q], x, g, onehot, α)
		I .+= e[q, k] .* (g * g')
	end
	return I
end

# Efficient scores and information for `pins` from per-gene-tree scores `S` and information `I`
function _project(S::Matrix{Float64}, I::Matrix{Float64}, pins::Vector{Int})
	np = size(S, 2)
	I = (I + I') / 2
	free = setdiff(1:np, pins)
	scale = maximum(abs, diag(I); init=1.0)
	free = filter(j -> I[j, j] > 1e-10 * scale, free)
	Iff = I[free, free]
	B = isempty(free) ? zeros(length(pins), 0) : I[pins, free] * pinv(Iff; rtol=1e-10)
	U = S[:, pins] .- S[:, free] * B'
	Ieff = I[pins, pins] .- B * I[free, pins]
	return U, (Ieff + Ieff') / 2
end

# Parameter objects (edges and hybrid nodes) of `net` in optimization order
function _paramobjects(net::HybridNetwork)
	idxobjmap = SNaQ.gatheroptimizationinfo(net)[3]
	return [idxobjmap[k] for k in sort(collect(keys(idxobjmap)))]
end

"""
Joint (`:QT`) and marginal (`:T`) analogue of `_fitpinned`: fits a copy of `fit.net` with the
parameters in `pins` fixed at their boundary, the lower bound 1e-4 of the free parameters. Lengths are bounded below by 1e-4 (the marginal fit's usual 0.01 would
constrain the sum of the edges that a hybrid splits). With `startfrom` (the other network's meet),
the fit starts only from that network's parameters, matched by rooted clade (`_transferparams`).
Returns the network, a `ModelFit` of it (for its densities), its parameter vector, and its log-likelihood.
"""
function _fitpinnedtd(fit::ModelFit, pins::Vector{Int}; maxeval::Int=1000, startfrom::Union{Nothing, HybridNetwork}=nothing)
	net = SNaQ.deepcopynetwork(fit.net)
	objs = _paramobjects(net)
	np = length(objs)
	ϵ = fit.ϵ
	x = [o isa Edge ? o.length : getparentedgeminor(o).gamma for o in objs]
	# Pinned parameters sit at the lower bound of the free ones: the densities' derivatives are NaN at 0
	lb = 1e-4
	x[pins] .= lb
	free = setdiff(1:np, pins)
	function setparams!(y)
		for (o, v) in zip(objs, y)
			if o isa Edge
				o.length = v
			else
				getparentedgeminor(o).gamma = v
				getparentedge(o).gamma = 1 - v
			end
		end
	end
	if !isempty(free)
		ds = gathermixturedistributions(net)
		tds = TDistribution.(ds)
		tD = observedtD(fit.data)
		mts = marginalizetD(tD)
		ub = [o isa Edge ? 25.0 : 0.9999 for o in objs]
		full(xf) = (y = copy(x); y[free] .= xf; y)
		opt = NLopt.Opt(NLopt.LD_LBFGS, length(free))
		opt.maxeval = maxeval
		opt.ftol_rel = opt.ftol_abs = opt.xtol_rel = opt.xtol_abs = 1e-12
		opt.lower_bounds = fill(lb, length(free))
		opt.upper_bounds = ub[free]
		NLopt.max_objective!(opt, (xf, grad) -> begin
			setparams!(full(xf))
			v, g = if fit.model == :QT
				ϵ == 0.0 ? faster_logf_∇logf(ds, tD) : smooth_faster_logf_∇logf(ds, tD, ϵ)
			else
				ϵ == 0.0 ? (logf(tds, mts), ∇logf(tds, mts)) : (smoothlogf(tds, mts, ϵ), smooth∇logf(tds, mts, ϵ))
			end
			length(grad) > 0 && (grad .= g[free])
			v
		end)
		# The smoothed objectives have local optima, so also start from unit lengths and keep the better fit
		starts = isnothing(startfrom) ? [clamp.(x[free], lb, ub[free]), [objs[j] isa Edge ? 1.0 : 0.1 for j in free]] :
			[clamp.(_transferparams(objs, net, startfrom)[free], lb, ub[free])]
		best = -Inf
		for x0 in starts
			v, xf, _ = NLopt.optimize(opt, x0)
			v > best && (best = v; x = full(xf))
		end
	end
	setparams!(x)
	pfit = ModelFit(net, fit.data, fit.model, ϵ, fit.ρ)
	return net, pfit, x, pfit.loglik
end

"""
Parameters for the objects `objs` of `net` taken from network `from` by rooted clade: an edge gets the
total length of the edges of `from` with its clade (`_clusterkey`), shared equally by the edges of
`net` with that clade, and a hybrid gets the γ of the hybrid of `from` whose minor parent edge has
the clade of its own. Parameters with no counterpart keep their values in `net`.
"""
function _transferparams(objs, net::HybridNetwork, from::HybridNetwork)::Vector{Float64}
	taxa = sort(tiplabels(net))
	total, nwith = Dict{Any, Float64}(), Dict{Any, Int}()
	for E in from.edge
		k = _clusterkey(E, taxa)
		total[k] = get(total, k, 0.0) + E.length
	end
	for E in net.edge
		k = _clusterkey(E, taxa)
		nwith[k] = get(nwith, k, 0) + 1
	end
	minorγ = Dict(_clusterkey(getparentedgeminor(H), taxa) => getparentedgeminor(H).gamma for H in from.hybrid)
	return map(objs) do o
		if o isa Edge
			k = _clusterkey(o, taxa)
			haskey(total, k) ? total[k] / nwith[k] : o.length
		else
			get(minorγ, _clusterkey(getparentedgeminor(o), taxa), getparentedgeminor(o).gamma)
		end
	end
end

# Largest difference between the quartet densities of two fits on a grid of gene tree branch lengths
function _densitygap(dA::Vector{QTDistribution}, dB::Vector{QTDistribution}, model::Symbol)::Float64
	gap = 0.0
	for (a, b) in zip(dA, dB), t in (0.05, 0.25, 0.75, 2.0, 5.0)
		if model == :QT
			for j in 1:3
				gap = max(gap, abs(f(a, j, t) - f(b, j, t)))
			end
		else
			gap = max(gap, abs(f(TDistribution(a), t) - f(TDistribution(b), t)))
		end
	end
	return gap
end

# Efficient scores and information for `pins` of the joint or marginal model at the fit `pfit`
function _efficientscorestd(pfit::ModelFit, pins::Vector{Int})
	tDs = genetreetDs(pfit.data)
	tds = TDistribution.(pfit.dists)
	ϵ = pfit.ϵ
	score(tD) = if pfit.model == :QT
		ϵ == 0.0 ? ∇logf(pfit.dists, tD) : smooth∇logf(pfit.dists, tD, ϵ)
	else
		ϵ == 0.0 ? ∇logf(tds, marginalizetD(tD)) : smooth∇logf(tds, marginalizetD(tD), ϵ)
	end
	S = reduce(vcat, [permutedims(score(tD)) for tD in tDs])
	return _project(S, _bartlettsensitivity(pfit), pins)
end

"""
Per-gene-tree sensitivity (information) of the joint or marginal composite likelihood at `pfit`,
from the second Bartlett identity applied to each quartet's density f_q: f_q integrates to 1 for
every parameter value, so E[-∇²log f_q] = E[∇log f_q ∇log f_q'] where the model is correct, as at
the meet. Its estimate, the per-quartet scores' outer products averaged over gene trees, is positive
semidefinite and needs no second derivatives. The observed Hessian (`sensitivity`) is not: at the
boundary, where pinned lengths are near 0, its ∇²f_q / f_q term makes it indefinite.
"""
function _bartlettsensitivity(pfit::ModelFit)::Matrix{Float64}
	ϵ = pfit.ϵ
	tds = TDistribution.(pfit.dists)
	nq = length(pfit.dists)
	score(q, tD, mt) = if pfit.model == :QT
		ϵ == 0.0 ? ∇logf(pfit.dists[q:q], tD[q:q, :]) : smooth∇logf(pfit.dists[q:q], tD[q:q, :], ϵ)
	else
		ϵ == 0.0 ? ∇logf(tds[q:q], mt[q:q, :]) : smooth∇logf(tds[q:q], mt[q:q, :], ϵ)
	end
	tDs = genetreetDs(pfit.data)
	I = zeros(length(pfit.dists[1].numbermap), length(pfit.dists[1].numbermap))
	for tD in tDs
		mt = pfit.model == :QT ? nothing : marginalizetD(tD)
		for q in 1:nq
			g = score(q, tD, mt)
			I .+= g * g'
		end
	end
	return I ./ length(tDs)
end

"""
max over δ ≥ 0 of 2δ'z - δ'Mδ, by coordinate ascent (exact for the small, positive definite `M`
used here). Directions with no information are dropped beforehand.
"""
function _conequad(z::AbstractVector{Float64}, M::Matrix{Float64}; iters::Int=200, tol::Float64=1e-12)::Float64
	d = length(z)
	d == 0 && return 0.0
	δ = zeros(d)
	for _ in 1:iters
		change = 0.0
		for k in 1:d
			r = z[k] - dot(view(M, k, :), δ) + M[k, k] * δ[k]
			new = max(0.0, r / M[k, k])
			change = max(change, abs(new - δ[k]))
			δ[k] = new
		end
		change < tol && break
	end
	return 2 * dot(δ, z) - dot(δ, M * δ)
end

# Whether the efficient information `I` is positive semidefinite (up to rounding)
_ispsd(I::Matrix{Float64}) = isempty(I) || minimum(eigvals(Symmetric(I))) >= -1e-8 * maximum(abs, I)

# Keeps the pinned directions with non-negligible efficient information
function _informative(U::Matrix{Float64}, I::Matrix{Float64})
	isempty(I) && return U, I
	keep = findall(k -> I[k, k] > 1e-8 * maximum(diag(I); init=1.0), 1:size(I, 1))
	return U[:, keep], I[keep, keep]
end


"""
	stratifiedclrt([model,] A, B, gts; ρ=1.0, ϵ=0.0, nsim=20_000, maxeval=1000, rng=Random.default_rng())

Equation-stratified composite likelihood ratio test of network `A` against network `B`, where `A`
and `B` need not be nested. `model` is `:quartet` (the default), `:joint`, `:marginal`, or `:all`.
The null hypothesis is that `A` is correct; it is rejected (in favour of `B`) when 2(ℓB - ℓA) is
large compared with its law at the meet of `A` and `B` (the submodel where all A-specific and
B-specific parameters are at their boundary), which is the least favourable null. `pvalue` is for B
over A and `pvalue_reverse` for A over B (swapping the roles of the networks). If `A` is nested in
`B`, the test is the cone-constrained test of `B`'s extra parameters.

Both networks' numerical parameters are fit to `gts` (with `fitmodel`), and to the meet. `meetgap`
is the largest difference between the two meet fits' expected CFs (quartet model) or quartet
densities (joint and marginal models). They are also `NaN` when the quadratic approximation at the meet breaks
down: non-finite efficient scores or information, or efficient information that is not positive
semidefinite. The joint and marginal models depend on the root, so their meet
compares edges by rooted clade, and their `strata` are those of the CF equations. `ϵ` smooths the
joint and marginal densities as in `fitmodel`; the meet check uses the unsmoothed densities.
"""
function stratifiedclrt(model::Symbol, A::HybridNetwork, B::HybridNetwork, gts::Vector{HybridNetwork};
	ρ::Float64=1.0, ϵ::Float64=0.0, nsim::Int=100_000, maxeval::Int=1000, rng::AbstractRNG=Random.default_rng())

	return _bymodel(model, ϵ) do m, ϵm
		taxa = _checkinputs([A, B], gts, m, ϵm)
		data = GeneTreeData(gts, taxa)
		fitA = fitmodel(HybridNetwork[A], data; model=m, ϵ=ϵm, maxeval=maxeval, ρ=ρ)
		fitB = fitmodel(HybridNetwork[B], data; model=m, ϵ=ϵm, maxeval=maxeval, ρ=ρ)
		stratifiedclrt(fitA, fitB; nsim=nsim, maxeval=maxeval, rng=rng)
	end
end
stratifiedclrt(A::HybridNetwork, B::HybridNetwork, gts::Vector{HybridNetwork}; kwargs...) =
	stratifiedclrt(:quartet, A, B, gts; kwargs...)

function stratifiedclrt(fitA::ModelFit, fitB::ModelFit; nsim::Int=100_000, maxeval::Int=1000,
	rng::AbstractRNG=Random.default_rng())

	model = fitA.model
	model == fitB.model || throw(ArgumentError("Both fits must use the same model."))
	fitA.ϵ == fitB.ϵ || throw(ArgumentError("Both fits must use the same ϵ."))
	ρ = fitA.ρ
	statistic = 2 * (fitB.loglik - fitA.loglik)
	strata = quartetstrata(fitA.net, fitB.net; ρ=ρ).strata
	counts = (concordant = count(==(:concordant), strata), nested = count(==(:nested), strata), crossing = count(==(:crossing), strata))

	rooted = model != :Q
	iom(net) = rooted ? _paramobjects(net) : findquartetequations(net)[4]
	pinsA = _meetpins(fitA.net, fitB.net, iom(fitA.net); rooted=rooted)
	pinsB = _meetpins(fitB.net, fitA.net, iom(fitB.net); rooted=rooted)
	fitpinned = rooted ? _fitpinnedtd : _fitpinned
	netA, eqA, xA, llA = fitpinned(fitA, pinsA; maxeval=maxeval)
	netB, eqB, xB, llB = fitpinned(fitB, pinsB; maxeval=maxeval)
	if rooted
		# Both pinned fits should reach the same submodel, but the joint and marginal objectives have
		# local optima: also start each from the other's meet and keep the better fit
		retryA = _fitpinnedtd(fitA, pinsA; maxeval=maxeval, startfrom=netB)
		retryB = _fitpinnedtd(fitB, pinsB; maxeval=maxeval, startfrom=netA)
		retryA[4] > llA && ((netA, eqA, xA, llA) = retryA)
		retryB[4] > llB && ((netB, eqB, xB, llB) = retryB)
	end
	meetgap = rooted ? _densitygap(eqA.dists, eqB.dists, model) : maximum(abs.(_expectedcfs(eqA, xA, ρ) .- _expectedcfs(eqB, xB, ρ)))
	failed = (statistic = statistic, pvalue = NaN, pvalue_reverse = NaN, meetgap = meetgap,
		npinsA = length(pinsA), npinsB = length(pinsB), strata = counts, loglikA = fitA.loglik, loglikB = fitB.loglik)

	if rooted
		UA, IA = _informative(_efficientscorestd(eqA, pinsA)...)
		UB, IB = _informative(_efficientscorestd(eqB, pinsB)...)
	else
		# Use whichever meet fit is better as the common null point for both efficient scores
		if llA >= llB
			netB, eqB, xB = _refitat(fitB, pinsB, _expectedcfs(eqA, xA, ρ); maxeval=maxeval)
		else
			netA, eqA, xA = _refitat(fitA, pinsA, _expectedcfs(eqB, xB, ρ); maxeval=maxeval)
		end
		UA, IA = _informative(_efficientscores(netA, eqA, xA, pinsA, fitA.data, ρ)...)
		UB, IB = _informative(_efficientscores(netB, eqB, xB, pinsB, fitA.data, ρ)...)
	end

	all(isfinite, UA) && all(isfinite, UB) && all(isfinite, IA) && all(isfinite, IB) || return failed
	_ispsd(IA) && _ispsd(IB) || return failed

	n = size(UA, 1)
	W = hcat(UA, UB)
	W .-= sum(W; dims=1) ./ n
	Ω = Symmetric(W' * W)		# covariance of the summed efficient scores
	F = eigen(Ω)
	root = F.vectors * Diagonal(sqrt.(max.(F.values, 0.0)))
	a = size(UA, 2)
	MA, MB = n .* IA, n .* IB
	ref = Vector{Float64}(undef, nsim)
	for s in 1:nsim
		z = root * randn(rng, size(W, 2))
		ref[s] = _conequad(view(z, (a + 1):length(z)), MB) - _conequad(view(z, 1:a), MA)
	end
	all(isfinite, ref) || return failed
	# Ties: much of the reference sits exactly at 0, where the fitted 2(ℓB - ℓA) is only 0 up to the
	# optimizers' precision, which is relative to the log-likelihood
	tol = 1e-6 * max(1.0, abs(fitA.loglik), abs(fitB.loglik))
	pvalue = count(>=(statistic - tol), ref) / nsim
	pvalue_reverse = count(<=(statistic + tol), ref) / nsim
	return (statistic = statistic, pvalue = pvalue, pvalue_reverse = pvalue_reverse, meetgap = meetgap,
		npinsA = length(pinsA), npinsB = length(pinsB), strata = counts, loglikA = fitA.loglik, loglikB = fitB.loglik)
end

# Refits the pinned network of `fit` to the CF table `target` (the other network's meet fit), so
# that both networks' efficient scores are evaluated at the same expected CFs.
function _refitat(fit::ModelFit, pins::Vector{Int}, target::Matrix{Float64}; maxeval::Int=1000)
	data = GeneTreeData(fit.data.gts, fit.data.taxa, nothing, nothing, target, fit.data.cfs)
	pseudo = ModelFit(fit.net, data, :Q, 0.0, fit.ρ, QTDistribution[], fit.eqns, fit.loglik, nothing, nothing, nothing)
	net, eqns, x, _ = _fitpinned(pseudo, pins; maxeval=maxeval)
	return net, eqns, x
end
