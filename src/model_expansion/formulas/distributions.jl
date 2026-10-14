
struct QTSingleQuartetDistribution
	even::Bool			# true: ((a,b),(c,d));	false: (((a,b),c),d);
	whichmajor::Int64	# 1: ab|cd, 2: ac|bd, 3: ad|bc
	t1_edges::Vector{Int}
	t2_edges::Vector{Int}
end
sumt(es::Vector{Int}, numbermap::Dict) = sum(numbermap[e][1].length for e in es; init=0.0)
f(d::QTSingleQuartetDistribution, q::Int64, t::Float64, numbermap::Dict)::Float64 = d.even ?
	f_ab_cd(q == d.whichmajor, t, sumt(d.t1_edges, numbermap), sumt(d.t2_edges, numbermap)) :
	f_ab_c_d(q == d.whichmajor, t, sumt(d.t1_edges, numbermap), sumt(d.t2_edges, numbermap))

# fT(d::QTSingleQuartetDistribution, t::Float64)::Float64 = d.even ? fT_ab_cd(t, d.t1, d.t2) : fT_ab_c_d(t, d.t1, d.t2);
# f(d::QTSingleQuartetDistribution, q::Int64, t::Float64)::Float64 = d.even ? f_ab_cd(q == d.whichmajor, t, d.t1, d.t2) : f_ab_c_d(q == d.whichmajor, t, d.t1, d.t2);
# fTQ(d::QTSingleQuartetDistribution, q::Int64, t::Float64)::Float64 = d.even ? fTQ_ab_cd(q == d.whichmajor, t, d.t1, d.t2) : fTQ_ab_c_d(q == d.whichmajor, t, d.t1, d.t2);


"""
Models the joint density f_{Q,T} (the QT model) as a linear combination
of `QTSingleQuartetDistribution` distributions (one per displayed tree).
Note that `gammas` is a `Vector` of `Vector` objects, where
each `Vector` holds information corresponding to a `QTSingleQuartetDistribution`
distribution in `dists`. Each of these `Vector`s consists of
`Tuple{PhyloNetworks.Node, Bool}` objects that are used to 
compute the associated probability of each `QTSingleQuartetDistribution` object
(i.e. the product of gammas, (1-gamma1)*gamma2*gamma3*...).
The `PhyloNetworks.Node` in the relevant hybrid node, and the
`Bool` signifies whether the major or minor edge is involved.
"""
struct QTDistribution <: ContinuousUnivariateDistribution
	dists::Vector{QTSingleQuartetDistribution}
	gammas::Vector{Vector{Tuple{Node,Bool}}}	# node: the hybrid node corresponding to the γ parameter
												# bool: whether this contribution is from the major edge (i.e. 1-γ)
												# this is needed for derivatives but not for anything else
	numbermap::Dict{Int64, Tuple{Union{Node,Edge}, Int64}}	# maps the values in `t1_edges` and `t2_edges`
															# to the edge objects in the actual `HybridNetwork`
															# and the optimization indices of each parameter
end
QTDistribution(ds::Vector{QTSingleQuartetDistribution}) = QTDistribution(ds, [])
# function Distributions.cdf(d::QTDistribution, x::Real)
# 	val::Float64 = 0.0
# 	for i in eachindex(d.dists)
# 		subd = d.dists[i]
# 		probsubd = length(d.gammas) == 0 ? 1.0 : p(d.gammas[i])
# 		val += probsubd * Distributions.cdf(subd, x)
# 	end
# 	return val
# end
Distributions.minimum(d::QTDistribution) = 0.0
Distributions.maximum(d::QTDistribution) = Inf
p(gtup::Vector{Tuple{Node,Bool}}) = prod(maj ? getparentedge(H).gamma : getparentedgeminor(H).gamma for (H, maj) in gtup; init=1.0)
p(gtup::Vector{Any}) = length(gtup) == 0 ? 1.0 : error("Vector{Any} only expected from an empty Vector.")
const NO_GAMMAS = Tuple{Node,Bool}[]

"""
Equivalent to `QTDistribution` but restricted to a given Q (i.e.
unrooted quartet topology). I.e. models densities for f_{T|Q}
instead of f_{T,Q}.

`whichQ` is which unrooted quartet (1=ab|cd, 2=ac|bd, 3=ad|bc),
`qtdist.dists` are the `QTSingleQuartetDistribution` distributions and `qtdist.gammas` contains the
information needed to discern probabilities associated with
each distribution in `dists`, along with first and second
derivatives of those probabilities.
"""
struct TGivenQDistribution <: ContinuousUnivariateDistribution
	qtdist::QTDistribution
	whichQ::Int64
end
function Distributions.cdf(d::TGivenQDistribution, x::Real)::Float64
	probQ_dist = [p(gtup) * fQ(dist, d.whichQ, d.qtdist.numbermap) for (dist, gtup) in zip(d.qtdist.dists, d.qtdist.gammas)]
	probQ_dist = [p / sum(probQ_dist) for p in probQ_dist]
	if length(probQ_dist) == 0 probQ_dist = [1.0] end

	totalcdf::Float64 = 0.0
	nmap = d.qtdist.numbermap;
	for (dist, probdist) in zip(d.qtdist.dists, probQ_dist)
		t1 = sumt(dist.t1_edges, nmap)
		t2 = sumt(dist.t2_edges, nmap)
		totalcdf += probdist * (dist.even ?
			cdf_f_ab_cd(d.whichQ == dist.whichmajor, x, t1, t2) :
			cdf_f_ab_c_d(d.whichQ == dist.whichmajor, x, t1, t2)
		) # / fQ(dist, d.whichQ, nmap)
	end
	return totalcdf / fQ(d.qtdist, d.whichQ)
end

function f(d::QTDistribution, j::Int64, t::Real)::Float64
	val::Float64 = 0.0
	for i in eachindex(d.dists)
		dist = d.dists[i]
		probdist = length(d.gammas) == 0 ? 1.0 : p(d.gammas[i])

		t1 = sumt(dist.t1_edges, d.numbermap)
		t2 = sumt(dist.t2_edges, d.numbermap)
		val += probdist * (dist.even ? f_ab_cd(j == dist.whichmajor, t, t1, t2) : f_ab_c_d(j == dist.whichmajor, t, t1, t2))	
	end
	return val
end
function fTQ(d::QTDistribution, j::Int64, t::Real)::Float64
	val::Float64 = 0.0
	for i in eachindex(d.dists)
		dist = d.dists[i]
		probdist = length(d.gammas) == 0 ? 1.0 : p(d.gammas[i])
		
		t1 = sumt(dist.t1_edges, d.numbermap)
		t2 = sumt(dist.t2_edges, d.numbermap)
		val += probdist * (dist.even ? fTQ_ab_cd(j == dist.whichmajor, t, t1, t2) : fTQ_ab_c_d(j == dist.whichmajor, t, t1, t2))
	end
	return val
end
viscdf(d::QTDistribution, j::Int64, t::Float64) = quadgk(x -> f(d, j, x), 0.0, t)[1]

function fQ(d::QTDistribution, q::Int64)::Float64
	val::Float64 = 0.0
	for i in eachindex(d.dists)
		dist = d.dists[i]
		probdist = length(d.gammas) == 0 ? 1.0 : p(d.gammas[i])
		val += probdist * fQ(dist, q, d.numbermap)
	end
	return val
end

function fQ(d::QTSingleQuartetDistribution, q::Int64, numbermap::Dict)::Float64
	t1 = sumt(d.t1_edges, numbermap)
	t2 = sumt(d.t2_edges, numbermap)

	return if d.whichmajor == q
		if d.even
			1-2/3*exp(-t1-t2)
		else
			1-2/3*exp(-t1)
		end
	else
		if d.even
			1/3*exp(-t1-t2)
		else
			1/3*exp(-t1)
		end
	end
end


struct TDistribution <: ContinuousUnivariateDistribution
	qtdist::QTDistribution
end
Distributions.minimum(d::TDistribution) = 0.0
Distributions.maximum(d::TDistribution) = Inf
function Distributions.cdf(d::TDistribution, x::Real)::Float64
	p1 = fQ(d.qtdist, 1);
	p2 = fQ(d.qtdist, 2);
	p3 = fQ(d.qtdist, 3);

	return p1 * Distributions.cdf(TGivenQDistribution(d.qtdist, 1), x) +
		p2 * Distributions.cdf(TGivenQDistribution(d.qtdist, 2), x) +
		p3 * Distributions.cdf(TGivenQDistribution(d.qtdist, 3), x)
end
function f(d::TDistribution, t::Float64)::Float64
	return f(d.qtdist, 1, t) +	f(d.qtdist, 2, t) + f(d.qtdist, 3, t)
end


struct PooledTDistribution <: ContinuousUnivariateDistribution
	tdists::Vector{TDistribution}
end
Distributions.minimum(d::PooledTDistribution) = 0.0
Distributions.maximum(d::PooledTDistribution) = Inf
function Distributions.cdf(d::PooledTDistribution, x::Real)::Float64
	return sum(Distributions.cdf(tdist, x) for tdist in d.tdists) / length(d.tdists)
end
function f(d::PooledTDistribution, t::Float64)::Float64
	return sum(f(tdist, t) for tdist in d.tdists) / length(d.tdists)
end
