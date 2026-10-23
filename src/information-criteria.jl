
####### CLICstatistic code
function CLICstatistic(varmat::Matrix{Float64}, sensmat::Matrix{Float64}, logfval::Float64; verbose=false)
	J = varmat
	H = .-sensmat
	
	# Fix singularity issues
    F = qr(H, ColumnNorm())
    r = rank(H)
    keep = sort(F.p[1:r])
	J = J[keep, keep]
	H = H[keep, keep]

	#adder = tr(inv(H) * inv(H * inv(J) * H))
	adder = tr(J * inv(H));
	H1stat = -logfval + adder
	verbose &&
		println("CLIC statistic = $(round(H1stat, digits=2)) (-log-likelihood $(-round(logfval, digits=2)) + penalty $(round(adder, digits=2)))")
	return H1stat
end

function AIC(LL::Float64, npar::Int)::Float64
	return 2*npar - 2*LL
end
AIC(net::HybridNetwork)::Float64 = AIC(SNaQscore(net), length(gatherparams(net)))

function BIC(LL::Float64, ngt::Int, npar::Int)::Float64
	return npar * log(ngt) - 2*LL
end
BIC(net::HybridNetwork, ngt::Int)::Float64 = BIC(SNaQscore(net), ngt, length(gatherparams(net)))

function qAIC(LL::Float64, eqns::Vector{QuartetData})::Float64
	return AIC(LL, eqparcount(eqns))
end
qAIC(net::HybridNetwork)::Float64 = qAIC(SNaQscore(net), findquartetequations(net)[1])

function qBIC(LL::Float64, eqns::Vector{QuartetData}, ngt::Int)::Float64
	return BIC(LL, ngt, eqparcount(eqns))
end
qBIC(net::HybridNetwork, ngt::Int)::Float64 = qBIC(SNaQscore(net), findquartetequations(net)[1], ngt)

"""
Gets the total number of variables in all of the equations `eqns`, including
interactions, and differentiating between `gamma_i` and `gamma_i^2`.
"""
function eqparcount(eqns::Vector{QuartetData})::Int
	uqcombos = Set{Set{Int}}()
	for eq in eqns
		_recureqparcount(eq.eqn, uqcombos, Set{Int}())
	end
	return length(uqcombos)
end
eqparcount(net::HybridNetwork)::Int = eqparcount(SNaQ.findquartetequations(net)[1]);
Ψ(net::HybridNetwork)::Int = eqparcount(net);

"""
Gets the set of variables in all of the equations `eqns`, including
interactions, and differentiating between `gamma_i` and `gamma_i^2`.
"""
function eqpars(eqns::Vector{QuartetData})::Set{Set{Int}}
	uqcombos = Set{Set{Int}}()
	for eq in eqns
		_recureqparcount(eq.eqn, uqcombos, Set{Int}())
	end
	return uqcombos
end
eqpars(net::HybridNetwork) = eqpars(SNaQ.findquartetequations(net)[1]);

"""
Helper function, prints all parameters used in [`eqparcount`](@ref)
for visual assessment. Not practical for complicated networks.
"""
function printprettyeqpars(net::HybridNetwork)
	params = eqpars(net)
	idxobjmap = SNaQ.gatheroptimizationinfo(net)[3];
	for parset in params
		prettystr = ""
		for (i, paridx) in enumerate(parset)
			issq = paridx > 100000
			if paridx > 100000
				paridx -= 100000
			end
			prettystr *= (typeof(idxobjmap[paridx]) <: Edge ? "t" : "γ")
			prettystr *= string(paridx)
			prettystr *= issq ? "²" : ""
			if i != length(parset)
				prettystr *= ":"
			end
		end
		println(prettystr)
	end
end

"""
Recursive helper function called from [`eqparcount`](@ref) to find the full set
of variables in a network's equations, including interactions and differentiating
between `gamma_i` and `gamma_i^2`.
"""
function _recureqparcount(curreq::RecursiveCFEquation, set::Set{Set{Int}}, interacting::Set{Int})
	if curreq.can_coalesce_here	# || length(curreq.divisions) == 0	<< can_coalesce_here always true when this is true
		push!(set, union(interacting, curreq.coal_edges))
	end

	for div in curreq.divisions
		if length(curreq.divisions) == 2
			# this is a function of just gamma
			_recureqparcount(div, set, union(interacting, curreq.division_H))
		else	# length is 4
			# this is a function of gamma and gamma^2
			_recureqparcount(div, set, union(interacting, [curreq.division_H, curreq.division_H+100000]))
		end
	end
end