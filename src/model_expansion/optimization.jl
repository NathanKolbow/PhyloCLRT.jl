
function subset_optimize_parameters∇!(net::HybridNetwork, qtdists::Vector{QTDistribution}, tD::Matrix{Vector{Float64}}; maxeval::Int64=100, verbose::Bool=true, optalgo::NLopt.Algorithm=NLopt.LD_LBFGS)::Float64
	length(qtdists) == size(tD, 1) || error("length(qtdists) := $(length(qtdists)) != $(size(tD, 1)) =: size(tD, 1)")
	length(qtdists) > 0 || error("length(qtdists) == 0")
	
	# Reduce the problem to only use relevant edges
	nmap = qtdists[1].numbermap;
	Enums = collect(keys(nmap));
	rel_iEnums = findall([any(qtdist -> any(md -> Enums[i] in md.t1_edges || Enums[i] in md.t2_edges, qtdist.dists), qtdists) for i in eachindex(Enums)])
	relevant_Enums = Enums[rel_iEnums];

	@info "Only optimizing edge indices $(rel_iEnums)"

	idxobjmap = SNaQ.gatheroptimizationinfo(net)[3];
	relobjs = [idxobjmap[k] for k in sort(collect(keys(idxobjmap))) if idxobjmap[k].number in relevant_Enums]
	x0 = [typeof(o) <: Edge ? o.length : getparentedgeminor(o).gamma for o in relobjs]

	# Optimization
	opt = Opt(optalgo, length(x0));
	maxeval!(opt, maxeval);

	opt.lower_bounds = fill(0.0001, length(x0))
	opt.upper_bounds = [typeof(o) <: Edge ? 25.0 : 0.9999 for o in relobjs]
	x0 = max.(x0, opt.lower_bounds)
	x0 = min.(x0, opt.upper_bounds)

	ftol_abs!(opt, 1e-12)
	ftol_rel!(opt, 1e-12)
	xtol_abs!(opt, 1e-12)
	xtol_rel!(opt, 1e-12)

	itercount = Int64[0]
	L0 = Float64[logf(qtdists, tD)];
	Lmax = Float64[L0[1]];
	t0 = Float64[time()];

	opt.max_objective = (x::Vector{Float64}, g::Vector{Float64}) -> subset_loglik∇!(qtdists, g, idxobjmap, rel_iEnums, x, tD, itercount, L0, Lmax, t0, verbose)
	fmax, xmax, ret = optimize(opt, x0)
	verbose && println(" [$(ret)]")

	# Set the values
	for i in eachindex(xmax)
		o = idxobjmap[i]
		if typeof(o) <: Edge
			o.length = xmax[i]
		else
			getparentedgeminor(o).gamma = xmax[i]
			getparentedge(o).gamma = 1-xmax[i]
		end
	end

	return logf(qtdists, tD)
end

function optimizeparameters∇!(net::HybridNetwork, tD::Matrix{Vector{Float64}}; maxeval::Int64=100, verbose::Bool=true, optalgo::NLopt.Algorithm=NLopt.LD_LBFGS)::Float64
	qtdists = gathermixturedistributions(net);

	idxobjmap = SNaQ.gatheroptimizationinfo(net)[3];
	relobjs = [idxobjmap[k] for k in sort(collect(keys(idxobjmap)))]
	x0 = [typeof(o) <: Edge ? o.length : getparentedgeminor(o).gamma for o in relobjs]

	# Optimization
	opt = Opt(optalgo, length(x0));
	maxeval!(opt, maxeval);

	opt.lower_bounds = fill(0.0001, length(x0))
	opt.upper_bounds = [typeof(o) <: Edge ? 25.0 : 0.9999 for o in relobjs]
	x0 = max.(x0, opt.lower_bounds)
	x0 = min.(x0, opt.upper_bounds)

	ftol_abs!(opt, 1e-8)
	ftol_rel!(opt, 1e-8)
	xtol_abs!(opt, 1e-5)
	xtol_rel!(opt, 1e-5)

	itercount = Int64[0]
	L0 = Float64[logf(qtdists, tD)];
	Lmax = Float64[L0[1]];
	t0 = Float64[time()];
	opt.max_objective = (x::Vector{Float64}, g::Vector{Float64}) -> loglik∇!(qtdists, g, idxobjmap, x, tD, itercount, L0, Lmax, t0, verbose)
	fmax, xmax, ret = optimize(opt, x0)
	verbose && println(" [$(ret)]")

	# Set the values
	for i in eachindex(xmax)
		o = idxobjmap[i]
		if typeof(o) <: Edge
			o.length = xmax[i]
		else
			getparentedgeminor(o).gamma = xmax[i]
			getparentedge(o).gamma = 1-xmax[i]
		end
	end

	return logf(qtdists, tD)
end
optimizeparameters∇!(net::HybridNetwork, tD::Matrix{Vector{Float64}}, ϵ::Float64; kwargs...) =
	ϵ == 0.0 ?
		optimizeparameters∇!(net, tD; kwargs...) :
		smooth_optimize_parameters∇!(net, tD; eps=ϵ, kwargs...)

function subset_loglik∇!(qtdists::Vector{QTDistribution}, grad::Vector{Float64}, idxobjmap::Dict, idxmap::Vector{Int64}, xs::Vector{Float64}, tD::Matrix{Vector{Float64}}, itercount::Vector{Int64}, L0::Vector{Float64}, Lmax::Vector{Float64}, t0::Vector{Float64}, verbose::Bool)::Float64
	for i in eachindex(xs)
		i = idxmap[i];
		o = idxobjmap[i]
		if typeof(o) <: Edge
			o.length = xs[i]
		else
			getparentedgeminor(o).gamma = xs[i]
			getparentedge(o).gamma = 1-xs[i]
		end
	end
	logfval = logf(qtdists, tD)
	g = ∇logf(qtdists, tD) ./ (length(tD[1, 1]) + length(tD[1, 2]) + length(tD[1, 3]))
	Lmax[1] = max(Lmax[1], logfval)

	itercount[1] += 1
	if verbose
		diffstring::String = Lmax[1] >= L0[1] ? "+$(round(Lmax[1] - L0[1], digits=2))" : "$(round(Lmax[1] - L0[1], digits=4))"
		telap = time() - t0[1];
		if telap > 180
			telap = string(round(telap / 180.0, digits=1), " minutes")
		else
			telap = string(round(telap, digits=1), " seconds")
		end

		printstyled(
			"\r$(itercount[1]) iterations passed, \t$(telap) passed, \tmax[Δlog(f)] = $(diffstring) (higher is better)        ",
			color=:red
		)
	end

	if length(grad) > 0
		grad .= g
	end
	return logfval
end

function loglik∇!(qtdists::Vector{QTDistribution}, grad::Vector{Float64}, idxobjmap::Dict, xs::Vector{Float64}, tD::Matrix{Vector{Float64}}, itercount::Vector{Int64}, L0::Vector{Float64}, Lmax::Vector{Float64}, t0::Vector{Float64}, verbose::Bool)::Float64
	for i in eachindex(xs)
		o = idxobjmap[i]
		if typeof(o) <: Edge
			o.length = xs[i]
		else
			getparentedgeminor(o).gamma = xs[i]
			getparentedge(o).gamma = 1-xs[i]
		end
	end
	logfval, g = faster_logf_∇logf(qtdists, tD)
	g ./= (length(tD[1, 1]) + length(tD[1, 2]) + length(tD[1, 3]))
	Lmax[1] = max(Lmax[1], logfval)

	itercount[1] += 1
	if verbose
		diffstring::String = Lmax[1] >= L0[1] ? "+$(round(Lmax[1] - L0[1], digits=2))" : "$(round(Lmax[1] - L0[1], digits=4))"
		telap = time() - t0[1];
		if telap > 180
			telap = string(round(telap / 180.0, digits=1), " minutes")
		else
			telap = string(round(telap, digits=1), " seconds")
		end

		printstyled(
			"\r$(itercount[1]) iterations passed, \t$(telap) passed, \tmax[Δlog(f)] = $(diffstring) (higher is better)        ",
			color=:red
		)
	end

	if length(grad) > 0
		grad .= g
	end
	return logfval
end

function faster_logf_∇logf(qtdists::Vector{QTDistribution}, tD::Matrix{Vector{Float64}})::Tuple{Float64, Vector{Float64}}
	nmap = qtdists[1].numbermap
	npar = length(nmap)

	LL::Float64 = 0.0
	∇LL::Vector{Float64} = zeros(npar)
	grad = zeros(npar)
	graddist = zeros(npar)

	ii = 0
	for iq in axes(tD, 1)
		d = qtdists[iq];
		for j = 1:3
			for t in tD[iq, j]
				ii += 1
				fval = max(0.0, f(d, j, t))
				dfval = df!(grad, graddist, d, j, t)

				LL += fval <= 0.0 ? 0.0 : log(fval)
				∇LL .+= dfval ./ fval
			end
		end
	end

	return LL, ∇LL
end

"""
Equivalent to `(smoothlogf(qtdists, tD, eps), smooth∇logf(qtdists, tD, eps))`, but only
evaluates the smoothed density once per observation instead of twice.
"""
function smooth_faster_logf_∇logf(qtdists::Vector{QTDistribution}, tD::Matrix{Vector{Float64}}, eps::Float64)::Tuple{Float64, Vector{Float64}}
	nmap = qtdists[1].numbermap
	npar = length(nmap)

	LL::Float64 = 0.0
	∇LL::Vector{Float64} = zeros(npar)
	ws = SmoothWorkspace(npar)

	for iq in axes(tD, 1)
		d = qtdists[iq];
		for j = 1:3
			for t in tD[iq, j]
				fval = smooth_f(d, j, t, eps)
				LL += fval <= 0.0 ? 0.0 : log(fval)
				∇LL .+= smooth_df!(ws.grad, ws.graddist, d, j, t, eps) ./ fval
			end
		end
	end

	return LL, ∇LL
end

function smooth_optimize_parameters∇!(net::HybridNetwork, tD::Matrix{Vector{Float64}}; eps::Float64=0.1, maxeval::Int64=100, verbose::Bool=true, optalgo::NLopt.Algorithm=NLopt.LD_LBFGS)::Float64
	qtdists = gathermixturedistributions(net);

	idxobjmap = SNaQ.gatheroptimizationinfo(net)[3];
	relobjs = [idxobjmap[k] for k in sort(collect(keys(idxobjmap)))]
	x0 = [typeof(o) <: Edge ? o.length : getparentedgeminor(o).gamma for o in relobjs]

	# Optimization
	opt = Opt(optalgo, length(x0));
	maxeval!(opt, maxeval);

	opt.lower_bounds = fill(0.0001, length(relobjs))
	opt.upper_bounds = [typeof(o) <: Edge ? 25.0 : 0.9999 for o in relobjs]
	x0 = max.(x0, opt.lower_bounds)
	x0 = min.(x0, opt.upper_bounds)

	ftol_abs!(opt, 1e-12)
	ftol_rel!(opt, 1e-12)
	xtol_abs!(opt, 1e-12)
	xtol_rel!(opt, 1e-12)

	itercount = Int64[0]
	L0 = Float64[logf(qtdists, tD)];
	Lmax = Float64[L0[1]];
	t0 = Float64[time()];
	opt.max_objective = (x::Vector{Float64}, g::Vector{Float64}) -> smooth_loglik∇!(qtdists, g, idxobjmap, x, tD, eps, itercount, L0, Lmax, t0, verbose)
	loglik∇!(qtdists, zeros(length(x0)), idxobjmap, x0, tD, itercount, L0, Lmax, t0, verbose)
	fmax, xmax, ret = optimize(opt, x0)
	verbose && println(" [$(ret)]")

	# Set the values
	for i in eachindex(xmax)
		o = idxobjmap[i]
		if typeof(o) <: Edge
			o.length = xmax[i]
		else
			getparentedgeminor(o).gamma = xmax[i]
			getparentedge(o).gamma = 1-xmax[i]
		end
	end

	return smoothlogf(qtdists, tD, eps)
end

function smooth_loglik∇!(qtdists::Vector{QTDistribution}, grad::Vector{Float64}, idxobjmap::Dict, xs::Vector{Float64}, tD::Matrix{Vector{Float64}}, eps::Float64, itercount::Vector{Int64}, L0::Vector{Float64}, Lmax::Vector{Float64}, t0::Vector{Float64}, verbose::Bool)::Float64
	for i in eachindex(xs)
		o = idxobjmap[i]
		if typeof(o) <: Edge
			o.length = xs[i]
		else
			getparentedgeminor(o).gamma = xs[i]
			getparentedge(o).gamma = 1-xs[i]
		end
	end
	logfval, g = smooth_faster_logf_∇logf(qtdists, tD, eps)
	Lmax[1] = max(Lmax[1], logfval)

	itercount[1] += 1
	if verbose
		diffstring::String = Lmax[1] >= L0[1] ? "+$(round(Lmax[1] - L0[1], digits=2))" : "$(round(Lmax[1] - L0[1], digits=4))"
		telap = time() - t0[1];
		if telap > 180
			telap = string(round(telap / 180.0, digits=1), " minutes")
		else
			telap = string(round(telap, digits=1), " seconds")
		end

		printstyled(
			"\r$(itercount[1]) iterations passed, \t$(telap) passed, \tmax[Δlog(f)] = $(diffstring) (higher is better)        ",
			color=:red
		)
	end

	if length(grad) > 0
		grad .= g
	end
	return logfval
end

function optimize_pooled_t_parameters∇!(net::HybridNetwork, tD::Matrix{Vector{Float64}}; maxeval::Int64=100, verbose::Bool=true, optalgo::NLopt.Algorithm=NLopt.LD_LBFGS)::Float64
	qtdists = gathermixturedistributions(net);
	ptdist = PooledTDistribution([TDistribution(d) for d in qtdists]);
	ts = reduce(vcat, tD)

	idxobjmap = SNaQ.gatheroptimizationinfo(net)[3];
	relobjs = [idxobjmap[k] for k in sort(collect(keys(idxobjmap)))]
	x0 = [typeof(o) <: Edge ? o.length : getparentedgeminor(o).gamma for o in relobjs]

	# Optimization
	opt = Opt(optalgo, length(x0));
	maxeval!(opt, maxeval);

	opt.lower_bounds = fill(0.01, length(x0))
	opt.upper_bounds = [typeof(o) <: Edge ? 25.0 : 0.9999 for o in relobjs]
	x0 = max.(x0, opt.lower_bounds)
	x0 = min.(x0, opt.upper_bounds)

	ftol_abs!(opt, 1e-12)
	ftol_rel!(opt, 1e-12)
	xtol_abs!(opt, 1e-12)
	xtol_rel!(opt, 1e-12)

	itercount = Int64[0]
	L0 = Float64[logf(ptdist, ts)];
	Lmax = Float64[L0[1]];
	t0 = Float64[time()];
	opt.max_objective = (x::Vector{Float64}, g::Vector{Float64}) -> pooled_t_loglik∇!(ptdist, g, idxobjmap, x, ts, itercount, L0, Lmax, t0, verbose)
	fmax, xmax, ret = optimize(opt, x0)
	verbose && println(" [$(ret)]")

	# Set the values
	for i in eachindex(xmax)
		o = idxobjmap[i]
		if typeof(o) <: Edge
			o.length = xmax[i]
		else
			getparentedgeminor(o).gamma = xmax[i]
			getparentedge(o).gamma = 1-xmax[i]
		end
	end

	return fmax
end

function pooled_t_loglik∇!(ptdist::PooledTDistribution, grad::Vector{Float64}, idxobjmap::Dict, xs::Vector{Float64}, ts::Vector{Float64}, itercount::Vector{Int64}, L0::Vector{Float64}, Lmax::Vector{Float64}, t0::Vector{Float64}, verbose::Bool)::Float64
	for i in eachindex(xs)
		o = idxobjmap[i]
		if typeof(o) <: Edge
			o.length = xs[i]
		else
			getparentedgeminor(o).gamma = xs[i]
			getparentedge(o).gamma = 1-xs[i]
		end
	end
	logfval = logf(ptdist, ts)
	g = ∇logf(ptdist, ts)
	Lmax[1] = max(Lmax[1], logfval)

	itercount[1] += 1
	if verbose
		diffstring::String = Lmax[1] >= L0[1] ? "+$(round(Lmax[1] - L0[1], digits=2))" : "$(round(Lmax[1] - L0[1], digits=4))"
		telap = time() - t0[1];
		if telap > 180
			telap = string(round(telap / 180.0, digits=1), " minutes")
		else
			telap = string(round(telap, digits=1), " seconds")
		end

		printstyled(
			"\r$(itercount[1]) iterations passed, \t$(telap) passed, \tmax[Δlog(f)] = $(diffstring) (higher is better)        ",
			color=:red
		)
	end

	grad .= g
	return logfval
end

function optimizetparameters∇!(net::HybridNetwork, tD::Matrix{Vector{Float64}}; maxeval::Int64=100, verbose::Bool=true, optalgo::NLopt.Algorithm=NLopt.LD_LBFGS)::Float64
	qtdists = gathermixturedistributions(net);
	tdists = [TDistribution(d) for d in qtdists];
	mts = marginalizetD(tD);

	idxobjmap = SNaQ.gatheroptimizationinfo(net)[3];
	relobjs = [idxobjmap[k] for k in sort(collect(keys(idxobjmap)))]
	x0 = [typeof(o) <: Edge ? o.length : getparentedgeminor(o).gamma for o in relobjs]

	# Optimization
	opt = Opt(optalgo, length(x0));
	maxeval!(opt, maxeval);

	opt.lower_bounds = fill(0.01, length(x0))
	opt.upper_bounds = [typeof(o) <: Edge ? 25.0 : 0.9999 for o in relobjs]
	x0 = max.(x0, opt.lower_bounds)
	x0 = min.(x0, opt.upper_bounds)

	ftol_abs!(opt, 1e-20)
	ftol_rel!(opt, 1e-20)
	xtol_abs!(opt, 1e-20)
	xtol_rel!(opt, 1e-20)

	itercount = Int64[0]
	L0 = Float64[logf(tdists, mts)];
	Lmax = Float64[L0[1]];
	t0 = Float64[time()];
	opt.max_objective = (x::Vector{Float64}, g::Vector{Float64}) -> t_loglik∇!(tdists, g, idxobjmap, x, mts, itercount, L0, Lmax, t0, verbose)
	fmax, xmax, ret = optimize(opt, x0)
	verbose && println(" [$(ret)]")

	# Set the values
	for i in eachindex(xmax)
		o = idxobjmap[i]
		if typeof(o) <: Edge
			o.length = xmax[i]
		else
			getparentedgeminor(o).gamma = xmax[i]
			getparentedge(o).gamma = 1-xmax[i]
		end
	end

	return fmax
end
optimizetparameters∇!(net::HybridNetwork, tD::Matrix{Vector{Float64}}, ϵ::Float64; kwargs...) =
	ϵ == 0.0 ?
		optimizetparameters∇!(net, tD; kwargs...) :
		smooth_optimize_t_parameters∇!(net, tD; eps=ϵ, kwargs...)

function t_loglik∇!(tdists::Vector{TDistribution}, grad::Vector{Float64}, idxobjmap::Dict, xs::Vector{Float64}, ts::Matrix{Float64}, itercount::Vector{Int64}, L0::Vector{Float64}, Lmax::Vector{Float64}, t0::Vector{Float64}, verbose::Bool)::Float64
	for i in eachindex(xs)
		o = idxobjmap[i]
		if typeof(o) <: Edge
			o.length = xs[i]
		else
			getparentedgeminor(o).gamma = xs[i]
			getparentedge(o).gamma = 1-xs[i]
		end
	end
	logfval = logf(tdists, ts)
	g = ∇logf(tdists, ts)
	Lmax[1] = max(Lmax[1], logfval)

	itercount[1] += 1
	if verbose
		diffstring::String = Lmax[1] >= L0[1] ? "+$(round(Lmax[1] - L0[1], digits=2))" : "$(round(Lmax[1] - L0[1], digits=4))"
		telap = time() - t0[1];
		if telap > 180
			telap = string(round(telap / 180.0, digits=1), " minutes")
		else
			telap = string(round(telap, digits=1), " seconds")
		end

		printstyled(
			"\r$(itercount[1]) iterations passed, \t$(telap) passed, \tmax[Δlog(f)] = $(diffstring) (higher is better)        ",
			color=:red
		)
	end

	grad .= g
	return logfval
end

function smooth_optimize_t_parameters∇!(net::HybridNetwork, tD::Matrix{Vector{Float64}}; eps::Float64=0.001, maxeval::Int64=100, verbose::Bool=true, optalgo::NLopt.Algorithm=NLopt.LD_LBFGS)::Float64
	qtdists = gathermixturedistributions(net);
	tdists = [TDistribution(d) for d in qtdists];
	mts = marginalizetD(tD);

	idxobjmap = SNaQ.gatheroptimizationinfo(net)[3];
	relobjs = [idxobjmap[k] for k in sort(collect(keys(idxobjmap)))]
	x0 = [typeof(o) <: Edge ? o.length : getparentedgeminor(o).gamma for o in relobjs]

	# Optimization
	opt = Opt(optalgo, length(x0));
	maxeval!(opt, maxeval);

	opt.lower_bounds = fill(0.01, length(x0))
	opt.upper_bounds = [typeof(o) <: Edge ? 25.0 : 0.9999 for o in relobjs]
	x0 = max.(x0, opt.lower_bounds)
	x0 = min.(x0, opt.upper_bounds)

	ftol_abs!(opt, 1e-20)
	ftol_rel!(opt, 1e-20)
	xtol_abs!(opt, 1e-20)
	xtol_rel!(opt, 1e-20)

	itercount = Int64[0]
	L0 = Float64[logf(tdists, mts)];
	Lmax = Float64[L0[1]];
	t0 = Float64[time()];
	opt.max_objective = (x::Vector{Float64}, g::Vector{Float64}) -> smooth_t_loglik∇!(tdists, g, idxobjmap, x, mts, eps, itercount, L0, Lmax, t0, verbose)
	fmax, xmax, ret = optimize(opt, x0)
	verbose && println(" [$(ret)]")

	# Set the values
	for i in eachindex(xmax)
		o = idxobjmap[i]
		if typeof(o) <: Edge
			o.length = xmax[i]
		else
			getparentedgeminor(o).gamma = xmax[i]
			getparentedge(o).gamma = 1-xmax[i]
		end
	end

	return fmax
end

function smooth_t_loglik∇!(tdists::Vector{TDistribution}, grad::Vector{Float64}, idxobjmap::Dict, xs::Vector{Float64}, ts::Matrix{Float64}, eps::Float64, itercount::Vector{Int64}, L0::Vector{Float64}, Lmax::Vector{Float64}, t0::Vector{Float64}, verbose::Bool)::Float64
	for i in eachindex(xs)
		o = idxobjmap[i]
		if typeof(o) <: Edge
			o.length = xs[i]
		else
			getparentedgeminor(o).gamma = xs[i]
			getparentedge(o).gamma = 1-xs[i]
		end
	end
	logfval = smoothlogf(tdists, ts, eps)
	g = smooth∇logf(tdists, ts, eps)
	Lmax[1] = max(Lmax[1], logfval)

	itercount[1] += 1
	if verbose
		diffstring::String = Lmax[1] >= L0[1] ? "+$(round(Lmax[1] - L0[1], digits=2))" : "$(round(Lmax[1] - L0[1], digits=4))"
		telap = time() - t0[1];
		if telap > 180
			telap = string(round(telap / 180.0, digits=1), " minutes")
		else
			telap = string(round(telap, digits=1), " seconds")
		end

		printstyled(
			"\r$(itercount[1]) iterations passed, \t$(telap) passed, \tmax[Δlog(f)] = $(diffstring) (higher is better)        ",
			color=:red
		)
	end

	grad .= g
	return logfval
end

function loglik(qtdists::Vector{QTDistribution}, idxobjmap::Dict, xs::Vector{Float64}, tD::Matrix{Vector{Float64}})::Float64
	for i in eachindex(xs)
		o = idxobjmap[i]
		if typeof(o) <: Edge
			o.length = xs[i]
		else
			getparentedgeminor(o).gamma = xs[i]
			getparentedge(o).gamma = 1-xs[i]
		end
	end
	return logf(qtdists, tD)
end


optimizerootplacement(net::HybridNetwork, gts::Vector{HybridNetwork}, ϵ::Float64=0.0; kwargs...)::HybridNetwork =
	optimizerootplacement(net, observedtdistribution(gts), ϵ; kwargs...)

function optimizerootplacement(net::HybridNetwork, tD::Matrix{Vector{Float64}}, ϵ::Float64=0.0; verbose::Bool=true, maxeval::Int64=100)::HybridNetwork
	bestLL::Float64 = -Inf
	bestnet::HybridNetwork = SNaQ.deepcopynetwork(net)
	
	for i in eachindex(net.edge)
		verbose && print("\rFinding best root placement ($(i)/$(length(net.edge)))...   ")
		curr = SNaQ.deepcopynetwork(net)
		try
			rootonedge!(curr, curr.edge[i])
			verbose && println()
		catch e
			continue
		end
		for E in curr.edge
			E.length = getchild(E).leaf ? -1 : max(E.length, 1.0)
			E.gamma = E.hybrid ? max(0.1, min(0.9, E.gamma)) : 1.0
		end
		try
			LL = optimizeparameters∇!(curr, tD, ϵ; maxeval=maxeval, verbose=verbose)
			if LL > bestLL
				bestLL = LL
				bestnet = curr
			end
		catch e
			@show writenewick(curr; round=true)
			rethrow(e)
		end
	end
	for E in bestnet.edge
		E.length = getchild(E).leaf ? -1 : max(E.length, 1.0)
	end

	return bestnet
end

optimizetrootplacement(net::HybridNetwork, gts::Vector{HybridNetwork}, ϵ::Float64=0.0; kwargs...)::HybridNetwork =
	optimizetrootplacement(net, observedtdistribution(gts), ϵ; kwargs...)

function optimizetrootplacement(net::HybridNetwork, tD::Matrix{Vector{Float64}}, ϵ::Float64=0.0; verbose::Bool=true, maxeval::Int64=100)::HybridNetwork
	bestLL::Float64 = -Inf
	bestnet::HybridNetwork = net
	
	for i in eachindex(net.edge)
		verbose && print("\rFinding best root placement ($(i)/$(length(net.edge)))...   ")
		curr = SNaQ.deepcopynetwork(net)
		try
			rootonedge!(curr, curr.edge[i])
		catch e
			continue
		end
		LL = optimizetparameters∇!(curr, tD, ϵ; maxeval=maxeval, verbose=verbose)
		if LL > bestLL
			bestLL = LL
			bestnet = curr
		end
	end
	verbose && println("done.")

	return bestnet
end


function optimize_root_bls!(net::HybridNetwork, tD::Matrix{Vector{Float64}})::Float64
	length(getroot(net).edge) == 2 || error("`net` must be rooted (root has $(length(getroot(net).edge)) attached edges instead of 2)")

	qtdists = gathermixturedistributions(net);
	E1, E2 = getroot(net).edge;
	U = E1.length + E2.length;
	
	# Optimization
	opt = Opt(:LN_BOBYQA, 1);
	opt.lower_bounds = [0.0]
	opt.upper_bounds = [U]
	opt.xtol_rel = 1e-8
	opt.max_objective = (x::Vector{Float64}, g::Vector{Float64}) -> loglik(net, qtdists, U-x[1], x[1], tD)
	fmax, xmax, ret = optimize(opt, [E2.length])
	return logf(qtdists, tD)
end


function loglik(net::HybridNetwork, qtdists::Vector{QTDistribution}, e1t::Float64, e2t::Float64, tD::Matrix{Vector{Float64}})::Float64
	E1, E2 = getroot(net).edge;
	E1.length = e1t
	E2.length = e2t
	return logf(qtdists, tD)
end

function loglik(net::HybridNetwork, tD::Matrix{Vector{Float64}})
	distns = gathermixturedistributions(net);  #gather_quartet_distributions(net);
	LL::Float64 = 0.0

	# The commented out portions below were actually computing
	# something completely different and arbitrary:
	# 	f_Q * f_{T,Q}
	# Not quite the marginal of Q, which would be f_{T,Q} / f_Q.
	# Now, the joint log-likelihood is computed.
	for i in axes(tD, 1)
		for j = 1:3
			# EPQ = 0.0
			# for (p, dist) in zip(distns[i].ps, distns[i].dists)
			# 	if j == dist.whichmajor
			# 		EPQ += p * (dist.even ? 1-2/3*exp(-dist.t1-dist.t2) : 1-2/3*exp(-dist.t1))
			# 	else
			# 		EPQ += p * (dist.even ? exp(-dist.t1-dist.t2) / 3 : exp(-dist.t1) / 3)
			# 	end
			# end

			for t in tD[i,j]
				# LL += log(EPQ) + log(f(distns[i], j, t))
				fval = f(distns[i], j, t)
				LL += fval <= 0.0 ? 0.0 : log(fval)
			end
		end
	end

	return LL
end

function gts2DCF(gts::Vector{HybridNetwork})
    q, t = countquartetsintrees(gts; showprogressbar=false);
    og_stdout = stdout
    redirect_stdout(devnull)
    try
        return readtableCF(DataFrame(tablequartetCF(q, t)))
    catch e
        rethrow(e)
    finally
        redirect_stdout(og_stdout)
    end
end
