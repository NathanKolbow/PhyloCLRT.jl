
function subset_optimize_parameters∇!(net::HybridNetwork, mixds::Vector{MyDistConcat}, tD::Matrix{Vector{Float64}}; maxeval::Int64=100, verbose::Bool=true, optalgo::NLopt.Algorithm=NLopt.LD_LBFGS)::Float64
	length(mixds) == size(tD, 1) || error("length(mixds) := $(length(mixds)) != $(size(tD, 1)) =: size(tD, 1)")
	length(mixds) > 0 || error("length(mixds) == 0")
	
	# Reduce the problem to only use relevant edges
	nmap = mixds[1].numbermap;
	Enums = collect(keys(nmap));
	rel_iEnums = findall([any(mdc -> any(md -> Enums[i] in md.t1_edges || Enums[i] in md.t2_edges, mdc.dists), mixds) for i in eachindex(Enums)])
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
	L0 = Float64[logf(mixds, tD)];
	Lmax = Float64[L0[1]];
	t0 = Float64[time()];

	opt.max_objective = (x::Vector{Float64}, g::Vector{Float64}) -> subset_loglik∇!(mixds, g, idxobjmap, rel_iEnums, x, tD, itercount, L0, Lmax, t0, verbose)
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

	return logf(mixds, tD)
end

function optimize_parameters∇!(net::HybridNetwork, tD::Matrix{Vector{Float64}}; maxeval::Int64=100, verbose::Bool=true, optalgo::NLopt.Algorithm=NLopt.LD_LBFGS)::Float64
	mixds = gather_mixture_distributions(net);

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
	L0 = Float64[logf(mixds, tD)];
	Lmax = Float64[L0[1]];
	t0 = Float64[time()];
	opt.max_objective = (x::Vector{Float64}, g::Vector{Float64}) -> loglik∇!(mixds, g, idxobjmap, x, tD, itercount, L0, Lmax, t0, verbose)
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

	return logf(mixds, tD)
end
optimize_parameters∇!(net::HybridNetwork, tD::Matrix{Vector{Float64}}, ϵ::Float64; kwargs...) =
	ϵ == 0.0 ?
		optimize_parameters∇!(net, tD; kwargs...) :
		smooth_optimize_parameters∇!(net, tD; eps=ϵ, kwargs...)

function subset_loglik∇!(mixds::Vector{MyDistConcat}, grad::Vector{Float64}, idxobjmap::Dict, idxmap::Vector{Int64}, xs::Vector{Float64}, tD::Matrix{Vector{Float64}}, itercount::Vector{Int64}, L0::Vector{Float64}, Lmax::Vector{Float64}, t0::Vector{Float64}, verbose::Bool)::Float64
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
	logfval = logf(mixds, tD)
	g = ∇logf(mixds, tD) ./ (length(tD[1, 1]) + length(tD[1, 2]) + length(tD[1, 3]))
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

function loglik∇!(mixds::Vector{MyDistConcat}, grad::Vector{Float64}, idxobjmap::Dict, xs::Vector{Float64}, tD::Matrix{Vector{Float64}}, itercount::Vector{Int64}, L0::Vector{Float64}, Lmax::Vector{Float64}, t0::Vector{Float64}, verbose::Bool)::Float64
	for i in eachindex(xs)
		o = idxobjmap[i]
		if typeof(o) <: Edge
			o.length = xs[i]
		else
			getparentedgeminor(o).gamma = xs[i]
			getparentedge(o).gamma = 1-xs[i]
		end
	end
	logfval, g = faster_logf_∇logf(mixds, tD)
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

function faster_logf_∇logf(mixds::Vector{MyDistConcat}, tD::Matrix{Vector{Float64}})::Tuple{Float64, Vector{Float64}}
	nmap = mixds[1].numbermap
	npar = length(nmap)

	LL::Float64 = 0.0
	∇LL::Vector{Float64} = zeros(npar)
	grad = zeros(npar)
	graddist = zeros(npar)

	ii = 0
	for iq in axes(tD, 1)
		d = mixds[iq];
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
Equivalent to `(smooth_logf(mixds, tD, eps), smooth_∇logf(mixds, tD, eps))`, but only
evaluates the smoothed density once per observation instead of twice.
"""
function smooth_faster_logf_∇logf(mixds::Vector{MyDistConcat}, tD::Matrix{Vector{Float64}}, eps::Float64)::Tuple{Float64, Vector{Float64}}
	nmap = mixds[1].numbermap
	npar = length(nmap)

	LL::Float64 = 0.0
	∇LL::Vector{Float64} = zeros(npar)
	ws = SmoothWorkspace(npar)

	for iq in axes(tD, 1)
		d = mixds[iq];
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
	mixds = gather_mixture_distributions(net);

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
	L0 = Float64[logf(mixds, tD)];
	Lmax = Float64[L0[1]];
	t0 = Float64[time()];
	opt.max_objective = (x::Vector{Float64}, g::Vector{Float64}) -> smooth_loglik∇!(mixds, g, idxobjmap, x, tD, eps, itercount, L0, Lmax, t0, verbose)
	loglik∇!(mixds, zeros(length(x0)), idxobjmap, x0, tD, itercount, L0, Lmax, t0, verbose)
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

	return smooth_logf(mixds, tD, eps)
end

function smooth_loglik∇!(mixds::Vector{MyDistConcat}, grad::Vector{Float64}, idxobjmap::Dict, xs::Vector{Float64}, tD::Matrix{Vector{Float64}}, eps::Float64, itercount::Vector{Int64}, L0::Vector{Float64}, Lmax::Vector{Float64}, t0::Vector{Float64}, verbose::Bool)::Float64
	for i in eachindex(xs)
		o = idxobjmap[i]
		if typeof(o) <: Edge
			o.length = xs[i]
		else
			getparentedgeminor(o).gamma = xs[i]
			getparentedge(o).gamma = 1-xs[i]
		end
	end
	logfval, g = smooth_faster_logf_∇logf(mixds, tD, eps)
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

function mdmaq_optimize_parameters∇!(net::HybridNetwork, tD::Matrix{Vector{Float64}}; maxeval::Int64=100, verbose::Bool=true, optalgo::NLopt.Algorithm=NLopt.LD_LBFGS)::Float64
	mixds = gather_mixture_distributions(net);
	mdmaq = MyDistMarginalizedAllQuartets([MyDistMarginalized(d) for d in mixds]);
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
	L0 = Float64[logf(mdmaq, ts)];
	Lmax = Float64[L0[1]];
	t0 = Float64[time()];
	opt.max_objective = (x::Vector{Float64}, g::Vector{Float64}) -> mdmaq_loglik∇!(mdmaq, g, idxobjmap, x, ts, itercount, L0, Lmax, t0, verbose)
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

function mdmaq_loglik∇!(mdmaq::MyDistMarginalizedAllQuartets, grad::Vector{Float64}, idxobjmap::Dict, xs::Vector{Float64}, ts::Vector{Float64}, itercount::Vector{Int64}, L0::Vector{Float64}, Lmax::Vector{Float64}, t0::Vector{Float64}, verbose::Bool)::Float64
	for i in eachindex(xs)
		o = idxobjmap[i]
		if typeof(o) <: Edge
			o.length = xs[i]
		else
			getparentedgeminor(o).gamma = xs[i]
			getparentedge(o).gamma = 1-xs[i]
		end
	end
	logfval = logf(mdmaq, ts)
	g = ∇logf(mdmaq, ts)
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

function mdm_optimize_parameters∇!(net::HybridNetwork, tD::Matrix{Vector{Float64}}; maxeval::Int64=100, verbose::Bool=true, optalgo::NLopt.Algorithm=NLopt.LD_LBFGS)::Float64
	mixds = gather_mixture_distributions(net);
	mdms = [MyDistMarginalized(d) for d in mixds];
	mts = marginalize_tD(tD);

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
	L0 = Float64[logf(mdms, mts)];
	Lmax = Float64[L0[1]];
	t0 = Float64[time()];
	opt.max_objective = (x::Vector{Float64}, g::Vector{Float64}) -> mdm_loglik∇!(mdms, g, idxobjmap, x, mts, itercount, L0, Lmax, t0, verbose)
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
mdm_optimize_parameters∇!(net::HybridNetwork, tD::Matrix{Vector{Float64}}, ϵ::Float64; kwargs...) =
	ϵ == 0.0 ?
		mdm_optimize_parameters∇!(net, tD; kwargs...) :
		smooth_mdm_optimize_parameters∇!(net, tD; eps=ϵ, kwargs...)

function mdm_loglik∇!(mdms::Vector{MyDistMarginalized}, grad::Vector{Float64}, idxobjmap::Dict, xs::Vector{Float64}, ts::Matrix{Float64}, itercount::Vector{Int64}, L0::Vector{Float64}, Lmax::Vector{Float64}, t0::Vector{Float64}, verbose::Bool)::Float64
	for i in eachindex(xs)
		o = idxobjmap[i]
		if typeof(o) <: Edge
			o.length = xs[i]
		else
			getparentedgeminor(o).gamma = xs[i]
			getparentedge(o).gamma = 1-xs[i]
		end
	end
	logfval = logf(mdms, ts)
	g = ∇logf(mdms, ts)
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

function smooth_mdm_optimize_parameters∇!(net::HybridNetwork, tD::Matrix{Vector{Float64}}; eps::Float64=0.001, maxeval::Int64=100, verbose::Bool=true, optalgo::NLopt.Algorithm=NLopt.LD_LBFGS)::Float64
	mixds = gather_mixture_distributions(net);
	mdms = [MyDistMarginalized(d) for d in mixds];
	mts = marginalize_tD(tD);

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
	L0 = Float64[logf(mdms, mts)];
	Lmax = Float64[L0[1]];
	t0 = Float64[time()];
	opt.max_objective = (x::Vector{Float64}, g::Vector{Float64}) -> smooth_mdm_loglik∇!(mdms, g, idxobjmap, x, mts, eps, itercount, L0, Lmax, t0, verbose)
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

function smooth_mdm_loglik∇!(mdms::Vector{MyDistMarginalized}, grad::Vector{Float64}, idxobjmap::Dict, xs::Vector{Float64}, ts::Matrix{Float64}, eps::Float64, itercount::Vector{Int64}, L0::Vector{Float64}, Lmax::Vector{Float64}, t0::Vector{Float64}, verbose::Bool)::Float64
	for i in eachindex(xs)
		o = idxobjmap[i]
		if typeof(o) <: Edge
			o.length = xs[i]
		else
			getparentedgeminor(o).gamma = xs[i]
			getparentedge(o).gamma = 1-xs[i]
		end
	end
	logfval = smooth_logf(mdms, ts, eps)
	g = smooth_∇logf(mdms, ts, eps)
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

function loglik(mixds::Vector{MyDistConcat}, idxobjmap::Dict, xs::Vector{Float64}, tD::Matrix{Vector{Float64}})::Float64
	for i in eachindex(xs)
		o = idxobjmap[i]
		if typeof(o) <: Edge
			o.length = xs[i]
		else
			getparentedgeminor(o).gamma = xs[i]
			getparentedge(o).gamma = 1-xs[i]
		end
	end
	return logf(mixds, tD)
end


optimize_root_placement(net::HybridNetwork, gts::Vector{HybridNetwork}, ϵ::Float64=0.0; kwargs...)::HybridNetwork =
	optimize_root_placement(net, t_distribution(gts), ϵ; kwargs...)

function optimize_root_placement(net::HybridNetwork, tD::Matrix{Vector{Float64}}, ϵ::Float64=0.0; verbose::Bool=true, maxeval::Int64=100)::HybridNetwork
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
			LL = optimize_parameters∇!(curr, tD, ϵ; maxeval=maxeval, verbose=verbose)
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

mdm_optimize_root_placement(net::HybridNetwork, gts::Vector{HybridNetwork}, ϵ::Float64=0.0; kwargs...)::HybridNetwork =
	mdm_optimize_root_placement(net, t_distribution(gts), ϵ; kwargs...)

function mdm_optimize_root_placement(net::HybridNetwork, tD::Matrix{Vector{Float64}}, ϵ::Float64=0.0; verbose::Bool=true, maxeval::Int64=100)::HybridNetwork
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
		LL = mdm_optimize_parameters∇!(curr, tD, ϵ; maxeval=maxeval, verbose=verbose)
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

	mixds = gather_mixture_distributions(net);
	E1, E2 = getroot(net).edge;
	U = E1.length + E2.length;
	
	# Optimization
	opt = Opt(:LN_BOBYQA, 1);
	opt.lower_bounds = [0.0]
	opt.upper_bounds = [U]
	opt.xtol_rel = 1e-8
	opt.max_objective = (x::Vector{Float64}, g::Vector{Float64}) -> loglik(net, mixds, U-x[1], x[1], tD)
	fmax, xmax, ret = optimize(opt, [E2.length])
	return logf(mixds, tD)
end


function loglik(net::HybridNetwork, mixds::Vector{MyDistConcat}, e1t::Float64, e2t::Float64, tD::Matrix{Vector{Float64}})::Float64
	E1, E2 = getroot(net).edge;
	E1.length = e1t
	E2.length = e2t
	return logf(mixds, tD)
end

function loglik(net::HybridNetwork, tD::Matrix{Vector{Float64}})
	distns = gather_mixture_distributions(net);  #gather_quartet_distributions(net);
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
