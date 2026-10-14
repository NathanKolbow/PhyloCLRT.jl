
for f in readdir(joinpath(@__DIR__, "julia_functions/"); join=true)
	include(f)
end

smooth_f(d::QTSingleQuartetDistribution, q::Int64, t::Float64, eps::Float64, numbermap::Dict)::Float64 = d.even ?
	smooth_f_ab_cd(q == d.whichmajor, t, sumt(d.t1_edges, numbermap), sumt(d.t2_edges, numbermap), eps) :
	smooth_f_ab_c_d(q == d.whichmajor, t, sumt(d.t1_edges, numbermap), sumt(d.t2_edges, numbermap), eps)
function smooth_f(d::QTDistribution, j::Int64, t::Real, eps::Float64)::Float64
	val::Float64 = 0.0
	for i in eachindex(d.dists)
		dist = d.dists[i]
		probdist = length(d.gammas) == 0 ? 1.0 : p(d.gammas[i])

		t1 = sumt(dist.t1_edges, d.numbermap)
		t2 = sumt(dist.t2_edges, d.numbermap)
		val += probdist * (dist.even ? smooth_f_ab_cd(j == dist.whichmajor, t, t1, t2, eps) : smooth_f_ab_c_d(j == dist.whichmajor, t, t1, t2, eps))	
	end
	return val
end
smooth_f(tdist::TDistribution, t::Float64, eps::Float64) = return smooth_f(tdist.qtdist, 1, t, eps) + smooth_f(tdist.qtdist, 2, t, eps) + smooth_f(tdist.qtdist, 3, t, eps)
smooth_f(ptdist::PooledTDistribution, t::Float64, eps::Float64) = sum(smooth_f(tdist, t, eps) for tdist in ptdist.tdists) / length(ptdist.tdists)

# Helper functions for a default eps value #

# smooth_d2f_ab_c_d_dt1dt1(ismajor::Bool, t::Float64, t1::Float64, t2::Float64) = smooth_d2f_ab_c_d_dt1dt1(ismajor, t, t1, t2, 0.1);
# smooth_d2f_ab_c_d_dt1dt2(ismajor::Bool, t::Float64, t1::Float64, t2::Float64) = smooth_d2f_ab_c_d_dt1dt2(ismajor, t, t1, t2, 0.1);
# smooth_d2f_ab_c_d_dt2dt1(ismajor::Bool, t::Float64, t1::Float64, t2::Float64) = smooth_d2f_ab_c_d_dt2dt1(ismajor, t, t1, t2, 0.1);
# smooth_d2f_ab_c_d_dt2dt2(ismajor::Bool, t::Float64, t1::Float64, t2::Float64) = smooth_d2f_ab_c_d_dt2dt2(ismajor, t, t1, t2, 0.1);
# smooth_d2f_ab_cd_dt1dt1(ismajor::Bool, t::Float64, t1::Float64, t2::Float64) = smooth_d2f_ab_cd_dt1dt1(ismajor, t, t1, t2, 0.1);
# smooth_d2f_ab_cd_dt1dt2(ismajor::Bool, t::Float64, t1::Float64, t2::Float64) = smooth_d2f_ab_cd_dt1dt2(ismajor, t, t1, t2, 0.1);
# smooth_d2f_ab_cd_dt2dt1(ismajor::Bool, t::Float64, t1::Float64, t2::Float64) = smooth_d2f_ab_cd_dt2dt1(ismajor, t, t1, t2, 0.1);
# smooth_d2f_ab_cd_dt2dt2(ismajor::Bool, t::Float64, t1::Float64, t2::Float64) = smooth_d2f_ab_cd_dt2dt2(ismajor, t, t1, t2, 0.1);
# smooth_df_ab_c_d_dt1(ismajor::Bool, t::Float64, t1::Float64, t2::Float64) = smooth_df_ab_c_d_dt1(ismajor, t, t1, t2, 0.1);
# smooth_df_ab_c_d_dt2(ismajor::Bool, t::Float64, t1::Float64, t2::Float64) = smooth_df_ab_c_d_dt2(ismajor, t, t1, t2, 0.1);
# smooth_df_ab_cd_dt1(ismajor::Bool, t::Float64, t1::Float64, t2::Float64) = smooth_df_ab_cd_dt1(ismajor, t, t1, t2, 0.1);
# smooth_df_ab_cd_dt2(ismajor::Bool, t::Float64, t1::Float64, t2::Float64) = smooth_df_ab_cd_dt2(ismajor, t, t1, t2, 0.1);
# smooth_f_ab_c_d(ismajor::Bool, t::Float64, t1::Float64, t2::Float64) = smooth_f_ab_c_d(ismajor, t, t1, t2, 0.1);
# smooth_f_ab_cd(ismajor::Bool, t::Float64, t1::Float64, t2::Float64) = smooth_f_ab_cd(ismajor, t, t1, t2, 0.1);

# Helper functions for a default eps value #

function smooth_d2γ(wrt1::Node, wrt2::Node, gammas::Vector{Tuple{Node, Bool}})::Float64
	wrt1 == wrt2 && return 0.0
	deriv::Float64 = 1.0
	for (H, major) in gammas
		if H == wrt1 || H == wrt2
			deriv *= major ? -1.0 : 1.0
		else
			deriv *= major ? getparentedge(H).gamma : getparentedgeminor(H).gamma
		end
	end
	return deriv
end

function smooth_dγ(wrt::Node, gammas::Vector{Tuple{Node, Bool}})::Float64
	deriv::Float64 = 1.0
	for (H, major) in gammas
		if H != wrt
			deriv *= major ? getparentedge(H).gamma : getparentedgeminor(H).gamma
		else
			deriv *= major ? -1.0 : 1.0
		end
	end
	return deriv
end

function smooth_dγ(d::QTSingleQuartetDistribution, j::Int64, t::Float64, eps::Float64, wrt::Node, gammas::Vector{Tuple{Node, Bool}}, numbermap::Dict)::Float64
	return smooth_dγ(wrt, gammas) * smooth_f(d, j, t, eps, numbermap)
end

smooth_df(d::QTSingleQuartetDistribution, j::Int64, t::Float64, eps::Float64, gammavec, nparam::Int64, numbermap::Dict)::Vector{Float64} =
	smooth_df!(zeros(nparam), d, j, t, eps, gammavec, numbermap)

function smooth_df!(grad::Vector{Float64}, d::QTSingleQuartetDistribution, j::Int64, t::Float64, eps::Float64, gammavec, numbermap::Dict)::Vector{Float64}
	fill!(grad, 0.0)
	t1 = sumt(d.t1_edges, numbermap);
	t2 = sumt(d.t2_edges, numbermap);

	# Deriv wrt edges (identical for every edge in `t1_edges`, and for every edge in `t2_edges`,
	# so each is only computed once)
	if length(d.t1_edges) > 0
		dt1 = p(gammavec) * (d.even ?
			smooth_df_ab_cd_dt1(j == d.whichmajor, t, t1, t2, eps) :
			smooth_df_ab_c_d_dt1(j == d.whichmajor, t, t1, t2, eps))
		for tnum in d.t1_edges
			grad[numbermap[tnum][2]] += dt1
		end
	end
	if length(d.t2_edges) > 0
		dt2 = p(gammavec) * (d.even ?
			smooth_df_ab_cd_dt2(j == d.whichmajor, t, t1, t2, eps) :
			smooth_df_ab_c_d_dt2(j == d.whichmajor, t, t1, t2, eps))
		for tnum in d.t2_edges
			grad[numbermap[tnum][2]] += dt2
		end
	end
	length(gammavec) == 0 && return grad

	# Deriv wrt gammas
	for (H, _) in gammavec
		if !haskey(numbermap, H.number)
			@info "numbermap missing $(H.number)"
		end
		iH = numbermap[H.number][2]
		grad[iH] = smooth_dγ(d, j, t, eps, H, gammavec, numbermap)
	end
	return grad
end

smooth_df(d::QTDistribution, j::Int64, t::Float64, eps::Float64)::Vector{Float64} =
	smooth_df!(zeros(length(d.numbermap)), zeros(length(d.numbermap)), d, j, t, eps)

function smooth_df!(grad::Vector{Float64}, graddist::Vector{Float64}, d::QTDistribution, j::Int64, t::Float64, eps::Float64)::Vector{Float64}
	nmap = d.numbermap;

	fill!(grad, 0.0)
	for i in eachindex(d.dists)
		dist = d.dists[i]
		gammavec = length(d.gammas) == 0 ? NO_GAMMAS : d.gammas[i]
		grad .+= smooth_df!(graddist, dist, j, t, eps, gammavec, nmap)
	end
	return grad
end

function smooth_dlogf(d::QTDistribution, j::Int64, t::Float64, eps::Float64)::Vector{Float64}
	return smooth_df(d, j, t, eps) ./ smooth_f(d, j, t, eps)
end

function smooth_dlogf!(grad::Vector{Float64}, graddist::Vector{Float64}, d::QTDistribution, j::Int64, t::Float64, eps::Float64)::Vector{Float64}
	smooth_df!(grad, graddist, d, j, t, eps)
	return grad ./= smooth_f(d, j, t, eps)
end

smooth_d2f(d::QTSingleQuartetDistribution, j::Int64, t::Float64, eps::Float64, gammavec, nparam::Int64, numbermap::Dict)::Matrix{Float64} =
	smooth_d2f!(zeros(nparam, nparam), zeros(nparam), d, j, t, eps, gammavec, numbermap)

function smooth_d2f!(∇::Matrix{Float64}, order1grads::Vector{Float64}, d::QTSingleQuartetDistribution, j::Int64, t::Float64, eps::Float64, gammavec, numbermap::Dict)::Matrix{Float64}
	fill!(∇, 0.0)
	t1 = sumt(d.t1_edges, numbermap);
	t2 = sumt(d.t2_edges, numbermap);

	# Second derivatives wrt edges (identical for every pair of edges in the same pair of
	# `t1_edges` / `t2_edges` sets, so each is only computed once)

	# dt1dt1
	if length(d.t1_edges) > 0
		dt1dt1 = p(gammavec) * (d.even ?
			smooth_d2f_ab_cd_dt1dt1(j == d.whichmajor, t, t1, t2, eps) :
			smooth_d2f_ab_c_d_dt1dt1(j == d.whichmajor, t, t1, t2, eps))
		for tnum in d.t1_edges
			iparam = numbermap[tnum][2]
			for tnum2 in d.t1_edges
				jparam = numbermap[tnum2][2]
				∇[iparam, jparam] += dt1dt1
			end
		end
	end

	# dt1dt2
	if length(d.t1_edges) > 0 && length(d.t2_edges) > 0
		dt1dt2 = p(gammavec) * (d.even ?
			smooth_d2f_ab_cd_dt1dt2(j == d.whichmajor, t, t1, t2, eps) :
			smooth_d2f_ab_c_d_dt1dt2(j == d.whichmajor, t, t1, t2, eps))
		for tnum in d.t1_edges
			iparam = numbermap[tnum][2]
			for tnum2 in d.t2_edges
				jparam = numbermap[tnum2][2]
				∇[iparam, jparam] += dt1dt2
			end
		end
	end

	# dt2dt1
	if length(d.t2_edges) > 0 && length(d.t1_edges) > 0
		dt2dt1 = p(gammavec) * (d.even ?
			smooth_d2f_ab_cd_dt2dt1(j == d.whichmajor, t, t1, t2, eps) :
			smooth_d2f_ab_c_d_dt2dt1(j == d.whichmajor, t, t1, t2, eps))
		for tnum in d.t2_edges
			iparam = numbermap[tnum][2]
			for tnum2 in d.t1_edges
				jparam = numbermap[tnum2][2]
				∇[iparam, jparam] += dt2dt1
			end
		end
	end

	# dt2dt2
	if length(d.t2_edges) > 0
		dt2dt2 = p(gammavec) * (d.even ?
			smooth_d2f_ab_cd_dt2dt2(j == d.whichmajor, t, t1, t2, eps) :
			smooth_d2f_ab_c_d_dt2dt2(j == d.whichmajor, t, t1, t2, eps))
		for tnum in d.t2_edges
			iparam = numbermap[tnum][2]
			for tnum2 in d.t2_edges
				jparam = numbermap[tnum2][2]
				∇[iparam, jparam] += dt2dt2
			end
		end
	end
	length(gammavec) == 0 && return ∇

	# We compute second order gradients as simple functions of the derivative of the γ portion
	# of the density and the regular first order gradients wrt the edges. We can do this b/c
	# there is NEVER crossover between γ and t variables, they are only ever combined via
	# trivial products

	smooth_df!(order1grads, d, j, t, eps, gammavec, numbermap)	# used in the loops below
	# dγt1 / dt1dγ
	for tnum in d.t1_edges
		iparam = numbermap[tnum][2]
		for (H, _) in gammavec
			iH = numbermap[H.number][2]
			iterval = smooth_dγ(H, gammavec) * order1grads[iparam] / p(gammavec)	# divide by p here because dγ is NOT THE DERIVATIVE
																# OF THE FULL DENSITY, ONLY the portion including γ,
																# and order1grads are the derivatives of the FULL
																# DENSITY including γ and t values. So, we need to
																# divide the order1grads portion by the gamma product,
																# which is why we divide by p
			∇[iparam, iH] += iterval
			∇[iH, iparam] += iterval
		end
	end

	# dγt2 / dt2dγ
	for tnum in d.t2_edges
		iparam = numbermap[tnum][2]
		for (H, _) in gammavec
			iH = numbermap[H.number][2]
			iterval = smooth_dγ(H, gammavec) * order1grads[iparam] / p(gammavec)	# divide by p here because dγ is NOT THE DERIVATIVE
																# OF THE FULL DENSITY, ONLY the portion including γ,
																# and order1grads are the derivatives of the FULL
																# DENSITY including γ and t values. So, we need to
																# divide the order1grads portion by the gamma product,
																# which is why we divide by p
			∇[iparam, iH] += iterval
			∇[iH, iparam] += iterval
		end
	end

	# dγdγ
	fval = smooth_f(d, j, t, eps, numbermap)
	for i = 1:(length(gammavec)-1)
		H1 = gammavec[i][1]
		iH1 = numbermap[H1.number][2]
		for j = (i+1):length(gammavec)
			H2 = gammavec[j][1]
			iH2 = numbermap[H2.number][2]
			iterval = smooth_d2γ(H1, H2, gammavec) * fval
			∇[iH1, iH2] += iterval
			∇[iH2, iH1] += iterval
		end
	end
	return ∇
end

smooth_d2f(d::QTDistribution, j::Int64, t::Float64, eps::Float64)::Matrix{Float64} =
	smooth_d2f!(SmoothWorkspace(d), d, j, t, eps)

function smooth_d2f!(ws::SmoothWorkspace, d::QTDistribution, j::Int64, t::Float64, eps::Float64)::Matrix{Float64}
	numbermap = d.numbermap;
	∇ = fill!(ws.hess, 0.0)

	# Hessians for edges and γs
	for i in eachindex(d.dists)
		dist = d.dists[i]
		gammavec = length(d.gammas) == 0 ? NO_GAMMAS : d.gammas[i]
		∇ .+= smooth_d2f!(ws.hessdist, ws.graddist, dist, j, t, eps, gammavec, numbermap)
	end
	return ∇
end

function smoothlogf(ds::Vector{QTDistribution}, tD::Matrix{Vector{Float64}}, eps::Float64)::Float64
	LL::Float64 = 0.0
	for iq in axes(tD, 1)
		d = ds[iq];
		for j = 1:3
			for t in tD[iq, j]
				fval = smooth_f(d, j, t, eps)
				# if fval < 0.0
				# 	@info "Index"
				# 	@show d, j, t, fval
				# 	error("""
				# 	Found f(ds[$iq], $j, t) = $(round(fval, digits=4)) < 0 which should not be possible.
				# 		t = $t
				# 	""")
				# end
				LL += fval <= 0.0 ? 0.0 : log(fval)
			end
		end
	end
	return LL
end

function smooth∇logf(ds::Vector{QTDistribution}, tD::Matrix{Vector{Float64}}, eps::Float64)::Vector{Float64}
	numbermap = ds[1].numbermap
	npar = length(numbermap)

	∇LL::Vector{Float64} = zeros(npar)
	ws = SmoothWorkspace(npar)
	for iq in axes(tD, 1)
		d = ds[iq];
		for j = 1:3
			for t in tD[iq, j]
				∇LL .+= smooth_dlogf!(ws.grad, ws.graddist, d, j, t, eps)
			end
		end
	end
	return ∇LL
end

function smooth_∇2logf(ds::Vector{QTDistribution}, tD::Matrix{Vector{Float64}}, eps::Float64)::Matrix{Float64}
	numbermap = ds[1].numbermap
	npar = length(numbermap)
	
	∇2LL::Matrix{Float64} = zeros(npar, npar)
	ws = SmoothWorkspace(npar)
	for iq in axes(tD, 1)
		d = ds[iq];
		for j = 1:3
			for t in tD[iq, j]
				fval = smooth_f(d, j, t, eps)
				g = smooth_dlogf!(ws.grad, ws.graddist, d, j, t, eps)
				H = smooth_d2f!(ws, d, j, t, eps)

				∇2LL .+= H ./ fval .- g .* g'
			end
		end
	end
	return ∇2LL
end

smoothsensitivity(ds::Vector{QTDistribution}, gts::Vector{HybridNetwork}, eps::Float64)::Matrix{Float64} =
	smoothsensitivity(ds, genetreeobservedtdistributions(gts), eps)

function smoothsensitivity(ds::Vector{QTDistribution}, tDs::Vector{Matrix{Vector{Float64}}}, eps::Float64)::Matrix{Float64}
	numbermap = ds[1].numbermap;
	npar = length(numbermap)
	H = zeros(npar, npar)
	for tD in tDs
		H .+= smooth_∇2logf(ds, tD, eps)
	end
	return H ./ length(tDs)
end

smoothvariability(ds::Vector{QTDistribution}, gts::Vector{HybridNetwork}, eps::Float64)::Matrix{Float64} =
	smoothvariability(ds, genetreeobservedtdistributions(gts), eps)

function smoothvariability(ds::Vector{QTDistribution}, tDs::Vector{Matrix{Vector{Float64}}}, eps::Float64)::Matrix{Float64}
	numbermap = ds[1].numbermap;
	npar = length(numbermap);
	J = zeros(npar, npar);
	for tD in tDs
		grad = smooth∇logf(ds, tD, eps)
		J .+= grad * grad'
	end
	return J ./ length(tDs)	# was  .* (length(gts) - 1) / length(gts)
end


################### FUNCTIONS FOR WHEN MARGINALIZING ACROSS ALL QUARTETS ###################
function smoothlogf(d::PooledTDistribution, t::Float64, eps::Float64)::Float64
	fval::Float64 = 0.0
	for tdist in d.tdists
		fval += smooth_f(tdist, t, eps)
	end
	return (fval <= 0.0 ? 0.0 : log(fval)) - log(length(d.tdists))
end

function smooth∇logf(d::PooledTDistribution, t::Float64, eps::Float64)::Vector{Float64}
	npar = length(d.tdists[1].qtdist.numbermap);
	∇LL::Vector{Float64} = zeros(npar)
	for tdist in d.tdists
		∇LL += smooth_df(tdist.qtdist, 1, t, eps)
		∇LL += smooth_df(tdist.qtdist, 2, t, eps)
		∇LL += smooth_df(tdist.qtdist, 3, t, eps)
	end
	sumfvals::Float64 = 0.0
	for tdist in d.tdists
		sumfvals += smooth_f(tdist, t, eps)
	end
	return ∇LL / sumfvals
end

function smooth_∇2logf(d::PooledTDistribution, t::Float64, eps::Float64)::Matrix{Float64}
	npar = length(d.tdists[1].qtdist.numbermap);
	sumd2fs::Matrix{Float64} = zeros(npar, npar);
	for tdist in d.tdists
		sumd2fs += smooth_d2f(tdist.qtdist, 1, t, eps)
		sumd2fs += smooth_d2f(tdist.qtdist, 2, t, eps)
		sumd2fs += smooth_d2f(tdist.qtdist, 3, t, eps)
	end
	sumfs::Float64 = 0.0
	for tdist in d.tdists
		sumfs += smooth_f(tdist, t, eps)
	end
	g = smooth∇logf(d, t, eps)
	return sumd2fs ./ sumfs .- g*g'
end

function smoothlogf(d::PooledTDistribution, ts::Vector{Float64}, eps::Float64)::Float64
	sumlogf::Vector{Float64} = zeros(Threads.maxthreadid())
	Threads.@threads :static for t in ts
		sumlogf[Threads.threadid()] += smoothlogf(d, t, eps)
	end
	return sum(sumlogf)
end

function smooth∇logf(d::PooledTDistribution, ts::Vector{Float64}, eps::Float64)::Vector{Float64}
	sum∇logf::Matrix{Float64} = zeros(Threads.maxthreadid(), length(d.tdists[1].qtdist.numbermap))
	Threads.@threads :static for t in ts
		sum∇logf[Threads.threadid(), :] += smooth∇logf(d, t, eps)
	end
	return sum(sum∇logf; dims=1)[1,:]
end

function smooth_∇2logf(d::PooledTDistribution, ts::Vector{Float64}, eps::Float64)::Matrix{Float64}
	npar = length(d.tdists[1].qtdist.numbermap);
	∇2LL::Array{Float64} = zeros(Threads.maxthreadid(), npar, npar)
	Threads.@threads :static for t in ts
		∇2LL[Threads.threadid(), :, :] .+= smooth_∇2logf(d, t, eps)
	end

	sum∇2LL::Matrix{Float64} = Matrix{Float64}(∇2LL[1, :, :])
	for i = 2:Threads.maxthreadid()
		sum∇2LL .+= ∇2LL[i, :, :]
	end
	return sum∇2LL
end

smoothsensitivity(d::PooledTDistribution, gts::Vector{HybridNetwork}, eps::Float64)::Matrix{Float64} =
	smoothsensitivity(d, genetreeobservedtdistributions(gts), eps)

function smoothsensitivity(d::PooledTDistribution, tDs::Vector{Matrix{Vector{Float64}}}, eps::Float64)::Matrix{Float64}
	numbermap = d.tdists[1].qtdist.numbermap;
	npar = length(numbermap)
	H = zeros(npar, npar)
	for tD in tDs
		H .+= smooth_∇2logf(d, reduce(vcat, tD), eps)
	end
	return H ./ length(tDs)
end

smoothvariability(d::PooledTDistribution, gts::Vector{HybridNetwork}, eps::Float64)::Matrix{Float64} =
	smoothvariability(d, genetreeobservedtdistributions(gts), eps)

function smoothvariability(d::PooledTDistribution, tDs::Vector{Matrix{Vector{Float64}}}, eps::Float64)::Matrix{Float64}
	numbermap = d.tdists[1].qtdist.numbermap;
	npar = length(numbermap);
	J = zeros(npar, npar);
	for tD in tDs
		grad = smooth∇logf(d, reduce(vcat, tD), eps)
		J .+= grad * grad'
	end
	return J ./ length(tDs)	# was  .* (length(gts) - 1) / length(gts)
end
################### FUNCTIONS FOR WHEN MARGINALIZING ACROSS ALL QUARTETS ###################


################### FUNCTIONS FOR WHEN MARGINALIZING WITHIN QUARTETS ###################
function smoothlogf(d::TDistribution, t::Float64, eps::Float64)::Float64
	smooth_fval = smooth_f(d, t, eps)
	return smooth_fval <= 0.0 ? 0.0 : log(smooth_fval)
end

smooth∇logf(d::TDistribution, t::Float64, eps::Float64)::Vector{Float64} =
	smooth_∇logf!(SmoothWorkspace(d), d, t, eps)

function smooth_∇logf!(ws::SmoothWorkspace, d::TDistribution, t::Float64, eps::Float64)::Vector{Float64}
	∇LL = ws.gradsum
	∇LL .= smooth_df!(ws.grad, ws.graddist, d.qtdist, 1, t, eps)
	∇LL .+= smooth_df!(ws.grad, ws.graddist, d.qtdist, 2, t, eps)
	∇LL .+= smooth_df!(ws.grad, ws.graddist, d.qtdist, 3, t, eps)
	sumfvals::Float64 = smooth_f(d, t, eps)
	return ∇LL ./= sumfvals
end

smooth_∇2logf(d::TDistribution, t::Float64, eps::Float64)::Matrix{Float64} =
	smooth_∇2logf!(SmoothWorkspace(d), d, t, eps)

function smooth_∇2logf!(ws::SmoothWorkspace, d::TDistribution, t::Float64, eps::Float64)::Matrix{Float64}
	sumd2fs = ws.hesssum
	sumd2fs .= smooth_d2f!(ws, d.qtdist, 1, t, eps)
	sumd2fs .+= smooth_d2f!(ws, d.qtdist, 2, t, eps)
	sumd2fs .+= smooth_d2f!(ws, d.qtdist, 3, t, eps)
	g = smooth_∇logf!(ws, d, t, eps)
	return sumd2fs .= sumd2fs ./ smooth_f(d, t, eps) .- g .* g'
end

function smoothlogf(d::TDistribution, ts::AbstractVector{Float64}, eps::Float64)::Float64
	sumlogf::Vector{Float64} = zeros(Threads.maxthreadid())
	Threads.@threads :static for t in ts
		sumlogf[Threads.threadid()] += smoothlogf(d, t, eps)
	end
	return sum(sumlogf)
end

function smooth∇logf(d::TDistribution, ts::AbstractVector{Float64}, eps::Float64, workspaces=threaded_workspaces(d))::Vector{Float64}
	sum∇logf::Matrix{Float64} = zeros(Threads.maxthreadid(), length(d.qtdist.numbermap))
	Threads.@threads :static for t in ts
		@views sum∇logf[Threads.threadid(), :] .+= smooth_∇logf!(workspaces[Threads.threadid()], d, t, eps)
	end
	return sum(sum∇logf; dims=1)[1,:]
end

function smooth_∇2logf(d::TDistribution, ts::AbstractVector{Float64}, eps::Float64, workspaces=threaded_workspaces(d))::Matrix{Float64}
	foreach(ws -> fill!(ws.hesstotal, 0.0), workspaces)
	Threads.@threads :static for t in ts
		ws = workspaces[Threads.threadid()]
		ws.hesstotal .+= smooth_∇2logf!(ws, d, t, eps)
	end

	sum∇2LL::Matrix{Float64} = copy(workspaces[1].hesstotal)
	for i = 2:Threads.maxthreadid()
		sum∇2LL .+= workspaces[i].hesstotal
	end
	return sum∇2LL
end

function smoothlogf(ds::Vector{TDistribution}, ts::Matrix{Float64}, eps::Float64)::Float64
	return sum(1:length(ds)) do i
		smoothlogf(ds[i], view(ts, i, :), eps)
	end
end

function smooth∇logf(ds::Vector{TDistribution}, ts::Matrix{Float64}, eps::Float64, workspaces=threaded_workspaces(ds[1]))::Vector{Float64}
	return sum(1:length(ds)) do i
		smooth∇logf(ds[i], view(ts, i, :), eps, workspaces)
	end
end

function smooth_∇2logf(ds::Vector{TDistribution}, ts::Matrix{Float64}, eps::Float64, workspaces=threaded_workspaces(ds[1]))::Matrix{Float64}
	return sum(1:length(ds)) do i
		smooth_∇2logf(ds[i], view(ts, i, :), eps, workspaces)
	end
end

smoothsensitivity(ds::Vector{TDistribution}, gts::Vector{HybridNetwork}, eps::Float64)::Matrix{Float64} =
	smoothsensitivity(ds, genetreeobservedtdistributions(gts), eps)

function smoothsensitivity(ds::Vector{TDistribution}, tDs::Vector{Matrix{Vector{Float64}}}, eps::Float64)::Matrix{Float64}
	numbermap = ds[1].qtdist.numbermap;
	npar = length(numbermap)
	H = zeros(npar, npar)
	workspaces = threaded_workspaces(ds[1])
	for tD in tDs
		H .+= smooth_∇2logf(ds, marginalizetD(tD), eps, workspaces)
	end
	return H ./ length(tDs)
end

smoothvariability(ds::Vector{TDistribution}, gts::Vector{HybridNetwork}, eps::Float64)::Matrix{Float64} =
	smoothvariability(ds, genetreeobservedtdistributions(gts), eps)

function smoothvariability(ds::Vector{TDistribution}, tDs::Vector{Matrix{Vector{Float64}}}, eps::Float64)::Matrix{Float64}
	numbermap = ds[1].qtdist.numbermap;
	npar = length(numbermap);
	J = zeros(npar, npar);
	workspaces = threaded_workspaces(ds[1])
	for tD in tDs
		grad = smooth∇logf(ds, marginalizetD(tD), eps, workspaces)
		J .+= grad * grad'
	end
	return J ./ length(tDs)	# was  .* (length(gts) - 1) / length(gts)
end
################### FUNCTIONS FOR WHEN MARGINALIZING WITHIN QUARTETS ###################



# include("../../simulate_bls.jl")
# Random.seed!(0);
# NGT = 100;		# increasing NGT smooths out the derivatives

# net = readnewick("(((a,c))#H1:::0.5,((b,#H2:::0.5),(((i,#H1:::0.5),j),(((k,e))#H2:::0.5,l))));");
# for E in net.edge E.length = 0.1 end
# mt = majortree(net);
# gts = simulatecoalescent(net, NGT, 1; inheritancecorrelation=1.0); tD = observedtdistribution(gts);
# # gts = simulatecoalescent(mt, NGT, 1; inheritancecorrelation=1.0); tD = observedtdistribution(gts);

# mts = marginalizetD(tD);
# ts = reduce(vcat, tD);

# # optimizeparameters∇!(net, tD; maxeval=1000)
# # optimizeparameters∇!(mt, tD)

# # SNaQ.gatherparams(net)
# # SNaQ.gatherparams(mt)

# # qtdists
# H1ds = gathermixturedistributions(net);
# H0ds = gathermixturedistributions(mt);
# var0 = smoothvariability(H0ds, gts, 0.1);
# var1 = smoothvariability(H1ds, gts, 0.1)
# hess1 = smooth_∇2logf(H1ds, tD, 0.1)
# hess0 = smooth_∇2logf(H0ds, tD, 0.1);
# grad1 = smooth∇logf(H1ds, tD, 0.1)
# logf1 = smoothlogf(H1ds, tD, 0.1);
# logf0 = smoothlogf(H0ds, tD, 0.1);



# # tdists
# H1ds = TDistribution.(gathermixturedistributions(net));
# H0ds = TDistribution.(gathermixturedistributions(mt));
# var0 = smoothvariability(H0ds, gts);
# var1 = smoothvariability(H1ds, gts);
# hess1 = smooth_∇2logf(H1ds, mts);
# hess0 = smooth_∇2logf(H0ds, mts);
# grad1 = smooth∇logf(H1ds, mts);
# logf1 = smoothlogf(H1ds, mts);
# logf0 = smoothlogf(H0ds, mts);

# # # # # ptdist
# # # # H1ds = PooledTDistribution(TDistribution.(gathermixturedistributions(net)));
# # # # H0ds = PooledTDistribution(TDistribution.(gathermixturedistributions(mt)));
# # # # var0 = smoothvariability(H0ds, gts)
# # # # var1 = smoothvariability(H1ds, gts)
# # # # hess1 = smooth_∇2logf(H1ds, ts)
# # # # hess0 = smooth_∇2logf(H0ds, ts)
# # # # grad1 = smooth∇logf(H1ds, ts)
# # # # logf1 = smoothlogf(H1ds, ts)
# # # # logf0 = smoothlogf(H0ds, ts)

# # SNaQ.gatherparams(net)
# # idx1 = setdiff(1:14, 12);
# # SNaQ.gatherparams(mt)
# # idx0 = setdiff(1:6, [2, 5, 6]);

# # rvar1 = var1[idx1, idx1];
# # rhess1 = hess1[idx1, idx1];
# # rgrad1 = grad1[idx1];
# # rvar0 = var0[idx0, idx0];
# # rhess0 = hess0[idx0, idx0];
# # cLRI_expandedmodel(rvar1, rhess1, rgrad1, logf1, logf0)
# # cLRtest(rvar1, rhess1, logf1, logf0)
# # cwP_expandedmodel(net, rvar1, rhess1, logf1, logf0)
# # cw_expandedmodel(rvar1, rhess1, logf1, logf0)


# # # 1.697299687023
# cLRI_expandedmodel(var1, hess1, grad1, logf1, logf0)
# cLRtest(var1, hess1, logf1, logf0)
# cwP_expandedmodel(net, var1, hess1, logf1, logf0)
# cw_expandedmodel(var1, hess1, logf1, logf0)
# CLICstatistic_expandedmodel(var1, hess1, logf1), CLICstatistic_expandedmodel(var0, hess0, logf0), CLICstatistic_expandedmodel(var1, hess1, logf1) < CLICstatistic_expandedmodel(var0, hess0, logf0)


# include("../../free_adjustments.jl")

# adjusted_tests(net, mt, gts; model=:joint);
# adjusted_tests(net, mt, gts; model=:marginal);

