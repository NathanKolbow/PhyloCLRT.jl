
function d2γ(wrt1::Node, wrt2::Node, gammas::Vector{Tuple{Node, Bool}})::Float64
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

function dγ(wrt::Node, gammas::Vector{Tuple{Node, Bool}})::Float64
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

function dγ(d::QTSingleQuartetDistribution, j::Int64, t::Float64, wrt::Node, gammas::Vector{Tuple{Node, Bool}}, numbermap::Dict)::Float64
	return dγ(wrt, gammas) * f(d, j, t, numbermap)
end

df(d::QTSingleQuartetDistribution, j::Int64, t::Float64, gammavec, nparam::Int64, numbermap::Dict)::Vector{Float64} =
	df!(zeros(nparam), d, j, t, gammavec, numbermap)

function df!(grad::Vector{Float64}, d::QTSingleQuartetDistribution, j::Int64, t::Float64, gammavec, numbermap::Dict)::Vector{Float64}
	fill!(grad, 0.0)
	t1 = sumt(d.t1_edges, numbermap);
	t2 = sumt(d.t2_edges, numbermap);

	# Deriv wrt edges (identical for every edge in `t1_edges`, and for every edge in `t2_edges`,
	# so each is only computed once)
	if length(d.t1_edges) > 0
		dt1 = p(gammavec) * (d.even ?
			df_ab_cd_dt1(j == d.whichmajor, t, t1, t2) :
			df_ab_c_d_dt1(j == d.whichmajor, t, t1, t2))
		for tnum in d.t1_edges
			grad[numbermap[tnum][2]] += dt1
		end
	end
	if length(d.t2_edges) > 0
		dt2 = p(gammavec) * (d.even ?
			df_ab_cd_dt2(j == d.whichmajor, t, t1, t2) :
			df_ab_c_d_dt2(j == d.whichmajor, t, t1, t2))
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
		grad[iH] = dγ(d, j, t, H, gammavec, numbermap)
	end
	return grad
end

df(d::QTDistribution, j::Int64, t::Float64)::Vector{Float64} =
	df!(zeros(length(d.numbermap)), zeros(length(d.numbermap)), d, j, t)

function df!(grad::Vector{Float64}, graddist::Vector{Float64}, d::QTDistribution, j::Int64, t::Float64)::Vector{Float64}
	nmap = d.numbermap;

	fill!(grad, 0.0)
	for i in eachindex(d.dists)
		dist = d.dists[i]
		gammavec = length(d.gammas) == 0 ? NO_GAMMAS : d.gammas[i]
		grad .+= df!(graddist, dist, j, t, gammavec, nmap)
	end
	return grad
end

function dlogf(d::QTDistribution, j::Int64, t::Float64)::Vector{Float64}
	return df(d, j, t) ./ f(d, j, t)
end

function d2f(d::QTSingleQuartetDistribution, j::Int64, t::Float64, gammavec, nparam::Int64, numbermap::Dict)::Matrix{Float64}
	∇ = zeros(nparam, nparam);
	t1 = sumt(d.t1_edges, numbermap);
	t2 = sumt(d.t2_edges, numbermap);

	# Second derivatives wrt edges (identical for every pair of edges in the same pair of
	# `t1_edges` / `t2_edges` sets, so each is only computed once)

	# dt1dt1
	if length(d.t1_edges) > 0
		dt1dt1 = p(gammavec) * (d.even ?
			d2f_ab_cd_dt1dt1(j == d.whichmajor, t, t1, t2) :
			d2f_ab_c_d_dt1dt1(j == d.whichmajor, t, t1, t2))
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
			d2f_ab_cd_dt1dt2(j == d.whichmajor, t, t1, t2) :
			d2f_ab_c_d_dt1dt2(j == d.whichmajor, t, t1, t2))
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
			d2f_ab_cd_dt2dt1(j == d.whichmajor, t, t1, t2) :
			d2f_ab_c_d_dt2dt1(j == d.whichmajor, t, t1, t2))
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
			d2f_ab_cd_dt2dt2(j == d.whichmajor, t, t1, t2) :
			d2f_ab_c_d_dt2dt2(j == d.whichmajor, t, t1, t2))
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

	order1grads = df(d, j, t, gammavec, nparam, numbermap)	# used in the loops below
	# dγt1 / dt1dγ
	for tnum in d.t1_edges
		iparam = numbermap[tnum][2]
		for (H, _) in gammavec
			iH = numbermap[H.number][2]
			iterval = dγ(H, gammavec) * order1grads[iparam] / p(gammavec)	# divide by p here because dγ is NOT THE DERIVATIVE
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
			iterval = dγ(H, gammavec) * order1grads[iparam] / p(gammavec)	# divide by p here because dγ is NOT THE DERIVATIVE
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
	fval = f(d, j, t, numbermap)
	for i = 1:(length(gammavec)-1)
		H1 = gammavec[i][1]
		iH1 = numbermap[H1.number][2]
		for j = (i+1):length(gammavec)
			H2 = gammavec[j][1]
			iH2 = numbermap[H2.number][2]
			iterval = d2γ(H1, H2, gammavec) * fval
			∇[iH1, iH2] += iterval
			∇[iH2, iH1] += iterval
		end
	end
	return ∇
end

function d2f(d::QTDistribution, j::Int64, t::Float64)::Matrix{Float64}
	numbermap = d.numbermap;
	nparam = length(numbermap);
	∇ = zeros(nparam, nparam);

	# Hessians for edges and γs
	for i in eachindex(d.dists)
		dist = d.dists[i]
		gammavec = length(d.gammas) == 0 ? [] : d.gammas[i]
		∇ .+= d2f(dist, j, t, gammavec, nparam, numbermap)
	end
	return ∇
end

function logf(ds::Vector{QTDistribution}, tD::Matrix{Vector{Float64}})::Float64
	LL::Float64 = 0.0
	for iq in axes(tD, 1)
		d = ds[iq];
		for j = 1:3
			for t in tD[iq, j]
				fval = f(d, j, t)
				# if fval < 0.0
				# 	@show d, j, t, fval
				# 	error("Found f(d, j, t) < 0 which should not be possible.")
				# end
				LL += fval <= 0.0 ? 0.0 : log(fval)
			end
		end
	end
	return LL
end

function ∇logf(ds::Vector{QTDistribution}, tD::Matrix{Vector{Float64}})::Vector{Float64}
	numbermap = ds[1].numbermap
	npar = length(numbermap)

	∇LL::Vector{Float64} = zeros(npar)
	for iq in axes(tD, 1)
		d = ds[iq];
		for j = 1:3
			for t in tD[iq, j]
				∇LL .+= dlogf(d, j, t)
			end
		end
	end
	return ∇LL
end

function ∇2logf(ds::Vector{QTDistribution}, tD::Matrix{Vector{Float64}})::Matrix{Float64}
	numbermap = ds[1].numbermap
	npar = length(numbermap)
	
	∇2LL::Matrix{Float64} = zeros(npar, npar)
	for iq in axes(tD, 1)
		d = ds[iq];
		for j = 1:3
			for t in tD[iq, j]
				fval = f(d, j, t)
				g = dlogf(d, j, t)
				H = d2f(d, j, t)

				∇2LL += H ./ fval .- g*g'
			end
		end
	end
	return ∇2LL
end

sensitivity(ds::Vector{QTDistribution}, gts::Vector{HybridNetwork})::Matrix{Float64} =
	sensitivity(ds, genetreeobservedtdistributions(gts))

function sensitivity(ds::Vector{QTDistribution}, tDs::Vector{Matrix{Vector{Float64}}})::Matrix{Float64}
	numbermap = ds[1].numbermap;
	npar = length(numbermap)
	H = zeros(npar, npar)
	for tD in tDs
		H .+= ∇2logf(ds, tD)
	end
	return H ./ length(tDs)
end

variability(ds::Vector{QTDistribution}, gts::Vector{HybridNetwork})::Matrix{Float64} =
	variability(ds, genetreeobservedtdistributions(gts))

function variability(ds::Vector{QTDistribution}, tDs::Vector{Matrix{Vector{Float64}}})::Matrix{Float64}
	numbermap = ds[1].numbermap;
	npar = length(numbermap);
	J = zeros(npar, npar);
	for tD in tDs
		grad = ∇logf(ds, tD)
		J .+= grad * grad'
	end
	return J ./ length(tDs)
end


################### FUNCTIONS FOR WHEN MARGINALIZING ACROSS ALL QUARTETS ###################
function logf(d::PooledTDistribution, t::Float64)::Float64
	fval::Float64 = 0.0
	for tdist in d.tdists
		fval += f(tdist, t)
	end
	return (fval <= 0.0 ? 0.0 : log(fval)) - log(length(d.tdists))
end

function ∇logf(d::PooledTDistribution, t::Float64)::Vector{Float64}
	npar = length(d.tdists[1].qtdist.numbermap);
	∇LL::Vector{Float64} = zeros(npar)
	for tdist in d.tdists
		∇LL += df(tdist.qtdist, 1, t)
		∇LL += df(tdist.qtdist, 2, t)
		∇LL += df(tdist.qtdist, 3, t)
	end
	sumfvals::Float64 = 0.0
	for tdist in d.tdists
		sumfvals += f(tdist, t)
	end
	return ∇LL / sumfvals
end

function ∇2logf(d::PooledTDistribution, t::Float64)::Matrix{Float64}
	npar = length(d.tdists[1].qtdist.numbermap);
	sumd2fs::Matrix{Float64} = zeros(npar, npar);
	for tdist in d.tdists
		sumd2fs += d2f(tdist.qtdist, 1, t)
		sumd2fs += d2f(tdist.qtdist, 2, t)
		sumd2fs += d2f(tdist.qtdist, 3, t)
	end
	sumfs::Float64 = 0.0
	for tdist in d.tdists
		sumfs += f(tdist, t)
	end
	g = ∇logf(d, t)
	return sumd2fs ./ sumfs .- g*g'
end

function logf(d::PooledTDistribution, ts::Vector{Float64})::Float64
	sumlogf::Vector{Float64} = zeros(Threads.maxthreadid())
	Threads.@threads :static for t in ts
		sumlogf[Threads.threadid()] += logf(d, t)
	end
	return sum(sumlogf)
end

function ∇logf(d::PooledTDistribution, ts::Vector{Float64})::Vector{Float64}
	sum∇logf::Matrix{Float64} = zeros(Threads.maxthreadid(), length(d.tdists[1].qtdist.numbermap))
	Threads.@threads :static for t in ts
		sum∇logf[Threads.threadid(), :] += ∇logf(d, t)
	end
	return sum(sum∇logf; dims=1)[1,:]
end

function ∇2logf(d::PooledTDistribution, ts::Vector{Float64})::Matrix{Float64}
	npar = length(d.tdists[1].qtdist.numbermap);
	∇2LL::Array{Float64} = zeros(Threads.maxthreadid(), npar, npar)
	Threads.@threads :static for t in ts
		∇2LL[Threads.threadid(), :, :] .+= ∇2logf(d, t)
	end

	sum∇2LL::Matrix{Float64} = Matrix{Float64}(∇2LL[1, :, :])
	for i = 2:Threads.maxthreadid()
		sum∇2LL .+= ∇2LL[i, :, :]
	end
	return sum∇2LL
end

sensitivity(d::PooledTDistribution, gts::Vector{HybridNetwork})::Matrix{Float64} =
	sensitivity(d, genetreeobservedtdistributions(gts))

function sensitivity(d::PooledTDistribution, tDs::Vector{Matrix{Vector{Float64}}})::Matrix{Float64}
	numbermap = d.tdists[1].qtdist.numbermap;
	npar = length(numbermap)
	H = zeros(npar, npar)
	for tD in tDs
		H .+= ∇2logf(d, reduce(vcat, tD))
	end
	return H ./ length(tDs)
end

variability(d::PooledTDistribution, gts::Vector{HybridNetwork})::Matrix{Float64} =
	variability(d, genetreeobservedtdistributions(gts))

function variability(d::PooledTDistribution, tDs::Vector{Matrix{Vector{Float64}}})::Matrix{Float64}
	numbermap = d.tdists[1].qtdist.numbermap;
	npar = length(numbermap);
	J = zeros(npar, npar);
	for tD in tDs
		grad = ∇logf(d, reduce(vcat, tD))
		J .+= grad * grad'
	end
	return J ./ length(tDs)
end
################### FUNCTIONS FOR WHEN MARGINALIZING ACROSS ALL QUARTETS ###################


################### FUNCTIONS FOR WHEN MARGINALIZING WITHIN QUARTETS ###################
function logf(d::TDistribution, t::Float64)::Float64
	fval = f(d, t)
	return fval <= 0.0 ? 0.0 : log(fval)
end

function ∇logf(d::TDistribution, t::Float64)::Vector{Float64}
	∇LL::Vector{Float64} = df(d.qtdist, 1, t) +
		df(d.qtdist, 2, t) +
		df(d.qtdist, 3, t)
	sumfvals::Float64 = f(d, t)
	return ∇LL / sumfvals
end

function ∇2logf(d::TDistribution, t::Float64)::Matrix{Float64}
	sumd2fs::Matrix{Float64} = d2f(d.qtdist, 1, t) +
		d2f(d.qtdist, 2, t) +
		d2f(d.qtdist, 3, t)
	g = ∇logf(d, t)
	return sumd2fs ./ f(d, t) .- g*g'
end

function logf(d::TDistribution, ts::Vector{Float64})::Float64
	sumlogf::Vector{Float64} = zeros(Threads.maxthreadid())
	Threads.@threads :static for t in ts
		sumlogf[Threads.threadid()] += logf(d, t)
	end
	return sum(sumlogf)
end

function ∇logf(d::TDistribution, ts::Vector{Float64})::Vector{Float64}
	sum∇logf::Matrix{Float64} = zeros(length(d.qtdist.numbermap), Threads.maxthreadid())
	Threads.@threads :static for t in ts
		@views sum∇logf[:, Threads.threadid()] .+= ∇logf(d, t)
	end
	return vec(sum(sum∇logf; dims=2))
end

function ∇2logf(d::TDistribution, ts::Vector{Float64})::Matrix{Float64}
	npar = length(d.qtdist.numbermap);
	∇2LL::Array{Float64} = zeros(Threads.maxthreadid(), npar, npar)
	Threads.@threads :static for t in ts
		∇2LL[Threads.threadid(), :, :] .+= ∇2logf(d, t)
	end

	sum∇2LL::Matrix{Float64} = Matrix{Float64}(∇2LL[1, :, :])
	for i = 2:Threads.maxthreadid()
		sum∇2LL .+= ∇2LL[i, :, :]
	end
	return sum∇2LL
end

function logf(ds::Vector{TDistribution}, ts::Matrix{Float64})::Float64
	return sum(1:length(ds)) do i
		logf(ds[i], ts[i,:])
	end
end

function ∇logf(ds::Vector{TDistribution}, ts::Matrix{Float64})::Vector{Float64}
	return sum(1:length(ds)) do i
		∇logf(ds[i], ts[i, :])
	end
end

function ∇2logf(ds::Vector{TDistribution}, ts::Matrix{Float64})::Matrix{Float64}
	return sum(1:length(ds)) do i
		∇2logf(ds[i], ts[i, :])
	end
end

sensitivity(ds::Vector{TDistribution}, gts::Vector{HybridNetwork})::Matrix{Float64} =
	sensitivity(ds, genetreeobservedtdistributions(gts))

function sensitivity(ds::Vector{TDistribution}, tDs::Vector{Matrix{Vector{Float64}}})::Matrix{Float64}
	numbermap = ds[1].qtdist.numbermap;
	npar = length(numbermap)
	H = zeros(npar, npar)
	for tD in tDs
		H .+= ∇2logf(ds, marginalizetD(tD))
	end
	return H ./ length(tDs)
end

variability(ds::Vector{TDistribution}, gts::Vector{HybridNetwork})::Matrix{Float64} =
	variability(ds, genetreeobservedtdistributions(gts))

function variability(ds::Vector{TDistribution}, tDs::Vector{Matrix{Vector{Float64}}})::Matrix{Float64}
	numbermap = ds[1].qtdist.numbermap;
	npar = length(numbermap);
	J = zeros(npar, npar);
	for tD in tDs
		grad = ∇logf(ds, marginalizetD(tD))
		J .+= grad * grad'
	end
	return J ./ length(tDs)
end
################### FUNCTIONS FOR WHEN MARGINALIZING WITHIN QUARTETS ###################
