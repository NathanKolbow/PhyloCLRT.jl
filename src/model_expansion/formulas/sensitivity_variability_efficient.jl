# Efficient version of `sensitivity_variability.jl`
# Not validated with as much scrutiny for correctness
# (also not really much faster at all)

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

function df(d::QTSingleQuartetDistribution, j::Int64, t::Float64, gammavec, nparam::Int64, numbermap::Dict)::Vector{Float64}
	grad = zeros(nparam);
	t1 = sumt(d.t1_edges, numbermap);
	t2 = sumt(d.t2_edges, numbermap);

	# Deriv wrt edges
	for tnum in d.t1_edges
		iparam = numbermap[tnum][2]
		grad[iparam] += p(gammavec) * (d.even ?
			df_ab_cd_dt1(j == d.whichmajor, t, t1, t2) :
			df_ab_c_d_dt1(j == d.whichmajor, t, t1, t2))
	end
	for tnum in d.t2_edges
		iparam = numbermap[tnum][2]
		grad[iparam] += p(gammavec) * (d.even ?
			df_ab_cd_dt2(j == d.whichmajor, t, t1, t2) :
			df_ab_c_d_dt2(j == d.whichmajor, t, t1, t2))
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

function df(d::QTDistribution, j::Int64, t::Float64)::Vector{Float64}
	nmap = d.numbermap;
	nparam = length(nmap)

	grad = zeros(nparam);
	for i in eachindex(d.dists)
		dist = d.dists[i]
		gammavec = length(d.gammas) == 0 ? [] : d.gammas[i]
		grad .+= df(dist, j, t, gammavec, nparam, nmap)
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

	# dt1dt1
	for tnum in d.t1_edges
		iparam = numbermap[tnum][2]
		for tnum2 in d.t1_edges
			jparam = numbermap[tnum2][2]
			∇[iparam, jparam] += p(gammavec) * (d.even ?
				d2f_ab_cd_dt1dt1(j == d.whichmajor, t, t1, t2) :
				d2f_ab_c_d_dt1dt1(j == d.whichmajor, t, t1, t2))
		end
	end

	# dt1dt2
	for tnum in d.t1_edges
		iparam = numbermap[tnum][2]
		for tnum2 in d.t2_edges
			jparam = numbermap[tnum2][2]
			∇[iparam, jparam] += p(gammavec) * (d.even ?
				d2f_ab_cd_dt1dt2(j == d.whichmajor, t, t1, t2) :
				d2f_ab_c_d_dt1dt2(j == d.whichmajor, t, t1, t2))
		end
	end

	# dt2dt1
	for tnum in d.t2_edges
		iparam = numbermap[tnum][2]
		for tnum2 in d.t1_edges
			jparam = numbermap[tnum2][2]
			∇[iparam, jparam] += p(gammavec) * (d.even ?
				d2f_ab_cd_dt2dt1(j == d.whichmajor, t, t1, t2) :
				d2f_ab_c_d_dt2dt1(j == d.whichmajor, t, t1, t2))
		end
	end

	# dt2dt2
	for tnum in d.t2_edges
		iparam = numbermap[tnum][2]
		for tnum2 in d.t2_edges
			jparam = numbermap[tnum2][2]
			∇[iparam, jparam] += p(gammavec) * (d.even ?
				d2f_ab_cd_dt2dt2(j == d.whichmajor, t, t1, t2) :
				d2f_ab_c_d_dt2dt2(j == d.whichmajor, t, t1, t2))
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
	for (H1, _) in gammavec
		iH1 = numbermap[H1.number][2]
		for (H2, _) in gammavec
			iH2 = numbermap[H2.number][2]
			iterval = d2γ(H1, H2, gammavec)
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
		∇ .+= p(gammavec) .* d2f(dist, j, t, gammavec, nparam, numbermap)
	end
	return ∇
end

function d2f!(sumd2fs::Matrix{Float64}, d::QTDistribution, j::Int64, t::Float64)
	numbermap = d.numbermap;
	nparam = length(numbermap);

	for i in eachindex(d.dists)
		dist = d.dists[i]
		gammavec = length(d.gammas) == 0 ? [] : d.gammas[i]
		sumd2fs .+= p(gammavec) .* d2f(dist, j, t, gammavec, nparam, numbermap)
	end
end

function logf(ds::Vector{QTDistribution}, tD::Matrix{Vector{Float64}})::Float64
	LL::Float64 = 0.0
	for iq in axes(tD, 1)
		d = ds[iq];
		for j = 1:3
			for t in tD[iq, j]
				fval = f(d, j, t)
				# if fval < 0.0 || isnan(fval)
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

function variability(ds::Vector{QTDistribution}, gts::Vector{HybridNetwork})::Matrix{Float64}
	numbermap = ds[1].numbermap;
	npar = length(numbermap);
	J = zeros(npar, npar);
	for gt in gts
		tD = observedtdistribution(HybridNetwork[gt]);
		grad = ∇logf(ds, tD)
		J .+= grad * grad'
	end
	return J
end


# Now code for `PooledTDistribution`
function logf(d::PooledTDistribution, t::Float64)::Float64
	fval::Float64 = 0.0
	for tdist in d.tdists
		fval += f(tdist, t)
	end
	return (fval <= 0.0 ? 0.0 : log(fval)) - log(length(d.tdists))
end

function ∇logf!(∇LL::Vector{Float64}, d::PooledTDistribution, t::Float64)
	sumfvals::Float64 = 0.0
	for tdist in d.tdists
		sumfvals += f(tdist, t)
	end

	for tdist in d.tdists
		∇LL .+= df(tdist.qtdist, 1, t) / sumfvals
		∇LL .+= df(tdist.qtdist, 2, t) / sumfvals
		∇LL .+= df(tdist.qtdist, 3, t) / sumfvals
	end
end

function ∇2logf!(∇2LL::Matrix{Float64}, d::PooledTDistribution, t::Float64)
	sumfs::Float64 = 0.0
	for tdist in d.tdists
		sumfs += f(tdist, t)
	end

	npar = length(d.tdists[1].qtdist.numbermap);
	sumd2fs::Matrix{Float64} = zeros(npar, npar);
	for tdist in d.tdists
		for j = 1:3
			d2f!(sumd2fs, tdist.qtdist, j, t)
		end
	end
	g = zeros(size(∇2LL, 1))
	∇logf!(g, d, t)
	g /= length(d.tdists)
	∇2LL .+= sumd2fs ./ sumfs .- g*g'
end

function logf(d::PooledTDistribution, ts::Vector{Float64})::Float64
	sumlogfvals::Float64 = 0.0
	for t in ts
		sumlogfvals += logf(d, t)
	end
	return sumlogfvals
end

function ∇logf(d::PooledTDistribution, ts::Vector{Float64})::Vector{Float64}
	sum∇logf::Vector{Float64} = zeros(length(d.tdists[1].qtdist.numbermap))
	for t in ts
		∇logf!(sum∇logf, d, t)
	end
	return sum∇logf
end

function ∇2logf(d::PooledTDistribution, ts::Vector{Float64})::Matrix{Float64}
	npar = length(d.tdists[1].qtdist.numbermap);
	∇2LL::Matrix{Float64} = zeros(npar, npar)
	for t in ts
		∇2logf!(∇2LL, d, t)
	end
	return ∇2LL
end

function variability(d::PooledTDistribution, gts::Vector{HybridNetwork})::Matrix{Float64}
	numbermap = d.tdists[1].qtdist.numbermap;
	npar = length(numbermap);
	J = zeros(npar, npar);
	for gt in gts
		tD = observedtdistribution(HybridNetwork[gt]);
		grad = ∇logf(d, reduce(vcat, tD))
		J .+= grad * grad'
	end
	return J ./ (length(gts) * (length(gts) - 1))
end


