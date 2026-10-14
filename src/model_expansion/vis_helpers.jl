
function histogramtest(obs::Vector{Float64}, exp::Vector{Float64}, d::QTSingleQuartetDistribution; binwidth::Float64=0.2, kwargs...)
	U = min(quantile(obs, 0.99), quantile(exp, 0.99));
	p = histogram(obs, label="O", alpha=0.25, bins=0:binwidth:U)
	histogram!(p, exp, label="E", alpha=0.25, bins=0:binwidth:U)

	fT = t -> d.even ? fT_ab_cd(t, d.t1, d.t2) : fT_ab_c_d(t, d.t1, d.t2);

	# 
	emp_bin = t -> sum(exp .>= t-binwidth/2.0 .&& exp .<= t+binwidth/2.0)

	xx = (binwidth/2.0):binwidth:(U-binwidth/2.0)
	fmax, imax = findmax(i -> emp_bin(xx[i]), eachindex(xx))
	imax += 3
	fmax = emp_bin(xx[imax])

	densfactor = fmax / fT(xx[imax])
	plot!(p, xx, fT.(xx) * densfactor, label="fT")
	return p
end


function histogramtest(obsV::Vector{Vector{Float64}}, expV::Vector{Vector{Float64}}, d::QTSingleQuartetDistribution; binwidth::Float64=0.2, kwargs...)
	ps = [];
	for j = 1:3
		obs = obsV[j]; exp = expV[j];
		U = min(quantile(obs, 0.99), quantile(exp, 0.99));
		p = histogram(obs, label="O", alpha=0.25, bins=0:binwidth:U)
		histogram!(p, exp, label="E", alpha=0.25, bins=0:binwidth:U)

		fT = t -> d.even ? f_ab_cd(j == d.whichmajor, t, d.t1, d.t2) : f_ab_c_d(j == d.whichmajor, t, d.t1, d.t2);
		emp_bin = t -> sum(exp .>= t-binwidth/2.0 .&& exp .<= t+binwidth/2.0)

		xx = (binwidth/2.0):binwidth:(U-binwidth/2.0)
		fmax, imax = findmax(i -> emp_bin(xx[i]), eachindex(xx))
		imax += 3
		fmax = emp_bin(xx[imax])

		densfactor = fmax / fT(xx[imax])
		plot!(p, xx, fT.(xx) * densfactor, label="fT")
		push!(ps, p)
	end
	return plot(ps[1], ps[2], ps[3])
end


function histogramcompare(obsV::Vector{Vector{Float64}}, expV::Vector{Vector{Float64}}; binwidth::Float64=0.2, kwargs...)
	ps = [];
	for j = 1:3
		obs = obsV[j]; exp = expV[j];
		U = min(quantile(obs, 0.99), quantile(exp, 0.99));
		p = histogram(obs, label="O", alpha=0.25, bins=0:binwidth:U)
		ptwin = twinx();
		histogram!(ptwin, exp, label="E", alpha=0.25, bins=0:binwidth:U, color=:orange)
		push!(ps, plot(p))
	end
	return plot(ps[1], ps[2], ps[3])
end


function histogramtest(obsV::Vector{Vector{Float64}}, d::QTDistribution; binwidth::Float64=0.2, kwargs...)
	ps = [];
	for j = 1:3
		obs = obsV[j];
		U = quantile(obs, 0.99)
		p = histogram(obs, label="O", alpha=0.5, bins=0:binwidth:U)

		fT = t -> f(d, j, t)
		emp_bin = t -> sum(obs .>= t-binwidth/2.0 .&& obs .<= t+binwidth/2.0)

		xx = (binwidth/2.0):binwidth:(U-binwidth/2.0)
		fmax, imax = findmax(i -> emp_bin(xx[i]), eachindex(xx))
		imax += 3
		fmax = emp_bin(xx[imax])

		densfactor = fmax / fT(xx[imax])
		plot!(p, xx, fT.(xx) * densfactor, label="fT")
		push!(ps, p)
	end
	return plot(ps[1], ps[2], ps[3])
end


function histogramtest2(obsV::Vector{Vector{Float64}}, d::QTDistribution, ttl::String=""; binwidth::Float64=0.2, kwargs...)
	ps = [];
	for j = 1:3
		obs = obsV[j];
		U = quantile(obs, 0.99)
		p = histogram(obs, label="O", alpha=1, bins=0:binwidth:U, title=ttl)
		
		xx = (binwidth/2.0):binwidth:(U-binwidth/2.0)
		Ebars = length(obs) / fQ(d, j) .* [(viscdf(d, j, xx[i]+binwidth/2) - viscdf(d, j, xx[i]-binwidth/2)) for i in eachindex(xx)] ./ (viscdf(d, j, maximum(xx) + binwidth/2) / fQ(d, j))
		# @show j, (viscdf(d, j, maximum(xx) + binwidth/2))
		
		for (x, y) in zip(xx, Ebars)
			bar!(p, [x], [y], label=nothing, color=:orange, bar_width=binwidth, alpha=0.35)
		end
		push!(ps, p)
	end
	return plot(ps[1], ps[2], ps[3])
end


function qcdftest(obsV::Vector{Vector{Float64}}, d::QTDistribution, ttl::String=""; kwargs...)
	p = plot([0,1],[0,1], color=:black, alpha=0.25, label=nothing, ylab="Expected", xlab="Observed", title=ttl);
	for j = 1:3
		obs = sort(obsV[j]);
		xx = [quantilerank(obs, o) for o in obs]
		# xx = (1:length(obs)) ./ length(obs)
		y = [Distributions.cdf(TGivenQDistribution(d, j), o) for o in obs]
		plot!(p, xx, y, label="Q$(j) (L=$(length(obs)))")
	end
	return p
end


function splithistogramtest(obsV::Vector{Vector{Float64}}, d1::QTSingleQuartetDistribution, d2::QTSingleQuartetDistribution, pd1::Float64; binwidth::Float64=0.2, kwargs...)
	ps = [];
	for j = 1:3
		obs = obsV[j];
		length(obs) > 10 || continue
		U = quantile(obs, 0.99);
		p = histogram(obs, label="O", alpha=0.25, bins=0:binwidth:U)

		fT1 = t -> d1.even ? f_ab_cd(j == d1.whichmajor, t, d1.t1, d1.t2) : f_ab_c_d(j == d1.whichmajor, t, d1.t1, d1.t2);
		fT2 = t -> d2.even ? f_ab_cd(j == d2.whichmajor, t, d2.t1, d2.t2) : f_ab_c_d(j == d2.whichmajor, t, d2.t1, d2.t2);
		fT = t -> fT1(t) * pd1 + fT2(t) * (1.0 - pd1)
		emp_bin = t -> sum(obs .>= t-binwidth/2.0 .&& obs .<= t+binwidth/2.0)

		xx = collect((binwidth/2.0):binwidth:(U-binwidth/2.0))
		fmax, imax = findmax(i -> emp_bin(xx[i]), eachindex(xx))
		imax += 3
		imax = min(imax, length(xx))
		fmax = emp_bin(xx[imax])

		# densfactor = fmax / fT(xx[imax])
		densfactor = mean(emp_bin(x) ./ fT(x) for x in xx if emp_bin(x) != 0)
		plot!(p, xx, fT.(xx) * densfactor, label="fT")
		push!(ps, p)
	end
	return plot(ps...)
end

const AV = AbstractVector;
function plotydd2(x::AV, y::AV, dy::AV, d2y::AV; dydiscont=true, discontpoints=true)
	length(y) > 0 || length(dy) > 0 || length(d2y) > 0 || error("None of y, dy d2y have length >0.")
	(length(y)==0 || length(y)==length(x)) || error("length(x)=$(length(x)), length(y)=$(length(y))")
	(length(dy)==0 || length(dy)==length(x)) || error("length(x)=$(length(x)), length(y)=$(length(dy))")
	(length(d2y)==0 || length(d2y)==length(x)) || error("length(x)=$(length(x)), length(y)=$(length(d2y))")

	pl = plot();

	if length(y) > 0
		plot!(pl, x, (y .- mean(y)) ./ maximum(abs.(y .- mean(y))), label="f (std)", color=:blue)
		hline!(pl, [0.0], color=:black, linestype=:dash, label=nothing)
	end

	if length(dy) > 0 || length(d2y) > 0
		pl = twinx()
	end

	if length(dy) > 0 && dydiscont
		x_segmented = []
		dy_segmented = []
		dydenom = maximum(abs.(dy))

		for (i, (xi, dyi)) in enumerate(zip(x, dy))
			if i == 1 || dyi < dy[i-1]
				push!(x_segmented, [xi])
				push!(dy_segmented, [dyi / dydenom])
			else
				push!(x_segmented[length(x_segmented)], xi)
				push!(dy_segmented[length(x_segmented)], dyi / dydenom)
			end
		end
		
		for i in eachindex(x_segmented)
			lab = i == 1 ? "df" : nothing
			plot!(pl, x_segmented[i], dy_segmented[i], label=lab, color=:red)
			if discontpoints
				scatter!(pl, x_segmented[i][[1]], dy_segmented[i][[1]], label=nothing, markercolor=:white, markerstrokecolor=:red, markersize=1.5)
			end
		end
	elseif length(dy) > 0
		plot!(pl, x, dy ./ maximum(abs.(dy)), label="df", color=:red)
	end

	if length(d2y) > 0
		plot!(pl, x, d2y ./ maximum(abs.(d2y)), label="d2f", color=:green)
	end
	return pl
end

function plotydd2_sep(x::AV, y::AV, dy::AV, d2y::AV, ptitle=""; dydiscont=true, d2ydiscont=true, numd=true, numd2broad=true, numd2step=10, numgradfrac=false, discontpoints=true, zeroy=true)
	length(y) > 0 || length(dy) > 0 || length(d2y) > 0 || error("None of y, dy d2y have length >0.")
	(length(y)==0 || length(y)==length(x)) || error("length(x)=$(length(x)), length(y)=$(length(y))")
	(length(dy)==0 || length(dy)==length(x)) || error("length(x)=$(length(x)), length(y)=$(length(dy))")
	(length(d2y)==0 || length(d2y)==length(x)) || error("length(x)=$(length(x)), length(y)=$(length(d2y))")

	plots = [];
	if length(y) > 0
		pl = plot(x, zeroy ? y .- mean(y) : y, label="log(f(x))", color=:blue)
		push!(plots, pl)
	end

	local numdx::Vector{Float64};
	local numdy::Vector{Float64};
	if length(y) > 0 && numd
		numdx = x[1:(end-1)] + diff(x) ./ 2.0;
		numdy = diff(y) ./ diff(x);
		pl = plot(numdx, numdy, label="≈dlog(f(x)) / dx", color=:magenta)
		push!(plots, pl)
	end

	if length(y) > 0 && length(dy) > 0 && numd && numgradfrac
		pl = plot(numdx, numdy ./ dy[1:(end-1)], label="dfrac", color=:cyan)
		push!(plots, pl)
	end

	if length(dy) > 0 && numd && numd2broad
		numd2i = unique(sort(Int.(floor.(range(1, length(x), step=numd2step)))))
		numd2x = x[numd2i[1:end-1]] .+ diff(x[numd2i]) ./ 2.0
		numd2y = diff(dy[numd2i]) ./ diff(x[numd2i])
		pl = plot(numd2x, numd2y, label="≈d2log(f(x)) / dx2", color=:orange)
		display(pl)
		push!(plots, pl)
	end

	if length(dy) > 0 && dydiscont
		x_segmented = []
		dy_segmented = []

		for (i, (xi, dyi)) in enumerate(zip(x, dy))
			if i == 1 || dyi < dy[i-1]
				push!(x_segmented, [xi])
				push!(dy_segmented, [dyi])
			else
				push!(x_segmented[length(x_segmented)], xi)
				push!(dy_segmented[length(x_segmented)], dyi)
			end
		end
		
		pl = plot();
		for i in eachindex(x_segmented)
			lab = i == 1 ? "dlog(f(x)) / dx" : nothing
			plot!(pl, x_segmented[i], dy_segmented[i], label=lab, color=:red)
			if discontpoints
				scatter!(pl, x_segmented[i][[1]], dy_segmented[i][[1]], label=nothing, markercolor=:white, markerstrokecolor=:red, markersize=1.5)
			end
		end
		push!(plots, pl)
	elseif length(dy) > 0
		pl = plot(x, dy, label="dlog(f(x)) / dx", color=:red)
		push!(plots, pl)
	end

	if length(d2y) > 0 && d2ydiscont
		x_segmented = []
		d2y_segmented = []

		for (i, (xi, d2yi)) in enumerate(zip(x, d2y))
			if i == 1 || d2yi < d2y[i-1]
				push!(x_segmented, [xi])
				push!(d2y_segmented, [d2yi])
			else
				push!(x_segmented[length(x_segmented)], xi)
				push!(d2y_segmented[length(x_segmented)], d2yi)
			end
		end
		
		pl = plot();
		for i in eachindex(x_segmented)
			lab = i == 1 ? "d²log(f(x)) / dx²" : nothing
			plot!(pl, x_segmented[i], d2y_segmented[i], label=lab, color=:green)
			if discontpoints
				scatter!(pl, x_segmented[i][[1]], d2y_segmented[i][[1]], label=nothing, markercolor=:white, markerstrokecolor=:green, markersize=1.5)
			end
		end
		push!(plots, pl)
	elseif length(d2y) > 0
		pl = plot(x, d2y, label="d²log(f(x)) / dx²", color=:green)
		push!(plots, pl)
	end

	title!(plots[1], ptitle)
	return plot(plots...)
end

function gather_ydyd2y_1var(distn, data, xx::AV, paramidx::Int64; smooth=false, ϵ=0.001, verbose=true)
	smooth = smooth && ϵ != 0.0
	nmap = if typeof(distn) <: Vector{QTDistribution}
		distn[1].numbermap
	elseif typeof(distn) <: Vector{TDistribution}
		distn[1].qtdist.numbermap
	elseif typeof(distn) <: PooledTDistribution
		distn.tdists[1].qtdist.numbermap
	else
		error("Unknown type of `distn` ($(typeof(distn)))")
	end
	npar = length(nmap)

	logfs = zeros(length(xx))
	dlogfs = zeros(length(xx), npar)
	d2logfs = zeros(length(xx), npar, npar)

	objnumber = findfirst(p -> p[2] == paramidx, pairs(nmap))
	obj = nmap[objnumber][1]
	setX!(x::Float64) = if typeof(obj) <: Edge
		obj.length = x
	else
		getparentedgeminor(obj).gamma = x
		getparentedge(obj).gamma = 1.0 - x
	end

	for (i, x) in enumerate(xx)
		verbose && print("\rGathering... ($(i) / $(length(xx)))")
		setX!(x)

		logfs[i] = smooth ? smoothlogf(distn, data, ϵ) : logf(distn, data)
		dlogfs[i, :] .= smooth ? smooth∇logf(distn, data, ϵ) : ∇logf(distn, data)
		d2logfs[i, :, :] .= smooth ? smooth_∇2logf(distn, data, ϵ) : ∇2logf(distn, data)
	end
	verbose && println()

	return logfs, dlogfs, d2logfs
end
