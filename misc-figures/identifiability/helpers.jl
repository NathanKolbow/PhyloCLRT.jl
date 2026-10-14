import Plots: plot, plot!

function getlogf(d::QTDistribution, q::Int64, t::Float64)::Float64
	fval = PhyloCLRT.f(d, q, t)
	return fval <= 0.0 ? 0.0 : log(fval);
end

function getlogfs(d::QTDistribution, tvals::AbstractVector{Float64})::Matrix{Float64}
	vals = zeros(2, length(tvals));
	for (i, tv) in enumerate(tvals)
		vals[1, i] = getlogf(d, 1, tv)
		vals[2, i] = getlogf(d, 2, tv)
	end
	return vals
end

function plotlogfs(vals::Matrix{Float64}, tvals::AbstractVector{Float64})
	pl = plot(tvals, vals[1, :], label="Q1")
	plot!(pl, tvals, vals[2, :], label="Q2 and Q3")
	return pl
end
