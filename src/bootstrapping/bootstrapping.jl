
struct BootstrappedGTData
	whichQs::Array{Int64}	# arrays are k x n where k is the number
	ts::Array{Float64}		# of quartets and n is the number of gts
end

function build_tD(bdat::BootstrappedGTData, gtidx::Int64)::Matrix{Vector{Float64}}
	nQ = size(bdat.ts, 1)
	tD = Matrix{Vector{Float64}}(undef, nQ, 3)
	for i = 1:nQ
		tD[i, 1] = bdat.whichQs[i, gtidx] == 1 ? Float64[bdat.ts[i, gtidx]] : Float64[]
		tD[i, 2] = bdat.whichQs[i, gtidx] == 2 ? Float64[bdat.ts[i, gtidx]] : Float64[]
		tD[i, 3] = bdat.whichQs[i, gtidx] == 3 ? Float64[bdat.ts[i, gtidx]] : Float64[]
	end
	return tD
end

function bootstrapped_data(net::HybridNetwork; getoptnet::Bool=true, verbose::Bool=true, samples::Int64=10_000, optargs...)
	qtdists = gathermixturedistributions(net);
	tDboot = Matrix{Vector{Float64}}(undef, length(qtdists), 3)
	qs = Array{Int64}(undef, length(qtdists), samples)
	ts = Array{Float64}(undef, length(qtdists), samples)
	for i in eachindex(qtdists)
		verbose && print("\rGenerating bootstrap data ($(i) / $(size(tDboot, 1)))   ")
		tDboot[i, 1] = Float64[]; tDboot[i, 2] = Float64[]; tDboot[i, 3] = Float64[];
		for j = 1:samples
			q, t = draw(qtdists[i])
			qs[i, j] = q
			ts[i, j] = t
			push!(tDboot[i, q], t)
		end
	end
	
	if getoptnet
		bootnet = SNaQ.deepcopynetwork(net);
		optimizeparameters∇!(bootnet, tDboot; verbose=verbose, optargs...)
		return bootnet, tDboot, BootstrappedGTData(qs, ts)
	else
		return tDboot, BootstrappedGTData(qs, ts)
	end
end

function variability(ds::Vector{QTDistribution}, bdat::BootstrappedGTData)::Matrix{Float64}
	numbermap = ds[1].numbermap;
	npar = length(numbermap);
	J = zeros(npar, npar);
	for j in axes(bdat.ts, 2)
		grad = ∇logf(ds, build_tD(bdat, j))
		J .+= grad * grad'
	end
	return J
end
