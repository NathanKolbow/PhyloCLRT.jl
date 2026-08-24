
function compute_Jacobian(net::HybridNetwork, eqns::Vector{SNaQ.QuartetData}, gts::Vector{HybridNetwork}, ρ::Float64=0.0; preopt::Bool=false)
	#gtcfs = gts2CFs(gts);
	if preopt
		SNaQ.fitnumericalparameters!(net, eqns, gts2CFs(gts), ρ; maxeval=Int(1e8))
	end
	
	params1 = SNaQ.gatherparams(net)
	J = zeros(length(params1), length(params1));
	for k in eachindex(gts)
		gtcf = gts2CFs([gts[k]])
		J .+= compute_Jacobian_1gt(net, eqns, gtcf, ρ)
	end
	return J ./ (length(gts) - 1)
end



function compute_Jacobian_1gt(net::HybridNetwork, eqns::Vector{SNaQ.QuartetData}, oCFs::Matrix{Float64}, ρ::Float64=0.0)
	params1 = SNaQ.gatherparams(net)
	J = zeros(length(params1), length(params1));
    gradientstorage = zeros(length(params1))
    for j in axes(oCFs, 1)
        gradientstorage .= 0.0
        SNaQ.computelossandgradient!(Vector{QuartetData}([eqns[j]]), params1, gradientstorage, oCFs[[j],:], rhotoalpha(ρ))
        if any(isnan.(gradientstorage)) error("NaN in gradient: quartet $j") end
        J .+= gradientstorage * gradientstorage'
    end
	return J / size(oCFs, 1)
end

