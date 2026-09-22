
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
	# Gradient of this gene tree's whole composite log-likelihood (summed over quartets). Its outer
	# product keeps the covariance between quartets of the same gene tree, which the variability
	# matrix of a composite likelihood must include.
    gradientstorage = zeros(length(params1))
    SNaQ.computelossandgradient!(eqns, params1, gradientstorage, oCFs, rhotoalpha(ρ))
    if any(isnan.(gradientstorage)) error("NaN in gradient") end
	# 1/#quartets matches the scaling of `computeHessian`
	return (gradientstorage * gradientstorage') / size(oCFs, 1)
end

