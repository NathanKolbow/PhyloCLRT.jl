#=
Sensitivity and variability computed from precomputed per-gene-tree t-distributions must be
identical to computing each gene tree's t-distribution in the loop, as they originally were.
=#

import PhyloCLRT: ∇2logf, smooth_∇2logf

Random.seed!(400)
const TDS_NET = generate_network(6, 1, 1.0, 0.3)
const TDS_GTS = simulatecoalescent(TDS_NET, 30, 1)
for E in TDS_NET.edge E.length = getchild(E).leaf ? -1.0 : 0.2 + rand() end

@testset "genetreeobservedtdistributions" begin
	tDs = genetreeobservedtdistributions(TDS_GTS)
	@test length(tDs) == length(TDS_GTS)
	@test all(isequal(tDs[i], observedtdistribution(HybridNetwork[TDS_GTS[i]])) for i in eachindex(TDS_GTS))
end

function original_sensitivity(∇2, d, gts, data)
	H = zeros(size(∇2(d, data(observedtdistribution(HybridNetwork[gts[1]])))))
	for gt in gts
		H .+= ∇2(d, data(observedtdistribution(HybridNetwork[gt])))
	end
	return H ./ length(gts)
end

function original_variability(∇, d, gts, data)
	grad = ∇(d, data(observedtdistribution(HybridNetwork[gts[1]])))
	J = zeros(length(grad), length(grad))
	for gt in gts
		grad = ∇(d, data(observedtdistribution(HybridNetwork[gt])))
		J .+= grad * grad'
	end
	return J ./ length(gts)
end

@testset "sensitivity and variability: $model" for model in ("joint", "marginal", "all quartets")
	ds = gathermixturedistributions(TDS_NET)
	d, data = if model == "joint"
		ds, identity
	elseif model == "marginal"
		TDistribution.(ds), marginalizetD
	else
		PooledTDistribution(TDistribution.(ds)), tD -> reduce(vcat, tD)
	end
	tDs = genetreeobservedtdistributions(TDS_GTS)
	eps = 0.01

	@test isequal(sensitivity(d, TDS_GTS), original_sensitivity(∇2logf, d, TDS_GTS, data))
	@test isequal(sensitivity(d, tDs), sensitivity(d, TDS_GTS))
	@test isequal(variability(d, TDS_GTS), original_variability(∇logf, d, TDS_GTS, data))
	@test isequal(variability(d, tDs), variability(d, TDS_GTS))

	@test isequal(smoothsensitivity(d, TDS_GTS, eps), original_sensitivity((x, y) -> smooth_∇2logf(x, y, eps), d, TDS_GTS, data))
	@test isequal(smoothsensitivity(d, tDs, eps), smoothsensitivity(d, TDS_GTS, eps))
	@test isequal(smoothvariability(d, TDS_GTS, eps), original_variability((x, y) -> smooth∇logf(x, y, eps), d, TDS_GTS, data))
	@test isequal(smoothvariability(d, tDs, eps), smoothvariability(d, TDS_GTS, eps))
end

@testset "root placement from a precomputed t-distribution" begin
	tD = observedtdistribution(TDS_GTS)
	for eps in (0.0, 0.01)
		@test writenewick(optimizerootplacement(TDS_NET, TDS_GTS, eps; maxeval=3, verbose=false)) ==
			writenewick(optimizerootplacement(TDS_NET, tD, eps; maxeval=3, verbose=false))
		@test writenewick(optimizetrootplacement(TDS_NET, TDS_GTS, eps; maxeval=3, verbose=false)) ==
			writenewick(optimizetrootplacement(TDS_NET, tD, eps; maxeval=3, verbose=false))
	end
end
