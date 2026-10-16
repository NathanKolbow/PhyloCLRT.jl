const PB = PhyloCLRT

Random.seed!(70)
const PB_H1 = generate_network(5, 1, 1.0, 0.3)
const PB_H0 = majortree(PB_H1)
const PB_GTS = simulatecoalescent(PB_H0, 50, 1)
const PB_TAXA = sort(tiplabels(PB_H1))

@testset "embednull" begin
	data = PB.GeneTreeData(PB_GTS, PB_TAXA)
	fit0 = PB.fitmodel(HybridNetwork[PB_H0], data; maxeval=200)
	embedded = PB.embednull(fit0.net, PB_H1)
	@test !isnothing(embedded)
	@test PB._objective(gathermixturedistributions(embedded), data, :QT, 0.0) ≈ fit0.loglik
	@test all(getparentedgeminor(H).gamma == 0.0 for H in embedded.hybrid)

	# Starting H1 at the embedded H0 means H1 always fits at least as well
	fit1 = PB._fitH1(fit0, PB_H1, data, true; maxeval=200)
	@test fit1.loglik >= fit0.loglik

	# Different root: not nested
	H1b = deepcopy(PB_H1)
	for E in H1b.edge
		getchild(E).leaf || continue
		try
			rootonedge!(H1b, E)
			break
		catch
		end
	end
	@test hardwiredclusterdistance(H1b, PB_H1, true) > 0
	@test isnothing(PB.embednull(fit0.net, H1b))

	# H0 with a hybrid of its own
	Random.seed!(71)
	H2 = generate_network(6, 2, 1.0, 0.3)
	H1c = deepcopy(H2)
	PhyloNetworks.deletehybridedge!(H1c, getparentedgeminor(H1c.hybrid[1]))
	gts = simulatecoalescent(H1c, 20, 1)
	data2 = PB.GeneTreeData(gts, sort(tiplabels(H2)))
	embedded2 = PB.embednull(H1c, H2)
	@test !isnothing(embedded2)
	@test PB._objective(gathermixturedistributions(embedded2), data2, :QT, 0.0) ≈
		PB._objective(gathermixturedistributions(H1c), data2, :QT, 0.0)
end

@testset "simulatenull and missing taxa" begin
	gts = deepcopy(PB_GTS[1:10])
	deleteleaf!(gts[1], "t1"); deleteleaf!(gts[2], "t3")
	sim = PB.simulatenull(MersenneTwister(1), PB_H0, gts)
	@test [sort(tiplabels(g)) for g in sim] == [sort(tiplabels(g)) for g in gts]
	@test all(E.length >= 0.0 for g in sim for E in g.edge)

	# Per-gene-tree t-distributions line up with the full set of quartets
	tDs = genetreeobservedtdistributions(gts)
	@test all(size(tD, 1) == binomial(5, 4) for tD in tDs)
	@test sum(sum(length.(tD)) for tD in tDs) == sum(length.(observedtdistribution(gts)))
	@test_throws ArgumentError parametricbootstrap(:cLR, PB_H0, PB_H1, gts; B=1, model=:T)
end

@testset "p-values" begin
	s = BootstrapStatistic(:x, (f0, f1) -> 0.0)
	r = PB._summarize(s, 2.0, [1.0, 2.0, 3.0, NaN])
	@test r.pvalue == (1 + 2) / (1 + 3)
	@test r.pvalue_upper == (1 + 2 + 1) / (1 + 4)
	@test r.nfailed == 1
	@test isnan(r.rejection_rate_under_H0)

	# p-value statistics are extreme when small
	r = PB._summarize(PB._getstatistic(:cLR1), 0.04, [0.01, 0.5, 0.9, 0.03]; α=0.05)
	@test r.pvalue == (1 + 2) / (1 + 4)
	@test r.rejection_rate_under_H0 == 0.5

	# IC differences: how often H1 is preferred
	r = PB._summarize(PB._getstatistic(:CLIC), 1.0, [-1.0, 2.0, -3.0, 0.5])
	@test r.rejection_rate_under_H0 == 0.5
end

@testset "parametricbootstrapall" begin
	res = parametricbootstrapall(PB_H0, PB_H1, PB_GTS; B=5, maxeval=200, rng=MersenneTwister(3))
	@test res.nested
	@test res.nnegative == 0
	@test res.table.statistic == [s.name for s in PB.BOOTSTRAP_STATISTICS]
	@test all(0.0 .< res.table.pvalue .<= 1.0)
	@test all(res.table.pvalue_upper .>= res.table.pvalue)
	@test all(res.bootstrap_statistics[:cLR] .>= 0.0)
	# AIC and BIC are 2Δℓ shifted by a constant
	p = Dict(zip(res.table.statistic, res.table.pvalue))
	@test p[:AIC] == p[:cLR] == p[:BIC]

	# Reproducible given the rng
	res2 = parametricbootstrapall(PB_H0, PB_H1, PB_GTS; B=5, maxeval=200, rng=MersenneTwister(3))
	@test isequal(res.table, res2.table)
end

@testset "parametricbootstrap" begin
	stats = BootstrapStatistic[PB._getstatistic(:cLR), PB._getstatistic(:AIC)]
	for (model, ϵ) in ((:T, 0.0), (:QT, 0.01))
		res = parametricbootstrapall(PB_H0, PB_H1, PB_GTS; statistics=stats, B=3, model=model, ϵ=ϵ, maxeval=50, rng=MersenneTwister(4))
		@test res.nested
		@test all(0.0 .< res.table.pvalue .<= 1.0)
	end

	r1 = parametricbootstrap(:cLR, PB_H0, PB_H1, PB_GTS; B=4, maxeval=200, rng=MersenneTwister(5))
	r2 = parametricbootstrap((f0, f1) -> 2 * (f1.loglik - f0.loglik), PB_H0, PB_H1, PB_GTS; B=4, maxeval=200, rng=MersenneTwister(5))
	@test r1.test_statistic == r2.test_statistic
	@test r1.pvalue == r2.pvalue
	@test length(r1.bootstrap_statistics) == 4
	@test_throws ArgumentError parametricbootstrap(:notastatistic, PB_H0, PB_H1, PB_GTS; B=1)
end

@testset "Q model" begin
	data = PB.GeneTreeData(PB_GTS, PB_TAXA)
	fit0 = PB.fitmodel(HybridNetwork[PB_H0], data; model=:Q, maxeval=200)

	# Matches SNaQ's composite log-likelihood of the fitted tree
	cf = gts2CFs(PB_GTS)
	ecf = SNaQ.computeexpectedCFs(fit0.net)
	@test fit0.loglik ≈ length(PB_GTS) * sum(cf[i] > 0 ? cf[i] * log(ecf[i]) : 0.0 for i in eachindex(cf)) rtol=1e-6
	@test PB.npar(fit0) == length(SNaQ.gatherparams(fit0.net))

	embedded = PB.embednull(fit0.net, PB_H1)
	@test PB._objective(embedded, data, :Q, 0.0, 1.0) ≈ fit0.loglik rtol=1e-8
	fit1 = PB._fitH1(fit0, PB_H1, data, true; model=:Q, maxeval=200)
	@test fit1.loglik >= fit0.loglik - 1e-6

	# Sensitivity is negative semidefinite at an interior maximum, and J is a sum of outer products
	@test length(PB.∇logf(fit1)) == PB.npar(fit1)
	@test size(PB.sensitivity(fit1)) == size(PB.variability(fit1)) == (PB.npar(fit1), PB.npar(fit1))
	@test maximum(eigvals(Symmetric(PB.sensitivity(fit0)))) < 1e-8
	@test all(eigvals(Symmetric(PB.variability(fit1))) .> -1e-8)

	res = parametricbootstrapall(PB_H0, PB_H1, PB_GTS; model=:Q, B=4, maxeval=200, rng=MersenneTwister(7))
	@test res.nested
	@test all(0.0 .< res.table.pvalue .<= 1.0)
	@test all(res.bootstrap_statistics[:cLR] .> -1e-6)
	res2 = parametricbootstrapall(PB_H0, PB_H1, PB_GTS; model=:Q, B=4, maxeval=200, rng=MersenneTwister(7))
	@test isequal(res.table, res2.table)

	@test_throws ArgumentError parametricbootstrap(:cLR, PB_H0, PB_H1, PB_GTS; B=1, model=:Q, ϵ=0.01)
	gts = deepcopy(PB_GTS[1:10]); deleteleaf!(gts[1], "t1")
	@test_throws ArgumentError parametricbootstrap(:cLR, PB_H0, PB_H1, gts; B=1, model=:Q)
end

@testset "pmap over workers" begin
	stats = BootstrapStatistic[PB._getstatistic(:cLR), PB._getstatistic(:cLR_pvalue)]
	serial = parametricbootstrapall(PB_H0, PB_H1, PB_GTS; statistics=stats, B=4, maxeval=200, rng=MersenneTwister(6))

	ids = addprocs(2; exeflags="--project=$(Base.active_project())")
	try
		@everywhere ids using PhyloCLRT
		parallel = parametricbootstrapall(PB_H0, PB_H1, PB_GTS; statistics=stats, B=4, maxeval=200, rng=MersenneTwister(6))
		@test isequal(serial.table, parallel.table)
	finally
		rmprocs(ids)
	end
end
