Random.seed!(80)
const MS_H1 = generate_network(5, 1, 1.0, 0.3)
const MS_H0 = majortree(MS_H1)
const MS_GTS = simulatecoalescent(MS_H0, 40, 1)

@testset "clrtest" begin
	for t in PhyloCLRT.CL_TESTS
		res = clrtest(:joint, t, MS_H0, MS_H1, MS_GTS; maxeval=200)
		@test res.test == t
		@test isnan(res.pvalue) || 0.0 <= res.pvalue <= 1.0
		@test res.nested
		@test res.loglik1 >= res.loglik0
	end
	@test_throws ArgumentError clrtest(:joint, :nope, MS_H0, MS_H1, MS_GTS)
	@test_throws ArgumentError clrtest(:bogus, :cLR, MS_H0, MS_H1, MS_GTS)
end

@testset "icscore" begin
	data = PhyloCLRT.GeneTreeData(MS_GTS, sort(tiplabels(MS_H1)))
	fit = PhyloCLRT.fitmodel(HybridNetwork[MS_H0], data; maxeval=200)
	@test icscore(:joint, :AIC, MS_H0, MS_GTS; maxeval=200) ≈ AIC(fit.loglik, PhyloCLRT.npar(fit))
	@test icscore(:joint, :BIC, MS_H0, MS_GTS; maxeval=200) ≈ BIC(fit.loglik, length(MS_GTS), PhyloCLRT.npar(fit))
	for ic in PhyloCLRT.INFORMATION_CRITERIA
		@test isfinite(icscore(:joint, ic, MS_H1, MS_GTS; maxeval=200))
	end
	@test_throws ArgumentError icscore(:joint, :nope, MS_H0, MS_GTS)
end

@testset "model aliases and :all" begin
	@test PhyloCLRT._models(:q) == PhyloCLRT._models(:quartet) == [:Q]
	@test PhyloCLRT._models(:M) == PhyloCLRT._models(:marginal) == [:T]
	@test PhyloCLRT._models(:J) == PhyloCLRT._models(:joint) == [:QT]
	res = clrtest(:all, :cLR, MS_H0, MS_H1, MS_GTS; maxeval=200)
	@test keys(res) == (:quartet, :marginal, :joint)
	@test res.joint.loglik1 ≈ clrtest(:j, :cLR, MS_H0, MS_H1, MS_GTS; maxeval=200).loglik1
	sc = icscore(:all, :AIC, MS_H1, MS_GTS; maxeval=200)
	@test keys(sc) == (:quartet, :marginal, :joint)
	sel = icselection(:all, [MS_H0, MS_H1], MS_GTS; ics=[:AIC], maxeval=200, verbose=false)
	@test keys(sel) == (:quartet, :marginal, :joint)
end

@testset "model selection wrappers" begin
	nets = [MS_H0, MS_H1]
	seq = sequentialselection(:joint, nets, MS_GTS; tests=[:cLR, :cLRγ], labels=["h=0", "h=1"], maxeval=200, verbose=false)
	@test size(seq.table) == (1, 8)
	@test keys(seq.selected) == (:cLR, :cLRγ)
	@test all(i -> i in 1:2, values(seq.selected))
	@test_throws ArgumentError sequentialselection(:joint, nets[1:1], MS_GTS)

	ic = icselection(:joint, nets, MS_GTS; ics=[:AIC, :BIC], maxeval=200, verbose=false)
	@test ic.table.hybrids == [0, 1]
	@test ic.selected.AIC == argmin(ic.table.AIC)
	@test_throws ArgumentError icselection(:joint, nets, MS_GTS; labels=["only one"])

	out = mktemp() do path, io
		redirect_stdout(io) do
			icselection(:joint, nets, MS_GTS; ics=[:AIC], maxeval=200)
		end
		flush(io)
		read(path, String)
	end
	@test occursin("AIC", out)
end

@testset "stratifiedclrt, joint and marginal" begin
	for m in (:joint, :marginal), ϵ in (0.0, 0.05)
		res = stratifiedclrt(m, MS_H0, MS_H1, MS_GTS; ϵ=ϵ, maxeval=200, nsim=500, rng=Xoshiro(1))
		@test res.npinsA == 0 && res.npinsB == 1
		@test res.statistic ≈ 2 * (res.loglikB - res.loglikA)
		@test isfinite(res.meetgap)
		@test isnan(res.pvalue) || 0.0 <= res.pvalue <= 1.0
	end
end

@testset "vuongnonnested" begin
	for m in (:quartet, :joint, :marginal)
		res = vuongnonnested(m, MS_H0, MS_H1, MS_GTS; maxeval=200)
		@test isfinite(res.statistic)
		@test res.pvalue ≈ ccdf(Normal(), res.statistic)
	end
	res = clrtest(:all, :VuongNonNested, MS_H0, MS_H1, MS_GTS; maxeval=200)
	@test keys(res) == (:quartet, :marginal, :joint)
	sel = sequentialselection(:joint, [MS_H0, MS_H1], MS_GTS; tests=(:ESCLRT, :VuongNonNested), maxeval=200, nsim=200, verbose=false)
	@test names(sel.table) ⊇ ["ESCLRT", "VuongNonNested"]
end
