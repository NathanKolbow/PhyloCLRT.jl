# Writes the gene trees and start networks in `data/`. These are committed so that every version of
# the package is tested on the same inputs; only rerun this when the cases in `cases.jl` change, and
# then save a new baseline. Usage: julia --project=. test/convergence/generate_data.jl

include(joinpath(@__DIR__, "convergence_core.jl"))

isparamedge(E) = !getchild(E).leaf

function writestarts(case)
	rng = Xoshiro(case.seed)
	truth = truthnet(case)
	starts = HybridNetwork[truth]

	default = readnewick(writenewick(truth))
	for E in default.edge isparamedge(E) && (E.length = 1.0) end
	for H in default.hybrid
		getparentedgeminor(H).gamma = 0.25
		getparentedge(H).gamma = 0.75
	end
	push!(starts, default)

	for _ in 1:case.nrandom
		rand_start = readnewick(writenewick(truth))
		for E in rand_start.edge isparamedge(E) && (E.length = 0.1 + 2.4 * rand(rng)) end
		for H in rand_start.hybrid
			γ = 0.05 + 0.4 * rand(rng)
			getparentedgeminor(H).gamma = γ
			getparentedge(H).gamma = 1.0 - γ
		end
		push!(starts, rand_start)
	end
	open(startsfile(case), "w") do io
		for net in starts println(io, writenewick(net)) end
	end
end

mkpath(CONV_DATA_DIR)
for dataset in CONV_DATASETS
	net = readnewick(CONV_NETS[dataset.net])
	gts = simulatecoalescent(Xoshiro(dataset.seed), net, dataset.ngt, 1; inheritancecorrelation=1.0)
	writemultinewick(gts, gtsfile(dataset))
end
for case in CONV_CASES
	writestarts(case)
end
println("Wrote $(length(CONV_DATASETS)) gene tree files and $(length(CONV_CASES)) start files to $CONV_DATA_DIR")
