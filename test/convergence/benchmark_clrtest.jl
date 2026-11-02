# End-to-end timing of a joint-model CLRT with 8 taxa and 500 gene trees (H0 is H1's major tree).
# Usage: julia --project=. [-t N] test/convergence/benchmark_clrtest.jl [OUTFILE.toml]

include(joinpath(@__DIR__, "convergence_core.jl"))
using TOML, Dates

H1 = readnewick(CONV_NETS["n8h1"])
H0 = majortree(H1)
gts = readmultinewick(gtsfile(convdataset("n8h1_500")))

clrtest(:joint, :cLR, H0, H1, gts[1:20]; maxeval=20)	# compile
seconds = @elapsed res = clrtest(:joint, :cLR, H0, H1, gts)
println("clrtest(:joint, :cLR), 8 taxa, 500 gene trees, $(Threads.nthreads()) thread(s): $(round(seconds, digits=2)) s, ",
	"loglik0 = $(res.loglik0), loglik1 = $(res.loglik1), statistic = $(res.statistic)")
if !isempty(ARGS)
	open(ARGS[1], "w") do io
		TOML.print(io, Dict("seconds" => seconds, "threads" => Threads.nthreads(), "loglik0" => res.loglik0,
			"loglik1" => res.loglik1, "statistic" => res.statistic, "pvalue" => res.pvalue, "date" => string(now())))
	end
end
