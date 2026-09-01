using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))
using PhyloNetworks, PhyloCoalSimulations, PhyloCLRT, Plots, StatsPlots
include(joinpath(@__DIR__, "helpers.jl"))

t = 1.0;
othert = 1e-4;
tre1 = readnewick("((a,b):$(t/2.0),(c,d):$(t/2.0));");
tre2 = readnewick("(((a,b):$(t),c),d);");
tre3 = readnewick("(a,(b,(c,d):$(t)));");

for E in vcat(tre1.edge, tre2.edge, tre3.edge) E.length = E.length == 1.0 ? 1.0 : othert end

d1 = gather_mixture_distributions(tre1)[1];
d2 = gather_mixture_distributions(tre2)[1];
d3 = gather_mixture_distributions(tre3)[1];

trange = 0:0.01:10.0;
logf1s = getlogfs(d1, trange);
logf2s = getlogfs(d2, trange);
logf3s = getlogfs(d3, trange);

plotlogfs(logf1s, trange)
plotlogfs(logf2s, trange)
plotlogfs(logf3s, trange)	# same as logf2s

# Find the `tre1` edge length dist'n the minimizes
# the different in logf values between distributions
tleftvals = 0:0.001:t;
SADs = []
for tleft in tleftvals
	getroot(tre1).edge[1].length = tleft
	getroot(tre1).edge[2].length = t - tleft
	logfs = getlogfs(d1, trange)
	SAD = sum(abs.(logfs .- logf2s))
	push!(SADs, SAD)
end

plot(tleftvals, SADs)
minimum(SADs)
