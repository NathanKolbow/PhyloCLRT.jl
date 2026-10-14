using PhyloCLRT

using PhyloNetworks, SNaQ, PhyloCoalSimulations, Random
using Distributions, Plots, StatsPlots, StatsBase, HypothesisTests, PhyloPlots, LinearAlgebra, CSV
using Plots, StatsPlots
import Plots: plot, plot!



############### SMOOTHED VOLATILE EXAMPLE FIGURE ###############
Random.seed!(2);
NGT = 5;
net = readnewick("(((a,b))#H1,((c,(d,#H1)),(e,f)));")
for E in net.edge
	E.length = E.hybrid ? 0.0 : 1.0
	E.gamma = E.hybrid ? 0.5 : 1.0
end

gts = simulatecoalescent(net, NGT, 1);
tD = observedtdistribution(gts);

qtdists = gathermixturedistributions(net);
optimizeparameters∇!(net, tD; maxeval=100)
x0 = SNaQ.gatherparams(net);
ioi = 1

ϵs = collect(range(0.0, 1.0, 1000));
xx = range(0.5, 1.5, 1000);
ydyd2ys = [gather_ydyd2y_1var(qtdists, tD, xx, ioi; smooth=true, ϵ=ϵ, verbose=false) for ϵ in ϵs];

plotdf = DataFrame(
	eps = repeat(ϵs, inner=length(xx)),
	x = repeat(xx, length(ϵs)),
	logf = reduce(vcat, [v[1] for v in ydyd2ys]),
	dlogf = reduce(vcat, [v[2][:, ioi] for v in ydyd2ys]),
	d2logf = reduce(vcat, [v[3][:, ioi, ioi] for v in ydyd2ys])
)
CSV.write(joinpath(@__DIR__, "volatile-plotting-data.csv"), plotdf)


# To identify which edge is being examined
PhyloPlots.plot(net; showedgelength = true);	# our edge will have length 1.5 now
PhyloPlots.plot(net; showedgenumber = true);