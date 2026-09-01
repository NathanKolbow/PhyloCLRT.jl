using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))
using PhyloNetworks, PhyloCoalSimulations, PhyloCLRT, Plots, StatsPlots
include(joinpath(@__DIR__, "helpers.jl"))

t1 = 0.3; t2 = 0.5; t3 = 3.3; t4 = 0.7; t5 = 0.2; gamma = 0.3; 
obst1 = 0.5; obst2 = 1.5;
t6 = 1.90342; t7 = 1.5;

tre = readnewick("((a,b):$(t6),(c,d):$(t7));");
net = readnewick("((((a,b):$(t2))#H1:$(t3),#H1:$(t4)):$(t5),(c,d):$(t1));");

for E in vcat(tre.edge, net.edge)
	E.length = max(0.0, E.length)
	E.gamma = E.hybrid ? (E.ismajor ? gamma : 1-gamma) : -1
end

d1 = gather_mixture_distributions(tre)[1];
d2 = gather_mixture_distributions(net)[1];

trange = 0:0.01:10.0;
logf1s = getlogfs(d1, trange);
logf2s = getlogfs(d2, trange);

plotlogfs(logf1s, trange)
plotlogfs(logf2s, trange)

plot(trange, logf1s[1,:] .- logf2s[1,:])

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
