using Pkg
Pkg.activate(joinpath(@__DIR__, "..", ".."))
using PhyloNetworks, PhyloCLRT

include(joinpath(@__DIR__, "..", "identifiability", "helpers.jl"))

net = readnewick("((((a,b):0.2)#H1:0.7::0.6,#H1:0.1::0.4):0.1,(c,d):1.0);");
bal = readnewick("((a,b):1.0,(c,d):1.0);");
cat = readnewick("(((a,b):0.5,c):0.5,d);");

for E in vcat(net.edge, bal.edge, cat.edge)
	E.length = getchild(E).leaf ? 0.0 : E.length
end

ts = 0:0.01:5;
logf_nets = getlogfs(gather_mixture_distributions(net)[1], ts);
logf_bal  = getlogfs(gather_mixture_distributions(bal)[1], ts);
logf_cat  = getlogfs(gather_mixture_distributions(cat)[1], ts);

plotlogfs(logf_nets, ts)
plotlogfs(logf_bal, ts)
plotlogfs(logf_cat, ts)

using DataFrames, CSV
CSV.write(joinpath(@__DIR__, "dist_data.csv"), vcat(
		DataFrame(
			x=ts, logf=logf_nets[1,:], whichQ="Q1", from="net"
		),
		DataFrame(
			x=ts, logf=logf_nets[2,:], whichQ="Q2 and Q3", from="net"
		),
		DataFrame(
			x=ts, logf=logf_bal[1,:], whichQ="Q1", from="bal"
		),
		DataFrame(
			x=ts, logf=logf_bal[2,:], whichQ="Q2 and Q3", from="bal"
		),
		DataFrame(
			x=ts, logf=logf_cat[1,:], whichQ="Q1", from="cat"
		),
		DataFrame(
			x=ts, logf=logf_cat[2,:], whichQ="Q2 and Q3", from="cat"
		)
	)
)
