using PhyloPlots

net = readnewick("((a:0.5)#H1:0.5::0.5,((b:0.5,#H2:0.5::0.5):0.5,(((i:0.5,#H1:0.5::0.5):0.5,j:0.5):0.5,((k:0.5)#H2:0.5::0.5,l:0.5):0.5):0.5):0.5);");
gts = simulatecoalescent(net, 1_000, 1);
tD = observedtdistribution(gts);
mts = marginalizetD(tD)



# MYDISTMARGINALIZED CHECKS
########## Check for edges ##########
qtdists = gathermixturedistributions(net);
tdists = [TDistribution(d) for d in qtdists];
idxobjmap = SNaQ.gatheroptimizationinfo(net)[3];
ie = findfirst(i -> net.edge[i].number == 32, 1:length(net.edge))	# 31: good, 32: bad
ks = collect(keys(idxobjmap));
it = ks[findfirst(i -> idxobjmap[ks[i]] == net.edge[ie], eachindex(ks))];
truet = 0.75;
net.edge[ie].length = truet;
gts = simulatecoalescent(net, 100, 1; inheritancecorrelation=1.0);
tD = observedtdistribution(gts);
mts = marginalizetD(tD);
numbermap = getnumbermap(net);
npar = length(numbermap);
optimizetparameters∇!(net, tD)

xx = [];
yy = [];
dyy = [];
d2yy = [];
newts = 0.5:0.01:1.0;
for newt in newts
	println("newt = $(newt)")
	net.edge[ie].length = newt;

	LL = logf(tdists, mts)
	∇LL = ∇logf(tdists, mts)
	∇2LL = ∇2logf(tdists, mts)

	push!(xx, newt)
	push!(yy, LL)
	push!(dyy, ∇LL[it])
	push!(d2yy, ∇2LL[it, it])
end
plot(xx, (yy .- mean(yy)) ./ maximum(abs.(yy .- mean(yy))), label="f (centered)", color=:blue)
vline!([truet], color=:red, linestyle=:dash, label="True value")
hline!([0.0], color=:black, linestyle=:dash, label=nothing)
plot!(xx, dyy ./ maximum(abs.(dyy)), label="df", color=:red)
plot!(xx, d2yy ./ maximum(abs.(d2yy)), label="d2f", color=:green)




########## Check for γs ##########
qtdists = gathermixturedistributions(net);
tdists = [TDistribution(d) for d in qtdists];
idxobjmap = SNaQ.gatheroptimizationinfo(net)[3];
iH = findfirst(i -> idxobjmap[i] == net.hybrid[1], sort(collect(keys(idxobjmap))))
trueγ = 0.3;
getparentedgeminor(idxobjmap[iH]).gamma = trueγ;
getparentedge(idxobjmap[iH]).gamma = 1.0 - trueγ;
gts = simulatecoalescent(net, 100, 1);
tD = observedtdistribution(gts);
mts = marginalizetD(tD);
numbermap = getnumbermap(net);
npar = length(numbermap);


xx = [];
yy = [];
dyy = [];
d2yy = [];
newγs = 0.05:0.01:0.95;
for (iγ, newγ) in enumerate(newγs)
	println("newγ = $(newγ)")
	getparentedgeminor(idxobjmap[iH]).gamma = newγ;
	getparentedge(idxobjmap[iH]).gamma = 1.0 - newγ;

	LL = logf(qtdists, tD)
	∇LL = ∇logf(qtdists, tD)
	∇2LL = ∇2logf(qtdists, tD)

	push!(xx, newγ)
	push!(yy, LL)
	push!(dyy, ∇LL[iH])
	push!(d2yy, ∇2LL[iH, iH])
end
plot(xx, (yy .- mean(yy)) ./ maximum(abs.(yy .- mean(yy))), label="f (centered)", color=:blue)
vline!([trueγ], color=:red, linestyle=:dash, label="True value")
hline!([0.0], color=:black, linestyle=:dash, label=nothing)
plot!(xx, dyy ./ maximum(abs.(dyy)), label="df", color=:red)
plot!(xx, d2yy ./ maximum(abs.(d2yy)), label="d2f", color=:green)







# MYDISTCONCAT CHECKS
########## Check for edges ##########
qtdists = gathermixturedistributions(net);
idxobjmap = SNaQ.gatheroptimizationinfo(net)[3];
ie = findfirst(i -> net.edge[i].number == 31, 1:length(net.edge))	# 31: good, 32: bad
ks = collect(keys(idxobjmap));
it = ks[findfirst(i -> idxobjmap[ks[i]] == net.edge[ie], eachindex(ks))];
truet = 0.75;
net.edge[ie].length = truet;
gts = simulatecoalescent(net, 100, 1; inheritancecorrelation=1.0);
tD = observedtdistribution(gts);
numbermap = getnumbermap(net);
npar = length(numbermap);


xx = [];
yy = [];
dyy = [];
d2yy = [];
newts = 0.5:0.01:1.0;
for newt in newts
	println("newt = $(newt)")
	net.edge[ie].length = newt;

	LL = logf(qtdists, tD)
	∇LL = ∇logf(qtdists, tD)
	∇2LL = ∇2logf(qtdists, tD)

	push!(xx, newt)
	push!(yy, LL)
	push!(dyy, ∇LL[it])
	push!(d2yy, ∇2LL[it, it])
end
plot(xx, (yy .- mean(yy)) ./ maximum(abs.(yy .- mean(yy))), label="f (centered)", color=:blue)
vline!([truet], color=:red, linestyle=:dash, label="True value")
hline!([0.0], color=:black, linestyle=:dash, label=nothing)
plot!(xx, dyy ./ maximum(abs.(dyy)), label="df", color=:red)
plot!(xx, d2yy ./ maximum(abs.(d2yy)), label="d2f", color=:green)




########## Check for γs ##########
qtdists = gathermixturedistributions(net);
idxobjmap = SNaQ.gatheroptimizationinfo(net)[3];
iH = findfirst(i -> idxobjmap[i] == net.hybrid[1], sort(collect(keys(idxobjmap))))
trueγ = 0.3;
getparentedgeminor(idxobjmap[iH]).gamma = trueγ;
getparentedge(idxobjmap[iH]).gamma = 1.0 - trueγ;
gts = simulatecoalescent(net, 100, 1);
tD = observedtdistribution(gts);
numbermap = getnumbermap(net);
npar = length(numbermap);

xx = [];
yy = [];
dyy = [];
d2yy = [];
newγs = 0.05:0.05:0.95;
for (iγ, newγ) in enumerate(newγs)
	println("newγ = $(newγ)")
	getparentedgeminor(idxobjmap[iH]).gamma = newγ;
	getparentedge(idxobjmap[iH]).gamma = 1.0 - newγ;

	LL = logf(qtdists, tD)
	∇LL = ∇logf(qtdists, tD)
	∇2LL = ∇2logf(qtdists, tD)

	push!(xx, newγ)
	push!(yy, LL)
	push!(dyy, ∇LL[iH])
	push!(d2yy, ∇2LL[iH, iH])
end
plot(xx, (yy .- mean(yy)) ./ maximum(abs.(yy .- mean(yy))), label="f (centered)", color=:blue)
vline!([trueγ], color=:red, linestyle=:dash, label="True value")
hline!([0.0], color=:black, linestyle=:dash, label=nothing)
plot!(xx, dyy ./ maximum(abs.(dyy)), label="df", color=:red)
plot!(xx, d2yy ./ maximum(abs.(d2yy)), label="d2f", color=:green)







# MDMAQ CHECKS
########## Check for edges ##########
qtdists = gathermixturedistributions(net);
ptdist = PooledTDistribution([TDistribution(d) for d in qtdists]);
idxobjmap = SNaQ.gatheroptimizationinfo(net)[3];
ie = findfirst(i -> net.edge[i].number == 32, 1:length(net.edge))	# 31: good, 32: bad
ks = collect(keys(idxobjmap));
it = ks[findfirst(i -> idxobjmap[ks[i]] == net.edge[ie], eachindex(ks))];
truet = 0.75;
net.edge[ie].length = truet;
gts = simulatecoalescent(net, 100, 1; inheritancecorrelation=1.0);
tD = observedtdistribution(gts);
ts = reduce(vcat, tD);
numbermap = getnumbermap(net);
npar = length(numbermap);


xx = [];
yy = [];
dyy = [];
d2yy = [];
notlogyy = [];
notlogdyy = [];
notlogd2yy = [];
newts = 0.65:0.01:0.85;
for newt in newts
	println("newt = $(newt)")
	net.edge[ie].length = newt;

	# This doesn't work ???
	LL = logf(ptdist, ts)
	∇LL = ∇logf(ptdist, ts)
	∇2LL = ∇2logf(ptdist, ts)
	# LL = logf(ptdist, ts)
	# ∇LL = ∇logf(ptdist, ts)
	# ∇2LL = ∇2logf(ptdist, ts)

	# # This works
	# push!(notlogyy, f(ptdist.tdists[12], ts[13]))
	# push!(notlogdyy, sum(df(ptdist.tdists[12].qtdist, j, ts[13])[it] for j = 1:3))
	# push!(notlogd2yy, sum(d2f(ptdist.tdists[12].qtdist, j, ts[13])[it,it] for j=1:3))
	
	# # This also works
	# push!(notlogyy, f(ptdist, ts[300]))
	# push!(notlogdyy, sum(df(tdist.qtdist, j, ts[300])[it] for tdist in ptdist.tdists, j = 1:3))
	# push!(notlogd2yy, sum(d2f(tdist.qtdist, j, ts[300])[it,it] for tdist in ptdist.tdists, j=1:3))

	push!(xx, newt)
	push!(yy, LL)
	push!(dyy, ∇LL[it])
	push!(d2yy, ∇2LL[it, it])
end
plot(xx, (yy .- mean(yy)) ./ maximum(abs.(yy .- mean(yy))), label="f (centered)", color=:blue)
vline!([truet], color=:red, linestyle=:dash, label="True value")
hline!([0.0], color=:black, linestyle=:dash, label=nothing)
plot!(xx, dyy ./ maximum(abs.(dyy)), label="df", color=:red)
plot!(xx, d2yy ./ maximum(abs.(d2yy)), label="d2f", color=:green)



########## Check for γs ##########
qtdists = gathermixturedistributions(net);
idxobjmap = SNaQ.gatheroptimizationinfo(net)[3];
iH = findfirst(i -> idxobjmap[i] == net.hybrid[1], sort(collect(keys(idxobjmap))))
trueγ = 0.3;
getparentedgeminor(idxobjmap[iH]).gamma = trueγ;
getparentedge(idxobjmap[iH]).gamma = 1.0 - trueγ;
gts = simulatecoalescent(net, 100, 1);
tD = observedtdistribution(gts);
numbermap = getnumbermap(net);
npar = length(numbermap);

xx = [];
yy = [];
dyy = [];
d2yy = [];
newγs = 0.05:0.05:0.95;
for (iγ, newγ) in enumerate(newγs)
	println("newγ = $(newγ)")
	getparentedgeminor(idxobjmap[iH]).gamma = newγ;
	getparentedge(idxobjmap[iH]).gamma = 1.0 - newγ;

	LL = logf(qtdists, tD)
	∇LL = ∇logf(qtdists, tD)
	∇2LL = ∇2logf(qtdists, tD)

	push!(xx, newγ)
	push!(yy, LL)
	push!(dyy, ∇LL[iH])
	push!(d2yy, ∇2LL[iH, iH])
end
plot(xx, (yy .- mean(yy)) ./ maximum(abs.(yy .- mean(yy))), label="f (centered)", color=:blue)
vline!([trueγ], color=:red, linestyle=:dash, label="True value")
hline!([0.0], color=:black, linestyle=:dash, label=nothing)
plot!(xx, dyy ./ maximum(abs.(dyy)), label="df", color=:red)
plot!(xx, d2yy ./ maximum(abs.(d2yy)), label="d2f", color=:green)





