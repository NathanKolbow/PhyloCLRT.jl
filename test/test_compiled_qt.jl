# `compiled_logf_∇logf!` against `faster_logf_∇logf`, including parameters on the bounds

setcompiledx!(idx, x) = for i in eachindex(x)
	o = idx[i]
	o isa PhyloNetworks.Edge ? (o.length = x[i]) : (getparentedgeminor(o).gamma = x[i]; getparentedge(o).gamma = 1 - x[i])
end

Random.seed!(41)
for newick in [
	"(((A:1,B:1):0.8,C:1):0.6,((D:1,E:1):0.5,F:1):0.9);",
	"(((A:1,(B:1)#H1:0.4::0.7):0.8,(#H1:0.3::0.3,C:1):0.5):0.6,((D:1,(E:1)#H2:0.3::0.8):0.5,(#H2:0.2::0.2,F:1):0.7):0.9);",
	"((((A:1,B:1):0.5,((C:1,D:1):0.4)#H1:0.3::0.75):0.7,(#H1:0.6::0.25,E:1):0.9):0.5,((F:1,G:1):0.8,H:1):1.2);",
]
	net = readnewick(newick)
	tD = observedtdistribution(simulatecoalescent(net, 60, 1; inheritancecorrelation=1.0))
	ds = gathermixturedistributions(net)
	idx = SNaQ.gatheroptimizationinfo(net)[3]
	c = PhyloCLRT.CompiledQT(ds, tD)
	ws = PhyloCLRT.CompiledQTWorkspace(c)
	@test length(c.kernels) <= length(ds) * length(ds[1].dists)
	for trial in 1:6
		x = [idx[k] isa PhyloNetworks.Node ? rand() : 3rand() for k in 1:length(idx)]
		trial == 5 && (x .= 1e-7)
		trial == 6 && (x = [idx[k] isa PhyloNetworks.Node ? 0.9999999 : 25.0 for k in 1:length(idx)])
		setcompiledx!(idx, x)
		ll, g = PhyloCLRT.faster_logf_∇logf(ds, tD)
		cg = zeros(length(x))
		cll = PhyloCLRT.compiled_logf_∇logf!(cg, ws, c, x)
		@test cll ≈ ll rtol=1e-12
		@test cg ≈ g rtol=1e-10 atol=1e-10 * length(tD)
	end
end
