#=
Precompilation workload. Runs a small version of the typical workflow (optimization under the
QT (joint) and T (marginal) models, then the likelihood components used by the hypothesis tests) once,
when the package is precompiled, so that the resulting compiled code is cached and does not
need to be compiled again in every new Julia session. This matters mostly for the smoothed
(ϵ > 0) densities, whose machine-generated formulas are slow to compile.
=#

using PrecompileTools: @setup_workload, @compile_workload

@setup_workload begin
	# A 5-taxon tree and a 5-taxon network with 1 hybrid; all quartet types
	# ((a,b),(c,d)) and (((a,b),c),d) and both hybrid parents are represented
	newicks = [
		"((((a:1.0,b:1.0):1.0,c:1.0):1.0,d:1.0):1.0,e:1.0);",
		"((((a:1.0,(b:1.0)#H1:0.0::0.7):1.0,c:1.0):1.0,(#H1:0.0::0.3,d:1.0):1.0):1.0,e:1.0);"
	]
	ϵ = 0.01

	@compile_workload begin
		for newick in newicks
			net = readnewick(newick)
			gts = simulatecoalescent(net, 10, 1)
			tD = observedtdistribution(gts)

			# QT model: optimization
			for eps in (0.0, ϵ)
				optnet = optimizerootplacement(net, gts, eps; maxeval=2, verbose=false)
				optimizeparameters∇!(optnet, tD, eps; maxeval=2, verbose=false)
			end

			# QT model: likelihood components
			ds = gathermixturedistributions(net)
			logf(ds, tD); ∇logf(ds, tD); sensitivity(ds, gts); variability(ds, gts)
			smoothlogf(ds, tD, ϵ); smooth∇logf(ds, tD, ϵ); smoothsensitivity(ds, gts, ϵ); smoothvariability(ds, gts, ϵ)

			# T model: optimization
			for eps in (0.0, ϵ)
				optnet = optimizetrootplacement(net, gts, eps; maxeval=2, verbose=false)
				optimizetparameters∇!(optnet, tD, eps; maxeval=2, verbose=false)
			end

			# T model: likelihood components
			mds = TDistribution.(ds)
			mts = marginalizetD(tD)
			logf(mds, mts); ∇logf(mds, mts); sensitivity(mds, gts); variability(mds, gts)
			smoothlogf(mds, mts, ϵ); smooth∇logf(mds, mts, ϵ); smoothsensitivity(mds, gts, ϵ); smoothvariability(mds, gts, ϵ)
		end
	end
end
