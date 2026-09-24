#=
Precompilation workload. Runs a small version of the typical workflow (optimization under the
joint and marginal models, then the likelihood components used by the hypothesis tests) once,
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
			tD = t_distribution(gts)

			# Joint model: optimization
			for eps in (0.0, ϵ)
				optnet = optimize_root_placement(net, gts, eps; maxeval=2, verbose=false)
				optimize_parameters∇!(optnet, tD, eps; maxeval=2, verbose=false)
			end

			# Joint model: likelihood components
			ds = gather_mixture_distributions(net)
			logf(ds, tD); ∇logf(ds, tD); sensitivity(ds, gts); variability(ds, gts)
			smooth_logf(ds, tD, ϵ); smooth_∇logf(ds, tD, ϵ); smooth_sensitivity(ds, gts, ϵ); smooth_variability(ds, gts, ϵ)

			# Marginal model: optimization
			for eps in (0.0, ϵ)
				optnet = mdm_optimize_root_placement(net, gts, eps; maxeval=2, verbose=false)
				mdm_optimize_parameters∇!(optnet, tD, eps; maxeval=2, verbose=false)
			end

			# Marginal model: likelihood components
			mds = MyDistMarginalized.(ds)
			mts = marginalize_tD(tD)
			logf(mds, mts); ∇logf(mds, mts); sensitivity(mds, gts); variability(mds, gts)
			smooth_logf(mds, mts, ϵ); smooth_∇logf(mds, mts, ϵ); smooth_sensitivity(mds, gts, ϵ); smooth_variability(mds, gts, ϵ)
		end
	end
end
