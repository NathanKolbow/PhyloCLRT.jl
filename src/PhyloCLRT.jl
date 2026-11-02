module PhyloCLRT

	using PhyloNetworks, SNaQ, PhyloCoalSimulations, Random, Distributed, StatsBase, LinearAlgebra, Distributions, Zygote, DataFrames,
		CSV, RCall, DataFramesMeta, Plots, StatsPlots, Printf, InPhyNet, NLopt

	import PhyloNetworks: Node, Edge, displayedtrees!, isTree, displayednetworks!
	import SNaQ: QuartetData, RecursiveCFEquation, tcgidentifiable, multisearch,
		semidirect_network!, findquartetequations, computeexpectedCFs, gatherparams
	import Plots: plot, plot!
	import StatsPlots: histogram, density, histogram!, density!
	
	include("displayedtrees.jl")

	include("zygote_calcs.jl")
	include("value_computations.jl")
	include("jacobian_computation.jl")
	include("hessian_computation.jl")
	include("hessian_reparam.jl")

	include("data/data_structs.jl")
	include("data/data_generation.jl")
	
	include("hypothesis-tests.jl")
	include("information-criteria.jl")
	include("hypothesis-tests/capushe.jl")

	include("model_expansion/formulas/distributions.jl")
	include("model_expansion/compiled_qt.jl")
	include("model_expansion/gather_t_distributions.jl")
	include("model_expansion/random_variables.jl")
	include("model_expansion/simulate_bls.jl")
	include("model_expansion/vis_helpers.jl")
	include("model_expansion/optimization.jl")
	include("model_expansion/formulas/sensitivity_variability.jl")
	include("model_expansion/formulas/densities.jl")
	include("model_expansion/formulas/density_integrals.jl")
	include("model_expansion/formulas/first_derivatives.jl")
	include("model_expansion/formulas/second_derivatives.jl")
	include("model_expansion/formulas/smoothing/smooth_memo.jl")
	include("model_expansion/formulas/smoothing/smooth_workspace.jl")
	include("model_expansion/formulas/smoothing/smooth_sens_var.jl")
	include("hypothesis-tests/parametric-bootstrap.jl")
	include("model-selection.jl")
	include("stratified-clrt.jl")
	include("vuong.jl")
	include("deprecated.jl")

	export # Densities and such
		logf, ∇logf, sensitivity, variability,
		smoothlogf, smooth∇logf, smoothsensitivity, smoothvariability,
		# Distributions
		QTSingleQuartetDistribution, QTDistribution, TDistribution, PooledTDistribution,
		# Key utility functions
		gts2DCF, gts2CFs, observedtdistribution, genetreeobservedtdistributions, marginalizetD,
		gathermixturedistributions,
		# Hypothesis test functions
		cLRγ, cLRI, cLR, cLR1, cLR2,
		# Information criteria
		CLIC, AIC, BIC, AICΨ, BICΨ,
		# Parametric bootstrap
		parametricbootstrap, parametricbootstrapall, BootstrapStatistic,
		# Model comparison and selection
		clrtest, icscore, sequentialselection, icselection,
		# Equation-stratified CLRT (quartet model, non-nested networks)
		stratifiedclrt, quartetstrata,
		# Vuong's non-nested test
		vuongnonnested,
		# Optimization
		optimizeparameters∇!, optimizerootplacement,
		optimizetparameters∇!, optimizetrootplacement

	include("precompile.jl")

	__init__() = init_smooth_memos()

end # module