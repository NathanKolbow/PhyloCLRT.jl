module PhyloCLRT

	function __init__()
		@warn "This package overwrites the behavior of the function `displayedtrees` in PhyloNetworks.jl. The result returned is still correct, but will contain more trees than strictly necessary."
	end

	# remove: Plots, StatsPlots, (other plotting things e.g. PlotlyJS)

	using PhyloNetworks, SNaQ, PhyloCoalSimulations, Random, StatsBase, LinearAlgebra, Distributions, Zygote, DataFrames,
		CSV, RCall, DataFramesMeta, Plots, StatsPlots, HypothesisTests,
		QuadGK, Printf, InPhyNet, NLopt, Roots, JLD2

	import PhyloNetworks: Node, Edge, displayedtrees!, isTree, displayednetworks!
	import SNaQ: QuartetData, RecursiveCFEquation, tcgidentifiable, multisearch,
		semidirect_network!, findquartetequations, computeexpectedCFs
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
	include("hypothesis-tests/capushe.jl")
	include("hypothesis-tests/universal.jl")
	include("hypothesis-tests/vuong.jl")

	## these hypothesis tests now stored in `src/hypothesis-tests.jl`
	# include("hypothesis-tests/clic.jl")
	# include("hypothesis-tests/cwP.jl")
	# include("hypothesis-tests/cLRI.jl")

	# include("hypothesis-tests/bootstrap.jl")	# never used

	include("model_expansion/formulas/distributions.jl")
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
	include("model_expansion/formulas/smoothing/smooth_sens_var.jl")
	include("bootstrapping/bootstrapping.jl")
	include("bootstrapping/bootstrapping-simple.jl")

	export # Densities and such
		logf, ∇logf, sensitivity, variability,
		smooth_logf, smooth_∇logf, smooth_sensitivity, smooth_variability,
		# Distributions
		MyDist, MyDistConcat, MyDistMarginalized, MyDistMarginalizedAllQuartets,
		# Key utility functions
		gts2DCF, gts2CFs, t_distribution, marginalize_tD,
		gather_mixture_distributions,
		# Hypothesis test functions
		cwP, cw, CLIC, cLRI, cLR, cLR1, cLR2,
		# Optimization
		optimize_parameters∇!, optimize_root_placement,
		mdm_optimize_parameters∇!, mdm_optimize_root_placement

end # module