# Deprecated names, kept so that existing scripts continue to work.
# `@deprecate` and `@deprecate_binding` also export the old names.
# Warnings are only shown when Julia is run with `--depwarn=yes`.

# Distributions
Base.@deprecate_binding MyDist QTSingleQuartetDistribution
Base.@deprecate_binding MyDistConcat QTDistribution
Base.@deprecate_binding MyDistMarginalized TDistribution
Base.@deprecate_binding MyDistMarginalizedAllQuartets PooledTDistribution

# Densities and such
@deprecate smooth_logf smoothlogf
@deprecate smooth_∇logf smooth∇logf
@deprecate smooth_sensitivity smoothsensitivity
@deprecate smooth_variability smoothvariability

# Key utility functions
@deprecate t_distribution observedtdistribution
@deprecate gene_tree_t_distributions genetreeobservedtdistributions
@deprecate marginalize_tD marginalizetD
@deprecate gather_mixture_distributions gathermixturedistributions

# Hypothesis tests
@deprecate cw cLR
@deprecate cwP cLRγ
@deprecate cLRP cLRγ
@deprecate qAIC AICΨ
@deprecate qBIC BICΨ

# Optimization
@deprecate optimize_parameters∇! optimizeparameters∇!
@deprecate optimize_root_placement optimizerootplacement
@deprecate mdm_optimize_parameters∇! optimizetparameters∇!
@deprecate mdm_optimize_root_placement optimizetrootplacement
