
"""
All pre-computed quantities needed to evaluate one model (H0 or H1) in a hypothesis test.

Fields:
- `topology`: the inferred `HybridNetwork`
- `eCFs`: expected concordance factors at the optimum (nquartets × 3 matrix)
- `loss`: composite log-likelihood at the optimum
- `J`: variability matrix estimated as the sum of outer products of per-quartet score vectors (nparams × nparams)
- `H`: negative Hessian of the composite log-likelihood at the optimum (nparams × nparams)
- `eqnlosses`: per-quartet composite log-likelihood contributions; length = 3 * nquartets,
  stored as three consecutive entries per quartet
"""
struct HypothesisData
    topology::HybridNetwork
    eCFs::Matrix{Float64}
    loss::Float64
    J::Matrix{Float64}
    H::Matrix{Float64}
    eqnlosses::Vector{Float64}
end

"""
Paired hypothesis data for one simulation trial.

Fields:
- `H0`: data for the null model (tree)
- `H1`: data for the alternative model (network)
- `whichtrue`: 0 if data were simulated from H0, 1 if from H1
- `oCFs`: observed concordance factors (nquartets × 3 matrix)
- `ngt`: number of gene trees used to compute `oCFs`
"""
struct TestData
    H0::HypothesisData
    H1::HypothesisData
    whichtrue::Int
    oCFs::Matrix{Float64}
    gtnewicks::Vector{String}
    ngt::Int
end