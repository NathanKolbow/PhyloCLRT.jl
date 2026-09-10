const EMPTY_INT_VEC::Vector{Int} = Vector{Int}([]);

function computeHessian(net::HybridNetwork, eqns::Vector{SNaQ.QuartetData}, oCFs::Matrix{Float64}, ρ::Float64=0.0)
    α = rhotoalpha(ρ)
    params = SNaQ.gatherparams(net)
    np = length(params)
    H = zeros(np, np)
    for (q, qeqn) in enumerate(eqns)
        # eCF Hessian d²eCF/dθᵢdθⱼ (direct γ parameterisation)
        hs = zeros(np, np, 3)
        rh = ones(np, np, 3)
        bv = falses(np)
        computeHessianRecur!(qeqn.eqn, params, hs, bv, α, rh)

        # eCF gradient deCF/dθᵢ (direct γ parameterisation)
        g = zeros(np, 3)
        rg = ones(np, 3)
        bv2 = falses(np)
        eCF1, eCF2 = SNaQ.computeexpectedCFandgradientrecur!(qeqn.eqn, params, g, bv2, α, rg)
        eCFs_q = max.([eCF1, eCF2, 1.0 - eCF1 - eCF2], 1e-5)

        # -∂²CL/∂θᵢ∂θⱼ = Σ_{q,k} oCF·(d·d/eCF² - d²/eCF)
        for i = 1:np, j = 1:np, k = 1:3
            oCF = oCFs[q, k]
            oCF == 0.0 && continue
            p1 = hs[i,j,k] / eCFs_q[k]
            p2 = g[i,k]*g[j,k] / eCFs_q[k]^2
            sub = oCF * (p1 - p2)
            H[i,j] += sub
        end
    end
    return H / length(eqns)
end

"""
Recursive computation of the Hessian of the composite log-likelihood over a
`RecursiveCFEquation` tree. Adapted from `computelossandgradient!` in SNaQ.jl.

- `hessian_storage[i,j,k]` accumulates ∂²CL / (∂θᵢ ∂θⱼ) for CF index k ∈ {1,2,3}.
- `running_hessian[i,j,k]` carries the chain-rule product down the recursion.
- Returns `(eCF₁, eCF₂)` for the subtree rooted at `eqn`.
"""
@fastmath function computeHessianRecur!(
    eqn::RecursiveCFEquation, params::Vector{Float64},
    hessian_storage::Array{Float64},
    params_seen::BitVector,
    α::Float64,
    running_hessian::Array{Float64})::Tuple{Float64, Float64}


    if eqn.division_H == -1

        exp_sum = eqn.coal_edges == EMPTY_INT_VEC ? 1 : exp(-sum(params[j] for j = 1:length(params_seen) if eqn.coal_mask[j]; init=0.0))

        # Hessian computation
        @inbounds @simd for param1_idx = 1:length(params)
            @inbounds @simd for param2_idx = 1:length(params)
                if eqn.coal_mask[param1_idx] && eqn.coal_mask[param2_idx]
                    # Take derivative of this w/ respect to both
                    # We are taking the derivative w.r.t. two edge lengths, so it doesn't
                    # actually matter if param1_idx == param2_idx, the deriv is the same either way
                    @inbounds @simd for k = 1:3
                        hessian_storage[param1_idx, param2_idx, k] += running_hessian[param1_idx, param2_idx, k] * ((eqn.which_coal == k) ? -2/3*exp_sum : 1/3*exp_sum)
                    end
                elseif (eqn.coal_mask[param1_idx] && params_seen[param2_idx]) || (params_seen[param1_idx] && eqn.coal_mask[param2_idx])
                    # Take derivative w.r.t. a single edge length parameter
                    # doesn't matter which is which, the deriv is the same
                    @inbounds @simd for k = 1:3
                        hessian_storage[param1_idx, param2_idx, k] += running_hessian[param1_idx, param2_idx, k] * ((eqn.which_coal == k) ? 2/3*exp_sum : -1/3*exp_sum)
                    end
                elseif params_seen[param1_idx] && params_seen[param2_idx]
                    # Seen both, so we just need to multiply the eCF contribution onto the deriv
                    @inbounds @simd for k = 1:3
                        hessian_storage[param1_idx, param2_idx, k] += running_hessian[param1_idx, param2_idx, k] * ((eqn.which_coal == k) ? 1-2/3*exp_sum : 1/3*exp_sum)
                    end
                end # else, 0
            end
        end

        # Return eCF contribution
        if eqn.which_coal == 1
            return 1-2/3*exp_sum, 1/3*exp_sum
        elseif eqn.which_coal == 2
            return 1/3*exp_sum, 1-2/3*exp_sum
        else
            return 1/3*exp_sum, 1/3*exp_sum
        end

    elseif length(eqn.divisions) == 4

        eqn_eCF1::Float64 = 0.0
        eqn_eCF2::Float64 = 0.0
        before = copy(params_seen)

        early_coal_exp_sum::Float64 = exp(-sum(params[j] for j = 1:length(params_seen) if eqn.coal_mask[j]; init=0.0))
        if eqn.can_coalesce_here
            # eCF contribution
            if eqn.which_coal == 1
                eqn_eCF1 += 1 - early_coal_exp_sum
            elseif eqn.which_coal == 2
                eqn_eCF2 += 1 - early_coal_exp_sum
            end

            # Hessian computation
            @inbounds @simd for param1_idx = 1:length(params)
                @inbounds @simd for param2_idx = 1:length(params)
                    if eqn.coal_mask[param1_idx] && eqn.coal_mask[param2_idx]
                        hessian_storage[param1_idx, param2_idx, eqn.which_coal] += running_hessian[param1_idx, param2_idx, eqn.which_coal] .* (.-early_coal_exp_sum)
                    elseif (eqn.coal_mask[param1_idx] && params_seen[param2_idx]) || (params_seen[param1_idx] && eqn.coal_mask[param2_idx])
                        hessian_storage[param1_idx, param2_idx, eqn.which_coal] += running_hessian[param1_idx, param2_idx, eqn.which_coal] .* early_coal_exp_sum
                    elseif params_seen[param1_idx] && params_seen[param2_idx]
                        hessian_storage[param1_idx, param2_idx, eqn.which_coal] += running_hessian[param1_idx, param2_idx, eqn.which_coal] .* (1 - early_coal_exp_sum)
                    end
                end
            end
            # Have to update the params_seen after the Hessian computation now 
            for param_idx in findall(eqn.coal_mask)
                params_seen[param_idx] = true
            end
        end

        running_hessian .*= early_coal_exp_sum
        !params_seen[eqn.division_H] || error("Already seen this param??")
        params_seen[eqn.division_H] = true
        γ::Float64 = params[eqn.division_H]
        @inbounds @simd for division_idx = 1:4
            split_grad::Float64 = SNaQ.quadsplitprobabilitygradient(division_idx, γ, α)
            split_prob::Float64 = SNaQ.quadsplitprobability(division_idx, γ, α)
            split_grad2::Float64 = quadsplitprobability_second_derivative(division_idx, γ, α)
            prev_running_hessian::Array{Float64} = deepcopy(running_hessian)

            # apply running gradient changes
            @inbounds @simd for param1_idx = 1:length(params)
                @inbounds @simd for param2_idx = 1:length(params)
                    if param1_idx == eqn.division_H || param2_idx == eqn.division_H
                        if param1_idx == param2_idx
                            running_hessian[param1_idx, param2_idx, :] .*= split_grad2
                        else
                            running_hessian[param1_idx, param2_idx, :] .*= split_grad
                        end
                    else
                        running_hessian[param1_idx, param2_idx, :] .*= split_prob
                    end
                end
            end
            # Apply the sign factor ∂(exp(-Σt_e))/∂t_e = -exp(-Σt_e) for each coal edge e.
            # Each coal edge e contributes a -1 factor to all cross-terms [e, i] with i≠e.
            # When two coal edges e1≠e2 are both active, the -1 is applied twice (once per
            # edge), so [e1,e2] gets (-1)^2 = +1, which is correct for the second derivative.
            @inbounds @simd for e in eqn.coal_edges
                @inbounds @simd for param_idx = 1:length(params)
                    if param_idx != e
                        running_hessian[e, param_idx, :] .*= -1
                        running_hessian[param_idx, e, :] .*= -1
                    end
                end
            end

            recur_probs::Tuple{Float64, Float64} = computeHessianRecur!(eqn.divisions[division_idx], params, hessian_storage, params_seen, α, running_hessian)

            # revert running gradient changes so that the next iteration is unbothered by them
            running_hessian = prev_running_hessian

            recur_probs = early_coal_exp_sum * split_prob .* recur_probs

            eqn_eCF1 += recur_probs[1]
            eqn_eCF2 += recur_probs[2]
        end

        # revert running_hessian and params_seen changes
        running_hessian ./= early_coal_exp_sum
        @inbounds @simd for e in eqn.coal_edges
            params_seen[e] = false
        end
        params_seen[eqn.division_H] = false
        if !all(params_seen .== before)
            error("params_seen changed")
        end

        return eqn_eCF1, eqn_eCF2

    else

        !eqn.can_coalesce_here || error("Can coalesce w/ 1 taxa splitting at a single hybrid??")

        γ = params[eqn.division_H]
        params_seen[eqn.division_H] = true

        # apply running hessian changes

        prev_running_hessian = deepcopy(running_hessian)
        @inbounds @simd for param1_idx = 1:length(params)
            @inbounds @simd for param2_idx = 1:length(params)
                if param1_idx == eqn.division_H && param2_idx == eqn.division_H
                    running_hessian[param1_idx, param2_idx, :] .= 0.0
                elseif param1_idx != eqn.division_H && param2_idx != eqn.division_H
                    running_hessian[param1_idx, param2_idx, :] .*= γ
                end # else, multiply by 1
            end
        end

        eqn_eCF1, eqn_eCF2 = γ .* computeHessianRecur!(eqn.divisions[1], params, hessian_storage, params_seen, α, running_hessian)

        # revert running hessian changes
        running_hessian = prev_running_hessian

        # apply running hessian changes
        @inbounds @simd for param1_idx = 1:length(params)
            @inbounds @simd for param2_idx = 1:length(params)
                if param1_idx == eqn.division_H && param2_idx == eqn.division_H
                    running_hessian[param1_idx, param2_idx, :] .= 0.0
                elseif param1_idx != eqn.division_H && param2_idx != eqn.division_H
                    running_hessian[param1_idx, param2_idx, :] .*= (1-γ)
                else
                    running_hessian[param1_idx, param2_idx, :] .*= -1.
                end
            end
        end

        secondary_probs = (1 - γ) .* computeHessianRecur!(eqn.divisions[2], params, hessian_storage, params_seen, α, running_hessian)

        # revert running hessian changes
        running_hessian = prev_running_hessian

        params_seen[eqn.division_H] = false
        
        eqn_eCF1 += secondary_probs[1]
        eqn_eCF2 += secondary_probs[2]

        return eqn_eCF1, eqn_eCF2

    end
end


### DEPRECATED ----- THIS IMPLEMENTATION HAS BUGS
### USE `SNaQ.computeexpectedCFandgradientrecur!` instead
# """
# Recursive gradient computation for the composite log-likelihood in the direct γ parameterisation.
# Hybrid γ parameters are used as-is (as returned by `findquartetequations`, i.e. minor γ ∈ [0,1]).
# No logit reparameterisation is applied.

# - `gradient_storage[i,k]` accumulates ∂eCF_k/∂θᵢ for CF index k ∈ {1,2,3}.
# - `running_gradient[i,k]` carries the chain-rule product down the recursion.
# - Returns `(eCF₁, eCF₂)` for the subtree rooted at `eqn`.
# """
# @fastmath function computeECFGradientRecur!(
#     eqn::RecursiveCFEquation, params::Vector{Float64},
#     gradient_storage::Matrix{Float64},
#     params_seen::BitVector,
#     α::Float64,
#     running_gradient::Array{Float64})::Tuple{Float64, Float64}

#     if eqn.division_H == -1

#         exp_sum = eqn.coal_edges == EMPTY_INT_VEC ? 1 : exp(-sum(params[j] for j = 1:length(params_seen) if eqn.coal_mask[j]))

#         @inbounds @simd for param_idx = 1:length(params)
#             if eqn.coal_mask[param_idx]
#                 @inbounds @simd for k = 1:3
#                     gradient_storage[param_idx, k] += running_gradient[param_idx, k] * ((eqn.which_coal == k) ? 2/3*exp_sum : -1/3*exp_sum)
#                 end
#             elseif params_seen[param_idx]
#                 @inbounds @simd for k = 1:3
#                     gradient_storage[param_idx, k] += running_gradient[param_idx, k] * ((eqn.which_coal == k) ? 1-2/3*exp_sum : 1/3*exp_sum)
#                 end
#             end
#         end

#         if eqn.which_coal == 1
#             return 1-2/3*exp_sum, 1/3*exp_sum
#         elseif eqn.which_coal == 2
#             return 1/3*exp_sum, 1-2/3*exp_sum
#         else
#             return 1/3*exp_sum, 1/3*exp_sum
#         end

#     elseif length(eqn.divisions) == 4

#         eqn_eCF1::Float64 = 0.0
#         eqn_eCF2::Float64 = 0.0
#         before = copy(params_seen)

#         early_coal_exp_sum::Float64 = exp(-sum(params[j] for j = 1:length(params_seen) if eqn.coal_mask[j]))
#         if eqn.can_coalesce_here
#             if eqn.which_coal == 1
#                 eqn_eCF1 += 1 - early_coal_exp_sum
#             elseif eqn.which_coal == 2
#                 eqn_eCF2 += 1 - early_coal_exp_sum
#             end

#             @inbounds @simd for param_idx = 1:length(params)
#                 if eqn.coal_mask[param_idx]
#                     !params_seen[param_idx] || error("Already seen this param??")
#                     gradient_storage[param_idx, eqn.which_coal] += running_gradient[param_idx, eqn.which_coal] .* early_coal_exp_sum
#                     params_seen[param_idx] = true
#                 elseif params_seen[param_idx]
#                     gradient_storage[param_idx, eqn.which_coal] += running_gradient[param_idx, eqn.which_coal] .* (1 - early_coal_exp_sum)
#                 end
#             end
#         end

#         running_gradient .*= early_coal_exp_sum
#         !params_seen[eqn.division_H] || error("Already seen this param??")
#         params_seen[eqn.division_H] = true
#         γ::Float64 = params[eqn.division_H]   # direct γ ∈ [0,1]
#         @inbounds @simd for division_idx = 1:4
#             split_prob::Float64 = SNaQ.quadsplitprobability(division_idx, γ, α)
#             split_grad::Float64 = SNaQ.quadsplitprobabilitygradient(division_idx, γ, α)
#             # Save the full gradient row for restoration — avoids NaN when split_prob == 0
#             # (γ → 0 or γ → 1 boundary) which would give 0/0 = NaN without this save.
#             prev_running_gradient::Matrix{Float64} = copy(running_gradient)

#             @inbounds @simd for param_idx = 1:length(params)
#                 if param_idx == eqn.division_H
#                     running_gradient[eqn.division_H, :] .*= split_grad
#                 else
#                     running_gradient[param_idx, :] .*= split_prob
#                 end
#             end
#             @inbounds @simd for e in eqn.coal_edges
#                 running_gradient[e, :] .*= -1.
#             end

#             recur_probs::Tuple{Float64, Float64} = computeECFGradientRecur!(eqn.divisions[division_idx], params, gradient_storage, params_seen, α, running_gradient)

#             running_gradient .= prev_running_gradient

#             recur_probs = early_coal_exp_sum * split_prob .* recur_probs
#             eqn_eCF1 += recur_probs[1]
#             eqn_eCF2 += recur_probs[2]
#         end

#         running_gradient ./= early_coal_exp_sum
#         @inbounds @simd for e in eqn.coal_edges
#             params_seen[e] = false
#         end
#         params_seen[eqn.division_H] = false
#         if !all(params_seen .== before)
#             error("params_seen changed")
#         end

#         return eqn_eCF1, eqn_eCF2

#     else
#         # 2-division hybrid node in direct γ parameterisation.
#         # ∂(γ·c₁ + (1-γ)·c₂)/∂γ = c₁ − c₂, so the chain-rule factor for the
#         # divH slot is +1 (child 1) and −1 (child 2); all other params scale by γ
#         # and (1-γ) respectively, same as in the non-hybrid case.
#         !eqn.can_coalesce_here || error("Can coalesce w/ 1 taxa splitting at a single hybrid??")

#         γ = params[eqn.division_H]   # direct γ
#         params_seen[eqn.division_H] = true

#         # Child 1 (weight γ): ∂γ/∂γ = 1
#         @inbounds @simd for param_idx = 1:length(params)
#             if param_idx != eqn.division_H
#                 running_gradient[param_idx, :] .*= γ
#             end
#             # divH slot: multiply by 1 — no-op
#         end

#         eqn_eCF1, eqn_eCF2 = γ .* computeECFGradientRecur!(eqn.divisions[1], params, gradient_storage, params_seen, α, running_gradient)

#         @inbounds @simd for param_idx = 1:length(params)
#             if param_idx != eqn.division_H
#                 running_gradient[param_idx, :] ./= γ
#             end
#         end

#         # Child 2 (weight 1-γ): ∂(1-γ)/∂γ = -1
#         @inbounds @simd for param_idx = 1:length(params)
#             if param_idx != eqn.division_H
#                 running_gradient[param_idx, :] .*= (1-γ)
#             else
#                 running_gradient[param_idx, :] .*= -1.0
#             end
#         end

#         secondary_probs = (1-γ) .* computeECFGradientRecur!(eqn.divisions[2], params, gradient_storage, params_seen, α, running_gradient)

#         @inbounds @simd for param_idx = 1:length(params)
#             if param_idx != eqn.division_H
#                 running_gradient[param_idx, :] ./= (1-γ)
#             else
#                 running_gradient[param_idx, :] ./= -1.0
#             end
#         end

#         params_seen[eqn.division_H] = false

#         eqn_eCF1 += secondary_probs[1]
#         eqn_eCF2 += secondary_probs[2]
#         return eqn_eCF1, eqn_eCF2
#     end
# end

"""
Second derivative of the quad-split probability with respect to γ, for the non-reparameterized
(direct γ) parameterization. `type` ∈ {1,2,3,4} indexes the four splitting patterns.
"""
function quadsplitprobability_second_derivative(type::Int, γ::Real, α::Real)::Float64
    if α == Inf
        if type == 1
            return 2
        elseif type == 2
            return 2
        else
            return -2
        end
    elseif α == 0.0
        return 0.0
    else
        if type == 1
            return 2 * α / (α + 1)
        elseif type == 2
            return 2 * α / (α + 1)
        else
            return - 2 * (α / (α + 1))
        end
    end
end

