"""
Recursive gradient computation for the reparameterized composite log-likelihood.
Hybrid γ parameters are stored as logit-transformed values `x = logit(γ)`;
the sigmoid `γ = 1/(1+exp(-x))` is applied at the two-division hybrid node.

- `gradient_storage[i,k]` accumulates ∂CL/∂xᵢ for CF index k ∈ {1,2,3}.
- `running_gradient[i,k]` carries the chain-rule product down the recursion.
- Returns `(eCF₁, eCF₂)` for the subtree rooted at `eqn`.
"""
@fastmath function computeECFGradientReparamRecur!(
    eqn::RecursiveCFEquation, params::Vector{Float64},
    gradient_storage::Matrix{Float64},
    params_seen::BitVector,
    α::Float64,
    running_gradient::Array{Float64})::Tuple{Float64, Float64}

    if eqn.division_H == -1

        exp_sum = eqn.coal_edges == EMPTY_INT_VEC ? 1 : exp(-sum(params[j] for j = 1:length(params_seen) if eqn.coal_mask[j]))

        # Gradient computation
        @inbounds @simd for param_idx = 1:length(params)
            if eqn.coal_mask[param_idx]
                # we need to take the derivative
                @inbounds @simd for k = 1:3
                    gradient_storage[param_idx, k] += running_gradient[param_idx, k] * ((eqn.which_coal == k) ? 2/3*exp_sum : -1/3*exp_sum)
                end
            elseif params_seen[param_idx]
                # don't need to take the derivative, but we do need to
                # multiply the eCF value onto the gradient
                @inbounds @simd for k = 1:3
                    gradient_storage[param_idx, k] += running_gradient[param_idx, k] * ((eqn.which_coal == k) ? 1-2/3*exp_sum : 1/3*exp_sum)
                end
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

        early_coal_exp_sum::Float64 = exp(-sum(params[j] for j = 1:length(params_seen) if eqn.coal_mask[j]))
        if eqn.can_coalesce_here
            # eCF contribution
            if eqn.which_coal == 1
                eqn_eCF1 += 1 - early_coal_exp_sum
            elseif eqn.which_coal == 2
                eqn_eCF2 += 1 - early_coal_exp_sum
            end

            # gradient contribution
            @inbounds @simd for param_idx = 1:length(params)
                if eqn.coal_mask[param_idx]
                    # calculate the derivative
                    !params_seen[param_idx] || error("Already seen this param??")
                    gradient_storage[param_idx, eqn.which_coal] += running_gradient[param_idx, eqn.which_coal] .* early_coal_exp_sum
                    params_seen[param_idx] = true
                elseif params_seen[param_idx]
                    gradient_storage[param_idx, eqn.which_coal] += running_gradient[param_idx, eqn.which_coal] .* (1 - early_coal_exp_sum)
                end
            end
        end

        running_gradient .*= early_coal_exp_sum
        !params_seen[eqn.division_H] || error("Already seen this param??")
        params_seen[eqn.division_H] = true
        γ::Float64 = params[eqn.division_H]
        @inbounds @simd for division_idx = 1:4
            split_prob::Float64 = quadsplitprobability_reparam(division_idx, γ, α)
            split_grad::Float64 = quadsplitprobabilitygradient_reparam(division_idx, γ, α)
            prev_gamma_grad::Vector{Float64} = running_gradient[eqn.division_H, :]   # store here in case `split_grad` is 0.0

            # apply running gradient changes
            @inbounds @simd for param_idx = 1:length(params)
                if param_idx == eqn.division_H
                    running_gradient[eqn.division_H, :] .*= split_grad
                else
                    running_gradient[param_idx, :] .*= split_prob
                end
            end
            @inbounds @simd for e in eqn.coal_edges
                running_gradient[e, :] .*= -1.
            end

            recur_probs::Tuple{Float64, Float64} = computeECFGradientReparamRecur!(eqn.divisions[division_idx], params, gradient_storage, params_seen, α, running_gradient)

            # revert running gradient changes so that the next iteration is unbothered by them
            @inbounds @simd for e in eqn.coal_edges
                running_gradient[e, :] .*= -1.
            end
            @inbounds @simd for param_idx = 1:length(params)
                if param_idx == eqn.division_H
                    running_gradient[eqn.division_H, :] .= prev_gamma_grad
                else
                    running_gradient[param_idx, :] ./= split_prob
                end
            end

            recur_probs = early_coal_exp_sum * split_prob .* recur_probs

            eqn_eCF1 += recur_probs[1]
            eqn_eCF2 += recur_probs[2]
        end

        # revert running_gradient and params_seen changes
        running_gradient ./= early_coal_exp_sum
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

        γ = 1 / (1 + exp(-params[eqn.division_H]))
        params_seen[eqn.division_H] = true

        # apply running gradient changes
        @inbounds @simd for param_idx = 1:length(params)
            if param_idx != eqn.division_H
                running_gradient[param_idx, :] .*= γ
            else
                running_gradient[param_idx, :] .*= exp(params[eqn.division_H]) / (exp(params[eqn.division_H]) + 1)^2
            end
        end

        eqn_eCF1, eqn_eCF2 = γ .* computeECFGradientReparamRecur!(eqn.divisions[1], params, gradient_storage, params_seen, α, running_gradient)

        # revert running gradient changes
        @inbounds @simd for param_idx = 1:length(params)
            if param_idx != eqn.division_H
                running_gradient[param_idx, :] ./= γ
            else
                running_gradient[param_idx, :] ./= exp(params[eqn.division_H]) / (exp(params[eqn.division_H]) + 1)^2
            end
        end


        # apply running gradient changes
        @inbounds @simd for param_idx = 1:length(params)
            if param_idx != eqn.division_H
                running_gradient[param_idx, :] .*= (1-γ)
            else
                running_gradient[param_idx, :] .*= -exp(params[eqn.division_H]) / (exp(params[eqn.division_H]) + 1)^2
            end
        end

        secondary_probs = (1 - γ) .* computeECFGradientReparamRecur!(eqn.divisions[2], params, gradient_storage, params_seen, α, running_gradient)

        # revert running gradient changes
        @inbounds @simd for param_idx = 1:length(params)
            if param_idx != eqn.division_H
                running_gradient[param_idx, :] ./= (1-γ)
            else
                running_gradient[param_idx, :] ./= -exp(params[eqn.division_H]) / (exp(params[eqn.division_H]) + 1)^2
            end
        end

        params_seen[eqn.division_H] = false
        
        eqn_eCF1 += secondary_probs[1]
        eqn_eCF2 += secondary_probs[2]

        return eqn_eCF1, eqn_eCF2

    end
end

"""
Recursive Hessian computation for the reparameterized composite log-likelihood.
Hybrid γ parameters are stored as logit-transformed values; the reparameterization
Jacobian is folded into the chain-rule product at each two-division hybrid node.

- `hessian_storage[i,j,k]` accumulates ∂²CL / (∂xᵢ ∂xⱼ) for CF index k ∈ {1,2,3}.
- `running_hessian[i,j,k]` carries the chain-rule product down the recursion.
- Returns `(eCF₁, eCF₂)` for the subtree rooted at `eqn`.
"""
@fastmath function computeHessianReparamRecur!(
    eqn::RecursiveCFEquation, params::Vector{Float64},
    hessian_storage::Array{Float64},
    params_seen::BitVector,
    α::Float64,
    running_hessian::Array{Float64})::Tuple{Float64, Float64}

    if eqn.division_H == -1

        exp_sum = eqn.coal_edges == EMPTY_INT_VEC ? 1 : exp(-sum(params[j] for j = 1:length(params_seen) if eqn.coal_mask[j]))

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

        early_coal_exp_sum::Float64 = exp(-sum(params[j] for j = 1:length(params_seen) if eqn.coal_mask[j]))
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
            split_grad::Float64 = quadsplitprobabilitygradient_reparam(division_idx, γ, α)
            split_prob::Float64 = quadsplitprobability_reparam(division_idx, γ, α)
            split_grad2::Float64 = quadsplitprobability_second_derivative_reparam(division_idx, γ, α)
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
            @inbounds @simd for e1 in eqn.coal_edges
                @inbounds @simd for e2 in eqn.coal_edges
                    # If e1 == e2 then we multiply by -1 twice, cancelling itself out
                    if e1 != e2
                        running_hessian[e1, e2, :] .*= -1
                    end
                end
            end

            recur_probs::Tuple{Float64, Float64} = computeHessianReparamRecur!(eqn.divisions[division_idx], params, hessian_storage, params_seen, α, running_hessian)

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

        x = params[eqn.division_H]
        γ = 1 / (1 + exp(-x))
        γ′ = γ * (1 - γ)            # dγ/dx  = sigmoid'(x)
        γ″ = γ′ * (1 - 2γ)          # d²γ/dx² = γ(1-γ)(1-2γ)
        params_seen[eqn.division_H] = true

        # apply running hessian changes for child 1
        prev_running_hessian = deepcopy(running_hessian)
        @inbounds @simd for param1_idx = 1:length(params)
            @inbounds @simd for param2_idx = 1:length(params)
                if param1_idx == eqn.division_H && param2_idx == eqn.division_H
                    # ∂²eCF/∂x² = γ″(x)·(c₁ − c₂); child 1 contributes γ″·c₁
                    running_hessian[param1_idx, param2_idx, :] .*= γ″
                elseif param1_idx != eqn.division_H && param2_idx != eqn.division_H
                    running_hessian[param1_idx, param2_idx, :] .*= γ
                else
                    # ∂²eCF/∂x∂θⱼ = γ′(x)·∂(c₁−c₂)/∂θⱼ; child 1 contributes γ′·∂c₁/∂θⱼ
                    running_hessian[param1_idx, param2_idx, :] .*= γ′
                end
            end
        end

        eqn_eCF1, eqn_eCF2 = γ .* computeHessianReparamRecur!(eqn.divisions[1], params, hessian_storage, params_seen, α, running_hessian)

        # revert running hessian changes
        running_hessian = prev_running_hessian

        # apply running hessian changes for child 2
        @inbounds @simd for param1_idx = 1:length(params)
            @inbounds @simd for param2_idx = 1:length(params)
                if param1_idx == eqn.division_H && param2_idx == eqn.division_H
                    # child 2 contributes −γ″·c₂ (negative sign for subtraction)
                    running_hessian[param1_idx, param2_idx, :] .*= -γ″
                elseif param1_idx != eqn.division_H && param2_idx != eqn.division_H
                    running_hessian[param1_idx, param2_idx, :] .*= (1 - γ)
                else
                    running_hessian[param1_idx, param2_idx, :] .*= -γ′
                end
            end
        end

        secondary_probs = (1 - γ) .* computeHessianReparamRecur!(eqn.divisions[2], params, hessian_storage, params_seen, α, running_hessian)

        # revert running hessian changes
        running_hessian = prev_running_hessian

        params_seen[eqn.division_H] = false
        
        eqn_eCF1 += secondary_probs[1]
        eqn_eCF2 += secondary_probs[2]

        return eqn_eCF1, eqn_eCF2

    end
end


"""
Quad-split probability under the logit reparameterization `x = logit(γ)`.
`type` ∈ {1,2,3,4} indexes the four splitting patterns; `α` controls the
degree of dependence between the two lineages at the hybrid node (α=Inf: independent).
"""
function quadsplitprobability_reparam(type::Int, x::Float64, α::Float64)::Float64
    γ::Float64 = 1/(1+exp(-x))
    if α == Inf
        if type == 1
            return γ * γ
        elseif type == 2
            return (1 - γ) * (1 - γ)
        else
            return γ * (1 - γ)
        end
    elseif α == 0.0
        if type == 1
            return γ
        elseif type == 2
            return 1 - γ
        else
            return 0
        end
    else
        if type == 1
            return γ * (1 / (α + 1) + α / (α + 1) * γ)
        elseif type == 2
            return (1 - γ) * (1 / (α + 1) + α / (α + 1) * (1 - γ))
        elseif type == 3 || type == 4
            return γ * (α / (α + 1)) * (1 - γ)
        end
    end

    error("Found impossible type: $(type) (α = $(α))")
end

"""
First derivative of the quad-split probability with respect to `x = logit(γ)`.
Currently implemented only for α = Inf (independent lineages).
"""
function quadsplitprobabilitygradient_reparam(type::Int, x::Float64, α::Float64)::Float64
    α == Inf || error("Only implemented for α = ∞")
    if type == 1
        return 2*exp(-x)/((exp(-x)+1)^3)
    elseif type == 2
        return -2*exp(x)/((exp(x)+1)^3)
    else
        return -(exp(x)-1)*exp(x)/((exp(x)+1)^3)
    end
end

"""
Second derivative of the quad-split probability with respect to `x = logit(γ)`.
Currently implemented only for α = Inf (independent lineages).
"""
function quadsplitprobability_second_derivative_reparam(type::Int, x::Real, α::Real)::Float64
    α == Inf || error("Only implemented for α == ∞")
    if type == 1
        return -2*(exp(x)-2)*exp(2*x)/((exp(x)+1)^4)
    elseif type == 2
        return 2*exp(x)*(2*exp(x)-1)/((exp(x)+1)^4)
    else
        return exp(x)*(exp(2*x)-4*exp(x)+1)/((exp(x)+1)^4)
    end
end
