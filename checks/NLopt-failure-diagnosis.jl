using NLopt, LinearAlgebra, Plots
using PhyloNetworks, SNaQ, PhyloCoalSimulations
using Distributions, Plots, StatsPlots, StatsBase, HypothesisTests, PhyloPlots
import Plots: plot, plot!
include(joinpath(@__DIR__, "..", "gather_t_distributions.jl"))
include(joinpath(@__DIR__, "..", "random_variables.jl"))
include(joinpath(@__DIR__, "..", "formulas", "densities.jl"))
include(joinpath(@__DIR__, "..", "formulas", "distributions.jl"))
include(joinpath(@__DIR__, "..", "simulate_bls.jl"))
include(joinpath(@__DIR__, "..", "vis_helpers.jl"))
include(joinpath(@__DIR__, "..", "optimization.jl"))
include(joinpath(@__DIR__, "..", "formulas", "sensitivity_variability.jl"))

function diagnoseNLoptfailure(objective_fn::Function, x0::Vector{Float64}; h=1e-12, tol=1e-4)
    println("=== Starting NLopt Objective Diagnosis ===")
    n = length(x0)
	emptygrad = zeros(n)
    
    # 1. Test scalar evaluation (No gradient requested)
    println("\n1. Testing scalar evaluation (grad vector is empty)...")
    val = nothing
    try
        val = objective_fn(x0, emptygrad)
        println("   ✓ Success! Objective value at x0: $val")
        if isnan(val) || isinf(val)
            @warn "   ⚠️ Objective returned $val (NaN/Inf) at x0!"
        end
    catch e
        @error "   ❌ Failed during basic scalar evaluation!" exception=e
        return
    end

    # 2. Test gradient mutation and validity
    println("\n2. Testing gradient mutation...")
    grad_ana = zeros(n)
    try
        objective_fn(x0, grad_ana)
        
        if all(grad_ana .== 0.0)
            @warn "   ⚠️ The gradient vector remained entirely all zeros."
            @warn "      Did you forget to mutate the `grad` argument in-place? (e.g., use `grad .= ...` instead of `grad = ...`)"
        else
            println("   ✓ Success! Gradient vector was modified.")
        end
        
        if any(isnan, grad_ana) || any(isinf, grad_ana)
            @warn "   ❌ Gradient contains NaN or Inf values!" grad_ana
        end
    catch e
        @error "   ❌ Failed during gradient evaluation!" exception=e
        return
    end

    # 3. Verify Gradient Accuracy via Finite Differences
    println("\n3. Verifying gradient accuracy against Finite Differences...")
    grad_num = zeros(n)
    try
        for i in 1:n
            x_plus = deepcopy(x0)
            x_minus = deepcopy(x0)
            x_plus[i] += h
            x_minus[i] -= h
            
            f_plus = objective_fn(x_plus, emptygrad)
            f_minus = objective_fn(x_minus, emptygrad)
            
            grad_num[i] = (f_plus - f_minus) / (2h)
        end
        
        # Compare analytical vs numerical
        diff = abs.(grad_ana .- grad_num)
        max_diff, max_idx = findmax(diff)
        
        println("   Max absolute discrepancy: $max_diff at index $max_idx")
        println("   Analytical component: $(grad_ana[max_idx])")
        println("   Numerical component:  $(grad_num[max_idx])")
        
        if max_diff > tol
            @warn "   ❌ Gradient mismatch detected! Your analytical gradient is likely incorrect."
            println("   Mismatched indices (Discrepancy > $tol):")
            for i in 1:n
                if diff[i] > tol
                    println("     Index $i: Analytical = $(grad_ana[i]), Numerical = $(grad_num[i]), Diff = $(diff[i])")
                end
            end
        else
            println("   ✓ Success! Analytical gradient matches numerical approximation.")
        end
        
    catch e
        @error "   ❌ Failed during finite difference step. Your function might be throwing domain errors near x0." exception=e
    end
    println("\n=== Diagnosis Complete ===")
end

function get_diagnosis_objective(net::HybridNetwork, tD::Matrix{Vector{Float64}}, type::String)
    type in ["mdm", "mdmaq", "mixds", "marginal", "joint", "supermarginal"] || error("Invalid `type` value ($(type)).")
    if type == "mixds" || type == "joint"
        return get_joint_diagnosis_objective(net, tD)
    elseif type == "mdm" || type == "marginal"
        return get_marginal_diagnosis_objective(net, marginalize_tD(tD))
    else
        return get_supermarginal_diagnosis_objective(net, reduce(vcat, tD))
    end
end

function get_joint_diagnosis_objective(net::HybridNetwork, tD::Matrix{Vector{Float64}})::Tuple{Vector{Float64},Function}
	idxobjmap = SNaQ.gatheroptimizationinfo(net)[3];
	relobjs = [idxobjmap[k] for k in sort(collect(keys(idxobjmap)))]
	x0 = [typeof(o) <: Edge ? o.length : getparentedgeminor(o).gamma for o in relobjs]
	mixds = gather_mixture_distributions(net);
	return x0, (x::Vector{Float64}, g::Vector{Float64}) -> loglik∇!(
		mixds, g, idxobjmap, x, tD,
		Int64[0], Float64[0.0], Float64[0.0], Float64[0.0], false
	)
end

function get_marginal_diagnosis_objective(net::HybridNetwork, mts::Vector{Vector{Float64}})::Tuple{Vector{Float64},Function}
	idxobjmap = SNaQ.gatheroptimizationinfo(net)[3];
	relobjs = [idxobjmap[k] for k in sort(collect(keys(idxobjmap)))]
	x0 = [typeof(o) <: Edge ? o.length : getparentedgeminor(o).gamma for o in relobjs]
	mixds = [MyDistMarginalized(d) for d in gather_mixture_distributions(net)];
	return x0, (x::Vector{Float64}, g::Vector{Float64}) -> mdm_loglik∇!(
		mixds, g, idxobjmap, x, mts,
		Int64[0], Float64[0.0], Float64[0.0], Float64[0.0], false
	)
end

function get_supermarginal_diagnosis_objective(net::HybridNetwork, ts::Vector{Float64})::Tuple{Vector{Float64},Function}
	idxobjmap = SNaQ.gatheroptimizationinfo(net)[3];
	relobjs = [idxobjmap[k] for k in sort(collect(keys(idxobjmap)))]
	x0 = [typeof(o) <: Edge ? o.length : getparentedgeminor(o).gamma for o in relobjs]
	mdmaq = MyDistMarginalizedAllQuartets([MyDistMarginalized(d) for d in gather_mixture_distributions(net)]);
	return x0, (x::Vector{Float64}, g::Vector{Float64}) -> mdmaq_loglik∇!(
		mdmaq, g, idxobjmap, x, ts,
		Int64[0], Float64[0.0], Float64[0.0], Float64[0.0], false
	)
end

function numericalgrad(obj, idx::Int64, h::Float64, ds::Vector{MyDistConcat}, tD::Matrix{Vector{Float64}})
	setobjval!(v::Float64) = if typeof(obj) <: Edge
		obj.length = v
	else
		getparentedgeminor(obj).gamma = v
		getparentedge(obj).gamma = 1.0 - v
	end
	getobjval() = if typeof(obj) <: Edge
		obj.length
	else
		getparentedgeminor(obj).gamma
	end

	v0 = getobjval()
	setobjval!(v0 + h / 2.0)
	gplus = ∇logf(ds, tD)[idx]
	setobjval!(v0 - h / 2.0)
	gminus = ∇logf(ds, tD)[idx]
	setobjval!(v0)
	return (gplus - gminus) / h
end

function plot_verify_manual_range(idxnumber::Int64, poi::Float64, paramLB::Float64, paramUB::Float64, npoints::Int64, net::HybridNetwork, tD::Matrix{Vector{Float64}}; verbose::Bool=true, showd2::Bool=false)
    mixds = gather_mixture_distributions(net);
    nmap = mixds[1].numbermap;

	paramnumber = [num for num in keys(nmap) if nmap[num][2] == idxnumber][1];
	obj, paridx = nmap[paramnumber];
    npar = length(nmap);

	θvals = sort(vcat(poi, collect(range(paramLB, paramUB, npoints))));
	logfs = zeros(length(θvals));
	dlogf_dθs = zeros(length(θvals));
    d2logf_dθ2s = zeros(npar, length(θvals));
    for (i, θ) in enumerate(θvals)
		verbose && print("\rSampling point $(i) / $(npoints+1)")
		if typeof(obj) <: Edge obj.length = θ else getparentedgeminor(obj).gamma = θ; getparentedge(obj).gamma = 1.0 - θ end

		logfs[i] = logf(mixds, tD)
		dlogf_dθs[i] = ∇logf(mixds, tD)[paridx];
        if showd2
            d2logf_dθ2s[:, i] .= ∇2logf(mixds, tD)[paridx, :];
        end
	end
	verbose && println()

	poival = round([dlogf_dθs[i] for i in eachindex(θvals) if θvals[i] == poi][1], digits=4)
	p = plot(θvals, logfs, xlab="Parameter value", label="log(f)", color=:blue, title="df(poi) = $(poival)")
	vline!([poi], color=:red, linestype=:dash, label=nothing, alpha=0.5)
	ptwin = twinx();
	plot!(ptwin, θvals, dlogf_dθs, label="dlogf/dθ", color=:red)
	hline!(ptwin, [0.0], color=:black, linestype=:dash, label=nothing, alpha=0.5)
    if showd2
        plot!(ptwin, θvals, d2logf_dθ2s[paridx, :], label=nothing, color=:green, alpha=0.15)
    end
    p1 = plot(p)
    p2 = plotydd2(θvals, logfs, dlogf_dθs, d2logf_dθ2s[paridx, :])
    display(p1); display(p2)
    return p1, p2
end


# # Diagnosis area
# optimize_parameters∇!(net, tD; maxeval=1000)

# net0 = SNaQ.deepcopynetwork(net);
# x0, fn = get_diagnosis_objective(deepcopy(net0), tD);
# diagnoseNLoptfailure(fn, x0; h=1e-12)

# ioi = 8;
# myp = plot_verify_manual_range(ioi, x0[ioi], x0[ioi] - 0.01, x0[ioi] + 0.01, 100, net0, tD)

# myg = zeros(length(x0));
# fn(x0, myg)
# myg
