
function check_gradient(analytical_grad::Function, f::Function, x::AbstractVector; 
                         h::Float64=1e-6, verbose::Bool=true)
    n = length(x)
    grad_analytical = analytical_grad(x)
    grad_numerical  = similar(x, Float64)

    for i in 1:n
        x_plus, x_minus = copy(x), copy(x)
        x_plus[i]  += h
        x_minus[i] -= h
        grad_numerical[i] = (f(x_plus) - f(x_minus)) / (2h)
    end

    abs_diff = abs.(grad_analytical .- grad_numerical)
    rel_diff = abs_diff ./ (abs.(grad_numerical) .+ 1e-8)

    if verbose
        println("Analytical: ", grad_analytical)
        println("Numerical:  ", grad_numerical)
        println("Max abs diff: ", maximum(abs_diff))
        println("Max rel diff: ", maximum(rel_diff))
    end

    return (analytical=grad_analytical, numerical=grad_numerical,
            max_abs_diff=maximum(abs_diff), max_rel_diff=maximum(rel_diff))
end

function check_gradient_range(analytical_grad::Function, f::Function,
                               lowerbound, upperbound;
                               nsamples::Int=100, h::Float64=1e-6,
                               tol::Float64=1e-4, verbose::Bool=true)

    n = max(length(lowerbound), length(upperbound))
    lb = length(lowerbound) == 1 ? fill(lowerbound[1], n) : collect(lowerbound)
    ub = length(upperbound) == 1 ? fill(upperbound[1], n) : collect(upperbound)
    @assert length(lb) == length(ub) == n "lowerbound and upperbound must match in length"
    @assert all(lb .<= ub) "lowerbound must be <= upperbound elementwise"

    max_abs_diffs = Vector{Float64}(undef, nsamples)
    max_rel_diffs = Vector{Float64}(undef, nsamples)
    points        = Vector{Vector{Float64}}(undef, nsamples)
    failures      = Int[]

    for k in 1:nsamples
        x = lb .+ rand(n) .* (ub .- lb)
        points[k] = x

        result = check_gradient(analytical_grad, f, x; h=h, verbose=false)
        max_abs_diffs[k] = result.max_abs_diff
        max_rel_diffs[k] = result.max_rel_diff

        if result.max_rel_diff > tol
            push!(failures, k)
        end
    end

    if verbose
        println("Checked $nsamples points in [$lb, $ub]")
        println("Worst max abs diff: ", maximum(max_abs_diffs))
        println("Worst max rel diff: ", maximum(max_rel_diffs))
        println("Failures (rel diff > $tol): ", length(failures), " / ", nsamples)
        if !isempty(failures)
            worst = failures[argmax(max_rel_diffs[failures])]
            println("Worst failing point: ", points[worst],
                    " (rel diff = ", max_rel_diffs[worst], ")")
        end
    end

    return (points=points, max_abs_diffs=max_abs_diffs, max_rel_diffs=max_rel_diffs,
            failures=failures)
end





function check_subfunction_derivatives(t::Float64, t1::Float64, t2::Float64; atol=1e-6, rtol=1e-3, verbose=true)
	fs = [
		x -> fT(t, x[1], t2),
		x -> fT(t, t1, x[1]),
		x -> fZ(t, x[1]),
		x -> fZ2E1(t, x[1]),
		x -> fT_3to1(t, x[1]),
		x -> fZplust2(t, x[1], t2),
		x -> fZplust2(t, t1, x[1]),
		x -> fZ2E1plust2(t, x[1], t2),
		x -> fZ2E1plust2(t, t1, x[1]),
		x -> fZrooted(t, x[1]),
		x -> fZrooted2E1(t, x[1]),
		x -> fA(t, x[1], t2),
		x -> fA(t, t1, x[1]),
	]
	dfs = [
		x -> dfT_dt1(t, x[1], t2),
		x -> dfT_dt2(t, t1, x[1]),
		x -> dfZ_dt(t, x[1]),
		x -> dfZ2E1_dt(t, x[1]),
		x -> dfT_3to1_dt2(t, x[1]),
		x -> dfZplust2_dt1(t, x[1], t2),
		x -> dfZplust2_dt2(t, t1, x[1]),
		x -> dfZ2E1plust2_dt1(t, x[1], t2),
		x -> dfZ2E1plust2_dt2(t, t1, x[1]),
		x -> dfZrooted_dt2(t, x[1]),
		x -> dfZrooted2E1_dt2(t, x[1]),
		x -> dfA_dt1(t, x[1], t2),
		x -> dfA_dt2(t, t1, x[1]),
	]
	x0s = [
		t1,
		t2,
		t1,
		t1,
		t1,
		t1,
		t2,
		t1,
		t2,
		t1,
		t1,
		t1,
		t2
	]
	ogfs = [
		dfT_dt1,
		dfT_dt2,
		dfZ_dt,
		dfZ2E1_dt,
		dfT_3to1_dt2,
		dfZplust2_dt1,
		dfZplust2_dt2,
		dfZ2E1plust2_dt1,
		dfZ2E1plust2_dt2,
		dfZrooted_dt2,
		dfZrooted2E1_dt2,
		dfA_dt1,
		dfA_dt2
	]

	allpass = true
	maxreldiff = -Inf; maxabsdiff = -Inf;
	for (i, (f, df, x0, ogf)) in enumerate(zip(fs, dfs, x0s, ogfs))
		agrad, ngrad, mad, mrd = check_gradient(df, f, [x0]; verbose=false)
		maxreldiff = max(maxreldiff, mrd); maxabsdiff = max(maxabsdiff, mad);

		(mad < atol || mrd < rtol) && continue
		allpass = false

		sciabsdiff = @sprintf("%.1e", mad)
		scireldiff = @sprintf("%.1e", mrd)
		verbose && println("""
		#$(i) ($(ogf)): maxabsdiff=$(sciabsdiff), maxreldiff=$(scireldiff)
			Analytical gradient: $(round.(agrad, digits=4))
			Numerical gradient:  $(round.(ngrad, digits=4))
		""")
	end

	if allpass && verbose
		sciabsdiff = @sprintf("%.1e", maxabsdiff)
		scireldiff = @sprintf("%.1e", maxreldiff)
		printstyled("All subfunction analytical gradient errors were within the provided tolerance.\n", color=:green)
		printstyled("\tmaxabsdiff=$(sciabsdiff), maxreldiff=$(scireldiff)\n", color=:cyan)
	end
	return allpass
end

function check_main_derivatives(t::Float64, t1::Float64, t2::Float64; atol=1e-7, rtol=1e-3, verbose=true)
	allpass = true
	for iseven in [true, false], dt1 in [true, false], ismajor in [true, false]
		f = x -> iseven ?
			(dt1 ? f_ab_cd(ismajor, t, x[1], t2) : f_ab_cd(ismajor, t, t1, x[1])) :
			(dt1 ? f_ab_c_d(ismajor, t, x[1], t2) : f_ab_c_d(ismajor, t, t1, x[1]))
		df = x -> iseven ?
			(dt1 ? df_ab_cd_dt1(ismajor, t, x[1], t2) : df_ab_cd_dt2(ismajor, t, t1, x[1])) :
			(dt1 ? df_ab_c_d_dt1(ismajor, t, x[1], t2) : df_ab_c_d_dt2(ismajor, t, t1, x[1]))

		agrad, ngrad, mad, mrd = check_gradient(df, f, [dt1 ? t1 : t2]; verbose=false)
		verbose && print("(ab,c$(iseven ? "" : ",")d) dt$(dt1 ? 1 : 2) $(ismajor ? "major" : "minor"): ")
		if mad < atol || mrd < rtol
			verbose && printstyled("PASSED\n", color=:green)
		else
			sad = @sprintf("%.1e", mad)
			srd = @sprintf("%.1e", mrd)
			verbose && printstyled("FAILED\n", color=:red)
			verbose && println("""
				absdiff=$(sad), reldiff=$(srd)
				analytical gradient = $(round.(agrad, digits=4))
				numerical gradient  = $(round.(ngrad, digits=4))
			""")
			allpass = false
		end
	end
	return allpass
end

function check_subfunction_second_derivatives(t::Float64, t1::Float64, t2::Float64; atol=1e-6, rtol=1e-2, verbose=true)
	dfs = [
		x -> dfT_dt1(t, x[1], t2),
		x -> dfT_dt1(t, t1, x[1]),
		x -> dfT_dt2(t, x[1], t2),
		x -> dfT_dt2(t, t1, x[1]),
		x -> dfZ_dt(t, x[1]),
		x -> dfZ2E1_dt(t, x[1]),
		x -> dfT_3to1_dt2(t, x[1]),
		x -> dfZplust2_dt1(t, x[1], t2),
		x -> dfZplust2_dt1(t, t1, x[1]),
		x -> dfZplust2_dt2(t, x[1], t2),
		x -> dfZplust2_dt2(t, t1, x[1]),
		x -> dfZ2E1plust2_dt1(t, x[1], t2),
		x -> dfZ2E1plust2_dt1(t, t1, x[1]),
		x -> dfZ2E1plust2_dt2(t, x[1], t2),
		x -> dfZ2E1plust2_dt2(t, t1, x[1]),
		x -> dfZrooted_dt2(t, x[1]),
		x -> dfZrooted2E1_dt2(t, x[1]),
		x -> dfA_dt1(t, x[1], t2),
		x -> dfA_dt1(t, t1, x[1]),
		x -> dfA_dt2(t, x[1], t2),
		x -> dfA_dt2(t, t1, x[1]),
	]
	d2fs = [
		x -> d2fT_dt1dt1(t, x[1], t2),
		x -> d2fT_dt1dt2(t, t1, x[1]),
		x -> d2fT_dt2dt1(t, x[1], t2),
		x -> d2fT_dt2dt2(t, t1, x[1]),
		x -> d2fZ_dtdt(t, x[1]),
		x -> d2fZ2E1_dtdt(t, x[1]),
		x -> d2fT3to1_dtdt(t, x[1]),
		x -> d2fZplust2_dt1dt1(t, x[1], t2),
		x -> d2fZplust2_dt1dt2(t, t1, x[1]),
		x -> d2fZplust2_dt2dt1(t, x[1], t2),
		x -> d2fZplust2_dt2dt2(t, t1, x[1]),
		x -> d2fZ2E1plust2_dt1dt1(t, x[1], t2),
		x -> d2fZ2E1plust2_dt1dt2(t, t1, x[1]),
		x -> d2fZ2E1plust2_dt2dt1(t, x[1], t2),
		x -> d2fZ2E1plust2_dt2dt2(t, t1, x[1]),
		x -> d2fZrooted_dtdt(t, x[1]),
		x -> d2fZrooted2E1_dtdt(t, x[1]),
		x -> d2fA_dt1dt1(t, x[1], t2),
		x -> d2fA_dt1dt2(t, t1, x[1]),
		x -> d2fA_dt2dt1(t, x[1], t2),
		x -> d2fA_dt2dt2(t, t1, x[1]),
	]
	x0s = [
		t1, t2, t1, t2, t1, t1, t1, t1, t2, t1, t2, t1, t2, t1, t2, t1, t1, t1, t2, t1, t2
	]
	ogfs = [
		d2fT_dt1dt1,
		d2fT_dt1dt2,
		d2fT_dt2dt1,
		d2fT_dt2dt2,
		d2fZ_dtdt,
		d2fZ2E1_dtdt,
		d2fT3to1_dtdt,
		d2fZplust2_dt1dt1,
		d2fZplust2_dt1dt2,
		d2fZplust2_dt2dt1,
		d2fZplust2_dt2dt2,
		d2fZ2E1plust2_dt1dt1,
		d2fZ2E1plust2_dt1dt2,
		d2fZ2E1plust2_dt2dt1,
		d2fZ2E1plust2_dt2dt2,
		d2fZrooted_dtdt,
		d2fZrooted2E1_dtdt,
		d2fA_dt1dt1,
		d2fA_dt1dt2,
		d2fA_dt2dt1,
		d2fA_dt2dt2
	]

	allpass = true
	maxreldiff = -Inf; maxabsdiff = -Inf;
	for (i, (f, df, x0, ogf)) in enumerate(zip(dfs, d2fs, x0s, ogfs))
		agrad, ngrad, mad, mrd = check_gradient(df, f, [x0]; verbose=false)
		maxreldiff = max(maxreldiff, mrd); maxabsdiff = max(maxabsdiff, mad);

		(mad < atol || mrd < rtol) && continue
		allpass = false

		sciabsdiff = @sprintf("%.1e", mad)
		scireldiff = @sprintf("%.1e", mrd)
		verbose && println("""
		#$(i) ($(ogf)): maxabsdiff=$(sciabsdiff), maxreldiff=$(scireldiff)
			Analytical ∂^2: $(round.(agrad, digits=4))
			Numerical ∂^2:  $(round.(ngrad, digits=4))
		""")
	end

	if allpass
		sciabsdiff = @sprintf("%.1e", maxabsdiff)
		scireldiff = @sprintf("%.1e", maxreldiff)
		verbose && printstyled("All subfunction analytical gradient errors were within the provided tolerance.\n", color=:green)
		verbose && printstyled("\tmaxabsdiff=$(sciabsdiff), maxreldiff=$(scireldiff)\n", color=:cyan)
	end
	return allpass
end

function check_main_second_derivatives(t::Float64, t1::Float64, t2::Float64; atol=1e-7, rtol=1e-3, verbose=true)
	allpass = true
	for iseven in [true, false], firstdt1 in [true, false], seconddt1 in [true, false], ismajor in [true, false]
		df = x -> if iseven
			if firstdt1
				if seconddt1
					df_ab_cd_dt1(ismajor, t, x[1], t2)
				else
					df_ab_cd_dt1(ismajor, t, t1, x[1])
				end
			else
				if seconddt1
					df_ab_cd_dt2(ismajor, t, x[1], t2)
				else
					df_ab_cd_dt2(ismajor, t, t1, x[1])
				end
			end
		else
			if firstdt1
				if seconddt1
					df_ab_c_d_dt1(ismajor, t, x[1], t2)
				else
					df_ab_c_d_dt1(ismajor, t, t1, x[1])
				end
			else
				if seconddt1
					df_ab_c_d_dt2(ismajor, t, x[1], t2)
				else
					df_ab_c_d_dt2(ismajor, t, t1, x[1])
				end
			end
		end
		
		d2f = x -> if iseven
			if firstdt1
				if seconddt1
					d2f_ab_cd_dt1dt1(ismajor, t, x[1], t2)
				else
					d2f_ab_cd_dt1dt2(ismajor, t, t1, x[1])
				end
			else
				if seconddt1
					d2f_ab_cd_dt2dt1(ismajor, t, x[1], t2)
				else
					d2f_ab_cd_dt2dt2(ismajor, t, t1, x[1])
				end
			end
		else
			if firstdt1
				if seconddt1
					d2f_ab_c_d_dt1dt1(ismajor, t, x[1], t2)
				else
					d2f_ab_c_d_dt1dt2(ismajor, t, t1, x[1])
				end
			else
				if seconddt1
					d2f_ab_c_d_dt2dt1(ismajor, t, x[1], t2)
				else
					d2f_ab_c_d_dt2dt2(ismajor, t, t1, x[1])
				end
			end
		end

		agrad, ngrad, mad, mrd = check_gradient(d2f, df, [seconddt1 ? t1 : t2]; verbose=false)
		verbose && print("(ab,c$(iseven ? "" : ",")d) dt$(firstdt1 ? 1 : 2)dt$(seconddt1 ? 1 : 2) $(ismajor ? "major" : "minor"): ")
		if mad < atol || mrd < rtol
			verbose && printstyled("PASSED\n", color=:green)
		else
			sad = @sprintf("%.1e", mad)
			srd = @sprintf("%.1e", mrd)
			verbose && printstyled("FAILED\n", color=:red)
			verbose && println("""
				absdiff=$(sad), reldiff=$(srd)
				analytical gradient = $(round.(agrad, digits=4))
				numerical gradient  = $(round.(ngrad, digits=4))
			""")
			allpass = false
		end
	end
	return allpass
end

function all_checks_many_params(; nsamp::Int64=100_000, stopearly::Bool=true)
	failures = 0
	failedparams = []
	for _ = 1:nsamp
		t, t1, t2 = max.(rand(3) .* 5.0, 0.01);
		while minimum(abs.([t-t1, t1-t2, t-t2])) < 1e-4
			t, t1, t2 = max.(rand(3) .* 5.0, 0.01);
		end
		anyfailures = !check_subfunction_derivatives(t, t1, t2; verbose=false) ||
			!check_main_derivatives(t, t1, t2; verbose=false) ||
			!check_subfunction_second_derivatives(t, t1, t2; verbose=false) ||
			!check_main_second_derivatives(t, t1, t2; verbose=false, atol=1e-3, rtol=1e-1)
		
		if anyfailures
			failures += 1
			push!(failedparams, [t, t1, t2])
			stopearly && break
		end
	end

	if failures == 0
		printstyled("All tests passed successfully.\n", color=:green)
	else
		stopearly && return failedparams[1]
		println("$(failures) failed parameter combinations:")
		for p in failedparams
			println("\t- t=$(p[1]);t1=$(p[2]);t2=$(p[3]);")
		end
		return failedparams
	end

	return nothing, nothing, nothing
end

# include(joinpath(@__DIR__, "densities.jl"))
# include(joinpath(@__DIR__, "first_derivatives.jl"))
# include(joinpath(@__DIR__, "second_derivatives.jl"))

# badparams = all_checks_many_params(; nsamp=1_000_000, stopearly=false)

# t, t1, t2 = all_checks_many_params(; nsamp=100_000)

# check_subfunction_derivatives(t, t1, t2)
# check_main_derivatives(t, t1, t2)
# check_subfunction_second_derivatives(t, t1, t2)
# check_main_second_derivatives(t, t1, t2; atol=1e-3, rtol=1e-1)

# ## Some individual checks that were used when bug hunting below
# fs = [
# 	x -> begin t2 = x[1]; 1/3*(-exp(-t1))*3/2*(exp(-t2)-exp(-3t2))*2/3 * fZrooted(t, t2) end

# 	x -> begin t2 = x[1]; 1/3*(-exp(-t1))*3/2*(exp(-t2)-exp(-3t2))*1/3 * fZrooted2E1(t, t2) end

# 	x -> begin t2 = x[1]; 1/3*(-exp(-t1))*(1-3/2*exp(-t2)+1/2*exp(-3t2)) * fT_3to1(t, t2) end
# ]
# dfs = [
# 	x -> begin t2 = x[1]; 1/3*(-exp(-t1))*3/2*(exp(-t2)-exp(-3t2))*2/3 * dfZrooted_dt2(t, t2) +
# 	1/3*(-exp(-t1))*3/2*(3exp(-3t2)-exp(-t2))*2/3 * fZrooted(t, t2) end

# 	x -> begin t2 = x[1]; 1/3*(-exp(-t1))*3/2*(exp(-t2)-exp(-3t2))*1/3 * dfZrooted2E1_dt2(t, t2) +
# 	1/3*(-exp(-t1))*3/2*(3exp(-3t2)-exp(-t2))*1/3 * fZrooted2E1(t, t2) end

# 	x -> begin t2 = x[1]; 1/3*(-exp(-t1))*(1-3/2*exp(-t2)+1/2*exp(-3t2)) * dfT_3to1_dt2(t, t2) +
# 	1/3*(-exp(-t1))*(3/2*exp(-t2)-exp(-3t2)) * fT_3to1(t, t2) end
# ]
# [check_gradient(df, f, [t2]; verbose=false) for (f, df) in zip(fs, dfs)]
# sum(f(t2) for f in dfs)

# check_gradient(
# 	x -> dfA_dt1(t, x[1], t2),
# 	x -> fA(t, x[1], t2),
# 	[t1]
# )