
####### CLICstatistic code
function CLICstatistic(varmat::Matrix{Float64}, sensmat::Matrix{Float64}, logfval::Float64; verbose=false)
	J = varmat
	H = .-sensmat
	
	# Fix singularity issues
    F = qr(H, ColumnNorm())
    r = rank(H)
    keep = sort(F.p[1:r])
	J = J[keep, keep]
	H = H[keep, keep]

	#adder = tr(inv(H) * inv(H * inv(J) * H))
	adder = tr(J * inv(H));
	H1stat = -logfval + adder
	verbose &&
		printstyled("\t$(round(H1stat, digits=2)) = $(-round(logfval, digits=2)) + $(round(adder, digits=2))\n", color=:red)
	return H1stat
end

####### cw code
function cw(H1_variability::Matrix{Float64}, H1_sensitivity::Matrix{Float64}, H1_logf::Float64, H0_logf::Float64)
	cwP = 2 * (H1_logf - H0_logf)
	J = H1_variability
	H = .-H1_sensitivity
	
	# Fix singularity issues
    F = qr(H, ColumnNorm())
    r = rank(H)
    keep = sort(F.p[1:r])
	J = J[keep, keep]
	H = H[keep, keep]

	try
		size(H, 1), rank(H)
	catch e
		@show H
		rethrow(e)
	end
	ν_a = if size(H, 1) != rank(H)
		real.(eigen(J * (inv(H'*H)*H')).values)
	else
		real.(eigen(J * inv(H)).values)
	end

	count = 0;
	pvalue_sim = 1_000_000;
	for _ = 1:pvalue_sim
		count += sum(ν * randn()^2 for ν in ν_a; init=0.0) >= cwP
	end
	return (test_statistic = cwP, pvalue = count / pvalue_sim, ν = ν_a)
end

####### cwP code
function cwP(net::HybridNetwork, H1_variability::Matrix{Float64}, H1_sensitivity::Matrix{Float64}, H1_logf::Float64, H0_logf::Float64)
	cwP = 2 * (H1_logf - H0_logf)
	J = H1_variability
	H = .-H1_sensitivity
	
	# Fix singularity issues
    F = qr(H, ColumnNorm())
    r = rank(H)
    keep = sort(F.p[1:r])
	J = J[keep, keep]
	H = H[keep, keep]

	G = H * inv(J) * H;

	idxobjmap = SNaQ.gatheroptimizationinfo(net)[3];
	ψidx = findall(ii -> typeof(idxobjmap[ii]) <: PhyloNetworks.Node, collect(keys(idxobjmap)))
	ψidx = collect(keys(idxobjmap))[ψidx]
	ψidx = [findfirst(ki -> keep[ki] == ψi, eachindex(keep)) for ψi in ψidx]
	H1ψψ = inv(H)[ψidx, ψidx]
	G1ψψ = inv(G)[ψidx, ψidx]
	ν_a = real.(eigen(inv(H1ψψ) * G1ψψ).values)
	count = 0
	pvalue_nsim = 100_000
	for _ = 1:pvalue_nsim
		count += sum(ν * randn()^2 for ν in ν_a; init=0.0) >= cwP
	end
	return (test_statistic = cwP, pvalue = count / pvalue_nsim, ν = ν_a)
end

####### cLRI code
function cLRI(var1::Matrix{Float64}, sens1::Matrix{Float64}, grad1, logf1, logf0)
	J = var1
	H = .-sens1
	
	# Fix singularity issues
    F = qr(H, ColumnNorm())
    r = rank(H)
    keep = sort(F.p[1:r])
	J = J[keep, keep]
	H = H[keep, keep]
	grad1 = grad1[keep]

	cU = grad1;
	G = H * inv(J) * H
	cS = cU' * H * inv(G) * H * cU
	cLR = 2 * (logf1 - logf0)
	cLRI = (cS / (cU' * H * cU)) * cLR;
	return (test_statistic = cLRI, pvalue = ccdf(Chisq(size(H, 1)), cLRI), adjusted_test_statistic = cLRI / size(H, 1))
end

function cLR(var1::Matrix{Float64}, sens1::Matrix{Float64}, logf1, logf0; pvalue_nsim=100_000)
	H = .-sens1
	J = var1
	
	# Fix singularity issues
    F = qr(H, ColumnNorm())
    r = rank(H)
    keep = sort(F.p[1:r])
	J = J[keep, keep]
	H = H[keep, keep]

	G = inv(H) * J * inv(H)
	ω = real.(eigen(H * inv(G)).values)
	cLR = 2*(logf1 - logf0)
	
	c1 = Chisq(1);
	count = 0
	for _ = 1:pvalue_nsim
		count += sum(rand(c1, length(ω)) .* ω) >= cLR
    end
	return count / pvalue_nsim
end

function cLR1(var1::Matrix{Float64}, sens1::Matrix{Float64}, logf1, logf0)
	H = .-sens1
	J = var1
	
	# Fix singularity issues
    F = qr(H, ColumnNorm())
    r = rank(H)
    keep = sort(F.p[1:r])
	J = J[keep, keep]
	H = H[keep, keep]

	G = inv(H) * J * inv(H)
	ω = real.(eigen(H * inv(G)).values)
	ωbar = sum(ω) / length(ω)
	cLR1 = 2*(logf1 - logf0) / ωbar
	return ccdf(Chisq(length(ω)), cLR1)
end

function cLR2(var1::Matrix{Float64}, sens1::Matrix{Float64}, logf1, logf0)
	H = .-sens1
	J = var1
	
	# Fix singularity issues
    F = qr(H, ColumnNorm())
    r = rank(H)
    keep = sort(F.p[1:r])
	J = J[keep, keep]
	H = H[keep, keep]

	G = inv(H) * J * inv(H)
	ω = real.(eigen(H * inv(G)).values)
	κ = sum(ω.^2) / sum(ω)
	ν = (sum(ω))^2 / sum(ω.^2)
	cLR2 = 2*(logf1 - logf0) / κ
	return ccdf(Chisq(ν), cLR2)
end
