
####### CLICstatistic code
function CLICstatistic_expandedmodel(varmat::Matrix{Float64}, hessian::Matrix{Float64}, logfval::Float64; verbose=false)
	J = varmat
	H = .-hessian

    F = qr(H, ColumnNorm())
    r = rank(H)
    keep = sort(F.p[1:r])
    H = H[keep, keep];
    J = J[keep, keep];

	adder = tr(J * inv(H));
	H1stat = -logfval + adder
	verbose &&
		println("CLIC statistic = $(round(H1stat, digits=2)) (-log-likelihood $(-round(logfval, digits=2)) + penalty $(round(adder, digits=2)))")
	return H1stat
end
CLICstatistic_expandedmodel(qtdists::Vector{QTDistribution}, tD::Matrix{Vector{Float64}}, gts::Vector{HybridNetwork}; verbose=false) =
	CLICstatistic_expandedmodel(variability(qtdists, gts), ∇2logf(qtdists, tD), logf(qtdists, tD); verbose=verbose)


# C_net = CLICstatistic_expandedmodel(H1ds, tD, gts; verbose=true)
# C_tre = CLICstatistic_expandedmodel(H0ds, tD, gts; verbose=true)
# C_net < C_tre	# lower is better






# # try optimized with negative adder example
# netboot, tDboot, individualtDs = bootstrapped_data(N; samples=1_000)
# mtreboot = SNaQ.deepcopynetwork(mtre);
# optimizeparameters∇!(netboot, tDboot; maxeval=1000)
# optimizeparameters∇!(mtreboot, tDboot; maxeval=1000)
# H0dsboot = gathermixturedistributions(mtreboot);
# H1dsboot = gathermixturedistributions(netboot);

# C_netboot = CLICstatistic_expandedmodel(H1dsboot, tDboot, gts; verbose=true)	# gt from net: 31049, -0.27
# C_treboot = CLICstatistic_expandedmodel(H0dsboot, tDboot, gts; verbose=true)	# gt from net: 32448, -2.0
# C_netboot < C_treboot

# C_net_bootdata = CLICstatistic_expandedmodel(H1dsboot, tD, gts; verbose=true)
# C_tre_bootdata = CLICstatistic_expandedmodel(H0dsboot, tD, gts; verbose=true)
# C_net_bootdata < C_tre_bootdata

# C_net_bootdata = CLICstatistic_expandedmodel(H1ds, tDboot, gts; verbose=true)
# C_tre_bootdata = CLICstatistic_expandedmodel(H0ds, tDboot, gts; verbose=true)
# C_net_bootdata < C_tre_bootdata



# var1 = variability(H1ds, gts)
# var0 = variability(H0ds, gts)
# hess1 = ∇2logf(H1ds, tD)
# hess0 = ∇2logf(H0ds, tD)
# grad1 = ∇logf(H1ds, tD)
# logf1 = logf(H1ds, tD)
# logf0 = logf(H0ds, tD)
# cw_expandedmodel(var1, hess1, logf1, logf0)
# cwP_expandedmodel(net, var1, hess1, logf1, logf0)
# cLRI_expandedmodel(var1, hess1, grad1, logf1, logf0)
# CLICstatistic_expandedmodel(var1, hess1, logf1)
# CLICstatistic_expandedmodel(var0, hess0, logf0)




####### cw code
function cw_expandedmodel(H1_variability, H1_hessian, H1_logf, H0_logf)
	cwP = 2 * (H1_logf - H0_logf)
	J = H1_variability
	H = .-H1_hessian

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
	pvalue_sim = 10_000;
	for _ = 1:pvalue_sim
		count += sum(ν * randn()^2 for ν in ν_a; init=0.0) >= cwP
	end
	return (test_statistic = cwP, pvalue = count / pvalue_sim, ν = ν_a)
end

####### cwP code
function cwP_expandedmodel(net, H1_variability, H1_hessian, H1_logf, H0_logf)
	cwP = 2 * (H1_logf - H0_logf)
	J = H1_variability
	H = .-H1_hessian
	G = H * inv(J) * H;

	idxobjmap = SNaQ.gatheroptimizationinfo(net)[3];
	keep = 1:length(idxobjmap);
	ψidx = findall(ii -> typeof(idxobjmap[ii]) <: PhyloNetworks.Node, collect(keys(idxobjmap)))
	ψidx = collect(keys(idxobjmap))[ψidx]
	ψidx = [findfirst(ki -> keep[ki] == ψi, eachindex(keep)) for ψi in ψidx]
	H1ψψ = inv(H)[ψidx, ψidx]
	G1ψψ = inv(G)[ψidx, ψidx]
	ν_a = real.(eigen(inv(H1ψψ) * G1ψψ).values)
	count = 0
	pvalue_nsim = 10_000
	for _ = 1:pvalue_nsim
		count += sum(ν * randn()^2 for ν in ν_a; init=0.0) >= cwP
	end
	return (test_statistic = cwP, pvalue = count / pvalue_nsim, ν = ν_a)
end

####### cLRI code
function cLRI_expandedmodel(var1, hess1, grad1, logf1, logf0)
	J = var1
	H = .-hess1	# for some reason we don't make this H negative? I don't know why though.

	cU = grad1;
	G = H * inv(J) * H
	cS = cU' * H * inv(G) * H * cU
	cLR = 2 * (logf1 - logf0)
	cLRI = (cS / (cU' * H * cU)) * cLR;
	return (test_statistic = cLRI, pvalue = ccdf(Chisq(size(H, 1)), cLRI), adjusted_test_statistic = cLRI / size(H, 1))
end

