
function simpleCLICbootstrap(N0::HybridNetwork, N1::HybridNetwork, gts; B=100, Bgts=length(gts))
	B_CLICnet = zeros(B);
	B_CLICtre = zeros(B);
	for iB = 1:B
		#bootgts = sample(gts, Bgts, replace=true)
		bootgts = simulatecoalescent(N0, Bgts, 1);
		boottD = t_distribution(bootgts)

		bootnet = SNaQ.deepcopynetwork(N1)
		boottre = SNaQ.deepcopynetwork(N0)

		H1ds = gather_mixture_distributions(bootnet)
		H0ds = gather_mixture_distributions(boottre)

		B_CLICnet[iB] = CLICstatistic_expandedmodel(H1ds, boottD, bootgts)
		B_CLICtre[iB] = CLICstatistic_expandedmodel(H0ds, boottD, bootgts)
	end

	tD = t_distribution(gts);
	CLICnet = CLICstatistic_expandedmodel(gather_mixture_distributions(N1), tD, gts)
	CLICtre = CLICstatistic_expandedmodel(gather_mixture_distributions(N0), tD, gts)
	pval = mean(B_CLICnet .- B_CLICtre .<= CLICnet - CLICtre)

	return B_CLICtre, B_CLICnet, pval
end
