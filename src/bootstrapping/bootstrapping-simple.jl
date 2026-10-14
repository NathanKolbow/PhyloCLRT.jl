
function simpleCLICbootstrap(N0::HybridNetwork, N1::HybridNetwork, gts; B=100, Bgts=length(gts))
	B_CLICnet = zeros(B);
	B_CLICtre = zeros(B);
	for iB = 1:B
		#bootgts = sample(gts, Bgts, replace=true)
		bootgts = simulatecoalescent(N0, Bgts, 1);
		boottD = observedtdistribution(bootgts)

		bootnet = SNaQ.deepcopynetwork(N1)
		boottre = SNaQ.deepcopynetwork(N0)

		H1ds = gathermixturedistributions(bootnet)
		H0ds = gathermixturedistributions(boottre)

		B_CLICnet[iB] = CLICstatistic_expandedmodel(H1ds, boottD, bootgts)
		B_CLICtre[iB] = CLICstatistic_expandedmodel(H0ds, boottD, bootgts)
	end

	tD = observedtdistribution(gts);
	CLICnet = CLICstatistic_expandedmodel(gathermixturedistributions(N1), tD, gts)
	CLICtre = CLICstatistic_expandedmodel(gathermixturedistributions(N0), tD, gts)
	pval = mean(B_CLICnet .- B_CLICtre .<= CLICnet - CLICtre)

	return B_CLICtre, B_CLICnet, pval
end
