

function bootstraptest(tdat::TestData; B::Int64=1_000, teststatfunc::Function=(td)->cLRI(td).adjusted_test_statistic, verbose::Bool=false)
	SNaQ.fitnumericalparameters!(tdat.H0.topology, tdat.oCFs)
	tobs = teststatfunc(tdat)

	H0copy = SNaQ.deepcopynetwork(tdat.H0.topology);
	H0eqns = SNaQ.findquartetequations(H0copy)[1];

	rootedH0 = SNaQ.deepcopynetwork(tdat.H0.topology);
	rootonedge!(rootedH0, getroot(rootedH0).edge[1])

	H1copy = SNaQ.deepcopynetwork(tdat.H1.topology)
	SNaQ.semidirectnetwork!(H1copy)
	H1eqns = SNaQ.findquartetequations(H1copy)[1];
	H1γs = [getparentedgeminor(H) for H in H1copy.hybrid];

	tB = zeros(B) .- Inf
	flip = falses(B);
	for i = 1:B
		try
			verbose && print("\rRunning bootstrap #$(i) / $(B)...  ")
			gts = simulatecoalescent(rootedH0, tdat.ngt, 1);
			Q = gts2CFs(gts);

			# Re-construct H1
			# LL = SNaQ.computeloss(H1eqns, SNaQ.gatherparams(H1copy), Q);
			# LL = SNaQ.fitnumericalparameters!(H1copy, H1eqns, Q; maxeval=Int(1e8));
			LL = SNaQ.optimize_bls_staticγ!(H1copy, H1eqns, Q; maxeval=Int(1e8));
			hdat1_boot = HypothesisData(H1copy, zeros(0, 0), LL, compute_Jacobian(H1copy, H1eqns, gts; preopt=false), computeHessian(H1copy, H1eqns, Q), Float64[])

			# Re-construct H0
			LL = SNaQ.fitnumericalparameters!(H0copy, H0eqns, Q; maxeval=Int(1e8))
			# LL = SNaQ.computeloss(H0eqns, SNaQ.gatherparams(H0copy), Q);
			hdat0_boot = HypothesisData(H0copy, zeros(0, 0), LL, compute_Jacobian(H0copy, H0eqns, gts; preopt=false), computeHessian(H0copy, H0eqns, Q), Float64[])

			tdat_boot = TestData(hdat0_boot, hdat1_boot, -1, Q, [writenewick(gt) for gt in gts], tdat.ngt)
			tB[i] = teststatfunc(tdat_boot)
			flip[i] = SNaQscore(H0copy) >= SNaQscore(H1copy)
		catch e
			rethrow(e)
			if typeof(e) <: InterruptException rethrow(e) end
		end
	end
	
	igood = findall(tB .!= -Inf .&& tB .!= 0.0)
	flip[igood] .= false
	if verbose
		println("""
		done.
		
		$(length(igood)) / $(B) bootstrap runs completed successfully.
		t_obs = $(tobs)
		mean(tB) = $(mean(tB))
		p-value: $(mean(tobs .<= tB[igood]))
		$(sum(flip[igood])) results have better H0 LL than H1 LL ($(sum(flip[igood] .&& tB[igood] .< tobs)) / $B would flip)
		""")
	end

	return mean(flip .|| abs(tobs) .<= tB[igood])
end
