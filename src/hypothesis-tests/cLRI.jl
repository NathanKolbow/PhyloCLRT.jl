# https://arxiv.org/pdf/1403.7093

function cLRI(tdat::TestData)
    # Rank-revealing QR on H1's J to find the numerically full-rank subspace
    J1 = tdat.H1.J
    keep1 = qr(J1', Val(true)).p[1:rank(J1)]
    J1_red = J1[keep1, keep1]
    H1_red = tdat.H1.H[keep1, keep1]

    # Map ψ-indices (hybrid γ) from the original parameter space to the reduced space
    idxobjmap = SNaQ.gatheroptimizationinfo(tdat.H1.topology)[3]
    ψidx_orig = collect(keys(idxobjmap))[
        findall(ii -> typeof(idxobjmap[ii]) <: PhyloNetworks.Node, collect(keys(idxobjmap)))
    ]
    # Positions in keep1 that correspond to a ψ parameter
    ψidx_red = Int[findfirst(==(idx), keep1) for idx in ψidx_orig if idx ∈ keep1]
    isempty(ψidx_red) && return (test_statistic = 0.0, pvalue = 1.0, adjusted_test_statistic = 0.0)

    G1_red = H1_red * inv(J1_red) * H1_red
    H1ψψ   = inv(H1_red)[ψidx_red, ψidx_red]
	G1ψψ   = inv(G1_red)[ψidx_red, ψidx_red]
	
	# Compute the score function
	cU = SNaQ.computegradient(tdat.H1.topology, tdat.oCFs, 0.0);
	cUψψ = cU[ψidx_red]

	cS = cUψψ' * H1ψψ * inv(G1ψψ) * H1ψψ * cUψψ
	cLR = 2 * (tdat.H1.loss - tdat.H0.loss)
	cLRI = (cS / (cUψψ' * H1ψψ * cUψψ) * cLR)[1,1]
	
	return (test_statistic = cLRI, pvalue = ccdf(Chisq(length(ψidx_red)), cLRI), adjusted_test_statistic = cLRI / length(ψidx_red))
end

function cLR(tdat::TestData; pvalue_nsim::Int64=100_000)::Float64
	H = tdat.H1.H
	J = tdat.H1.J
	
	# Fix singularity issues
    F = qr(H, ColumnNorm())
    r = rank(H)
    keep = sort(F.p[1:r])
	J = J[keep, keep]
	H = H[keep, keep]

	G = inv(H) * J * inv(H)
	ω = real.(eigen(H * inv(G)).values)
	cLR = 2*(tdat.H1.loss - tdat.H0.loss)
	
	c1 = Chisq(1);
	count = 0
	for _ = 1:pvalue_nsim
		count += sum(rand(c1, length(ω)) .* ω) >= cLR
    end
	return count / pvalue_nsim
end

function cLR1(tdat::TestData)::Float64
	H = tdat.H1.H
	J = tdat.H1.J
	
	# Fix singularity issues
    F = qr(H, ColumnNorm())
    r = rank(H)
    keep = sort(F.p[1:r])
	J = J[keep, keep]
	H = H[keep, keep]

	G = inv(H) * J * inv(H)
	ω = real.(eigen(H * inv(G)).values)
	ωbar = sum(ω) / length(ω)
	cLR1 = 2*(tdat.H1.loss - tdat.H0.loss) / ωbar
	return ccdf(Chisq(length(ω)), cLR1)
end

function cLR2(tdat::TestData)::Float64
	H = tdat.H1.H
	J = tdat.H1.J
	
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
	cLR2 = 2*(tdat.H1.loss - tdat.H0.loss) / κ
	return ccdf(Chisq(ν), cLR2)
end
