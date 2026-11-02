
# A flattened form of `gathermixturedistributions(net)` for fast, repeated evaluation of the QT
# log-likelihood and its gradient directly from the optimization parameters `x` (in the order of
# `numbermap`). Equivalent to `faster_logf_∇logf` up to floating point rounding. Within each quartet,
# displayed-tree components with the same density are merged and their inheritance weights summed.

# One distinct component density of a quartet, shared by the displayed trees in `members`
struct QTKernel
	even::Bool
	whichmajor::Int
	t1::Vector{Int}			# parameter indices of the edges summed into t1
	t2::Vector{Int}
	members::Vector{Int}	# indices into `CompiledQT.trees`
end

struct CompiledQT
	npar::Int
	hybidx::Vector{Int}						# parameter index of each hybrid's minor γ
	trees::Vector{Vector{Bool}}				# for each displayed tree, whether it uses each hybrid's major edge
	kernels::Vector{QTKernel}				# all quartets' kernels, contiguous by quartet
	kernelrange::Vector{UnitRange{Int}}		# the kernels of each quartet
	obs::Matrix{Vector{Float64}}			# the observed t-distribution, `tD`
	factored::BitMatrix						# (quartet, Q) where every kernel is ab|cd and minor, see `_factoredQ!`
	sumlogh::Matrix{Float64}				# Σ log h(t) over the observations of factored (quartet, Q)
end

# Every kernel's density for minor Q in an ab|cd quartet is 1/3 exp(-t1-t2) h(t), so the density
# of a quartet whose kernels are all like this factors into a function of the parameters times h(t).
_minorh(t::Float64)::Float64 = 2/3 * fE3(t) + 1/3 * fE32E1(t)

function CompiledQT(qtdists::Vector{QTDistribution}, tD::Matrix{Vector{Float64}})
	length(qtdists) == size(tD, 1) || error("length(qtdists) := $(length(qtdists)) != $(size(tD, 1)) =: size(tD, 1)")
	nmap = qtdists[1].numbermap
	gammas = qtdists[1].gammas
	hybs = length(gammas) == 0 ? Node[] : [H for (H, _) in gammas[1]]
	hybidx = [nmap[H.number][2] for H in hybs]
	trees = length(gammas) == 0 ? [Bool[]] : [[maj for (_, maj) in gtup] for gtup in gammas]
	for (gtup, tree) in zip(gammas, trees)
		[H for (H, _) in gtup] == hybs || error("Displayed trees list their hybrids in different orders.")
	end

	kernels = QTKernel[]
	kernelrange = UnitRange{Int}[]
	for d in qtdists
		length(d.dists) == length(trees) || error("Expected $(length(trees)) displayed trees, found $(length(d.dists)).")
		first = length(kernels) + 1
		keys = Dict{Tuple{Bool, Int, Vector{Int}, Vector{Int}}, Int}()
		for (k, dist) in enumerate(d.dists)
			t1 = [nmap[e][2] for e in dist.t1_edges]
			t2 = [nmap[e][2] for e in dist.t2_edges]
			key = (dist.even, dist.whichmajor, sort(t1), sort(t2))
			if haskey(keys, key)
				push!(kernels[keys[key]].members, k)
			else
				push!(kernels, QTKernel(dist.even, dist.whichmajor, t1, t2, [k]))
				keys[key] = length(kernels)
			end
		end
		push!(kernelrange, first:length(kernels))
	end

	nq = length(qtdists)
	factored = falses(nq, 3)
	sumlogh = zeros(nq, 3)
	for iq in 1:nq, j in 1:3
		ks = kernels[kernelrange[iq]]
		all(u -> u.even && u.whichmajor != j, ks) || continue
		hs = _minorh.(tD[iq, j])
		all(>(0.0), hs) || continue
		factored[iq, j] = true
		sumlogh[iq, j] = sum(log, hs; init=0.0)
	end
	return CompiledQT(length(nmap), hybidx, trees, kernels, kernelrange, tD, factored, sumlogh)
end

# Per-evaluation values, all indexed like `CompiledQT.kernels` except `qll` (by quartet)
struct CompiledQTWorkspace
	p::Vector{Float64}		# probability of each displayed tree
	dp::Matrix{Float64}		# its derivative wrt each hybrid's γ, (tree, hybrid)
	T1::Vector{Float64}
	T2::Vector{Float64}
	W::Vector{Float64}		# summed probability of each kernel's displayed trees
	dW::Matrix{Float64}		# (hybrid, kernel)
	G::Vector{Float64}		# kernel density, and its derivatives wrt t1 and t2, at the current observation
	D1::Vector{Float64}
	D2::Vector{Float64}
	S1::Vector{Float64}		# Σ over observations of D1 / f, D2 / f, and G / f
	S2::Vector{Float64}
	SG::Vector{Float64}
	qll::Vector{Float64}
	coef::Vector{NTuple{8, Float64}}	# see `_kernelcoefs`
end
function CompiledQTWorkspace(c::CompiledQT)
	nk, nh, nt = length(c.kernels), length(c.hybidx), length(c.trees)
	z() = zeros(nk)
	return CompiledQTWorkspace(zeros(nt), zeros(nt, nh), z(), z(), z(), zeros(nh, nk), z(), z(), z(), z(), z(), z(),
		zeros(length(c.kernelrange)), fill(ntuple(_ -> 0.0, 8), nk))
end

# Terms of the kernel densities that only depend on t1 and t2
function _kernelcoefs(t1::Float64, t2::Float64)::NTuple{8, Float64}
	E1, E2, E32 = exp(-t1), exp(-t2), exp(-3t2)
	return (E1, E2, E32, exp(-t1-t2), (1-E1)*(1-E2), (1-E1)*E2, E1*(1-E2), E1*E2)
end

# f_ab_cd, df_ab_cd_dt1 and df_ab_cd_dt2 together, with `fe3` = fE3(t) and `fe32` = fE32E1(t)
@inline function _fused_ab_cd(ismajor::Bool, t::Float64, t1::Float64, t2::Float64, C::NTuple{8, Float64}, fe3::Float64, fe32::Float64)
	_, _, _, E12, a, b, c, d = C
	minor = 1/3 * E12 * (2/3 * fe3 + 1/3 * fe32)
	ismajor || return (minor, -minor, -minor)

	fTv = fT(t, t1, t2)
	fZ1, fZ2 = fZ(t, t1), fZ(t, t2)
	fZE1, fZE2 = fZ2E1(t, t1), fZ2E1(t, t2)
	g = a * fTv + b*2/3 * fZ1 + b*1/3 * fZE1 + c*2/3 * fZ2 + c*1/3 * fZE2 + minor
	d1 = c * fTv + a * dfT_dt1(t, t1, t2) +
		d*2/3 * fZ1 + b*2/3 * dfZ_dt(t, t1) +
		d*1/3 * fZE1 + b*1/3 * dfZ2E1_dt(t, t1) -
		c*2/3 * fZ2 - c*1/3 * fZE2 - minor
	d2 = b * fTv + a * dfT_dt2(t, t1, t2) -
		b*2/3 * fZ1 - b*1/3 * fZE1 +
		d*2/3 * fZ2 + c*2/3 * dfZ_dt(t, t2) +
		d*1/3 * fZE2 + c*1/3 * dfZ2E1_dt(t, t2) - minor
	return (g, d1, d2)
end

# f_ab_c_d, df_ab_c_d_dt1 and df_ab_c_d_dt2 together
@inline function _fused_ab_c_d(ismajor::Bool, t::Float64, t1::Float64, t2::Float64, C::NTuple{8, Float64}, fe3::Float64, fe32::Float64)
	E1, E2, E32, _, a, b, _, _ = C
	k2 = 3/2 * (E2 - E32)			# its derivative wrt t2 is 3/2 (3 E32 - E2)
	k3 = 1 - 3/2*E2 + 1/2*E32		# its derivative wrt t2 is k2
	fZr, fZr2, fT31 = fZrooted(t, t2), fZrooted2E1(t, t2), fT_3to1(t, t2)
	E3part = 2/3 * fe3 + 1/3 * fe32
	Zrpart = 2/3 * fZr + 1/3 * fZr2
	minor = 1/3 * E1 * (E32 * E3part + k2 * Zrpart + k3 * fT31)
	dminor2 = 1/3 * E1 * (-3 * E32 * E3part + 3/2 * (3 * E32 - E2) * Zrpart +
		k2 * (2/3 * dfZrooted_dt2(t, t2) + 1/3 * dfZrooted2E1_dt2(t, t2)) + k3 * dfT_3to1_dt2(t, t2) + k2 * fT31)
	ismajor || return (minor, -minor, dminor2)

	fAv, fZp, fZEp = fA(t, t1, t2), fZplust2(t, t1, t2), fZ2E1plust2(t, t1, t2)
	g = a * fAv + b*2/3 * fZp + b*1/3 * fZEp + minor
	d1 = a * dfA_dt1(t, t1, t2) + E1*(1-E2) * fAv +
		b*2/3 * dfZplust2_dt1(t, t1, t2) + E1*E2*2/3 * fZp +
		b*1/3 * dfZ2E1plust2_dt1(t, t1, t2) + E1*E2*1/3 * fZEp - minor
	d2 = a * dfA_dt2(t, t1, t2) + b * fAv +
		b*2/3 * dfZplust2_dt2(t, t1, t2) - b*2/3 * fZp +
		b*1/3 * dfZ2E1plust2_dt2(t, t1, t2) - b*1/3 * fZEp + dminor2
	return (g, d1, d2)
end

function _setparams!(ws::CompiledQTWorkspace, c::CompiledQT, x::AbstractVector{Float64})
	nh = length(c.hybidx)
	for (k, tree) in enumerate(c.trees)
		p = 1.0
		for h in 1:nh
			p *= tree[h] ? 1.0 - x[c.hybidx[h]] : x[c.hybidx[h]]
		end
		ws.p[k] = p
		for h in 1:nh
			dp = 1.0
			for h2 in 1:nh
				dp *= h2 == h ? (tree[h2] ? -1.0 : 1.0) : (tree[h2] ? 1.0 - x[c.hybidx[h2]] : x[c.hybidx[h2]])
			end
			ws.dp[k, h] = dp
		end
	end
	for (u, kern) in enumerate(c.kernels)
		s1 = 0.0
		for i in kern.t1 s1 += x[i] end
		s2 = 0.0
		for i in kern.t2 s2 += x[i] end
		ws.T1[u], ws.T2[u] = s1, s2
		ws.coef[u] = _kernelcoefs(s1, s2)
		w = 0.0
		for k in kern.members w += ws.p[k] end
		ws.W[u] = w
		for h in 1:nh
			dw = 0.0
			for k in kern.members dw += ws.dp[k, h] end
			ws.dW[h, u] = dw
		end
	end
end

# Log-likelihood of quartet `iq`, with its kernels' sums S1, S2 and SG
function _quartetloglik!(ws::CompiledQTWorkspace, c::CompiledQT, iq::Int)
	ks = c.kernelrange[iq]
	LL = 0.0
	for u in ks
		ws.S1[u] = ws.S2[u] = ws.SG[u] = 0.0
	end
	for j in 1:3
		ts = c.obs[iq, j]
		isempty(ts) && continue
		if c.factored[iq, j]
			C = 0.0
			for u in ks C += ws.W[u] * (1/3 * exp(-ws.T1[u] - ws.T2[u])) end
			if C > 0.0
				n = length(ts)
				LL += n * log(C) + c.sumlogh[iq, j]
				for u in ks
					a = n * (1/3 * exp(-ws.T1[u] - ws.T2[u])) / C
					ws.S1[u] -= a
					ws.S2[u] -= a
					ws.SG[u] += a
				end
				continue
			end
		end
		for t in ts
			fe3, fe32 = fE3(t), fE32E1(t)
			fval = 0.0
			for u in ks
				kern = c.kernels[u]
				ismajor = j == kern.whichmajor
				g, d1, d2 = kern.even ?
					_fused_ab_cd(ismajor, t, ws.T1[u], ws.T2[u], ws.coef[u], fe3, fe32) :
					_fused_ab_c_d(ismajor, t, ws.T1[u], ws.T2[u], ws.coef[u], fe3, fe32)
				ws.G[u] = g
				ws.D1[u] = isempty(kern.t1) ? 0.0 : d1
				ws.D2[u] = isempty(kern.t2) ? 0.0 : d2
				fval += ws.W[u] * g
			end
			fval = max(0.0, fval)
			LL += fval <= 0.0 ? 0.0 : log(fval)
			for u in ks
				ws.S1[u] += ws.D1[u] / fval
				ws.S2[u] += ws.D2[u] / fval
				ws.SG[u] += ws.G[u] / fval
			end
		end
	end
	ws.qll[iq] = LL
end

"""
The QT log-likelihood at parameters `x`, with its gradient written to `grad`. Quartets are spread
over threads; the result doesn't depend on the number of threads.
"""
function compiled_logf_∇logf!(grad::AbstractVector{Float64}, ws::CompiledQTWorkspace, c::CompiledQT, x::AbstractVector{Float64})::Float64
	_setparams!(ws, c, x)
	nq = length(c.kernelrange)
	nt = Threads.nthreads()
	if nt == 1 || nq < 2
		for iq in 1:nq _quartetloglik!(ws, c, iq) end
	else
		# Tasks rather than `@threads`, which would conflict with `@threads :static` in a concurrent T fit
		tasks = [Threads.@spawn(for iq in r _quartetloglik!(ws, c, iq) end) for r in Iterators.partition(1:nq, cld(nq, nt))]
		foreach(wait, tasks)
	end

	fill!(grad, 0.0)
	nh = length(c.hybidx)
	for (u, kern) in enumerate(c.kernels)
		for i in kern.t1 grad[i] += ws.W[u] * ws.S1[u] end
		for i in kern.t2 grad[i] += ws.W[u] * ws.S2[u] end
		for h in 1:nh grad[c.hybidx[h]] += ws.dW[h, u] * ws.SG[u] end
	end
	return sum(ws.qll)
end
