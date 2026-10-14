#=
The in-place derivative functions (`df!`, `smooth_df!`, `smooth_d2f!`, ...) must return values
identical to the allocating functions, regardless of what their buffers held before.
=#

import PhyloCLRT: SmoothWorkspace, smooth_f, smooth_df, smooth_df!, smooth_dlogf, smooth_dlogf!, smooth_d2f, smooth_d2f!,
	smooth∇logf, smooth_∇logf!, smooth_∇2logf, smooth_∇2logf!, threaded_workspaces, df, df!

identical(a::AbstractArray, b::AbstractArray) = size(a) == size(b) && all(x -> x[1] === x[2] || (isnan(x[1]) && isnan(x[2])), zip(a, b))
dirty!(ws::SmoothWorkspace) = foreach(a -> fill!(a, NaN), (ws.grad, ws.graddist, ws.gradsum, ws.hess, ws.hessdist, ws.hesssum))

@testset "in-place smoothed derivatives, $nhyb hybrid(s)" for nhyb in (0, 1, 2)
	Random.seed!(100 + nhyb)
	net = generate_network(6, nhyb, 1.0, 0.3)
	for E in net.edge E.length = getchild(E).leaf ? -1.0 : 0.2 + rand() end
	ds = gathermixturedistributions(net)
	ws = SmoothWorkspace(ds[1])
	rng = Random.Xoshiro(nhyb)

	for d in ds, j = 1:3, eps in (1e-4, 0.01, 0.1)
		t = 3rand(rng)
		tdist = TDistribution(d)

		dirty!(ws)
		@test identical(smooth_df!(ws.grad, ws.graddist, d, j, t, eps), smooth_df(d, j, t, eps))
		dirty!(ws)
		@test identical(smooth_dlogf!(ws.grad, ws.graddist, d, j, t, eps), smooth_dlogf(d, j, t, eps))
		dirty!(ws)
		@test identical(smooth_d2f!(ws, d, j, t, eps), smooth_d2f(d, j, t, eps))

		dirty!(ws)
		fval = smooth_f(d, j, t, eps)
		g = smooth_dlogf!(ws.grad, ws.graddist, d, j, t, eps)
		H = smooth_d2f!(ws, d, j, t, eps)
		@test identical(H ./ fval .- g .* g', smooth_d2f(d, j, t, eps) ./ fval .- smooth_dlogf(d, j, t, eps) * smooth_dlogf(d, j, t, eps)')

		dirty!(ws)
		sumdfs = smooth_df(d, 1, t, eps) + smooth_df(d, 2, t, eps) + smooth_df(d, 3, t, eps)
		@test identical(smooth_∇logf!(ws, tdist, t, eps), sumdfs / smooth_f(tdist, t, eps))

		dirty!(ws)
		sumd2fs = smooth_d2f(d, 1, t, eps) + smooth_d2f(d, 2, t, eps) + smooth_d2f(d, 3, t, eps)
		g = sumdfs / smooth_f(tdist, t, eps)
		@test identical(smooth_∇2logf!(ws, tdist, t, eps), sumd2fs ./ smooth_f(tdist, t, eps) .- g * g')
		@test identical(smooth_∇2logf(tdist, t, eps), sumd2fs ./ smooth_f(tdist, t, eps) .- g * g')
		@test identical(smooth∇logf(tdist, t, eps), g)
	end

	d = ds[1]
	tdist = TDistribution(d)
	smooth_df!(ws.grad, ws.graddist, d, 1, 0.7, 0.01)
	smooth_d2f!(ws, d, 1, 0.7, 0.01)
	smooth_∇2logf!(ws, tdist, 0.7, 0.01)
	@test (@allocated smooth_df!(ws.grad, ws.graddist, d, 1, 0.7, 0.01)) == 0
	@test (@allocated smooth_dlogf!(ws.grad, ws.graddist, d, 1, 0.7, 0.01)) == 0
	@test (@allocated smooth_d2f!(ws, d, 1, 0.7, 0.01)) == 0
	@test (@allocated smooth_∇logf!(ws, tdist, 0.7, 0.01)) == 0
	@test (@allocated smooth_∇2logf!(ws, tdist, 0.7, 0.01)) == 0
end

@testset "in-place unsmoothed derivatives, $nhyb hybrid(s)" for nhyb in (0, 1, 2)
	Random.seed!(200 + nhyb)
	net = generate_network(6, nhyb, 1.0, 0.3)
	for E in net.edge E.length = getchild(E).leaf ? -1.0 : 0.2 + rand() end
	ds = gathermixturedistributions(net)
	npar = length(ds[1].numbermap)
	grad = fill(NaN, npar)
	graddist = fill(NaN, npar)
	for d in ds, j = 1:3, t in (0.1, 0.8, 2.5)
		fill!(grad, NaN); fill!(graddist, NaN)
		@test identical(df!(grad, graddist, d, j, t), df(d, j, t))
	end
	df!(grad, graddist, ds[1], 1, 0.7)
	@test (@allocated df!(grad, graddist, ds[1], 1, 0.7)) == 0
end

@testset "marginal Hessian accumulation, $nhyb hybrid(s)" for nhyb in (0, 1)
	Random.seed!(300 + nhyb)
	net = generate_network(6, nhyb, 1.0, 0.3)
	for E in net.edge E.length = getchild(E).leaf ? -1.0 : 0.2 + rand() end
	tdist = TDistribution(gathermixturedistributions(net)[1])
	npar = length(tdist.qtdist.numbermap)
	ts = 3 .* rand(Random.Xoshiro(nhyb), 40)

	∇2LL = zeros(Threads.maxthreadid(), npar, npar)
	Threads.@threads :static for t in ts
		∇2LL[Threads.threadid(), :, :] .+= smooth_∇2logf(tdist, t, 0.01)
	end
	original = Matrix{Float64}(∇2LL[1, :, :])
	for i = 2:Threads.maxthreadid()
		original .+= ∇2LL[i, :, :]
	end

	@test identical(smooth_∇2logf(tdist, ts, 0.01), original)
	@test identical(smooth_∇2logf(tdist, view(reshape(ts, 1, :), 1, :), 0.01, threaded_workspaces(tdist)), original)
end
