#=
The in-place smoothed derivative functions (`smooth_df!`, `smooth_d2f!`, ...) must return values
identical to the allocating functions, regardless of what their `SmoothWorkspace` held before.
=#

import PhyloCLRT: SmoothWorkspace, smooth_f, smooth_df, smooth_df!, smooth_dlogf, smooth_dlogf!, smooth_d2f, smooth_d2f!,
	smooth_∇logf, smooth_∇logf!, smooth_∇2logf, smooth_∇2logf!

identical(a::AbstractArray, b::AbstractArray) = size(a) == size(b) && all(x -> x[1] === x[2] || (isnan(x[1]) && isnan(x[2])), zip(a, b))
dirty!(ws::SmoothWorkspace) = foreach(a -> fill!(a, NaN), (ws.grad, ws.graddist, ws.gradsum, ws.hess, ws.hessdist, ws.hesssum))

@testset "in-place smoothed derivatives, $nhyb hybrid(s)" for nhyb in (0, 1, 2)
	Random.seed!(100 + nhyb)
	net = generate_network(6, nhyb, 1.0, 0.3)
	for E in net.edge E.length = getchild(E).leaf ? -1.0 : 0.2 + rand() end
	ds = gather_mixture_distributions(net)
	ws = SmoothWorkspace(ds[1])
	rng = Random.Xoshiro(nhyb)

	for d in ds, j = 1:3, eps in (1e-4, 0.01, 0.1)
		t = 3rand(rng)
		mdm = MyDistMarginalized(d)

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
		@test identical(smooth_∇logf!(ws, mdm, t, eps), sumdfs / smooth_f(mdm, t, eps))

		dirty!(ws)
		sumd2fs = smooth_d2f(d, 1, t, eps) + smooth_d2f(d, 2, t, eps) + smooth_d2f(d, 3, t, eps)
		g = sumdfs / smooth_f(mdm, t, eps)
		@test identical(smooth_∇2logf!(ws, mdm, t, eps), sumd2fs ./ smooth_f(mdm, t, eps) .- g * g')
		@test identical(smooth_∇2logf(mdm, t, eps), sumd2fs ./ smooth_f(mdm, t, eps) .- g * g')
		@test identical(smooth_∇logf(mdm, t, eps), g)
	end

	d = ds[1]
	mdm = MyDistMarginalized(d)
	smooth_df!(ws.grad, ws.graddist, d, 1, 0.7, 0.01)
	smooth_d2f!(ws, d, 1, 0.7, 0.01)
	smooth_∇2logf!(ws, mdm, 0.7, 0.01)
	@test (@allocated smooth_df!(ws.grad, ws.graddist, d, 1, 0.7, 0.01)) == 0
	@test (@allocated smooth_dlogf!(ws.grad, ws.graddist, d, 1, 0.7, 0.01)) == 0
	@test (@allocated smooth_d2f!(ws, d, 1, 0.7, 0.01)) == 0
	@test (@allocated smooth_∇logf!(ws, mdm, 0.7, 0.01)) == 0
	@test (@allocated smooth_∇2logf!(ws, mdm, 0.7, 0.01)) == 0
end
