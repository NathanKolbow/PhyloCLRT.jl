# Tests for the closed-form densities, their derivatives, second derivatives, and CDFs
# in `src/model_expansion/formulas/{densities,first_derivatives,second_derivatives,density_integrals}.jl`.
#
# These functions are internal (not exported), so they're accessed as `PhyloCLRT.fname`.
# Rather than hand-deriving each formula, every derivative/second-derivative is checked
# against a central finite difference of the function one level down (density -> first
# derivative -> second derivative -> ... and cdf -> density), and every cdf is checked
# against a numerical (trapezoidal) integral of its density. Sample points are drawn away
# from the piecewise "knots" (e.g. t == t1, t == t1+t2) since the functions are only
# piecewise-smooth and finite differences are meaningless exactly at a kink.

import PhyloCLRT

Random.seed!(20240601)

# --- sampling helpers -------------------------------------------------------

"""Draw x in [lo, hi] such that |x - a| > gap for every a in `avoid`."""
function rand_gap(lo::Float64, hi::Float64, avoid::Vector{Float64}, gap::Float64)
	for _ = 1:10_000
		x = lo + rand() * (hi - lo)
		all(a -> abs(x - a) > gap, avoid) && return x
	end
	error("could not find a point respecting all gaps")
end

"""
Sample `n` triples (t, t1, t2) away from the knots t1, t2, t1+t2, min(t1,t2), max(t1,t2)
(and away from t1 == t2), suitable for testing any of the 3-argument (t, t1, t2) densities.
"""
function sample_t_t1_t2(n::Int; tmax=3.0, gap=0.05)
	out = Tuple{Float64,Float64,Float64}[]
	while length(out) < n
		t1 = rand_gap(0.2, tmax, Float64[], gap)
		t2 = rand_gap(0.2, tmax, [t1], gap)
		t = rand_gap(0.05, 2tmax, [t1, t2, t1 + t2, min(t1, t2), max(t1, t2)], gap)
		push!(out, (t, t1, t2))
	end
	return out
end

"""Sample `n` pairs (x, t) away from the knot x == t, for the 2-argument densities."""
function sample_x_t(n::Int; tmax=3.0, gap=0.05)
	out = Tuple{Float64,Float64}[]
	while length(out) < n
		t = rand_gap(0.2, tmax, Float64[], gap)
		x = rand_gap(0.05, 2tmax, [t], gap)
		push!(out, (x, t))
	end
	return out
end

const TRIPLES = sample_t_t1_t2(15)
const PAIRS = sample_x_t(15)

fd(f, x; h=1e-6) = (f(x + h) - f(x - h)) / (2h)

function trapz(f, a::Float64, b::Float64; n=4000)
	b <= a && return 0.0
	xs = range(a, b, length=n)
	ys = f.(xs)
	h = (b - a) / (n - 1)
	return h * (sum(ys) - (ys[1] + ys[end]) / 2)
end

# --- generic checkers --------------------------------------------------------

"""Check `dfun(t,t1,t2) ≈ d/dt1 basefun(t,t1,t2)` and `≈ d/dt2` over `TRIPLES`."""
function check_t1t2_derivs(basefun, dt1fun, dt2fun; samples=TRIPLES, rtol=1e-3, atol=1e-5)
	for (t, t1, t2) in samples
		@test dt1fun(t, t1, t2) ≈ fd(x -> basefun(t, x, t2), t1) rtol = rtol atol = atol
		@test dt2fun(t, t1, t2) ≈ fd(x -> basefun(t, t1, x), t2) rtol = rtol atol = atol
	end
end

"""Same as above, but for functions taking a leading `ismajor::Bool`."""
function check_t1t2_derivs_ismajor(basefun, dt1fun, dt2fun; samples=TRIPLES, rtol=1e-3, atol=1e-5)
	for ismajor in (true, false), (t, t1, t2) in samples
		@test dt1fun(ismajor, t, t1, t2) ≈ fd(x -> basefun(ismajor, t, x, t2), t1) rtol = rtol atol = atol
		@test dt2fun(ismajor, t, t1, t2) ≈ fd(x -> basefun(ismajor, t, t1, x), t2) rtol = rtol atol = atol
	end
end

"""Check `dfun(x,t) ≈ d/dt basefun(x,t)` over `PAIRS` (derivative wrt the 2nd argument)."""
function check_t_deriv(basefun, dtfun; samples=PAIRS, rtol=1e-3, atol=1e-5)
	for (x, t) in samples
		@test dtfun(x, t) ≈ fd(y -> basefun(x, y), t) rtol = rtol atol = atol
	end
end

@testset "fT and derivatives" begin
	check_t1t2_derivs(PhyloCLRT.fT, PhyloCLRT.dfT_dt1, PhyloCLRT.dfT_dt2)
	for (t, t1, t2) in TRIPLES
		@test PhyloCLRT.d2fT_dt1dt1(t, t1, t2) ≈ fd(x -> PhyloCLRT.dfT_dt1(t, x, t2), t1) rtol = 1e-3 atol = 1e-5
		@test PhyloCLRT.d2fT_dt2dt2(t, t1, t2) ≈ fd(x -> PhyloCLRT.dfT_dt2(t, t1, x), t2) rtol = 1e-3 atol = 1e-5
		@test PhyloCLRT.d2fT_dt1dt2(t, t1, t2) ≈ fd(x -> PhyloCLRT.dfT_dt1(t, t1, x), t2) rtol = 1e-3 atol = 1e-5
		@test PhyloCLRT.d2fT_dt2dt1(t, t1, t2) ≈ PhyloCLRT.d2fT_dt1dt2(t, t1, t2)
	end
	@testset "edge cases" begin
		@test PhyloCLRT.fT(1.0, 0.0, 1.0) == 0.0   # t1 == 0: can't coalesce in time 0
		@test PhyloCLRT.fT(1.0, 1.0, 0.0) == 0.0
		@test PhyloCLRT.fT(-1.0, 1.0, 1.0) == 0.0  # t < 0
		@test PhyloCLRT.fT(0.0, 1.0, 1.0) >= 0.0
		@test isfinite(PhyloCLRT.fT(100.0, 1.0, 1.0))
		@test PhyloCLRT.fT(100.0, 1.0, 1.0) >= 0.0
		@test PhyloCLRT.fT(1.0, 2.0, 2.0) >= 0.0   # t1 == t2 (m == M knot)
	end
end

@testset "fZ, fZ2E1 and derivatives" begin
	check_t_deriv(PhyloCLRT.fZ, PhyloCLRT.dfZ_dt)
	check_t_deriv(PhyloCLRT.fZ2E1, PhyloCLRT.dfZ2E1_dt)
	for (z, t) in PAIRS
		@test PhyloCLRT.d2fZ_dtdt(z, t) ≈ fd(s -> PhyloCLRT.dfZ_dt(z, s), t) rtol = 1e-3 atol = 1e-5
		@test PhyloCLRT.d2fZ2E1_dtdt(z, t) ≈ fd(s -> PhyloCLRT.dfZ2E1_dt(z, s), t) rtol = 1e-3 atol = 1e-5
	end
	@testset "edge cases" begin
		@test PhyloCLRT.fZ(-1.0, 1.0) == 0.0
		@test PhyloCLRT.fZ(1.0, 0.0) == 0.0
		@test PhyloCLRT.fZ2E1(-1.0, 1.0) == 0.0
		@test PhyloCLRT.fZ2E1(1.0, 0.0) == 0.0
		@test isfinite(PhyloCLRT.fZ(50.0, 1.0))
		@test isfinite(PhyloCLRT.fZ2E1(50.0, 1.0))
	end
end

@testset "fT_3to1 and derivative" begin
	check_t_deriv(PhyloCLRT.fT_3to1, PhyloCLRT.dfT_3to1_dt2)
	for (t, t2) in PAIRS
		@test PhyloCLRT.d2fT3to1_dtdt(t, t2) ≈ fd(s -> PhyloCLRT.dfT_3to1_dt2(t, s), t2) rtol = 1e-3 atol = 1e-5
	end
	@testset "edge cases" begin
		@test PhyloCLRT.fT_3to1(-1.0, 1.0) == 0.0
		@test PhyloCLRT.fT_3to1(2.0, 1.0) == 0.0   # t > t2
		@test PhyloCLRT.fT_3to1(1.0, 0.0) == 0.0
	end
end

@testset "fZplust2, fZ2E1plust2 and derivatives" begin
	check_t1t2_derivs(PhyloCLRT.fZplust2, PhyloCLRT.dfZplust2_dt1, PhyloCLRT.dfZplust2_dt2)
	check_t1t2_derivs(PhyloCLRT.fZ2E1plust2, PhyloCLRT.dfZ2E1plust2_dt1, PhyloCLRT.dfZ2E1plust2_dt2)
	for (t, t1, t2) in TRIPLES
		@test PhyloCLRT.d2fZplust2_dt1dt1(t, t1, t2) ≈ fd(x -> PhyloCLRT.dfZplust2_dt1(t, x, t2), t1) rtol = 1e-3 atol = 1e-5
		@test PhyloCLRT.d2fZplust2_dt2dt2(t, t1, t2) ≈ fd(x -> PhyloCLRT.dfZplust2_dt2(t, t1, x), t2) rtol = 1e-3 atol = 1e-5
		@test PhyloCLRT.d2fZplust2_dt1dt2(t, t1, t2) ≈ fd(x -> PhyloCLRT.dfZplust2_dt1(t, t1, x), t2) rtol = 1e-3 atol = 1e-5
		@test PhyloCLRT.d2fZplust2_dt2dt1(t, t1, t2) ≈ PhyloCLRT.d2fZplust2_dt1dt2(t, t1, t2)

		@test PhyloCLRT.d2fZ2E1plust2_dt1dt1(t, t1, t2) ≈ fd(x -> PhyloCLRT.dfZ2E1plust2_dt1(t, x, t2), t1) rtol = 1e-3 atol = 1e-5
		@test PhyloCLRT.d2fZ2E1plust2_dt2dt2(t, t1, t2) ≈ fd(x -> PhyloCLRT.dfZ2E1plust2_dt2(t, t1, x), t2) rtol = 1e-3 atol = 1e-5
		@test PhyloCLRT.d2fZ2E1plust2_dt1dt2(t, t1, t2) ≈ fd(x -> PhyloCLRT.dfZ2E1plust2_dt1(t, t1, x), t2) rtol = 1e-3 atol = 1e-5
		@test PhyloCLRT.d2fZ2E1plust2_dt2dt1(t, t1, t2) ≈ PhyloCLRT.d2fZ2E1plust2_dt1dt2(t, t1, t2)
	end
	@testset "edge cases" begin
		@test PhyloCLRT.fZplust2(1.0, 0.0, 1.0) == 0.0
		@test PhyloCLRT.fZplust2(0.5, 1.0, 1.0) == 0.0  # z < t2: below the shifted support
		@test PhyloCLRT.fZ2E1plust2(1.0, 0.0, 1.0) == 0.0
		@test PhyloCLRT.fZ2E1plust2(0.5, 1.0, 1.0) == 0.0
	end
end

@testset "fZrooted, fZrooted2E1 and derivatives" begin
	check_t_deriv(PhyloCLRT.fZrooted, PhyloCLRT.dfZrooted_dt2)
	check_t_deriv(PhyloCLRT.fZrooted2E1, PhyloCLRT.dfZrooted2E1_dt2)
	for (z, t2) in PAIRS
		@test PhyloCLRT.d2fZrooted_dtdt(z, t2) ≈ fd(s -> PhyloCLRT.dfZrooted_dt2(z, s), t2) rtol = 1e-3 atol = 1e-5
		@test PhyloCLRT.d2fZrooted2E1_dtdt(z, t2) ≈ fd(s -> PhyloCLRT.dfZrooted2E1_dt2(z, s), t2) rtol = 1e-3 atol = 1e-5
	end
	@testset "edge cases" begin
		@test PhyloCLRT.fZrooted(-1.0, 1.0) == 0.0
		@test PhyloCLRT.fZrooted(1.0, 0.0) == 0.0
		@test PhyloCLRT.fZrooted2E1(-1.0, 1.0) == 0.0
		@test PhyloCLRT.fZrooted2E1(1.0, 0.0) == 0.0
	end
end

@testset "fA and derivatives" begin
	check_t1t2_derivs(PhyloCLRT.fA, PhyloCLRT.dfA_dt1, PhyloCLRT.dfA_dt2)
	for (t, t1, t2) in TRIPLES
		@test PhyloCLRT.d2fA_dt1dt1(t, t1, t2) ≈ fd(x -> PhyloCLRT.dfA_dt1(t, x, t2), t1) rtol = 1e-3 atol = 1e-5
		@test PhyloCLRT.d2fA_dt2dt2(t, t1, t2) ≈ fd(x -> PhyloCLRT.dfA_dt2(t, t1, x), t2) rtol = 1e-3 atol = 1e-5
		@test PhyloCLRT.d2fA_dt1dt2(t, t1, t2) ≈ fd(x -> PhyloCLRT.dfA_dt1(t, t1, x), t2) rtol = 1e-3 atol = 1e-5
		@test PhyloCLRT.d2fA_dt2dt1(t, t1, t2) ≈ PhyloCLRT.d2fA_dt1dt2(t, t1, t2)
	end
	@testset "edge cases" begin
		@test PhyloCLRT.fA(-1.0, 1.0, 1.0) == 0.0
		@test PhyloCLRT.fA(5.0, 1.0, 1.0) == 0.0  # t > t1 + t2
		@test PhyloCLRT.fA(0.5, 2.0, 2.0) >= 0.0  # t1 == t2
	end
end

@testset "fE3, fE32E1" begin
	for t in [-1.0, 0.0, 0.1, 1.0, 5.0, 50.0]
		@test PhyloCLRT.fE3(t) >= 0.0
		@test PhyloCLRT.fE32E1(t) >= 0.0
		@test isfinite(PhyloCLRT.fE3(t))
		@test isfinite(PhyloCLRT.fE32E1(t))
	end
	@test PhyloCLRT.fE3(-1.0) == 0.0
	@test PhyloCLRT.fE32E1(-1.0) == 0.0
	@test PhyloCLRT.fE3(0.0) ≈ 3.0
end

@testset "fT_ab_cd, fT_ab_c_d and derivatives" begin
	check_t1t2_derivs(PhyloCLRT.fT_ab_cd, PhyloCLRT.dfT_ab_cd_dt1, PhyloCLRT.dfT_ab_cd_dt2)
	check_t1t2_derivs(PhyloCLRT.fT_ab_c_d, PhyloCLRT.dfT_ab_c_d_dt1, PhyloCLRT.dfT_ab_c_d_dt2)
	for (t, t1, t2) in TRIPLES
		@test PhyloCLRT.fT_ab_cd(t, t1, t2) >= 0.0
		@test PhyloCLRT.fT_ab_c_d(t, t1, t2) >= 0.0
	end
end

@testset "f_ab_cd, f_ab_c_d, fTQ_ab_cd, fTQ_ab_c_d and derivatives" begin
	check_t1t2_derivs_ismajor(PhyloCLRT.f_ab_cd, PhyloCLRT.df_ab_cd_dt1, PhyloCLRT.df_ab_cd_dt2)
	check_t1t2_derivs_ismajor(PhyloCLRT.f_ab_c_d, PhyloCLRT.df_ab_c_d_dt1, PhyloCLRT.df_ab_c_d_dt2)
	check_t1t2_derivs_ismajor(PhyloCLRT.fTQ_ab_cd, PhyloCLRT.dfTQ_ab_cd_dt1, PhyloCLRT.dfTQ_ab_cd_dt2)
	check_t1t2_derivs_ismajor(PhyloCLRT.fTQ_ab_c_d, PhyloCLRT.dfTQ_ab_c_d_dt1, PhyloCLRT.dfTQ_ab_c_d_dt2)

	for ismajor in (true, false), (t, t1, t2) in TRIPLES
		@test PhyloCLRT.f_ab_cd(ismajor, t, t1, t2) >= 0.0
		@test PhyloCLRT.f_ab_c_d(ismajor, t, t1, t2) >= 0.0
		@test PhyloCLRT.fTQ_ab_cd(ismajor, t, t1, t2) >= 0.0
		@test PhyloCLRT.fTQ_ab_c_d(ismajor, t, t1, t2) >= 0.0

		@test PhyloCLRT.d2f_ab_cd_dt1dt1(ismajor, t, t1, t2) ≈
			fd(x -> PhyloCLRT.df_ab_cd_dt1(ismajor, t, x, t2), t1) rtol = 1e-3 atol = 1e-5
		@test PhyloCLRT.d2f_ab_cd_dt2dt2(ismajor, t, t1, t2) ≈
			fd(x -> PhyloCLRT.df_ab_cd_dt2(ismajor, t, t1, x), t2) rtol = 1e-3 atol = 1e-5
		@test PhyloCLRT.d2f_ab_cd_dt1dt2(ismajor, t, t1, t2) ≈
			fd(x -> PhyloCLRT.df_ab_cd_dt1(ismajor, t, t1, x), t2) rtol = 1e-3 atol = 1e-5
		@test PhyloCLRT.d2f_ab_cd_dt2dt1(ismajor, t, t1, t2) ≈ PhyloCLRT.d2f_ab_cd_dt1dt2(ismajor, t, t1, t2)

		@test PhyloCLRT.d2f_ab_c_d_dt1dt1(ismajor, t, t1, t2) ≈
			fd(x -> PhyloCLRT.df_ab_c_d_dt1(ismajor, t, x, t2), t1) rtol = 1e-3 atol = 1e-5
		@test PhyloCLRT.d2f_ab_c_d_dt2dt2(ismajor, t, t1, t2) ≈
			fd(x -> PhyloCLRT.df_ab_c_d_dt2(ismajor, t, t1, x), t2) rtol = 1e-3 atol = 1e-5
		@test PhyloCLRT.d2f_ab_c_d_dt1dt2(ismajor, t, t1, t2) ≈
			fd(x -> PhyloCLRT.df_ab_c_d_dt1(ismajor, t, t1, x), t2) rtol = 1e-3 atol = 1e-5
		@test PhyloCLRT.d2f_ab_c_d_dt2dt1(ismajor, t, t1, t2) ≈ PhyloCLRT.d2f_ab_c_d_dt1dt2(ismajor, t, t1, t2)

		@test PhyloCLRT.d2fTQ_ab_cd_dt1dt1(ismajor, t, t1, t2) ≈
			fd(x -> PhyloCLRT.dfTQ_ab_cd_dt1(ismajor, t, x, t2), t1) rtol = 1e-2 atol = 1e-4
		@test PhyloCLRT.d2fTQ_ab_cd_dt2dt2(ismajor, t, t1, t2) ≈
			fd(x -> PhyloCLRT.dfTQ_ab_cd_dt2(ismajor, t, t1, x), t2) rtol = 1e-2 atol = 1e-4
		@test PhyloCLRT.d2fTQ_ab_cd_dt1dt2(ismajor, t, t1, t2) ≈
			fd(x -> PhyloCLRT.dfTQ_ab_cd_dt1(ismajor, t, t1, x), t2) rtol = 1e-2 atol = 1e-4
		@test PhyloCLRT.d2fTQ_ab_cd_dt2dt1(ismajor, t, t1, t2) ≈
			fd(x -> PhyloCLRT.dfTQ_ab_cd_dt2(ismajor, t, x, t2), t1) rtol = 1e-2 atol = 1e-4

		@test PhyloCLRT.d2fTQ_ab_c_d_dt1dt1(ismajor, t, t1, t2) ≈
			fd(x -> PhyloCLRT.dfTQ_ab_c_d_dt1(ismajor, t, x, t2), t1) rtol = 1e-2 atol = 1e-4
		@test PhyloCLRT.d2fTQ_ab_c_d_dt2dt2(ismajor, t, t1, t2) ≈
			fd(x -> PhyloCLRT.dfTQ_ab_c_d_dt2(ismajor, t, t1, x), t2) rtol = 1e-2 atol = 1e-4
		@test PhyloCLRT.d2fTQ_ab_c_d_dt1dt2(ismajor, t, t1, t2) ≈
			fd(x -> PhyloCLRT.dfTQ_ab_c_d_dt1(ismajor, t, t1, x), t2) rtol = 1e-2 atol = 1e-4
		@test PhyloCLRT.d2fTQ_ab_c_d_dt2dt1(ismajor, t, t1, t2) ≈
			fd(x -> PhyloCLRT.dfTQ_ab_c_d_dt2(ismajor, t, x, t2), t1) rtol = 1e-2 atol = 1e-4
	end
end

@testset "CDFs match numerical integrals and derivatives of the densities" begin
	CUT = 30.0  # far enough into the exponential tail to be numerically negligible

	for (t, t1, t2) in TRIPLES
		m, M = minmax(t1, t2)
		# fT / cdf_fT: support [0, ∞)
		@test PhyloCLRT.cdf_fT(0.0, m, M) ≈ 0.0 atol = 1e-8
		@test PhyloCLRT.cdf_fT(CUT, m, M) - PhyloCLRT.cdf_fT(0.0, m, M) ≈
			trapz(x -> PhyloCLRT.fT(x, m, M), 0.0, CUT) rtol = 1e-2 atol = 1e-4
		@test fd(x -> PhyloCLRT.cdf_fT(x, m, M), t) ≈ PhyloCLRT.fT(t, m, M) rtol = 1e-3 atol = 1e-5

		# fA / cdf_fA: finite support [0, t1+t2]
		@test PhyloCLRT.cdf_fA(0.0, t1, t2) ≈ 0.0 atol = 1e-8
		@test PhyloCLRT.cdf_fA(t1 + t2, t1, t2) ≈ 1.0 atol = 1e-3
		@test PhyloCLRT.cdf_fA(t1 + t2, t1, t2) ≈
			trapz(x -> PhyloCLRT.fA(x, t1, t2), 0.0, t1 + t2) rtol = 1e-2 atol = 1e-4

		# fZplust2 / cdf_fZplust2: support [t2, ∞)
		@test PhyloCLRT.cdf_fZplust2(t2, t1, t2) ≈ 0.0 atol = 1e-8
		@test PhyloCLRT.cdf_fZplust2(t2 + CUT, t1, t2) ≈
			trapz(x -> PhyloCLRT.fZplust2(x, t1, t2), t2, t2 + CUT) rtol = 1e-2 atol = 1e-4

		# fZ2E1plust2 / cdf_fZ2E1plust2: support [t2, ∞)
		@test PhyloCLRT.cdf_fZ2E1plust2(t2, t1, t2) ≈ 0.0 atol = 1e-8
		@test PhyloCLRT.cdf_fZ2E1plust2(t2 + CUT, t1, t2) ≈
			trapz(x -> PhyloCLRT.fZ2E1plust2(x, t1, t2), t2, t2 + CUT) rtol = 1e-2 atol = 1e-4
	end

	for (x, t) in PAIRS
		@test PhyloCLRT.cdf_fZ(0.0, t) ≈ 0.0 atol = 1e-8
		@test PhyloCLRT.cdf_fZ(CUT, t) ≈ trapz(y -> PhyloCLRT.fZ(y, t), 0.0, CUT) rtol = 1e-2 atol = 1e-4
		@test fd(y -> PhyloCLRT.cdf_fZ(y, t), x) ≈ PhyloCLRT.fZ(x, t) rtol = 1e-3 atol = 1e-5

		@test PhyloCLRT.cdf_fZ2E1(0.0, t) ≈ 0.0 atol = 1e-8
		@test PhyloCLRT.cdf_fZ2E1(CUT, t) ≈ trapz(y -> PhyloCLRT.fZ2E1(y, t), 0.0, CUT) rtol = 1e-2 atol = 1e-4
		@test fd(y -> PhyloCLRT.cdf_fZ2E1(y, t), x) ≈ PhyloCLRT.fZ2E1(x, t) rtol = 1e-3 atol = 1e-5

		@test PhyloCLRT.cdf_fZrooted(0.0, t) ≈ 0.0 atol = 1e-8
		@test PhyloCLRT.cdf_fZrooted(CUT, t) ≈ trapz(y -> PhyloCLRT.fZrooted(y, t), 0.0, CUT) rtol = 1e-2 atol = 1e-4

		@test PhyloCLRT.cdf_fZrooted2E1(0.0, t) ≈ 0.0 atol = 1e-8
		@test PhyloCLRT.cdf_fZrooted2E1(CUT, t) ≈ trapz(y -> PhyloCLRT.fZrooted2E1(y, t), 0.0, CUT) rtol = 1e-2 atol = 1e-4

		# fT_3to1 has all its mass on [0, t2]
		@test PhyloCLRT.cdf_fT_3to1(0.0, t) ≈ 0.0 atol = 1e-8
		@test PhyloCLRT.cdf_fT_3to1(t, t) ≈ 1.0 atol = 1e-3
		@test PhyloCLRT.cdf_fT_3to1(t, t) ≈ trapz(y -> PhyloCLRT.fT_3to1(y, t), 0.0, t) rtol = 1e-2 atol = 1e-4
	end

	@test PhyloCLRT.cdf_fE3(0.0) ≈ 0.0 atol = 1e-8
	@test PhyloCLRT.cdf_fE3(CUT) ≈ trapz(PhyloCLRT.fE3, 0.0, CUT) rtol = 1e-2 atol = 1e-4
	@test fd(PhyloCLRT.cdf_fE3, 1.0) ≈ PhyloCLRT.fE3(1.0) rtol = 1e-3 atol = 1e-5
	@test PhyloCLRT.cdf_fE3(CUT) ≈ 1.0 atol = 1e-3

	@test PhyloCLRT.cdf_fE32E1(0.0) ≈ 0.0 atol = 1e-8
	@test PhyloCLRT.cdf_fE32E1(CUT) ≈ trapz(PhyloCLRT.fE32E1, 0.0, CUT) rtol = 1e-2 atol = 1e-4
	@test fd(PhyloCLRT.cdf_fE32E1, 1.0) ≈ PhyloCLRT.fE32E1(1.0) rtol = 1e-3 atol = 1e-5

	for ismajor in (true, false), (t, t1, t2) in TRIPLES
		@test PhyloCLRT.cdf_f_ab_cd(ismajor, 0.0, t1, t2) ≈ 0.0 atol = 1e-8
		@test PhyloCLRT.cdf_f_ab_cd(ismajor, CUT, t1, t2) ≈
			trapz(x -> PhyloCLRT.f_ab_cd(ismajor, x, t1, t2), 0.0, CUT) rtol = 1e-2 atol = 1e-4

		@test PhyloCLRT.cdf_f_ab_c_d(ismajor, 0.0, t1, t2) ≈ 0.0 atol = 1e-8
		@test PhyloCLRT.cdf_f_ab_c_d(ismajor, CUT, t1, t2) ≈
			trapz(x -> PhyloCLRT.f_ab_c_d(ismajor, x, t1, t2), 0.0, CUT) rtol = 1e-2 atol = 1e-4
	end
end
