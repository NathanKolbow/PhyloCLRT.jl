# Convergence tests for parameter optimization. Each case is fit from several starts (the true
# parameters, a default start, and random starts), and the best fit is checked against the truth,
# the other starts, a restart from itself, and the gradient there. Results are compared with
# `baseline/` when it exists. Usage, from the package root:
#
#   julia --project=. test/convergence/runconvergence.jl                  # single thread
#   julia --project=. -t 8 test/convergence/runconvergence.jl             # threads
#   julia --project=. -p 8 test/convergence/runconvergence.jl             # processes
#   julia --project=. test/convergence/runconvergence.jl --save-baseline  # overwrite the baseline
#   julia --project=. test/convergence/runconvergence.jl --out DIR        # write results to DIR
#
# Results go to `results/` (or `baseline/` with --save-baseline). Timings are only comparable
# between runs with the same number of threads and processes.

using Distributed, Test, CSV, DataFrames, Dates, TOML, Printf

const CONV_DIR = @__DIR__
@everywhere include($(joinpath(CONV_DIR, "convergence_core.jl")))

const SAVE_BASELINE = "--save-baseline" in ARGS
const BASELINE_DIR = joinpath(CONV_DIR, "baseline")
const OUT_ARG = findfirst(==("--out"), ARGS)
const OUT_DIR = SAVE_BASELINE ? BASELINE_DIR : isnothing(OUT_ARG) ? joinpath(CONV_DIR, "results") : abspath(ARGS[OUT_ARG + 1])

# Log-likelihoods within `lltol` of each other are treated as the same optimum. The optimizers stop
# at a relative change of 1e-8 (QT, T) or 1e-12 (Q) in the objective, so this allows 100x that.
lltol(ll::Float64)::Float64 = 1e-6 * abs(ll) + 1e-6
const CONV_GTOL = 1e-3		# largest allowed projected gradient entry, per gene tree (Q model only)
const CONV_MINFRAC = 0.5	# smallest allowed fraction of starts reaching the best optimum

# The commit of the PhyloCLRT that is loaded, which need not be this repository's
function gitcommit()
	src = dirname(pathof(PhyloCLRT))
	try strip(read(`git -C $src rev-parse --short HEAD`, String)) * (isempty(read(`git -C $src status --porcelain -- .`, String)) ? "" : "-dirty") catch; "unknown" end
end

println("Convergence tests: $(length(CONV_CASES)) cases, $(Threads.nthreads()) thread(s), $(nworkers()) worker(s)")
t0 = time()

# Phase 1: every start of every case
startitems = [(c.name, i) for c in CONV_CASES for i in eachindex(startlabels(c))]
fits = DataFrame(convmap(runstart, startitems))
@printf("  %d fits done in %.1f s\n", nrow(fits), time() - t0)

# Phase 2: checks at each case's best fit
bestrows = [fits[findall(==(c.name), fits.case), :][argmax(fits.loglik[fits.case .== c.name]), :] for c in CONV_CASES]
checks = DataFrame(convmap(runcheck, [(r.case, r.newick) for r in bestrows]))

cases = DataFrame(case=String[], model=String[], ngt=Int[], npar=Int[], beststart=String[], bestloglik=Float64[],
	truthloglik=Float64[], truthstartloglik=Float64[], fracatbest=Float64[], restartgain=Float64[],
	reevaldiff=Float64[], maxprojgrad=Float64[], fitseconds=Float64[])
for (c, best, chk) in zip(CONV_CASES, bestrows, eachrow(checks))
	cf = fits[fits.case .== c.name, :]
	tol = lltol(best.loglik)
	push!(cases, (c.name, String(c.model), chk.ngt, chk.npar, best.start, best.loglik, chk.truthloglik,
		cf.loglik[findfirst(==("truth"), cf.start)], count(>=(best.loglik - tol), cf.loglik) / nrow(cf),
		chk.restartloglik - best.loglik, chk.bestloglik_reeval - best.loglik, chk.maxprojgrad, sum(cf.seconds)))
end
totalseconds = time() - t0
@printf("  done in %.1f s\n", totalseconds)

mkpath(OUT_DIR)
CSV.write(joinpath(OUT_DIR, "fits.csv"), fits)
CSV.write(joinpath(OUT_DIR, "cases.csv"), cases)
open(joinpath(OUT_DIR, "meta.toml"), "w") do io
	TOML.print(io, Dict("commit" => gitcommit(), "date" => string(now()), "julia" => string(VERSION),
		"threads" => Threads.nthreads(), "workers" => nworkers(), "totalseconds" => totalseconds))
end
println("  results written to $OUT_DIR")

hasbaseline = !SAVE_BASELINE && isfile(joinpath(BASELINE_DIR, "cases.csv"))
base = hasbaseline ? CSV.read(joinpath(BASELINE_DIR, "cases.csv"), DataFrame) : nothing
basefits = hasbaseline ? CSV.read(joinpath(BASELINE_DIR, "fits.csv"), DataFrame) : nothing
basemeta = hasbaseline ? TOML.parsefile(joinpath(BASELINE_DIR, "meta.toml")) : nothing

println()
@printf("%-20s %5s %4s %15s %10s %8s %10s %9s %8s", "case", "ngt", "npar", "best loglik", "-truth", "at best", "restart", "max ∇", "fit s")
hasbaseline && @printf(" %11s %7s", "-baseline", "time×")
println()
for r in eachrow(cases)
	@printf("%-20s %5d %4d %15.4f %10.4f %8.2f %10.2e %9.2e %8.2f", r.case, r.ngt, r.npar, r.bestloglik,
		r.bestloglik - r.truthloglik, r.fracatbest, r.restartgain, r.maxprojgrad, r.fitseconds)
	if hasbaseline
		i = findfirst(==(r.case), base.case)
		isnothing(i) ? print("  (not in baseline)") : @printf(" %11.2e %7.2f", r.bestloglik - base.bestloglik[i], r.fitseconds / base.fitseconds[i])
	end
	println()
end
hasbaseline && @printf("\nTotal time %.1f s (baseline %.1f s at commit %s with %d thread(s), %d worker(s))\n",
	totalseconds, basemeta["totalseconds"], basemeta["commit"], basemeta["threads"], basemeta["workers"])
println()

@testset "Convergence" begin
	for r in eachrow(cases)
		c = convcase(r.case)
		cf = fits[fits.case .== r.case, :]
		tol = lltol(r.bestloglik)
		@testset "$(r.case)" begin
			@test all(isfinite, cf.loglik)
			@test all(cf.inbounds)
			@test r.bestloglik >= r.truthloglik - tol			# at least as good as the true parameters
			@test r.truthstartloglik >= r.bestloglik - tol		# starting at the truth finds the best optimum
			@test r.fracatbest >= CONV_MINFRAC					# most starts find the best optimum
			@test r.restartgain <= tol							# restarting at the best fit doesn't improve it
			@test abs(r.reevaldiff) <= tol						# the fitted network reproduces the optimum
			# Stationary, up to the box constraints. Only checked for Q: the unsmoothed QT and T log-likelihoods
			# are piecewise smooth in the parameters, so their maxima can sit on kinks where the gradient isn't 0.
			c.model == :Q && @test r.maxprojgrad <= CONV_GTOL
		end
	end
	@testset "nested" begin
		for (c0, c1) in CONV_NESTED
			ll0 = cases.bestloglik[findfirst(==(c0), cases.case)]
			ll1 = cases.bestloglik[findfirst(==(c1), cases.case)]
			@test ll1 >= ll0 - lltol(ll0)
		end
	end
	if hasbaseline
		@testset "no regression from baseline" begin
			for r in eachrow(cases)
				i = findfirst(==(r.case), base.case)
				isnothing(i) && continue
				@test r.bestloglik >= base.bestloglik[i] - lltol(base.bestloglik[i])
				@test r.truthstartloglik >= base.truthstartloglik[i] - lltol(base.truthstartloglik[i])
			end
		end
	end
end
