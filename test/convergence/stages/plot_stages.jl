# Plots the convergence-suite and clrtest-benchmark results of each stage in this folder to
# `runtimes.pdf` and `convergence.pdf`. Usage: julia --project=. test/convergence/stages/plot_stages.jl

using CSV, DataFrames, TOML, Plots, Printf
gr()

const DIR = @__DIR__
const STAGES = ["1-before", "2-optimizer", "3-efficiency"]
const LABELS = ["(i) before", "(ii) optimizer", "(iii) efficiency"]
const COLORS = [:gray55, :steelblue, :darkorange]

readstage(st, t, file) = CSV.read(joinpath(DIR, st, "t$t", file), DataFrame)
meta(st, t) = TOML.parsefile(joinpath(DIR, st, "t$t", "meta.toml"))
bench(st, t) = TOML.parsefile(joinpath(DIR, st, "bench-t$t.toml"))
lltol(ll) = 1e-6 * abs(ll) + 1e-6

cases = [readstage(st, 1, "cases.csv") for st in STAGES]
fits = [readstage(st, 1, "fits.csv") for st in STAGES]
casenames = cases[1].case
short(c) = replace(c, "joint_" => "J ", "marginal_" => "M ", "quartet_" => "Q ", "_null" => "")

# Runtimes
function groupedbars(values::Matrix{Float64}, xlabels; kwargs...)
	n, k = size(values)
	w = 0.8 / k
	p = plot(; legend=:topright, xticks=(1:n, xlabels), grid=:y, kwargs...)
	for j in 1:k
		bar!(p, (1:n) .+ (j - (k + 1) / 2) * w, values[:, j]; bar_width=w, label=LABELS[j], color=COLORS[j], linecolor=:white)
	end
	return p
end

suite = [meta(st, t)["totalseconds"] for t in (1, 8), st in STAGES]
p1 = groupedbars(suite, ["1 thread", "8 threads"]; ylabel="seconds", title="Convergence suite, total time", ylims=(0, maximum(suite) * 1.15))
for (i, t) in enumerate((1, 8)), j in 1:3
	annotate!(p1, i + (j - 2) * 0.8 / 3, suite[i, j], text(@sprintf("%.0f", suite[i, j]), 7, :bottom))
end
bt = [bench(st, t)["seconds"] for t in (1, 8), st in STAGES]
p2 = groupedbars(bt, ["1 thread", "8 threads"]; ylabel="seconds", title="clrtest(:joint), 8 taxa, 500 gene trees", legend=:top, ylims=(0, maximum(bt) * 1.45))
for (i, t) in enumerate((1, 8)), j in 1:3
	annotate!(p2, i + (j - 2) * 0.8 / 3, bt[i, j], text(@sprintf("%.1f", bt[i, j]), 7, :bottom))
end
joint = findall(startswith("joint"), casenames)
jt = hcat([c.fitseconds[joint] for c in cases]...)
p3 = plot(; yscale=:log10, xticks=(1:length(joint), short.(casenames[joint])), ylabel="seconds (log scale)", xrotation=30,
	title="Joint fits per case, total over all starts, 1 thread", legend=:topleft, grid=true, xlims=(0.5, length(joint) + 0.5))
for j in 1:3
	scatter!(p3, (1:length(joint)) .+ (j - 2) * 0.15, jt[:, j]; label=LABELS[j], color=COLORS[j], ms=7, markerstrokewidth=0)
end
plot(p1, p2, p3; layout=@layout([a b; c]), size=(1000, 760), margin=5Plots.mm)
savefig(joinpath(DIR, "runtimes.pdf"))

# Convergence: gaps to the best log-likelihood found for each case by any stage and start
best = Dict(c => maximum(maximum(f.loglik[f.case .== c]) for f in fits) for c in casenames)
δs = 10 .^ range(-8, 1, length=200)
p4 = plot(; xscale=:log10, xlabel="log-likelihood gap to best known optimum", ylabel="fraction of fits within gap",
	title="Joint model: all starts of all cases", legend=:bottomright, ylims=(0, 1), grid=true)
p5 = plot(; xscale=:log10, xlabel="log-likelihood gap to best known optimum", ylabel="fraction of fits within gap",
	title="Marginal model: all starts of all cases", legend=:bottomright, ylims=(0, 1), grid=true)
for (j, f) in enumerate(fits)
	gaps = [best[c] for c in f.case] .- f.loglik
	for (p, prefix) in ((p4, "joint"), (p5, "marginal"))
		g = gaps[startswith.(f.case, prefix)]
		plot!(p, δs, [count(<=(δ), g) / length(g) for δ in δs]; label=LABELS[j], color=COLORS[j], lw=2.5)
	end
end
frac = hcat([c.fracatbest for c in cases]...)
nonq = findall(c -> !startswith(c, "quartet"), casenames)
p6 = groupedbars(frac[nonq, :], short.(casenames[nonq]); ylabel="fraction of starts", xrotation=30, ylims=(0, 1.15),
	title="Starts reaching the case's best optimum (within tolerance)", legend=:topright)

# The suite's per-case checks, as in runconvergence.jl
function nfailed(c, f)
	n = 0
	for r in eachrow(c)
		cf = f[f.case .== r.case, :]
		tol = lltol(r.bestloglik)
		n += !all(isfinite, cf.loglik) + !all(cf.inbounds) + (r.bestloglik < r.truthloglik - tol) +
			(r.truthstartloglik < r.bestloglik - tol) + (r.fracatbest < 0.5) + (r.restartgain > tol) +
			(abs(r.reevaldiff) > tol) + (r.model == "Q" && r.maxprojgrad > 1e-3)
	end
	return n
end
nf = [nfailed(c, f) for (c, f) in zip(cases, fits)]
p7 = bar(LABELS, nf; color=COLORS, legend=false, ylabel="failed checks", title="Failed convergence checks (of $(8 * length(casenames) - 10))",
	linecolor=:white, grid=:y, ylims=(0, maximum(nf) * 1.2 + 1))
annotate!(p7, [(i - 0.5, nf[i], text(string(nf[i]), 9, :bottom)) for i in 1:3])
plot(p4, p5, p6, p7; layout=(2, 2), size=(1100, 800), margin=5Plots.mm)
savefig(joinpath(DIR, "convergence.pdf"))
println("Wrote runtimes.pdf and convergence.pdf to $DIR")
