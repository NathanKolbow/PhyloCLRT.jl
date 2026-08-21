include(joinpath(@__DIR__, "hypothesis-tests", "clic.jl"))
include(joinpath(@__DIR__, "hypothesis-tests", "cwP.jl"))
include(joinpath(@__DIR__, "hypothesis-tests", "vuong.jl"))
include(joinpath(@__DIR__, "hypothesis-tests", "universal.jl"))
include(joinpath(@__DIR__, "hypothesis-tests", "cLRI.jl"))
include(joinpath(@__DIR__, "hypothesis-tests", "test_evals.jl"))
include(joinpath(@__DIR__, "data", "data_generation.jl"))
using Plots, StatsPlots, Distributions, Random, StatsBase, CSV, DataFrames


# ── p-value wrappers ─────────────────────────────────────────────────────────
# Each returns a scalar ∈ [0,1]; small = reject H0 (favour network).
# CLIC returns 0 (reject H0) or 1 (retain H0).

function cwPresult(dat::TestData)::Float64
    return cwPtest(dat)[2]
end
function cwresult(dat::TestData)::Float64
    return cwtest(dat)[2]
end
function CLIC_H1onlyresult(dat::TestData)::Float64
    return CLICtest_onlyH1(dat) ? 0.0 : 1.0
end
function cwPAutoremoveresult(dat::TestData)::Float64
    return cwPtestAutoremove(dat)[2]
end
function cwPridgeresult(dat::TestData)::Float64
    return cwPridgetest(dat)[2]
end
function momentMatchingresult(dat::TestData)::Float64
    return testEvalsMomentMatching(dat)
end
function CLICresult(dat::TestData)::Float64
    # Higher is worse, so if H1 is lower, we pick H1 and the p-value is 0.0
    return CLICstatistic(dat.H1) < CLICstatistic(dat.H0) ? 0.0 : 1.0
end
function universalresult(dat::TestData)::Float64
    return min(1.0, max(0.0, 1.0 - universalTest(dat)))
end
function cLRIresult(dat::TestData)::Float64
    return cLRI(dat).pvalue
end
function Vuongresult(dat::TestData)::Float64
	res = Vuongoverlapping(dat)
	return max(res.rejectsamepvalue, res.rejectH0pvalue)
end


# ── Sweep parameters ─────────────────────────────────────────────────────────
zs      = collect(1:100)
ngts    = [100, 300, 1_000]
mints   = [0.1, 0.5, 1.5]
ntaxas  = [8, 10, 12, 15]
nhyb = length(ARGS) == 1 ? parse(Int64, ARGS[1]) : 2

method_pairs = [
    ("cwP",         cwPresult),
    ("cw",          cwresult),
    ("CLIC",        CLICresult),
    ("CLICψ",       CLIC_H1onlyresult),
    ("Vuong",       Vuongresult),
    ("cLRI",        cLRIresult)
]
method_names   = [p[1] for p in method_pairs]
method_fns     = [p[2] for p in method_pairs]
nm = length(method_fns)

H0true_results  = zeros(nm, length(ntaxas), length(ngts), length(mints))
H1true_results  = zeros(nm, length(ntaxas), length(ngts), length(mints))
worked_counts   = zeros(nm, length(ntaxas), length(ngts), length(mints))

for (itaxa, ntaxa) in enumerate(ntaxas)
    GC.gc()
    for (iz, z) in enumerate(zs)
        for (igt, ngt) in enumerate(ngts)
            for (imint, mint) in enumerate(mints)
                for (imethod, method) in enumerate(method_fns)
                    print("\rimethod=$(imethod)/$(nm) n=$(ntaxa) z=$(z) ngt=$(ngt) mint=$(mint)      ")
                    flush(stdout)
                    try
                        datH0 = hyptestdata("TCG", "TCG", "tree", ntaxa, nhyb, z, ngt, mint, 0)
                        datH1 = hyptestdata("TCG", "TCG", "tree", ntaxa, nhyb, z, ngt, mint, 1)
                        H0result = method(datH0)
                        H1result = method(datH1)
                        H0true_results[imethod, itaxa, igt, imint] += H0result
                        H1true_results[imethod, itaxa, igt, imint] += H1result
                        worked_counts[imethod, itaxa, igt, imint]  += 1
                    catch e
                        if typeof(e) <: SingularException ||
                            (typeof(e) <: ErrorException && length(e.msg) > 29 &&
                             e.msg[1:29] == "SingularException: rank(J) = ")
                            # expected for rank-deficient J; silently skip
                        elseif typeof(e) <: InterruptException
                            rethrow(e)
                        else
                            @error "n=$(ntaxa) nhyb=$(nhyb) z=$(z) ngt=$(ngt) mint=$(mint) method=$(method_names[imethod])" exception=e
                        end
                    end
                end
            end
        end
        ### Write partial results after each ntaxa group so they survive a timeout ###
        _H0 = H0true_results ./ max.(worked_counts, 1)
        _H1 = H1true_results ./ max.(worked_counts, 1)
        rows_partial = NamedTuple{(:method, :ntaxa, :ngt, :mint, :pvalue, :whichtrue), NTuple{6,Any}}[]
        for (im, mn) in enumerate(method_names)
            for (it, nt) in enumerate(ntaxas)
                for (ig, ng) in enumerate(ngts)
                    for (ii, mi) in enumerate(mints)
                        worked_counts[im,it,ig,ii] > 0 || continue
                        push!(rows_partial, (mn, nt, ng, mi, _H0[im,it,ig,ii], 0))
                        push!(rows_partial, (mn, nt, ng, mi, _H1[im,it,ig,ii], 1))
                    end
                end
            end
        end
        CSV.write(joinpath(@__DIR__, "data", "out", "pvalues$(nhyb)hyb.csv"), DataFrame(rows_partial))
        ### Write partial results after each ntaxa group so they survive a timeout ###
    end



    ### Write partial results after each ntaxa group so they survive a timeout ###
    println("\nDone n=$(ntaxa). Writing partial CSV…")
    flush(stdout)
    _H0 = H0true_results ./ max.(worked_counts, 1)
    _H1 = H1true_results ./ max.(worked_counts, 1)
    rows_partial = NamedTuple{(:method, :ntaxa, :ngt, :mint, :pvalue, :whichtrue), NTuple{6,Any}}[]
    for (im, mn) in enumerate(method_names)
        for (it, nt) in enumerate(ntaxas)
            for (ig, ng) in enumerate(ngts)
                for (ii, mi) in enumerate(mints)
                    worked_counts[im,it,ig,ii] > 0 || continue
                    push!(rows_partial, (mn, nt, ng, mi, _H0[im,it,ig,ii], 0))
                    push!(rows_partial, (mn, nt, ng, mi, _H1[im,it,ig,ii], 1))
                end
            end
        end
    end
    CSV.write(joinpath(@__DIR__, "data", "out", "pvalues$(nhyb)hyb.csv"), DataFrame(rows_partial))
    println("  wrote $(length(rows_partial)) rows (partial, $(itaxa)/$(length(ntaxas)) ntaxa groups done).")
    flush(stdout)
    ### Write partial results after each ntaxa group so they survive a timeout ###
end

H0true_results ./= max.(worked_counts, 1)
H1true_results ./= max.(worked_counts, 1)

println("\nAll ntaxa groups done. Writing final CSV…")

# ── Write results to CSV ─────────────────────────────────────────────────────
# Note: H0true_results and H1true_results are already divided by worked_counts above.
rows = NamedTuple{(:method, :ntaxa, :ngt, :mint, :pvalue, :whichtrue), NTuple{6,Any}}[]
for (imethod, mname) in enumerate(method_names)
    for (itaxa, ntaxa) in enumerate(ntaxas)
        for (igt, ngt) in enumerate(ngts)
            for (imint, mint) in enumerate(mints)
                worked_counts[imethod,itaxa,igt,imint] > 0 || continue
                push!(rows, (mname, ntaxa, ngt, mint, H0true_results[imethod,itaxa,igt,imint], 0))
                push!(rows, (mname, ntaxa, ngt, mint, H1true_results[imethod,itaxa,igt,imint], 1))
            end
        end
    end
end

df = DataFrame(rows)
CSV.write(joinpath(@__DIR__, "data", "out", "pvalues$(nhyb)hyb.csv"), df)
println("Wrote data/out/pvalues$(nhyb)hyb.csv with $(nrow(df)) rows.")

# ── Quick summary per method ─────────────────────────────────────────────────
println("\nMethod summary (mean p-value across all conditions; ideal: H0≈0.5, H1≈0):")
for (imethod, mname) in enumerate(method_names)
    mask = worked_counts[imethod,:,:,:] .> 0
    h0_mean = any(mask) ? sum(H0true_results[imethod,:,:,:][mask]) / sum(mask) : NaN
    h1_mean = any(mask) ? sum(H1true_results[imethod,:,:,:][mask]) / sum(mask) : NaN
    println("  ", rpad(mname, 14), "  H0=", round(h0_mean, digits=4), "  H1=", round(h1_mean, digits=4))
end
