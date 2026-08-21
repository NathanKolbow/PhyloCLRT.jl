include(joinpath(@__DIR__, "hypothesis-tests", "clic.jl"))
include(joinpath(@__DIR__, "hypothesis-tests", "cwP.jl"))
include(joinpath(@__DIR__, "hypothesis-tests", "vuong.jl"))
include(joinpath(@__DIR__, "hypothesis-tests", "universal.jl"))
include(joinpath(@__DIR__, "hypothesis-tests", "cLRI.jl"))
include(joinpath(@__DIR__, "hypothesis-tests", "bootstrap.jl"))
include(joinpath(@__DIR__, "hypothesis-tests", "test_evals.jl"))
include(joinpath(@__DIR__, "hypothesis-tests", "capushe.jl"))
include(joinpath(@__DIR__, "data", "data_generation.jl"))
using Plots, StatsPlots, Distributions, Random, StatsBase, CSV, DataFrames

outfolder = joinpath(@__DIR__, "data", "progressive-hmax")

zs = collect(1:25)
ngts = [50, 300, 1000]
mints = [0.3, 1.5]
ntaxas = [10, 12]
truehs = [0, 1, 2, 3, 4]
τs = [0.0, 0.25, 0.5]

# df = DataFrame(
# 	z=Int64[], ngt=Int64[], mint=Float64[],
# 	ntaxa=Int64[], trueh=Int64[], ICstat=Float64[],
# 	hmax=Int64[], method=String[], pvalue=Float64[],
# 	uqid=Int64[], tau=Float64[]
# )
global df = CSV.read("data/progressive-hmax/out.csv", DataFrame)

function Vuongfunc(dat::TestData)::Float64
	res = Vuongoverlapping(dat)
	return max(res.rejectsamepvalue, res.rejectH0pvalue)
end

function dfhasallentries(uqid::Int64, methodpairs)::Bool
	global df
	methods = [m[1] for m in methodpairs]
	fdf = filter(r -> r.uqid == uqid && r.method ∈ methods, eachrow(df))
	return all(m -> m ∈ fdf.method, methods)
end

function dfhasentry(uqid::Int64, method::String)::Bool
	return length(filter(r -> r.uqid == uqid && r.method == method, eachrow(df))) != 0
end

ICstatpairs = [
	("CLIC", 	CLICstatistic),
	("CLICψ", 	CLICstatisticψ),
	("CLICψψ", 	CLICstatisticψψ)
]
testpairs = [
	("cw", (tdat) -> cwtest(tdat)[2]),
	("cwP", (tdat) -> cwPtest(tdat)[2]),
	#("Universal", (tdat) -> min(1.0, max(0.0, 1.0 - universalTest(tdat)))),
	("cLRI", (tdat) -> cLRI(tdat).pvalue)
	#("bootstrap cLRI B=100", (d) -> bootstraptest(d; B=100, verbose=false))
]
othermethods = ["DDSE", "Djump", "Vuong", "Vuongvar", "VuongH0"];

global uqid = 0
for z in zs global df
for ngt in ngts
for ntaxa in ntaxas
for trueh in truehs
	CSV.write(joinpath(outfolder, "out.csv"), df)
	trueh > 3 && ntaxa == 10 && continue
for mint in mints
for τ in τs
try
	global uqid
	uqid += 1
	print("\rz=$(z) ngt=$(ngt) mint=$(mint) n=$(ntaxa) h=$(trueh) τ=$(τ)          ")
	dfhasallentries(uqid, vcat(ICstatpairs, testpairs, othermethods)) && continue

	# Unique ID per setting to make it easier to pair results
	hypdats, oCFs, gts = oneshotToHmax(ntaxa, trueh, trueh+2, ngt, mint, z; τ=τ)
	gtnewicks = [writenewick(gt) for gt in gts]

	# IC statistics
	for (method, f) in ICstatpairs
		dfhasentry(uqid, method) && continue
		try
			for (i, hypdat) in enumerate(hypdats)
				push!(df, [z, ngt, mint, ntaxa, trueh, f(hypdat), i-1, method, -1.0, uqid, τ])
			end
		catch e
			if typeof(e) <: InterruptException rethrow(e) end
			@error "\n\nntaxa=$(ntaxa); trueh=$(trueh); z=$(z); ngt=$(ngt); mint=$(mint); τ=$(τ); method=$(method);"
			@info e
		end
	end

	# Tests
	for (method, f) in testpairs
		dfhasentry(uqid, method) && continue
		try
			push!(df, [z, ngt, mint, ntaxa, trueh, -1.0, 0, method, 0.0, uqid, τ])
			for i = 1:(length(hypdats)-1)
				test_pvalue = f(TestData(hypdats[i], hypdats[i+1], -1, oCFs, gtnewicks, ngt))
				push!(df, [z, ngt, mint, ntaxa, trueh, -1.0, i, method, test_pvalue, uqid, τ])
			end
		catch e
			if typeof(e) <: InterruptException rethrow(e) end
			@error "\n\nntaxa=$(ntaxa); trueh=$(trueh); z=$(z); ngt=$(ngt); mint=$(mint); τ=$(τ); method=$(method);"
			@info e
		end
	end

	# Vuong here so we only run things once
	if !dfhasallentries(uqid, [("Vuong",0), ("Vuongvar",0), ("VuongH0",0)])
		for i = 0:(length(hypdats)-1)
			for m in ["Vuong", "Vuongvar", "VuongH0"]
				vres = i == 0 ? nothing : Vuongoverlapping(TestData(hypdats[i], hypdats[i+1], -1, oCFs, gtnewicks, ngt))
				i == 0 && dfhasentry(uqid, m) && continue
				if i == 0
					push!(df, [z, ngt, mint, ntaxa, trueh, -1.0, 0, m, 0.0, uqid, τ])
				else
					push!(df, [
						z, ngt, mint, ntaxa, trueh, -1.0, i, m,
						m == "Vuong" ? max(vres.rejectsamepvalue, vres.rejectH0pvalue) : m == "Vuongvar" ? vres.rejectsamepvalue : vres.rejectH0pvalue,
						uqid, τ
					])
				end
			end
		end
	end

	# Djump and DDSE require unique approaches (with try-catch b/c sometimes capushe doesn't like the inputs)
	if dfhasentry(uqid, "DDSE")
		try
			dfhasentry(uqid, "DDSE") && continue
			DDSEresults = DDSEtest(hypdats, length(gts))
			for (hmax, ddsescore) in zip(0:(trueh+2), DDSEresults.scores)
				push!(df, [z, ngt, mint, ntaxa, trueh, ddsescore, hmax, "DDSE", -1.0, uqid, τ])
			end
		catch e
			rethrow(e)
			if typeof(e) <: InterruptException rethrow(e) end
			@error "\n\nntaxa=$(ntaxa); trueh=$(trueh); z=$(z); ngt=$(ngt); mint=$(mint); τ=$(τ); method=$(method);"
			@info e
		end
	end

	if dfhasentry(uqid, "Djump")
		try
			Djumpresults = Djumptest(hypdats, length(gts))
			for (hmax, djumpscore) in zip(0:(trueh+2), Djumpresults.scores)
				push!(df, [z, ngt, mint, ntaxa, trueh, djumpscore, hmax, "Djump", -1.0, uqid, τ])
			end
		catch e
			rethrow(e)
			if typeof(e) <: InterruptException rethrow(e) end
			@error "\n\nntaxa=$(ntaxa); trueh=$(trueh); z=$(z); ngt=$(ngt); mint=$(mint); τ=$(τ); method=$(method);"
			@info e
		end
	end

	CSV.write(joinpath(outfolder, "out.csv"), df)
catch e
	if typeof(e) <: InterruptException rethrow(e) end
end
end
end
end
end
end
end
CSV.write(joinpath(outfolder, "out.csv"), df)

