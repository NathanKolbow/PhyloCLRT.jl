# Question: our simulations so far show that with small edge lengths it is very difficult
#           to determine whether the model is a tree or network. How many gene trees do we
#           need as input to be able to tell the difference consistently?
#
# Only using cwP because that performed the best overall.

include(joinpath(@__DIR__, "hypothesis-tests", "clic.jl"))
include(joinpath(@__DIR__, "hypothesis-tests", "cwP.jl"))
include(joinpath(@__DIR__, "hypothesis-tests", "vuong.jl"))
include(joinpath(@__DIR__, "hypothesis-tests", "universal.jl"))
include(joinpath(@__DIR__, "hypothesis-tests", "test_evals.jl"))
include(joinpath(@__DIR__, "data", "data_generation.jl"))
using Random, StatsBase, CSV, DataFrames

# Tests to conduct
testpairs = [
	("cwP", (dat)->cwPtest(dat).pvalue),
	("cw",	(dat)->cwtest(dat).pvalue),
	("CLIC", (dat)->CLICstatistic(dat.H1) > CLICstatistic(dat.H0) ? 0.0 : 1.0),
	("CLICψ", (dat)->CLICstatisticψ(dat.H1) > CLICstatisticψ(dat.H0) ? 0.0 : 1.0),
	("CLICψψ", (dat)->CLICstatisticψψ(dat.H1) > CLICstatisticψψ(dat.H0) ? 0.0 : 1.0)
];

# Parameter grid
ngts = [25, 100, 1_000, 5_000];
zs = 1:100;
mints = [0.1, 0.25, 0.50, 1.0];	# added 1.0 for a sanity check, because lower mint values
								# seem to do worse as you get more data right now

# Data df
df = DataFrame(ngt=Int64[], whichtrue=Int64[], pvalue=Float64[], method=String[], mint=Float64[])

# Run the simulations
for (iz, z) in enumerate(zs), (ingt, ngt) in enumerate(ngts), mint in mints, (methodname, f) in testpairs
	try
		print("\rz=$(z) ngt=$(ngt) m=$(methodname) t=$(mint)        ")
		datH0 = hyptestdata("TCG", "TCG", "tree", 10, 1, z, ngt, mint, 0)
		push!(df, [ngt, 0, f(datH0), methodname, mint])
		
		datH1 = hyptestdata("TCG", "TCG", "tree", 10, 1, z, ngt, mint, 1)
		push!(df, [ngt, 1, f(datH1), methodname, mint])

		CSV.write(joinpath(@__DIR__, "data", "smallt", "out.csv"), df)
	catch e
		if typeof(e) <: InterruptException
			rethrow(e)
		end
	end
end


# # trueCLL defined in cwP.jl
# datH1 = hyptestdata("TCG", "TCG", "tree", 10, 1, 3, 5000, 1.0, 1);
# cwPtest(datH1)


# # Run this sequence with cwPtest using tdat.HX.loss and with trueCLL(...)
# cwPtest(TestData(hypdats[1], hypdats[2], -1, oCFs, Vector{String}([]), length(gts)))
# cwPtest(TestData(hypdats[2], hypdats[3], -1, oCFs, Vector{String}([]), length(gts)))
# cwPtest(TestData(hypdats[3], hypdats[4], -1, oCFs, Vector{String}([]), length(gts)))
# cwPtest(TestData(hypdats[4], hypdats[5], -1, oCFs, Vector{String}([]), length(gts)))


