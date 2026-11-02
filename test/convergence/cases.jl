# Networks, data sets and fitting cases for the convergence tests. Gene trees and start
# networks are generated once by `generate_data.jl` and stored in `data/`, so that every
# version of the package is checked on exactly the same inputs.

# Generating (true) networks and the networks that are fit. Leaf edge lengths only matter for simulation.
const CONV_NETS = Dict{String, String}(
	"n5h1" => "((A:1,(B:1)#H1:0.5::0.7):0.6,((#H1:0.4::0.3,C:1):0.7,(D:1,E:1):0.5):0.4);",
	"n6h0" => "(((A:1,B:1):0.8,C:1):0.6,((D:1,E:1):0.5,F:1):0.9);",
	"n6h1" => "(((A:1,(B:1)#H1:0.4::0.7):0.8,(#H1:0.3::0.3,C:1):0.5):0.6,((D:1,E:1):0.5,F:1):0.9);",
	"n6h2" => "(((A:1,(B:1)#H1:0.4::0.7):0.8,(#H1:0.3::0.3,C:1):0.5):0.6,((D:1,(E:1)#H2:0.3::0.8):0.5,(#H2:0.2::0.2,F:1):0.7):0.9);",
	"n7h0" => "(((A:1,B:1):0.4,(C:1,D:1):0.9):0.5,((E:1,F:1):0.3,G:1):0.7);",
	"n7h1" => "(((A:1,B:1):0.4,(C:1,(D:1)#H1:0.5::0.9):0.9):0.5,((E:1,F:1):0.3,(#H1:0.2::0.1,G:1):0.7):0.7);",
	"n8h1" => "((((A:1,B:1):0.5,((C:1,D:1):0.4)#H1:0.3::0.75):0.7,(#H1:0.6::0.25,E:1):0.9):0.5,((F:1,G:1):0.8,H:1):1.2);",
	"n8h2" => "((((A:1,(B:1)#H1:0.5::0.8):1.0,(#H1:0.5::0.2,C:1):0.3):0.6,((D:1,(E:1)#H2:0.5::0.7):0.4,(#H2:0.5::0.3,F:1):0.8):0.7):0.5,(G:1,H:1):1.1);",
)

# Gene trees are simulated from `net` with fully dependent inheritance (ρ = 1).
const CONV_DATASETS = [
	(name="n5h1_100", net="n5h1", ngt=100, seed=1501),
	(name="n6h0_200", net="n6h0", ngt=200, seed=1601),
	(name="n6h1_100", net="n6h1", ngt=100, seed=1611),
	(name="n6h1_300", net="n6h1", ngt=300, seed=1612),
	(name="n6h2_300", net="n6h2", ngt=300, seed=1621),
	(name="n7h0_200", net="n7h0", ngt=200, seed=1701),
	(name="n8h1_300", net="n8h1", ngt=300, seed=1811),
	(name="n8h1_500", net="n8h1", ngt=500, seed=1812),
	(name="n8h2_300", net="n8h2", ngt=300, seed=1821),
]

# `fit` is fit to `data`. When `fit` differs from the generating network, the true parameters
# are the generating network's placed into `fit` (only nested fits are allowed). `nrandom` random
# starts are used along with the truth and a default start. Models: :QT (joint), :T (marginal), :Q (quartet).
const CONV_CASES = [
	(name="joint_n6h0",        model=:QT, data="n6h0_200", fit="n6h0", nrandom=4, seed=11),
	(name="joint_n6h1",        model=:QT, data="n6h1_300", fit="n6h1", nrandom=4, seed=12),
	(name="joint_n6h2",        model=:QT, data="n6h2_300", fit="n6h2", nrandom=4, seed=13),
	(name="joint_n8h1",        model=:QT, data="n8h1_300", fit="n8h1", nrandom=4, seed=14),
	(name="joint_n8h1_500",    model=:QT, data="n8h1_500", fit="n8h1", nrandom=2, seed=15),
	(name="joint_n8h2",        model=:QT, data="n8h2_300", fit="n8h2", nrandom=4, seed=16),
	(name="joint_n7_null_h0",  model=:QT, data="n7h0_200", fit="n7h0", nrandom=3, seed=17),
	(name="joint_n7_null_h1",  model=:QT, data="n7h0_200", fit="n7h1", nrandom=4, seed=18),
	(name="marginal_n5h1",     model=:T,  data="n5h1_100", fit="n5h1", nrandom=3, seed=21),
	(name="marginal_n6h1",     model=:T,  data="n6h1_100", fit="n6h1", nrandom=2, seed=22),
	(name="quartet_n6h1",      model=:Q,  data="n6h1_300", fit="n6h1", nrandom=4, seed=31),
	(name="quartet_n8h2",      model=:Q,  data="n8h2_300", fit="n8h2", nrandom=4, seed=32),
	(name="quartet_n7_null_h0",model=:Q,  data="n7h0_200", fit="n7h0", nrandom=3, seed=33),
	(name="quartet_n7_null_h1",model=:Q,  data="n7h0_200", fit="n7h1", nrandom=4, seed=34),
]

# Pairs of cases fit to the same gene trees where the second network contains the first,
# so the second's maximized log-likelihood must be at least the first's.
const CONV_NESTED = [
	("joint_n7_null_h0", "joint_n7_null_h1"),
	("quartet_n7_null_h0", "quartet_n7_null_h1"),
]
