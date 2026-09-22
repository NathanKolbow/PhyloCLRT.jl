# `compute_Jacobian`: averaged outer products of per-gene-tree score vectors

Random.seed!(2)
net = generate_network(6, 1, 1.0, 0.3)
gts = simulatecoalescent(net, 30, 1)
eqns, _, params, _ = SNaQ.findquartetequations(net)

J = PhyloCLRT.compute_Jacobian(net, eqns, gts)
@test size(J) == (length(params), length(params))
@test all(isfinite, J)
@test J ≈ J'
@test minimum(eigvals(Symmetric(J))) > -1e-10   # sum of outer products is PSD
