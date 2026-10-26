# PhyloCLRT

Composite likelihood ratio tests and information criteria for selecting among phylogenetic
networks using gene tree topologies and branch lengths.

## Installation

```julia
using Pkg
Pkg.add("PhyloCLRT")
```

## Example

Networks must be rooted and have the same taxa. Here, gene trees are simulated from a
network with two hybrids (`h = 2`), and we choose among networks with `h = 0, 1, 2, 3`.

```julia
using PhyloCLRT, PhyloNetworks, PhyloCoalSimulations

net0 = readnewick("((((A:1.0,B:1.0):1.0,C:2.0):1.0,((D:1.0,E:1.0):1.0,F:2.0):1.0):1.0,((G:1.0,H:1.0):1.0,I:2.0):2.0);")
net1 = readnewick("((((A:1.0,(B:0.5)#H1:0.5::0.8):1.0,(#H1:0.5::0.2,C:1.0):1.0):1.0,((D:1.0,E:1.0):1.0,F:2.0):1.0):1.0,((G:1.0,H:1.0):1.0,I:2.0):2.0);")
net2 = readnewick("((((A:1.0,(B:0.5)#H1:0.5::0.8):1.0,(#H1:0.5::0.2,C:1.0):1.0):1.0,((D:1.0,(E:0.5)#H2:0.5::0.7):1.0,(#H2:0.5::0.3,F:1.0):1.0):1.0):1.0,((G:1.0,H:1.0):1.0,I:2.0):2.0);")
net3 = readnewick("((((A:1.0,(B:0.5)#H1:0.5::0.8):1.0,(#H1:0.5::0.2,C:1.0):1.0):1.0,((D:1.0,(E:0.5)#H2:0.5::0.7):1.0,(#H2:0.5::0.3,F:1.0):1.0):1.0):1.0,((G:1.0,(H:0.5)#H3:0.5::0.75):1.0,(#H3:0.5::0.25,I:1.0):1.0):2.0);")
nets = [net0, net1, net2, net3]

gts = simulatecoalescent(net2, 200, 1)
```

Every function below takes the composite likelihood model as its first argument: `:quartet`
(concordance factors only), `:marginal` (branch lengths only), `:joint` (both), or `:all` to
run all three.

**Sequential testing** compares each network to the next, most complex one with every
composite likelihood ratio test, and prints a table of p-values:

```julia
res = sequentialselection(:joint, nets, gts)
res.selected    # index in `nets` chosen by each test
```

**Information criteria** score every network (in any order):

```julia
res = icselection(:joint, nets, gts)
res.selected    # index in `nets` chosen by each criterion
```

**All three models at once** with `:all`, which prints a table for each model and returns a
named tuple with one entry per model (this takes about three times as long):

```julia
res = sequentialselection(:all, nets, gts)
res.quartet.selected
res.marginal.table
res.joint.fits

res = icselection(:all, nets, gts)
icscore(:all, :AIC, net2, gts)    # (quartet = ..., marginal = ..., joint = ...)
```

**Single tests and scores** are also available:

```julia
clrtest(:joint, :cLR, net1, net2, gts)    # also :cLRγ, :cLR1, :cLR2, :cLRI
icscore(:joint, :AIC, net2, gts)          # also :BIC, :CLIC, :AICΨ, :BICΨ
```

For p-values from a parametric bootstrap instead, see `parametricbootstrap`.

## License

MIT; see [LICENSE](LICENSE).
