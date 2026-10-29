# PhyloCLRT.jl

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Julia](https://img.shields.io/badge/Julia-%E2%89%A5%201.10-9558B2.svg)](https://julialang.org)

**PhyloCLRT** is a Julia package for selecting among phylogenetic networks with composite
likelihood. Given a set of candidate rooted networks and a sample of gene trees, it fits each
network's numerical parameters and compares the networks with composite likelihood ratio tests
(CLRTs) and composite likelihood information criteria, using gene tree topologies, branch lengths,
or both.

## Contents

- [Overview](#overview)
- [Installation](#installation)
- [Quick start](#quick-start)
- [Available tests and criteria](#available-tests-and-criteria)
- [Citation](#citation)

## Overview

Every user-facing function takes the composite likelihood model as its first argument:

| Model       | Data used                                          |
| ----------- | -------------------------------------------------- |
| `:quartet`  | Quartet concordance factors (as in SNaQ)           |
| `:marginal` | Gene tree branch lengths                           |
| `:joint`    | Concordance factors and branch lengths together    |
| `:all`      | Runs all three and returns one result per model    |

The main entry points are:

- `sequentialselection`: sequential CLRTs over networks of increasing complexity.
- `icselection`: information-criterion scores for any set of candidate networks.
- `clrtest` and `icscore`: a single test or score.
- `parametricbootstrap`: p-values from a parametric bootstrap.

All candidate networks must be rooted and share the same taxa. The `:quartet` and `:marginal`
models also require every gene tree to contain every taxon.

## Installation

PhyloCLRT requires Julia 1.10 or later and is not yet registered in the General registry. It
depends on the `lazysnaq` branch of [SNaQ.jl](https://github.com/JuliaPhylo/SNaQ.jl), which should
be installed first:

```julia
using Pkg
Pkg.add(url="https://github.com/JuliaPhylo/SNaQ.jl", rev="lazysnaq")
Pkg.add(url="https://github.com/NathanKolbow/PhyloCLRT")
```

## Quick start

Simulate 200 gene trees from a network with two hybrids (`net2`), then choose among candidate
networks with zero to three hybrids:

```julia
using PhyloCLRT, PhyloNetworks, PhyloCoalSimulations

net0 = readnewick("((((A:1.0,B:1.0):1.0,C:2.0):1.0,((D:1.0,E:1.0):1.0,F:2.0):1.0):1.0,((G:1.0,H:1.0):1.0,I:2.0):2.0);")
net1 = readnewick("((((A:1.0,(B:0.5)#H1:0.5::0.8):1.0,(#H1:0.5::0.2,C:1.0):1.0):1.0,((D:1.0,E:1.0):1.0,F:2.0):1.0):1.0,((G:1.0,H:1.0):1.0,I:2.0):2.0);")
net2 = readnewick("((((A:1.0,(B:0.5)#H1:0.5::0.8):1.0,(#H1:0.5::0.2,C:1.0):1.0):1.0,((D:1.0,(E:0.5)#H2:0.5::0.7):1.0,(#H2:0.5::0.3,F:1.0):1.0):1.0):1.0,((G:1.0,H:1.0):1.0,I:2.0):2.0);")
net3 = readnewick("((((A:1.0,(B:0.5)#H1:0.5::0.8):1.0,(#H1:0.5::0.2,C:1.0):1.0):1.0,((D:1.0,(E:0.5)#H2:0.5::0.7):1.0,(#H2:0.5::0.3,F:1.0):1.0):1.0):1.0,((G:1.0,(H:0.5)#H3:0.5::0.75):1.0,(#H3:0.5::0.25,I:1.0):1.0):2.0);")
nets = [net0, net1, net2, net3]

gts = simulatecoalescent(net2, 200, 1)
```

### Sequential testing

Each network is tested against the next, more complex one with every CLRT, and a table of
p-values is printed:

```julia
res = sequentialselection(:quartet, nets, gts);
res.selected    # index in `nets` chosen by each test
```

### Information criteria

Every network is scored, and candidates may be given in any order:

```julia
res = icselection(:joint, nets, gts);
res.selected    # index in `nets` chosen by each criterion
```

### All models at once

With `:all`, a table is printed for each model and a named tuple with one entry per model is
returned. This takes roughly three times as long as a single model.

```julia
res = sequentialselection(:all, nets, gts);
res.quartet.selected
res.marginal.table
res.joint.fits

res = icselection(:all, nets, gts);
icscore(:all, :AIC, net2, gts)    # (quartet = ..., marginal = ..., joint = ...)
```

### Single tests and scores

```julia
clrtest(:joint, :cLR, net1, net2, gts);
icscore(:joint, :AIC, net2, gts);
```

## Available tests and criteria

**Composite likelihood ratio tests** (the `test` argument of `clrtest`, and the `tests` keyword
of `sequentialselection`):

| Test              | Nested only | Description                                                        |
| ----------------- | :---------: | ------------------------------------------------------------------ |
| `:cLR`            | yes         | CLR statistic against a weighted χ² reference distribution         |
| `:cLRγ`           | yes         | Weighted χ² reference restricted to the inheritance (γ) parameters |
| `:cLR1`           | yes         | First-order (mean) adjusted CLR statistic                          |
| `:cLR2`           | yes         | Second-order (Satterthwaite) adjusted CLR statistic                |
| `:cLRI`           | yes         | Invariant adjusted CLR statistic                                   |
| `:ESCLRT`         | no          | Equation-stratified CLRT (`:quartet` model; see `stratifiedclrt`)  |
| `:VuongNonNested` | no          | Vuong's test for non-nested models (see `vuongnonnested`)          |

**Information criteria** (the `ic` argument of `icscore`, and the `ics` keyword of
`icselection`): `:AIC`, `:BIC`, `:CLIC`, `:AICΨ`, and `:BICΨ`. Lower scores are better.

Full details on arguments and return values are in each function's docstring, e.g. `?clrtest`
in the Julia REPL.

## Citation

If you use PhyloCLRT in your research, please cite it as:

```bibtex
@software{kolbow_phyloclrt,
  author = {Kolbow, Nathan},
  title  = {{PhyloCLRT.jl}: Composite likelihood ratio tests for phylogenetic networks},
  url    = {https://github.com/NathanKolbow/PhyloCLRT},
  year   = {2026},
}
```

## License

PhyloCLRT is released under the MIT License; see [LICENSE](LICENSE).
