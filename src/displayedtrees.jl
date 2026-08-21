
# Near identical re-implementation of `PhyloNetworks.displayedtrees` that
# ensures the number of returned trees is `2^H`. PhyloNetworks can return
# fewer than `2^H` if e.g. removing one hybrid edge inherently removes
# another.

# function alldisplayedtrees(
#     net0::HybridNetwork,
#     gamma::Float64;
#     nofuse::Bool=false,
#     unroot::Bool=false,
#     multgammas::Bool=false,
#     keeporiginalroot::Bool=false
# )
#     trees = HybridNetwork[]
#     net = deepcopy(net0)
#     deletehybridthreshold!(net,gamma,nofuse,unroot, multgammas, keeporiginalroot)
#     alldisplayedtrees!(trees,net,nofuse,unroot, multgammas, keeporiginalroot)
#     return trees # should have length 2^net.numhybrids
# end

function PhyloNetworks.displayedtrees!(
    trees::Array{HybridNetwork,1},
    net::HybridNetwork,
    nofuse::Bool=false,
    unroot::Bool=false,
    multgammas::Bool=false,
    keeporiginalroot::Bool=false
)
	H0 = net.numhybrids;
    if isTree(net)
        # warning: no update of edges containroot (true) or boole1 and booln1 (-1) for cycle number
        push!(trees, net)
    else
        netmin = displayednetworks!(net, net.hybrid[1], nofuse, unroot, multgammas, keeporiginalroot)
		for j = net.numhybrids:(H0-1)
	        displayedtrees!(trees, j == H0 - 1 ? net : deepcopy(net), nofuse, unroot, multgammas, keeporiginalroot)
		end
		for j = netmin.numhybrids:(H0-1)
	        displayedtrees!(trees, j == H0 - 1 ? netmin : deepcopy(netmin), nofuse, unroot, multgammas, keeporiginalroot)
		end
    end
end

# net = readnewick("(t4,(#H4:1.0::0.21,(((((t2,#H1:1.0::0.448):1.0,(t7)#H3:3.481::0.9):16.854,(t1)#H2:1.0::0.587):6.365,((t5)#H1:1.0::0.552)#H4:1.0::0.79):1.0,(((t6,t3):1.011,#H2:1.0::0.413):9.325,#H3:1.0::0.1):9.327):2.702):1.0);");