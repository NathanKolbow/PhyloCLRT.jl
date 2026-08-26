
function DDSEtest(hypdats::Vector{HypothesisData}, ngt::Int64)
	hs = [d.topology.numhybrids for d in hypdats]
	logliks = SNaQscore.([d.topology for d in hypdats])
	scores = .-DDSEpenalties(logliks, hs, ngt)
	return (besth = hs[findmax(scores)[2]], scores = scores)
end

function DDSEpenalties(logliks::Vector{Float64}, hs::Vector{Int64}, ngt::Int64)::Vector{Float64}
	@rput logliks
	@rput hs
	@rput ngt
	R"""
		library(capushe)
		library(tidyverse)
		smalldf <- data.frame(name = paste0(hs), penshape = hs+1, complexity = hs+1, contrast = -logliks)
		df <- uncount(smalldf, 10)
		cap <- capushe(df, ngt)
		scores <- smalldf$contrast + 2.0 * cap@DDSE@kappa * smalldf$penshape
	"""
	@rget scores
	return scores
end


function Djumptest(hypdats::Vector{HypothesisData}, ngt::Int64)
	hs = [d.topology.numhybrids for d in hypdats]
	logliks = SNaQscore.([d.topology for d in hypdats])
	besth = Djumpbestmodel(logliks, hs, ngt)
	return (besth = besth, scores = [h == besth ? 1.0 : 0.0 for h in hs])
end

function Djumpbestmodel(logliks::Vector{Float64}, hs::Vector{Int64}, ngt::Int64)::Int64
	@rput logliks
	@rput hs
	@rput ngt
	R"""
		library(capushe)
		library(tidyverse)
		df <- data.frame(name = paste0(hs), penshape = hs+1, complexity = hs+1, contrast = -logliks) %>%
			uncount(50)
		cap <- capushe(df, ngt)
		djumpmodel <- cap@Djump@model
	"""
	@rget djumpmodel
	return parse(Int64, djumpmodel)
end

