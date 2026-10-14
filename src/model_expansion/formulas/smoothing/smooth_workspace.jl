
"""
Preallocated arrays that the in-place smoothed derivative functions (`smooth_df!`, `smooth_d2f!`, ...)
write into, so that no new arrays are needed for each observation.
"""
struct SmoothWorkspace
	grad::Vector{Float64}
	graddist::Vector{Float64}
	gradsum::Vector{Float64}
	hess::Matrix{Float64}
	hessdist::Matrix{Float64}
	hesssum::Matrix{Float64}
	hesstotal::Matrix{Float64}
end
SmoothWorkspace(nparam::Int64) = SmoothWorkspace(
	zeros(nparam), zeros(nparam), zeros(nparam),
	zeros(nparam, nparam), zeros(nparam, nparam), zeros(nparam, nparam), zeros(nparam, nparam)
)
SmoothWorkspace(d::QTDistribution) = SmoothWorkspace(length(d.numbermap))
SmoothWorkspace(d::TDistribution) = SmoothWorkspace(d.qtdist)

threaded_workspaces(d) = [SmoothWorkspace(d) for _ = 1:Threads.maxthreadid()]
