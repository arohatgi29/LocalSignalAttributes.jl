module LocalSignalAttributes
# This module provides a collection of functions for local signal attributes
# including smoothing, local frequency estimation, local similarity computation, and more.

# external dependencies
using Interpolations

# Includes
include("Conjgrad.jl")
include("Smooth.jl")
include("SmoothDivision.jl")
include("LocalFrequency.jl")
include("LocalSimilarity.jl")
include("WarpScan.jl")
include("AmplitudeBalance.jl")
include("AutoPicking.jl")

# Exports
export conjgrad, 
       conjgrad!,
       smooth, 
       smooth!,
       smooth_division,
       local_frequency,
       local_similarity,
       warpscan,
       warpscan1,
       warp1,
       abalance,
       autopick
end
