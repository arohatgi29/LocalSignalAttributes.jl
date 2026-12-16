module LocalSignalAttributes

# Imports
using FFTW
using LinearAlgebra

# Includes
include("Ai2refl.jl")
include("Conjgrad.jl")
include("Ricker.jl")
include("Smooth.jl")
include("SmoothDivision.jl")
include("LocalFrequency.jl")
include("LocalSimilarity.jl")
include("WarpScan.jl")
include("AmplitudeBalance.jl")
include("AutoPicking.jl")

# Exports
export conjgrad, 
       ricker, 
       smooth, 
       smooth_division,
       local_frequency,
       local_similarity,
       warpscan,
       warpscan1,
       warp1,
       abalance,
       autopick
end