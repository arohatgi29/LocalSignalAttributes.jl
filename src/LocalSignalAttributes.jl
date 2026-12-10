module LocalSignalAttributes

# Imports
using FFTW
using LinearAlgebra

# Includes
include("Ai2refl.jl")
include("Conjgrad.jl")
include("Deriv.jl")
include("Ricker.jl")
include("Smooth.jl")
include("SmoothDivision.jl")
include("Hilbert.jl")
include("LocalFrequency.jl")
include("LocalSimilarity.jl")
include("WarpScan.jl")
include("AmplitudeBalance.jl")
include("FindMinimum.jl")
include("DynamicProgramming.jl")
include("interpolate.jl")
include("DynamicProgTrajectory.jl")
include("AutoPicking.jl")
include("PartialSum.jl")
include("InterLeave.jl")
include("Depth2Time.jl")
include("InverseSpline.jl")
include("PostFilter.jl")
include("Regularization.jl")
include("Trim.jl")

# Exports
export conjgrad, 
       ricker, 
       smooth, 
       smooth_division,
       hilbert,
       local_frequency,
       local_similarity,
       warpscan,
       warpscan1
       autopick,
       depth2time
end