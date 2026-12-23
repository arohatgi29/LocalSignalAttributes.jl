"""
    Smooth division using conjugate gradient method with shaping regularization by smoothing.

Arguments:
- `numerator`: Numerator array
- `denominator`: Denominator array
- `radius`: Smoothing radius
- `niter`: Number of iterations (default: 100)
- `verb`: Verbosity flag (default: false)

Returns:
- Array representing the smooth division result
"""
function smooth_division(numerator::AbstractArray, denominator::AbstractArray, radius::Vector{Int}; 
    niter=100, verb=false)
    n = length(numerator)
    p0 = similar(numerator)
    fill!(p0, zero(eltype(p0)))
    x = copy(p0)
    # normalization
    norm = sum(abs2, denominator)
    if iszero(norm)
        return x
    end
    norm = sqrt(n/norm)
    scale = denominator * norm
    # weighting function (self-adjoint, so forward and adjoint are the same)
    weight!(forw, input, output) = (@. output = scale * input)
    # shaping function (self-adjoint, so forward and adjoint are the same)
    shape!(input) = smooth!(input, radius)
    conjgrad!(weight!, shape!, numerator * norm, p0, x; 
              ϵ=1.0, niter=niter, tolerance=1.0e-7, verb=verb)
    return x
end 
