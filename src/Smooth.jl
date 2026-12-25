
"""
Causal and anticausal integration in place.

Arguments:
- `x`: Input array
- `der`: Boolean flag indicating whether to compute derivatives (default: false)

Returns:
- Nothing (modifies `x` in place)
"""
function doubint!(x::Vector{T}, der=false) where T <: Real
    n = length(x)  
    ranges = der ? (1:n, ) : (1:n, n:-1:1)
    for range in ranges
        t = zero(T)
        for i in range
            t += x[i]
            x[i] = t
        end
    end
end

"""
Reflecting boundary conditions for smoothing.

Arguments:
- `t`: Input array with extra boundary elements
- `nb`: Smoothing radius

Returns:
- Array with reflecting boundaries applied
"""
function fold(t::Vector{T}, nb::Integer) where T <: Real 
    nt = length(t)
    n = nt - 2*nb
    # copy middle
    x = t[1+nb:n+nb]
    # reflections from the right side 
    for j in nb+n:2*n:nt
        for i in 1:min(n,nt-j); x[n+1-i] += t[j+i]; end
        for i in 1:min(n,nt-j-n); x[i] += t[j+n+i]; end
    end
    # reflections from the left side
    for j in nb+1:-2*n:1
        for i in 1:min(n,j-1); x[i] += t[j-i]; end
        for i in 1:min(n,j-1-n); x[n+1-i] += t[j-i-n]; end
    end
    return x
end

"""
Reflecting boundary conditions for smoothing (in-place version).

Arguments:
- `t`: Input array with extra boundary elements
- `x`: Output array to store the folded result
- `nb`: Smoothing radius

Returns:
- Nothing (modifies `x` in place)
"""
function fold!(t::Vector{T}, x::AbstractArray{T}, nb::Integer) where T <: Real 
    nt = length(t)
    n = nt - 2*nb
    # copy middle
    for i in 1:n
        x[i] = t[i+nb]
    end
    # reflections from the right side 
    for j in nb+n:2*n:nt
        for i in 1:min(n,nt-j); x[n+1-i] += t[j+i]; end
        for i in 1:min(n,nt-j-n); x[i] += t[j+n+i]; end
    end
    # reflections from the left side
    for j in nb+1:-2*n:1
        for i in 1:min(n,j-1); x[i] += t[j-i]; end
        for i in 1:min(n,j-1-n); x[n+1-i] += t[j-i-n]; end
    end
end

"""
Smoothing of a 1D signal by triangle filtering with reflecting boundaries.

Arguments:
- `x`: Input signal array
- `nb`: Smoothing radius
- `der`: Boolean flag indicating whether to compute derivatives (default: false)

Returns:
- Smoothed signal array of the same length as `x`
"""
function smooth(x::AbstractArray{T}, nb::Int, der=false) where T <: Real
    n = length(x)
    t = zeros(T,n+2*nb)
    for i in 1:n
        xi = x[i]/(nb*nb)
        t[i] -= xi
        t[i+nb] += 2*xi
        t[i+2*nb] -= xi
    end
    doubint!(t, der)
    return fold(t, nb)
end

"""
Smoothing of a 1D signal by triangle filtering with reflecting boundaries (in-place version).

Arguments:
- `x`: Input signal array to be modified in place
- `t`: Temporary array for intermediate computations (of length `length(x) + 2*nb`) - must be preallocated
- `nb`: Smoothing radius
- `der`: Boolean flag indicating whether to compute derivatives (default: false)

Returns:
- Nothing (modifies `x` in place)
"""
function smooth!(x::AbstractArray{T}, t::Vector{T}, nb::Int, der=false) where T <: Real
    n = length(x)
    fill!(t, zero(T))
    for i in 1:n
        xi = x[i]/(nb*nb)
        t[i] -= xi
        t[i+nb] += 2*xi
        t[i+2*nb] -= xi
    end
    doubint!(t, der)
    fold!(t, x, nb)
end

"""
Multidimensional smoothing of an array.

Arguments:
- `x`: Input array
- `nb`: Array of smoothing radii for each dimension
- `der`: Boolean flag indicating whether to compute derivatives (default: false)

Returns:
- Smoothed array of the same size as `x`
"""
function smooth(x::AbstractArray, nb::Array{Int}, der=false)
    y = copy(x)
    smooth!(y, nb, der)
    return y
end

"""
Multidimensional smoothing of an array (in-place version).
"""
function smooth!(x::AbstractArray, nb::Array{Int}, der=false)
    dmax = length(nb)
    # loop over dimensions
    for dim in 1:dmax
        rect = nb[dim]
        if rect <= 1 && !der
            continue # no smoothing needed for this dimension
        end
        t = zeros(eltype(x), size(x, dim)+2*rect)
        dims = Tuple(d for d in 1:dmax if d != dim)
        for inp in eachslice(x; dims=dims)
            smooth!(inp, t, rect, der)
        end
    end
end