using LocalSignalAttributes
using Interpolations

"""
Compute the local similarity between a warped input signal and another signal.

Arguments:
- `inp`: Input signal array of size (n1, n2)
- `oth`: Other signal array of size (n1, n2)
- `time`: Time vector of length n1
- `gamma`: Array of stretch/squeeze factors
- `radius`: Radius for local similarity computation (default: [1,1,1])

Returns:
- Local similarity array of size (n1, length(gamma), n2)
"""
function warpscan(inp::AbstractMatrix{T}, oth::AbstractMatrix{T}, 
	              time::AbstractRange, gamma::AbstractRange; radius=[1,1,1], verb=false) where T <: Real
	n1, n2 = size(inp)
	ng = length(gamma)
	tmin, tmax = time[1], time[end]
	
	warp = zeros(eltype(inp), n1, ng, n2)
	other = similar(warp)
	
	for i2 in 1:n2 # loop over traces
		intp = cubic_spline_interpolation(time, view(inp, :, i2))
		for ig in 1:ng # loop over stretch/squeeze
			for i1 in 1:n1
				τ = time[i1]*gamma[ig]
				if tmin <= τ <= tmax
					warp[i1, ig, i2] = intp(τ)
				end
				other[i1, ig, i2] = oth[i1, i2]
			end
		end
	end

	return local_similarity(warp, other, radius; verb=verb)
end

"""
Compute the local similarity between a warped input signal and another signal (1D version).

Arguments:
- `inp`: Input signal array of length n1
- `oth`: Other signal array of length n1
- `time`: Time vector of length n1
- `gamma`: Array of stretch/squeeze factors
- `radius`: Radius for local similarity computation (default: [1,1])

Returns:
- Local similarity array of size (n1, length(gamma))
"""
function warpscan1(inp::AbstractVector{T}, oth::AbstractVector{T}, time::AbstractRange, gamma::AbstractRange; radius=[1, 1], verb=false) where T <: Real
	n1 = length(inp)
	ng = length(gamma)
	tmin, tmax = time[1], time[end]
	
	warp = zeros(eltype(inp), n1, ng)
	other = similar(warp)
	
	intp = cubic_spline_interpolation(time, inp)
	for ig in 1:ng # loop over stretch/squeeze
		for i1 in 1:n1
			τ = time[i1]*gamma[ig]
			if tmin <= τ <= tmax
				warp[i1, ig] = intp(τ)
			end
			other[i1, ig] = oth[i1]
		end
	end

	return local_similarity(warp, other, radius; verb=verb)
end

"""
	warp1

    Perform 1D warping of the input signal `inp` according to the stretch/squeeze factors `gamma`.
    Returns the warped signal array of the same size as `inp`.
"""
function warp1(inp::AbstractMatrix{T}, time::AbstractRange, gamma::AbstractMatrix{T}) where T <: Real
	n1, n2 = size(inp)
	warped = similar(inp)
	tmin, tmax = time[1], time[end]
	
	for i2 in 1:n2 # loop over traces
		intp = cubic_spline_interpolation(time, inp[:, i2])
		for i1 in 1:n1
			τ = time[i1]*gamma[i1,i2]
			if tmin <= τ <= tmax	
				warped[i1, i2] = intp(τ)
			else
				warped[i1, i2] = zero(eltype(inp))
			end
		end
	end

	return warped
end	