"""
    find_minimum(ic, nc, jc, c, prob)

    Find the minimum of a quadratic approximation given the current index `ic`, the number of elements `nc`,
    the jump `jc`, the central value `c`, and the probe vector `prob`.
    Returns the minimum value and its corresponding index.
"""
function find_minimum(ic::Integer, nc::Integer, jc::Integer, c::T, prob::Vector{T}) where T <: AbstractFloat
    # c is the central value at the current index prob[ic]
    # fm, f0, fp represent the values at the previous, current, and next indices respectively
    if 1==ic # left boundary
		ic += 1
		fm, f0, fp = c, prob[ic], prob[ic+1]
	elseif nc==ic # right boundary
		ic -= 1
		fm, f0, fp = prob[ic-1], prob[ic], c
    else
		fm, f0, fp = prob[ic-1], c, prob[ic+1]
	end

    # jump to the absolute index based on the current index and the jump value
	ic += jc

    # problem setting: f(x) = a/2*x^2 - b*x + f0, where a and b are computed from fm, f0, fp
    # f(-1) = fm, f(0) = f0, f(1) = fp

    # compute the quadratic coefficient for the parabola fitting
    a = fm+fp-2*f0
	
    if a <= 0.0 # no quadratic minimum 
		if fm < f0 && fm < fp # fm is the minimum
		    return fm, ic-1
		end 
		if fp < f0 && fp < fm # fp is the minimum
		    return fp, ic+1
		end 
		return f0, ic
	end
	
    b = (fm-fp)/2
    x = b/a
	
    # check if outside the interval [-1, 1]
    if x > one(T)
		return fp, ic+1
	end
    if x < -one(T)
		return fm, ic-1
	end

    if f0 < b*x/2 # must be positive
		return f0, ic
	end
	
    return f0-b*x/2, ic+x
end

"""
    find_minimum(ic, nc, jc, c, prob, coord)

    Find the minimum of a quadratic approximation given the current index `ic`, the number of elements `nc`,
    the jump `jc`, the central value `c`, and the probe vector `prob`.
    Assumes non-uniform spacing with coordinates given by `coord`. 
    Returns the minimum value and its corresponding coordinate.
"""
function find_minimum(ic::Integer, nc::Integer, jc::Integer, c::T, prob::Vector{T}, coord::AbstractVector) where T <: AbstractFloat
    # c is the central value at the current index prob[ic]
    # fm, f0, fp represent the values at the previous, current, and next indices respectively
    if 1==ic # left boundary
		ic += 1
		fm, f0, fp = c, prob[ic], prob[ic+1]
	elseif nc==ic # right boundary
		ic -= 1
		fm, f0, fp = prob[ic-1], prob[ic], c
    else
		fm, f0, fp = prob[ic-1], c, prob[ic+1]
	end

    # jump to the absolute index based on the current index and the jump value
	ic += jc

    if 1==ic # left boundary
        m = coord[ic+1] - coord[ic]
    else
        m = coord[ic] - coord[ic-1]
    end
    if length(coord)==ic # right boundary
        p = coord[ic] - coord[ic-1]
    else
        p = coord[ic+1] - coord[ic]
    end

    # problem setting: f(x) = a/2*x^2 - b*x + f0, where a and b are computed from fm, f0, fp
    # f(-m) = fm, f(0) = f0, f(p) = fp

    # compute the quadratic coefficient for the parabola fitting
    a = ((m*fp + p*fm)/(m+p) - f0)*2/(m*p)
	
    if a <= 0.0 # no quadratic minimum 
		if fm < f0 && fm < fp # fm is the minimum
		    return fm, coord[ic-1]
		end 
		if fp < f0 && fp < fm # fp is the minimum
		    return fp, coord[ic+1]
		end 
		return f0, coord[ic]
	end
	
    b = ((p*p*fm - m*m*fp)/(m+p) + f0*(m-p))/(m*p)
    x = b/a
	
    # check if outside the interval [-m, p]
    if x > p
		return fp, coord[ic+1]
	end
    if x < -m
		return fm, coord[ic-1]
	end
    
    if f0 < b*x/2 # must be positive
		return f0, coord[ic]
	end
	
    return f0-b*x/2, coord[ic]+x
end

"""
    dynprog(i0, scan; an=1.0, gate=3)

    Perform dynamic programming to find the optimal path through the 2D `scan` array starting from index `i0`.
    The `an` parameter controls the pseudo-slowness, and `gate` limits the search window.
    Returns the next positions, the path indices, and the time array.
"""
function dynprog(i0::Integer, scan::AbstractMatrix{T}; an=1.0, gate=3) where T <: Real 
	n1, n2 = size(scan)
	# pseudo-slowness
	weight = exp.(-scan') # exponential of the negative transpose
	dist = Array{T}(undef, n2)
	prev = similar(dist)
	next = similar(dist)
	what = similar(weight)
	prob = Array{T}(undef, 2*gate-1)
	time = similar(weight)
	
    # precompute distance between two points inside one layer
	for i2 in 1:n2
		dist[i2] = sqrt((i2-1)^2+an^2)
	end

    # initialize the first layer of the time array based on the starting index i0
	for i2 in 1:n2
        # average slowness inside the first layer
		w = (weight[i2,1]+weight[i0,1])/2 
        # travel time from i0 to i2 in the first layer
        what[i2,1] = i0
		time[i2,1] = abs(i2-i0)*w 
	end
	
	for i2 in 1:n2
        # average slowness between the first and the second layer
		w = (weight[i2,2]+weight[i0,1])/2 
        # travel time from i0 in the first layer to i2 in the second layer
		prev[i2] = dist[1+abs(i2-i0)]*w
        # where the ray comes from in the previous layer
		what[i2,2] = i0
		time[i2,2] = prev[i2]
	end
	
    for i1 in 3:n1
		for i2 in 1:n2
		    w = weight[i2, i1]
            # search window boundaries for the current layer
		    ib, ie = max(i2-gate, 0), min(i2+gate, n2+1)
		    c = typemax(T) # infinity
	    	ic = 0
	    	for i in ib+1:ie-1
                # average slowness between the current and previous layer
				w2 = (w+weight[i,i1-1])/2
                # traveltime from the previous layer to the current layer
				d = dist[1+abs(i2-i)]*w2+prev[i]
                # index relative to the beginning of the search window
				it = i-ib 
                prob[it]=d
				if (d < c) 
                    # find minimal travel time and its index within the search window
		    		c =	d  
				    ic = it
				end
			end
            # refine the minimum travel time within the search window   
	    	next[i2], what[i2, i1] = find_minimum(ic,ie-ib-1,ib,c,prob)
		end
		prev .= next
		time[:,i1] .= prev
	end
	return next, what, time
end

"""
    dynprog(i0, scan, coord; an=1.0, gate=3)

    Perform dynamic programming to find the optimal path through the 2D `scan` array starting from index `i0` 
    using non-uniform coordinates defined by `coord`.
    The `an` parameter controls the pseudo-slowness, and `gate` limits the search window.
    Returns the next positions, the path coordinates, and the time array.
"""
function dynprog(i0::Integer, scan::AbstractMatrix{T}, coord::AbstractVector; an=1.0, gate=3) where T <: Real
	n1, n2 = size(scan)
	# pseudo-slowness
	weight = exp.(-scan') # exponential of the negative transpose
	prev = Array{T}(undef, n2)
	next = similar(prev)
	what = similar(weight)
	prob = Array{T}(undef, 2*gate-1)
	time = similar(weight)

    # initialize the first layer of the time array based on the starting index i0
	for i2 in 1:n2
        # average slowness inside the first layer
		w = (weight[i2,1]+weight[i0,1])/2 
        # travel time from i0 to i2 in the first layer
        what[i2,1] = coord[i0]
		time[i2,1] = abs(coord[i2]-coord[i0])*w 
	end
	
	for i2 in 1:n2
        # average slowness between the first and the second layer
		w = (weight[i2,2] + weight[i0,1])/2 
        # travel time from i0 in the first layer to i2 in the second layer
        prev[i2] = sqrt((coord[i2]-coord[i0])^2+an^2)*w
        # where the ray comes from in the previous layer
		what[i2,2] = coord[i0]
		time[i2,2] = prev[i2]
	end
	
    for i1 in 3:n1
		for i2 in 1:n2
		    w = weight[i2, i1]
            # search window boundaries for the current layer
		    ib, ie = max(i2-gate, 0), min(i2+gate, n2+1)
		    c = typemax(T) # infinity
	    	ic = 0
	    	for i in ib+1:ie-1
                # average slowness between the current and previous layer
				w2 = (w + weight[i,i1-1])/2
                # traveltime from the previous layer to the current layer
                d = sqrt((coord[i2]-coord[i])^2+an^2)*w2 + prev[i]
                # index relative to the beginning of the search window
				it = i-ib 
                prob[it]=d
				if (d < c) 
                    # find minimal travel time and its index within the search window
		    		c =	d  
				    ic = i
				end
			end
            # refine the minimum travel time within the search window   
	    	next[i2], what[i2, i1] = find_minimum(ic-ib,ie-ib-1,ib,c,prob, coord)
		end
		prev .= next
		time[:,i1] .= prev
	end
	return next, what, time
end

"""
    interpolate(f, slice)

    Perform linear interpolation on the 1D `slice` array at fractional index `f`.
    Returns the interpolated value.
"""
function interpolate(f, slice::AbstractVector{T}) where T <: Real
	# linear interpolation
	n = length(slice)
    k = floor(Int, f)
	
    if (k > n-1) 
		return slice[n]
	end
    if (k < 1) 
		return slice[1]
	end

	w = f-k
    return slice[k]*(1.0-w) + slice[k+1]*w
end

"""
    Round `x` to the nearest index in the `coord` array.
    Returns an integer in the range [1, length(coord)].
"""
function nround(x, coord::AbstractVector)
    n = length(coord)
    k = searchsortedfirst(coord, x)
    if k <= 1
        return 1
    elseif k > n
        return n
    elseif x - coord[k-1] <= coord[k] - x
        return k-1
    else
        return k
    end
end

"""
    interpolate(f, slice, coord)

    Perform linear interpolation on the 1D `slice` array at fractional index `f`,
    using the coordinate array `coord` for spacing.
    Returns the interpolated value.
"""
function interpolate(f, slice::AbstractVector{T}, coord::AbstractVector) where T <: Real
	# linear interpolation with coordinate spacing
	n = length(slice)

    k = searchsortedlast(coord, f)
    if k == 0
        return slice[1]
    end
    if k == n
        return slice[n]
    end 

	w = (f - coord[k]) / (coord[k+1] - coord[k])
    return slice[k]*(1.0-w) + slice[k+1]*w
end

"""
    dynprog_traj(next, what)

    Extract the trajectory from the dynamic programming results.
    `next` contains the next positions, and `what` contains the path indices.
    Returns the trajectory as an array of indices.
"""
function dynprog_traj(next::AbstractVector{T}, what::AbstractMatrix{T}) where T <: Real
	n2, n1 = size(what)
	traj = Array{T}(undef, n1)

    # minimum at the bottom 
	fc = argmin(next)   

    for i1 in n1:-1:1 # got back to the top layer
		traj[i1]=fc
		fc = interpolate(fc, @view(what[:,i1]))
	end
	
	return traj
end

"""
    dynprog_traj(next, what, coord)

    Extract the trajectory from the dynamic programming results using the coordinate array `coord`.
    `next` contains the next positions, and `what` contains the path indices.
    Returns the trajectory as an array of coordinates.
"""
function dynprog_traj(next::AbstractVector{T}, what::AbstractMatrix{T}, coord::AbstractVector) where T <: Real
	n2, n1 = size(what)
	traj = Array{T}(undef, n1)

    # minimum at the bottom 
	fc = coord[argmin(next)]

    for i1 in n1:-1:1 # got back to the top layer
		traj[i1]=fc
		fc = interpolate(fc, @view(what[:,i1]), coord)
	end
	
	return traj
end

"""
    autopick(scan; an=1.0, gate=3, smooth=true, o2=0.0, d2=1.0, start=o2, radius=[1, 1])

    Perform automatic picking on the 3D `scan` array.
    The `an` parameter controls the pseudo-slowness, `gate` limits the search window,
    `smooth` enables smoothing, `o2` and `d2` define the coordinate transformation,
    `start` defines the starting coordinate, and `radius` controls the smoothing radius.
    Returns the picked positions.
"""
function autopick(scan; an=1.0, gate=3, smooth=true, o2=0.0, d2=1.0, start=o2, radius=[1, 1])
    n = size(scan)
    if length(n) < 3
        n1, n2 = n
        n3 = 1
    else
        n1, n2, n3 = n
    end

    pick = Array{eltype(scan)}(undef, n1, n3)
    if smooth
        ampl = similar(pick)
    end

    i0 = min(max(1, round(Int, 1.0 + (start - o2) / d2)), n2)

    for i3 in 1:n3
        slice = scan[:, :, i3] # 2D slice
        next, what = dynprog(i0, slice; an=an, gate=gate)
        pick[:, i3] = dynprog_traj(next, what)

        if smooth
            for i1 in 1:n1
                ct = pick[i1, i3]
                ampl[i1, i3] = interpolate(ct, @view(slice[i1, :]))
            end
        end
    end

    pick .= (pick .- 1) * d2 .+ o2

    if smooth
        pick .= (pick .- start) .* ampl
        pick .= smooth_division(pick, ampl, radius) .+ start
    end

    return pick
end

"""
    autopick(scan, coord; an=1.0, gate=3, smooth=true, start=o2, radius=[1, 1])

    Perform automatic picking on the 3D `scan` array using nonuniform spacing defined by `coord` coordinates.
    The `an` parameter controls the pseudo-slowness, `gate` limits the search window,
    `start` defines the starting coordinate, and `radius` controls the smoothing radius.
    Returns the picked positions.
"""
function autopick(scan, coord; an=1.0, gate=3, smooth=true, start=coord[1], radius=[1, 1])
    n = size(scan)
    if length(n) < 3
        n1, n2 = n
        n3 = 1
    else
        n1, n2, n3 = n
    end

    pick = Array{eltype(scan)}(undef, n1, n3)
    if smooth
        ampl = similar(pick)
    end

    i0 = min(max(1, nround(start, coord)), n2)

    for i3 in 1:n3
        slice = scan[:, :, i3] # 2D slice
        next, what = dynprog(i0, slice, coord; an=an, gate=gate)
        pick[:, i3] = dynprog_traj(next, what, coord)

        if smooth
            for i1 in 1:n1
                ct = pick[i1, i3]
                ampl[i1, i3] = interpolate(ct, @view(slice[i1, :]), coord)
            end
        end
    end

    if smooth
        pick .= (pick .- start) .* ampl
        pick .= smooth_division(pick, ampl, radius) .+ start
    end

    return pick
end

