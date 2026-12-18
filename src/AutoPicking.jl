using LocalSignalAttributes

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
    find_minimum(ic, nc, jc, c, prob, m, p)

    Find the minimum of a quadratic approximation given the current index `ic`, the number of elements `nc`,
    the jump `jc`, the central value `c`, and the probe vector `prob`.
    Assumes non-uniform spacing with distances `m` and `p` to the previous and next points, respectively.
    Returns the minimum value and its corresponding index.
"""
function find_minimum(ic::Integer, nc::Integer, jc::Integer, c::T, prob::Vector{T}, m, p) where T <: AbstractFloat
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
    # f(-m) = fm, f(0) = f0, f(p) = fp

    # compute the quadratic coefficient for the parabola fitting
    a = ((m*fp + p*fm)/(m+p) - f0)*2/(m*p)
	
    if a <= 0.0 # no quadratic minimum 
		if fm < f0 && fm < fp # fm is the minimum
		    return fm, ic-1
		end 
		if fp < f0 && fp < fm # fp is the minimum
		    return fp, ic+1
		end 
		return f0, ic
	end
	
    b = ((p*p*fm - m*m*fp)/(m+p) + f0*(m-p))/(m*p)
    x = b/a
	
    # check if outside the interval [-m, p]
    if x > p
		return fp, ic+1
	end
    if x < -m
		return fm, ic-1
	end
    
    if f0 < b*x/2 # must be positive
		return f0, ic
	end
	
    return f0-b*x/2, ic+x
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
    dynprog(i0, scan; an=1.0, gate=3)

    Perform dynamic programming to find the optimal path through the 2D `scan` array starting from index `i0`.
    The `an` parameter controls the pseudo-slowness, and `gate` limits the search window.
    Returns the next positions, the path indices, and the time array.
"""
function dynprog(i0::Integer, scan::AbstractMatrix{T}, coord::Array; an=1.0, gate=3) where T <: Real
	n1, n2 = size(scan)
	# pseudo-slowness
	weight = exp.(-scan') # exponential of the negative transpose
	dist = Array{T}(undef, n2, n2)
	prev = similar(dist)
	next = similar(dist)
	what = similar(weight)
	prob = Array{T}(undef, 2*gate-1)
	time = similar(weight)
	
    # precompute distance between two points inside one layer
	for i2 in 1:n2
        dist[i2, i2] = an 
        for j2 in i2+1:n2
		    dist[i2, j2] = sqrt((coord[i2]-coord[j2])^2+an^2)
            dist[j2, i2] = dist[i2, j2]  # symmetric matrix
        end
	end

    # initialize the first layer of the time array based on the starting index i0
	for i2 in 1:n2
        # average slowness inside the first layer
		w = (weight[i2,1]+weight[i0,1])/2 
        # travel time from i0 to i2 in the first layer
		time[i2,1] = abs(coord[i2]-coord[i0])*w 
	end
	
	for i2 in 1:n2
        # average slowness between the first and the second layer
		w = (weight[i2,2] + weight[i0,1])/2 
        # travel time from i0 in the first layer to i2 in the second layer
		prev[i2] = dist[i2, i0]*w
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
				w2 = (w + weight[i,i1-1])/2
                # traveltime from the previous layer to the current layer
				d = dist[i2, i]*w2 + prev[i]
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
            m = ic > 1 ? coord[ic] - coord[ic-1] : zero(T)
            p = ic < n2 ? coord[ic+1] - coord[ic] : zero(T)
	    	next[i2], what[i2, i1] = find_minimum(ic-ib,ie-ib-1,ib,c,prob, m, p)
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
    interpolate(f, slice, coord)

    Perform linear interpolation on the 1D `slice` array at fractional index `f`,
    using the coordinate array `coord` for spacing.
    Returns the interpolated value.
"""
function interpolate(f, slice::AbstractVector{T}, coord::Array) where T <: Real
	# linear interpolation with coordinate spacing
	n = length(slice)

    k = n
    for i in 1:n
        if f < coord[i]
            k = i-1
            break
        end
    end
 
    if (k > n-1) 
		return slice[n]
	end
    if (k < 1) 
		return slice[1]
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
	c, fc = findmin(next)   

    for i1 in n1:-1:1 # got back to the top layer
		traj[i1]=fc
		fc = interpolate(fc, @view(what[:,i1]))
	end
	
	return traj
end

"""
    dynprog_traj(next, what)

    Extract the trajectory from the dynamic programming results.
    `next` contains the next positions, and `what` contains the path indices.
    Returns the trajectory as an array of indices.
"""
function dynprog_traj(next::AbstractVector{T}, what::AbstractMatrix{T}, coord::Array) where T <: Real
	n2, n1 = size(what)
	traj = Array{T}(undef, n1)

    # minimum at the bottom 
	c, fc = findmin(next)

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
    `vel0` is the initial velocity, and `radius` controls the smoothing radius.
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
                it = floor(Int, ct)

                if it >= n2
                    ampl[i1, i3] = slice[i1, n2]
                elseif it < 1
                    ampl[i1, i3] = slice[i1, 1]
                else
                    ct -= it
                    ampl[i1, i3] = slice[i1, it] * (1.0 - ct) + slice[i1, it + 1] * ct
                end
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
