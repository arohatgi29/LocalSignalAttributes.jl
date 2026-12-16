using LocalSignalAttributes

"""
    Digital Hilbert transform

    Computes the analytic signal using the Hilbert transform.
    Returns the imaginary part of the analytic signal.
"""
function hilbert(x::Vector{T}; order=100) where T <: Real
    n = length(x) # nt
    t, y = deepcopy(x), similar(x) # h, trace2
    c = 1/2
    c2 = c*c
    for it in order:-1:1
        y[1] = t[1] + (t[3]-2*t[2]+t[1])*c2
        y[2] = t[2] + (t[4]-3*t[2]+2*t[1])*c2        
        for i in 3:n-2
            y[i] = t[i]+(t[i+2]-2*t[i]+t[i-2])*c2
        end
        y[n-1] = t[n-1] + (t[n-3]-3*t[n-1]+2*t[n])*c2
        y[n] = t[n] + (t[n-2]-2*t[n-1]+t[n])*c2
        for i in 1:n
            t[i] = x[i] + y[i]*(2*it-1)/(2*it)
        end
    end
    y[1] = 2*(t[1]-t[2])*c
    for i in 2:n-1
        y[i] = (t[i-1]-t[i+1])*c
    end
    y[n] = 2*(t[n-1]-t[n])*c
    return y
end

"""
    Derivative filter

    Computes the derivative of a signal using a digital filter.
"""
function deriv(x::Vector{T}, order::Int) where T <: Real
    "derivative filter"
    n = length(x) # nt
    t, y = deepcopy(x), similar(x) # h, trace2
    for it in order:-1:1
        for i in 2:n-1
            y[i] = t[i]-(t[i+1]+t[i-1])/2
        end
        y[1], y[n] = y[2], y[n-1]
        for i in 1:n
            t[i] = x[i] + y[i]*it/(2*it+1)
        end
    end
    y[1] = t[2]-t[1]
    for i in 2:n-1
        y[i] = (t[i+1]-t[i-1])/2
    end
    y[n] = t[n]-t[n-1]
    return y
end

"""
    Local frequency attribute

    Computes the local frequency of a signal or a 2D section using the Hilbert transform and derivative filter.
"""
function local_frequency(section::Array, radius::Vector{Int}; order=100, niter=100, dt=nothing)
    # two-dimensional, with smoothing in both dimensions
    n, n2 = size(section)
    num, den = similar(section), similar(section)
    for i2 in 1:n2
        trace = section[:,i2]
        hilb = hilbert(trace; order=order)
        dtrace = deriv(trace, order)
        dhilb = deriv(hilb, order)
        for i=1:n
            if i < order || i > n-order
                num[i,i2] = den[i,i2] = zero(eltype(trace))
            else
                num[i,i2] = trace[i]*dhilb[i] - hilb[i]*dtrace[i]
                den[i,i2] = trace[i]*trace[i] + hilb[i]*hilb[i]
            end
        end
    end
    phase = smooth_division(num, den, radius; niter=niter)
	if dt != nothing
    	phase /= (2*π*dt) # convert to Hertz
	end
	return phase
end

"""
    Local frequency attribute for 1D signal

    Computes the local frequency of a 1D signal using the Hilbert transform and derivative filter.
"""
function local_frequency(trace::Array, radius::Int; order=100, niter=100, dt=nothing, verb=false)
        hilb = hilbert(trace; order=order)
        dtrace = deriv(trace, order)
        dhilb = deriv(hilb, order)
        n = length(trace)
        num, den = similar(trace), similar(trace)
        for i=1:n
            if i < order || i > n-order
                num[i] = den[i] = zero(eltype(trace))
            else
                num[i] = trace[i]*dhilb[i] - hilb[i]*dtrace[i]
                den[i] = trace[i]*trace[i] + hilb[i]*hilb[i]
            end
        end
        phase = smooth_division(num, den, [radius]; niter=niter, verb=verb)
        if dt != nothing
            phase /= (2*π*dt) # convert to Hertz
        end
        return phase
end