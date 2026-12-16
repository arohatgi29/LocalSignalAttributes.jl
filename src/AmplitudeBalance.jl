"""
    Amplitude balancing

    Computes a weight to balance the amplitude of `input` to match `other`.

Arguments:
- `input`: Input array
- `other`: Reference array
- `radius`: Smoothing radius for the weight
- `order`: Order for the Hilbert transform (default: 100)
- `niter`: Number of iterations for smooth division (default: 100)
- `verb`: Verbosity flag (default: false)

Returns:
- Tuple containing the balanced input and the weight array
"""
function abalance(input, other, radius::Vector{Int}; order=100, niter=100, verb=false)
    # compute envelops
    h_input = mapslices(trace -> hilbert(trace; order=order), input; dims=1)
    h_other = mapslices(trace -> hilbert(trace; order=order), other; dims=1)
    e_input = sqrt.(input .* input + h_input .* h_input)
    e_other = sqrt.(other .* other + h_other .* h_other)
    weight = smooth_division(e_other, e_input, radius; niter=niter, verb=verb)
    return input .* weight, weight
end

"""
    Amplitude balancing for 1D signals

    Computes a weight to balance the amplitude of `input` to match `other` for 1D signals.

Arguments:
- `input`: Input array
- `other`: Reference array
- `radius`: Smoothing radius for the weight
- `order`: Order for the Hilbert transform (default: 100)
- `niter`: Number of iterations for smooth division (default: 100)
- `verb`: Verbosity flag (default: false)

Returns:
- Tuple containing the balanced input and the weight array
"""
function abalance(input, other, radius::Int; order=100, niter=100, verb=false)
   # compute envelops for 1D signals
   h_input = hilbert(input; order=order)
   h_other = hilbert(other; order=order)
   e_input = sqrt.(input .* input + h_input .* h_input)
   e_other = sqrt.(other .* other + h_other .* h_other)
   weight = smooth_division(e_other, e_input, [radius]; niter=niter, verb=verb)
   return input .* weight, weight
end