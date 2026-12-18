"""
Double-precision dot product for arrays
"""
dsdot(x, y) = sum(i -> Float64(x[i]) * Float64(y[i]), eachindex(x, y))

"""
Conjugate-gradient algorithm for shaping regularization
"""
function conjgrad(forw::Function, adj::Function, shaping::Function, 
                  d::AbstractArray, p0::AbstractArray; 
                  ϵ=1.0, niter=1, tolerance=1.0e-7, verb=false)

    p = copy(p0)
    x = copy(shaping(p))
    T = eltype(x)
    r = forw(x) .- d
    λ = T(ϵ)
    sp, sx, sr = similar(p), similar(x), similar(r)
    gp, gx, gr = similar(p), similar(x), similar(r)
    gnp, g0 = zero(Float64), zero(Float64)   # must persist across iterations

    for iter in 1:niter
        gx .= adj(r) .- λ .* x
        gp .= shaping(gx) .+ λ .* p
        gx .= shaping(gp)
        gr .= forw(gx)

        gn = dsdot(gp, gp)
        if verb
            @show iter, T(gn)
        end
        if iszero(gn)
            break
        end

        if iter == 1
            g0 = gn
            @. sp = gp
            @. sx = gx
            @. sr = gr
        else
            γ = gn / g0
            β = T(gn / gnp)

            if γ < tolerance || β < tolerance
                # converged
                break
            end

            @. sp = gp + β * sp
            @. sx = gx + β * sx
            @. sr = gr + β * sr
        end

        gnp = gn

        α = dsdot(sr, sr) + λ * (dsdot(sp, sp) - dsdot(sx, sx))
        α = T(-gn / α)

        @. p = p + α * sp
        @. x = x + α * sx
        @. r = r + α * sr
    end

    return x
end
