"""
Double-precision squared L2 norm of a vector
"""
norm2(x) = sum(v -> abs2(Float64(v)), x)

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

        gn = norm2(gp)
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

        α2 = norm2(sr) + ϵ * (norm2(sp) - norm2(sx))
        α = T(-gn / α2)

        @. p = p + α * sp
        @. x = x + α * sx
        @. r = r + α * sr
    end

    return x
end

"""
Conjugate-gradient algorithm for shaping regularization (in-place version)

operator!(forward, input, output) must overwrite output, not add to it.
p and x get overwritten in-place, so they must be allocated outside of this.
The solution is returned in x.
"""
function conjgrad!(operator!::Function, shaping!::Function, 
                  d::AbstractArray, p::AbstractArray, x::AbstractArray; 
                  ϵ=1.0, niter=1, tolerance=1.0e-7, verb=false)
    x .= p
    shaping!(x)
    T = eltype(x)
    r = similar(d, T)
    operator!(true, x, r) # forward operation x -> r
    r .-= d
    λ = T(ϵ)
    sp, sx, sr = similar(p), similar(x), similar(r)
    gp, gx, gr = similar(p), similar(x), similar(r)
    gnp, g0 = zero(Float64), zero(Float64)   # must persist across iterations

    for iter in 1:niter
        operator!(false, r, gx) # adjoint operation r -> gx
        @. gx = gx - λ * x
        shaping!(gx)
        @. gp = gx + λ * p
        gx .= gp
        shaping!(gx)
        operator!(true, gx, gr) # forward operation gx -> gr

        gn = norm2(gp)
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

        α2 = norm2(sr) + ϵ * (norm2(sp) - norm2(sx))
        α = T(-gn / α2)

        @. p = p + α * sp
        @. x = x + α * sx
        @. r = r + α * sr
    end
end

