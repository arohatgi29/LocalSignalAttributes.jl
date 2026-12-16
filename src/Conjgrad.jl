using LinearAlgebra

function conjgrad(forward::Function, adjoint::Function, shaping::Function, 
                  d::AbstractArray, p0::AbstractArray; 
                  ϵ=1.0, niter=1, tolerance=1.0e-7, verb=false)
    "Conjugate-gradient algorithm for shaping regularization"

    p = copy(p0)
    x = shaping(p)
    T = eltype(x)
    r = forward(x) .- d
    λ = T(ϵ)
    sp, sx, sr = similar(p), similar(x), similar(r)
    gp, gx, gr = similar(p), similar(x), similar(r)
    gnp, g0 = zero(Float64), zero(Float64)

    for iter in 1:niter
        gx .= adjoint(r) .- λ .* x
        gp .= shaping(gx) .+ λ .* p
        gx .= shaping(gp)
        gr .= forward(gx)

        gn = gp ⋅ gp
        if verb
            @show iter, gn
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

        α = sr ⋅ sr + λ * (sp ⋅ sp - sx ⋅ sx)
        α = -gn / α

        @. p = p + α * sp
        @. x = x + α * sx
        @. r = r + α * sr
    end

    return x
end
