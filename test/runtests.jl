using LocalSignalAttributes
using Test

@testset "LocalSignalAttributes.jl" begin

# [TEST CASE 2]: Tests for conjgrad (shaping-regularization CG)
   @testset "conjgrad" begin
      # deterministic, well-conditioned overdetermined operator (20×8)
      A = [sin(0.7i + 1.3j) + (i == j ? 2.0 : 0.0) for i in 1:20, j in 1:8]
      d = [cos(0.37i) for i in 1:20]
      forw(x) = A * x
      adj(r) = transpose(A) * r

      # identity shaping -> plain least squares; also guards against
      # x aliasing p when shaping returns its argument unchanged
      p0 = zeros(8)
      x = conjgrad(forw, adj, identity, d, p0; niter=20, tolerance=1e-14)
      @test x ≈ A \ d rtol=1e-8
      @test p0 == zeros(8)                      # starting model not mutated

      # symmetric shaping H with ‖H‖ ≤ 1: matches the closed form
      # x = [λ I + H²(AᵀA − λ I)]⁻¹ H² Aᵀ d  (shaping applied as H and Hᵀ)
      B = [1.0 / (1 + abs(i - j)) for i in 1:8, j in 1:8]
      H = B / maximum(sum(B; dims=1))            # B is symmetric, so its max column sum bounds ‖B‖
      Id = one(B)                               # identity matrix
      for λ in (0.5, 2.0)
         x = conjgrad(forw, adj, v -> H * v, d, zeros(8); ϵ=λ, niter=50, tolerance=1e-14)
         S = H * H
         @test x ≈ (λ * Id + S * (transpose(A) * A - λ * Id)) \ (S * transpose(A) * d) rtol=1e-6
      end

      # early stopping: more iterations than needed give the same answer
      x1 = conjgrad(forw, adj, identity, d, zeros(8); niter=20)
      x2 = conjgrad(forw, adj, identity, d, zeros(8); niter=200)
      @test x1 ≈ x2

      # zero data -> zero gradient -> returns the (zero) starting model
      @test conjgrad(forw, adj, identity, zeros(20), zeros(8); niter=5) == zeros(8)

      # multidimensional arrays: elementwise weighting w .* x on a matrix
      w = [1.0 + 0.1i + 0.2j for i in 1:6, j in 1:4]
      dm = [sin(0.5i) * cos(0.3j) for i in 1:6, j in 1:4]
      xm = conjgrad(x -> w .* x, r -> w .* r, identity, dm, zeros(6, 4); niter=50, tolerance=1e-14)
      @test size(xm) == (6, 4)
      @test xm ≈ dm ./ w rtol=1e-8

      # Float32 input stays Float32 and agrees with the Float64 solution
      A32 = Float32.(A)
      x32 = conjgrad(x -> A32 * x, r -> transpose(A32) * r, identity, Float32.(d), zeros(Float32, 8); niter=20)
      @test eltype(x32) == Float32
      @test x32 ≈ A \ d rtol=1e-4

      # norm2 (sum of squares) accumulates Float32 products in Float64
      u = Float32[1.0f4, 1.0]
      @test LocalSignalAttributes.norm2(u) === 1.00000001e8
      @test foldl(+, u .* u) == 1.0f8                         # Float32 accumulation loses the 1
   end

# [TEST CASE 2b]: Tests for conjgrad! (in-place version)
   @testset "conjgrad!" begin
      A = [sin(0.7i + 1.3j) + (i == j ? 2.0 : 0.0) for i in 1:20, j in 1:8]
      d = [cos(0.37i) for i in 1:20]
      # operator!(forward, input, output) overwrites output
      matrix_op(A) = (forward, inp, out) -> (out .= forward ? A * inp : transpose(A) * inp; nothing)

      # no shaping -> plain least squares
      d0 = copy(d)
      p, x = zeros(8), fill(NaN, 8)             # the initial contents of x are ignored
      conjgrad!(matrix_op(A), identity, d, p, x; niter=20, tolerance=1e-14)
      @test x ≈ A \ d rtol=1e-8
      @test p ≈ x                               # x = shaping(p)
      @test d == d0                             # data not mutated

      # symmetric shaping, zero and nonzero starting models: matches the closed form
      B = [1.0 / (1 + abs(i - j)) for i in 1:8, j in 1:8]
      H = B / maximum(sum(B; dims=1))
      Id = one(B)
      S = H * H
      shape!(v) = (v .= H * v; nothing)
      for λ in (0.5, 2.0), p0 in (zeros(8), [0.3i - 1.0 for i in 1:8])
         p, x = copy(p0), zeros(8)
         conjgrad!(matrix_op(A), shape!, d, p, x; ϵ=λ, niter=50, tolerance=1e-14)
         @test x ≈ (λ * Id + S * (transpose(A) * A - λ * Id)) \ (S * transpose(A) * d) rtol=1e-6
         @test x ≈ H * p
      end

      # before convergence, every iteration count gives the same result as conjgrad
      p0 = [0.3i - 1.0 for i in 1:8]
      for niter in 0:4
         p, x = copy(p0), zeros(8)
         conjgrad!(matrix_op(A), shape!, d, p, x; ϵ=0.5, niter)
         @test x ≈ conjgrad(v -> A * v, r -> transpose(A) * r, v -> H * v, d, p0; ϵ=0.5, niter)
      end

      # zero data -> zero gradient -> stays at the (zero) starting model
      p, x = zeros(8), ones(8)
      conjgrad!(matrix_op(A), identity, zeros(20), p, x; niter=5)
      @test x == zeros(8)
      @test p == zeros(8)

      # multidimensional arrays
      w = [1.0 + 0.1i + 0.2j for i in 1:6, j in 1:4]
      dm = [sin(0.5i) * cos(0.3j) for i in 1:6, j in 1:4]
      x = zeros(6, 4)
      conjgrad!((forward, inp, out) -> (out .= w .* inp), identity, dm, zeros(6, 4), x; niter=50, tolerance=1e-14)
      @test x ≈ dm ./ w rtol=1e-8

      # in-place triangle smoothing as the shaping operator
      w = [1.0 + 0.5sin(0.2i) for i in 1:60]
      ds = [cos(0.1i) for i in 1:60]
      x = zeros(60)
      conjgrad!((forward, inp, out) -> (out .= w .* inp), v -> smooth!(v, zeros(68), 4), ds, zeros(60), x; niter=10)
      @test x ≈ conjgrad(v -> w .* v, v -> w .* v, v -> smooth(v, 4), ds, zeros(60); niter=10)

      # multidimensional in-place smoothing as the shaping operator
      w = [1.0 + 0.5sin(0.2i) * cos(0.3j) for i in 1:30, j in 1:10]
      ds = [cos(0.1i + 0.2j) for i in 1:30, j in 1:10]
      p, x = zeros(30, 10), zeros(30, 10)
      conjgrad!((forward, inp, out) -> (out .= w .* inp), v -> smooth!(v, [4, 2]), ds, p, x; niter=10)
      @test x ≈ conjgrad(v -> w .* v, v -> w .* v, v -> smooth(v, [4, 2]), ds, zeros(30, 10); niter=10)
      @test x ≈ smooth(p, [4, 2])               # x = shaping(p)

      # Float32 arrays
      x32 = zeros(Float32, 8)
      conjgrad!(matrix_op(Float32.(A)), identity, Float32.(d), zeros(Float32, 8), x32; niter=20)
      @test x32 ≈ A \ d rtol=1e-4
   end

# [TEST CASE 3]: Test for smooth function
   input_smooth = [
       1.0 2.0 3.0;
       4.0 5.0 6.0;
       7.0 8.0 9.0
   ]
   nb = [1, 1]
   expected_output_smooth = [1.0 2.0 3.0; 4.0 5.0 6.0; 7.0 8.0 9.0]
   output_smooth = smooth(input_smooth, nb)
   @test output_smooth ≈ expected_output_smooth

# [TEST CASE 4]: Test for Smooth Division function
   numerator = [1.0, 2.0, 3.0, 4.0]
   denominator = [0.1, 0.2, 0.3, 0.4]
   radius = [1]
   expected_output_smooth_division = [9.99999999483288, 10.00000001181633, 9.999999990811466, 10.000000002537154]
   output_smooth_division = smooth_division(numerator, denominator, radius)
   @test isapprox(output_smooth_division, expected_output_smooth_division; atol=1e-6)


# [TEST CASE 5]: Test for Hilbert
   time= range(start=-0.8, step=0.004, length=10)
   signal = cos.(10*π*time .* (1 .+ 0.5*time));
   order = 200

   expected_output_hilbert =
   [-0.2874437040916611
    -0.2885828660794889
    -0.29088594524740863
    -0.2936094264330329
    -0.2967589011785119
    -0.29994399158363105
    -0.30316175842461224
    -0.30600529028484935
    -0.30846513336674164
    -0.30970403176420547]

    output_hilbert = LocalSignalAttributes.hilbert(signal; order)
    @test output_hilbert ≈ expected_output_hilbert atol=1e-6

# [TEST CASE 6]: Test for Local Frequency
   time = range(start=-0.8, step=0.004, length=1424)
   signal = cos.(10π .* time .* (1 .+ 0.5 .* time))
   signal2D = reshape(signal, :, 1)  # Convert to 2D array
   inst_signal = local_frequency(signal2D, [1]; order=200, niter=300, dt=0.004)
   @test size(inst_signal) == size(signal2D)
   expected_inst_signal_1 = 8.702030607025977e-12
   expected_inst_signal_200 = 4.930558808579891
   expected_inst_signal_400 = 8.979962425480627
   expected_inst_signal_600 = 12.979998161034956
   expected_inst_signal_800 = 16.979997596140944
   @test isapprox(inst_signal[1, 1], expected_inst_signal_1; atol=0.025, rtol=1e-6)
   @test isapprox(inst_signal[200, 1], expected_inst_signal_200; atol=0.025, rtol=1e-6)
   @test isapprox(inst_signal[400, 1], expected_inst_signal_400; atol=0.025, rtol=1e-6)
   @test isapprox(inst_signal[600, 1], expected_inst_signal_600; atol=0.025, rtol=1e-6)
   @test isapprox(inst_signal[800, 1], expected_inst_signal_800; atol=0.025, rtol=1e-6)

# [TEST CASE 7]: Smoothing with radius > 1
   @testset "smooth" begin
      x = [sin(0.3i) + 0.1i for i in 1:40]
      for nb in (2, 5, 9)
         # triangle smoothing with reflecting boundaries keeps constants and the total sum
         @test smooth(fill(3.0, 40), nb) ≈ fill(3.0, 40)
         @test sum(smooth(x, nb)) ≈ sum(x)
         # in-place version matches the allocating one; the work array t
         # has length n + 2nb and its initial contents are ignored
         y, t = copy(x), fill(NaN, 40 + 2nb)
         smooth!(y, t, nb)
         @test y ≈ smooth(x, nb)
         # the work array can be reused
         y = reverse(x)
         smooth!(y, t, nb)
         @test y ≈ smooth(reverse(x), nb)
         # derivative option
         y = copy(x)
         smooth!(y, t, nb, true)
         @test y ≈ smooth(x, nb, true)
         # a work array of the wrong length is an error
         @test_throws BoundsError smooth!(copy(x), zeros(40 + 2nb - 1), nb)
         @test_throws BoundsError smooth!(copy(x), zeros(40 + 2nb + 1), nb)
      end
      # smoothing reduces roughness
      noise = [isodd(i) ? 1.0 : -1.0 for i in 1:40]
      @test sum(abs2, smooth(noise, 4)) < 0.1 * sum(abs2, noise)

      # multidimensional smoothing equals 1D smoothing applied along each axis
      a = [sin(0.2i) * cos(0.3j) + 0.01 * i * j * k for i in 1:20, j in 1:12, k in 1:6]
      expected = copy(a)
      for (dim, nb) in enumerate((4, 3, 2))
         for line in eachslice(expected; dims=Tuple(d for d in 1:3 if d != dim))
            line .= smooth(collect(line), nb)
         end
      end
      @test smooth(a, [4, 3, 2]) ≈ expected
      # the input is not modified
      a0 = copy(a)
      smooth(a, [4, 3, 2])
      @test a == a0

      # multidimensional in-place version: same result, written into the input array
      y = copy(a)
      smooth!(y, [4, 3, 2])
      @test y ≈ expected
      # radius 1 skips the dimension, so the array is exactly unchanged
      y = copy(a)
      smooth!(y, [1, 1, 1])
      @test y == a
      # radius 1 along one axis smooths only along the other
      m = a[:, :, 1]
      y = copy(m)
      smooth!(y, [1, 3])
      @test y ≈ mapslices(row -> smooth(row, 3), m; dims=2)
      # with der=true, radius 1 is a derivative and must not be skipped
      @test smooth(x, [1], true) ≈ smooth(x, 1, true)
      @test !(smooth(x, [1], true) ≈ x)
      y = copy(m)
      smooth!(y, [1, 3], true)
      @test y ≈ mapslices(row -> smooth(row, 3, true), mapslices(col -> smooth(col, 1, true), m; dims=1); dims=2)
      # constants and the total sum are preserved
      y = fill(3.0, 20, 12)
      smooth!(y, [4, 3])
      @test y ≈ fill(3.0, 20, 12)
      y = copy(m)
      smooth!(y, [4, 3])
      @test sum(y) ≈ sum(m)
      # one radius for a vector matches the 1D method
      y, y1 = copy(x), copy(x)
      smooth!(y, [5])
      smooth!(y1, zeros(50), 5)
      @test y ≈ y1
      # Float32 arrays
      y = Float32.(a)
      smooth!(y, [4, 3, 2])
      @test y ≈ expected rtol=1e-4
      # dot-product test: smoothing is self-adjoint, ⟨S u, v⟩ = ⟨u, S v⟩,
      # as conjgrad requires of a shaping operator (including radii larger than the array)
      for (sz, nb) in (((100,), [5]), ((7,), [9]), ((7,), [40]), ((30, 20), [5, 3]),
                       ((30, 20), [1, 6]), ((8, 5), [12, 11]), ((20, 12, 6), [4, 3, 2]))
         u = reshape([sin(1.7i^2) for i in 1:prod(sz)], sz)
         v = reshape([cos(2.3i^2 + 0.5) for i in 1:prod(sz)], sz)
         Su, Sv = copy(u), copy(v)
         smooth!(Su, nb)
         smooth!(Sv, nb)
         @test sum(Su .* v) ≈ sum(u .* Sv) atol=1e-12 * sqrt(sum(abs2, u) * sum(abs2, v))
      end
   end

# [TEST CASE 8]: Smooth division recovers a known ratio
   @testset "smooth_division" begin
      den = [1.0 + 0.5sin(0.2i) for i in 1:60]
      @test isapprox(smooth_division(3.0 .* den, den, [5]), fill(3.0, 60); rtol=1e-3)
      den2 = [1.0 + 0.5sin(0.2i) * cos(0.3j) for i in 1:30, j in 1:10]
      @test isapprox(smooth_division(-2.0 .* den2, den2, [4, 2]), fill(-2.0, 30, 10); rtol=5e-3)
      # zero denominator returns zeros
      @test smooth_division(ones(10), zeros(10), [2]) == zeros(10)
      # zero numerator returns zeros (conjgrad stops at a zero gradient)
      @test smooth_division(zeros(10), ones(10), [2]) == zeros(10)
   end

# [TEST CASE 9]: Local similarity
   @testset "local_similarity" begin
      x = [sin(0.25i) * exp(-0.01i) for i in 1:100]
      # a signal is perfectly similar to itself and to a scaled copy
      @test all(abs.(local_similarity(x, x, [5]) .- 1) .< 0.01)
      @test all(abs.(local_similarity(x, 2.5 .* x, [5]) .- 1) .< 0.01)
      # a sign flip also counts as similar
      @test all(abs.(local_similarity(x, -x, [5]) .- 1) .< 0.01)
      # unrelated signals: nonnegative, and less similar than identical ones
      y = [cos(0.4i) for i in 1:100]
      s = local_similarity(x, y, [5])
      @test size(s) == size(x)
      @test all(s .>= 0)
      @test sum(s) < 0.9 * length(s)
   end

# [TEST CASE 10]: Warping and warp scanning
   @testset "warpscan" begin
      n1 = 200
      time = range(0.0, 1.0, length=n1)
      gamma = range(0.9, 1.1, length=21)
      wavelet(t) = sum(ricker_t -> (1 - 2(π * 25 * (t - ricker_t))^2) * exp(-(π * 25 * (t - ricker_t))^2),
                       (0.2, 0.35, 0.55, 0.7))
      γ0 = 1.05
      inp = wavelet.(time)
      oth = wavelet.(γ0 .* time)   # inp stretched by γ0

      # warp1 with gamma = 1 is the identity, and with gamma = γ0 it reproduces oth
      inp2 = hcat(inp, 2 .* inp)
      @test warp1(inp2, time, ones(n1, 2)) ≈ inp2
      w = warp1(inp2, time, fill(γ0, n1, 2))
      @test isapprox(w[1:150, 1], oth[1:150]; atol=0.02)  # cubic-spline accuracy
      @test w[end, 1] == 0.0  # beyond the time axis

      # warpscan1: shape, and the best gamma is γ0
      s1 = warpscan1(inp, oth, time, gamma; radius=[10, 2])
      @test size(s1) == (n1, length(gamma))
      @test gamma[argmax(vec(sum(s1; dims=1)))] ≈ γ0
      # with no stretch, the best gamma is 1
      s0 = warpscan1(inp, inp, time, gamma; radius=[10, 2])
      @test gamma[argmax(vec(sum(s0; dims=1)))] ≈ 1.0

      # warpscan (2D): same answer for every trace
      s2 = warpscan(hcat(inp, inp), hcat(oth, oth), time, gamma; radius=[10, 2, 1])
      @test size(s2) == (n1, length(gamma), 2)
      for i2 in 1:2
         @test gamma[argmax(vec(sum(s2[:, :, i2]; dims=1)))] ≈ γ0
      end
   end

# [TEST CASE 11]: Automatic picking follows a ridge
   @testset "autopick" begin
      n1, n2 = 50, 15
      scan = [exp(-((i2 - 8)^2) / 4) for i1 in 1:n1, i2 in 1:n2]  # ridge at column 8
      # with o2=0, d2=1 column 8 has coordinate 7
      p = autopick(scan; smooth=false, start=7.0)
      @test size(p) == (n1, 1)
      @test all(p .≈ 7.0)
      # starting away from the ridge, the path moves onto it
      p = autopick(scan; smooth=false, start=3.0)
      @test p[1] ≈ 3.0
      @test all(abs.(p[10:end] .- 7.0) .< 0.1)
      # with smoothing
      p = autopick(scan; start=3.0, radius=[3, 1])
      @test all(isfinite, p)
      @test all(abs.(p[10:end] .- 7.0) .< 0.1)
      # pick equal to start everywhere gives a zero numerator in smooth_division
      @test all(isfinite, autopick(scan; start=7.0, radius=[3, 1]))
      # coordinates are mapped through o2 and d2
      p = autopick(scan; smooth=false, o2=100.0, d2=10.0, start=170.0)
      @test all(p .≈ 170.0)
   end

# [TEST CASE 11b]: Automatic picking on a nonuniform grid
   @testset "autopick nonuniform" begin
      AP = LocalSignalAttributes

      @testset "nround" begin
         c = [0.0, 1.0, 3.0, 4.0]
         # index of the nearest coordinate
         for (x, k) in ((0.4, 1), (0.6, 2), (1.4, 2), (1.9, 2), (2.1, 3), (2.6, 3), (3.2, 3), (3.8, 4))
            @test AP.nround(x, c) == k
         end
         # coordinates on the grid map to their own index
         for k in eachindex(c)
            @test AP.nround(c[k], c) == k
         end
         # clamped to 1:length(coord) outside the grid
         @test AP.nround(-1.0, c) == 1
         @test AP.nround(9.0, c) == 4
         # a uniform grid matches rounding of the fractional index
         u = collect(100.0 .+ 10.0 .* (0:9))
         for x in (98.0, 103.0, 107.0, 131.0, 166.0, 200.0)
            @test AP.nround(x, u) == clamp(round(Int, 1 + (x - 100) / 10), 1, 10)
         end
         # ranges work as coordinates
         @test AP.nround(2.6, 0.0:1.0:5.0) == 4
      end

      @testset "interpolate with coordinates" begin
         c = [0.0, 1.0, 3.0, 4.0]
         v = [10.0, 20.0, 40.0, 50.0]
         @test AP.interpolate(0.0, v, c) ≈ 10.0
         @test AP.interpolate(2.0, v, c) ≈ 30.0
         @test AP.interpolate(3.5, v, c) ≈ 45.0
         # constant extrapolation outside the grid
         @test AP.interpolate(-1.0, v, c) == 10.0
         @test AP.interpolate(4.0, v, c) == 50.0
         @test AP.interpolate(7.0, v, c) == 50.0
         # a uniform grid 1:n reproduces index-based interpolation
         x = [sin(0.7i) for i in 1:10]
         for f in (1.0, 2.3, 5.5, 9.9)
            @test AP.interpolate(f, x, collect(1.0:10.0)) ≈ AP.interpolate(f, x)
         end
      end

      @testset "find_minimum with spacing" begin
         # unit spacing with coordinates 1:n reproduces the uniform version
         prob = [3.0, 1.0, 2.0]
         for (ic, c) in ((2, 1.0), (1, 3.0), (3, 2.0))
            @test all(AP.find_minimum(ic, 3, 0, c, prob, [1.0, 2.0, 3.0]) .≈ AP.find_minimum(ic, 3, 0, c, prob))
         end
         # exact minimum of a parabola sampled at -m, 0, p; the spacing m, p comes from coord,
         # and the location is returned as a coordinate
         f(x) = (x - 0.3)^2 + 1
         m, p = 0.5, 2.0
         coord = [9.5, 10.0, 12.0]
         prob = [f(-m), f(0.0), f(p)]
         v, x = AP.find_minimum(2, 3, 0, prob[2], prob, coord)
         @test v ≈ 1.0
         @test x ≈ 10.3
         # the jump shifts the stencil within coord
         v, x = AP.find_minimum(2, 3, 2, prob[2], prob, [0.0, 1.0, 9.5, 10.0, 12.0])
         @test v ≈ 1.0
         @test x ≈ 10.3
         # at either edge of the search window the stencil moves inward, and the spacing with it
         for (ic, c) in ((1, prob[1]), (3, prob[3]))
            v, x = AP.find_minimum(ic, 3, 1, c, prob, [0.0, 9.5, 10.0, 12.0, 20.0])
            @test v ≈ 1.0
            @test x ≈ 10.3
         end
         # minimum beyond the next point: return the next point
         g(x) = (x - 3)^2
         prob = [g(-m), g(0.0), g(p)]
         @test all(AP.find_minimum(2, 3, 0, prob[2], prob, coord) .≈ (g(p), 12.0))
         # minimum beyond the previous point: return the previous point
         h(x) = (x + 2)^2
         prob = [h(-m), h(0.0), h(p)]
         @test all(AP.find_minimum(2, 3, 0, prob[2], prob, coord) .≈ (h(-m), 9.5))
         # no convexity: return the smallest sample
         prob = [1.0, 2.0, 1.5]
         @test all(AP.find_minimum(2, 3, 0, prob[2], prob, coord) .≈ (1.0, 9.5))
         prob = [2.0, 2.5, 1.5]
         @test all(AP.find_minimum(2, 3, 0, prob[2], prob, coord) .≈ (1.5, 12.0))
      end

      n1, n2 = 50, 15
      scan = [exp(-((i2 - 8)^2) / 4) for i1 in 1:n1, i2 in 1:n2]  # ridge at column 8

      @testset "dynprog with coordinates" begin
         # with coordinates 1:n2, coordinates and indices coincide
         coord = collect(1.0:n2)
         for i0 in (3, 8)
            next, what, time = AP.dynprog(i0, scan, coord)
            unext, uwhat, utime = AP.dynprog(i0, scan)
            @test next ≈ unext
            @test what[:, 2:end] ≈ uwhat[:, 2:end]  # column 1 is never set
            @test time ≈ utime
            @test AP.dynprog_traj(next, what, coord) ≈ AP.dynprog_traj(unext, uwhat)
         end
      end

      @testset "autopick with coordinates" begin
         # with coordinates 1:n2, matches the uniform version with o2=1
         coord = collect(1.0:n2)
         @test autopick(scan, coord; smooth=false, start=3.0) ≈ autopick(scan; smooth=false, o2=1.0, start=3.0)
         @test autopick(scan, coord; start=3.0, radius=[3, 1]) ≈ autopick(scan; o2=1.0, start=3.0, radius=[3, 1])
         # a uniform grid o2 + d2*(0:n2-1) matches the uniform version
         # (distances are in coordinate units, so an scales with d2)
         coord = collect(100.0 .+ 10.0 .* (0:n2-1))
         @test autopick(scan, coord; an=10.0, smooth=false, start=130.0) ≈ autopick(scan; smooth=false, o2=100.0, d2=10.0, start=130.0)
         @test autopick(scan, coord; an=10.0, start=130.0, radius=[3, 1]) ≈ autopick(scan; o2=100.0, d2=10.0, start=130.0, radius=[3, 1])
         # a genuinely nonuniform grid: the pick moves onto the ridge at coordinate 5
         c = [0.0, 0.5, 1.0, 2.0, 3.0, 3.5, 4.0, 5.0, 6.0, 7.0, 7.5, 8.0, 9.0, 10.0, 11.0]
         s = [exp(-((c[i2] - 5.0)^2) / 2) for i1 in 1:n1, i2 in 1:n2]
         p = autopick(s, c; smooth=false, start=5.0)
         @test size(p) == (n1, 1)
         @test all(p .≈ 5.0)
         p = autopick(s, c; smooth=false, start=2.0)
         @test p[1] ≈ 2.0
         @test all(abs.(p[10:end] .- 5.0) .< 0.1)
         p = autopick(s, c; start=2.0, radius=[3, 1])
         @test all(isfinite, p)
         @test all(abs.(p[10:end] .- 5.0) .< 0.1)
      end
   end

# [TEST CASE 13]: Amplitude balancing
   @testset "abalance" begin
      x = [sin(0.25i) * exp(-0.01i) for i in 1:100]
      # 2D: other is input scaled by 2, so the weight is 2 and the balanced input matches other
      X = hcat(x, 0.5 .* x)
      balanced, weight = abalance(X, 2 .* X, [5, 1])
      @test size(balanced) == size(X) && size(weight) == size(X)
      @test all(abs.(weight .- 2) .< 0.01)
      @test isapprox(balanced, 2 .* X; rtol=1e-2)
      # 1D method with an integer radius
      balanced, weight = abalance(x, 3 .* x, 5)
      @test size(weight) == size(x)
      @test all(abs.(weight .- 3) .< 0.015)
      @test isapprox(balanced, 3 .* x; rtol=1e-2)
   end

# [TEST CASE 14]: Local frequency of a 1D trace
   @testset "local_frequency 1D" begin
      t = range(0, 1, length=500)
      trace = cos.(2π * 20 .* t)
      # a 20 Hz cosine has a local frequency of 20 Hz away from the ends
      @test all(abs.(local_frequency(collect(trace), 5; dt=step(t))[50:450] .- 20) .< 0.5)
   end

# [TEST CASE 15]: Verbosity flag
   @testset "verb" begin
      # run f with stdout redirected, and return what it printed
      function printed(f)
         mktemp() do path, io
            redirect_stdout(f, io)
            flush(io)
            read(path, String)
         end
      end
      x = [sin(0.25i) * exp(-0.01i) for i in 1:50]
      y = [cos(0.3i) for i in 1:50]
      time = range(0.0, 1.0, length=50)
      gamma = range(0.95, 1.05, length=3)

      # quiet by default
      @test isempty(printed(() -> conjgrad(identity, identity, identity, ones(5), zeros(5); niter=3)))
      @test isempty(printed(() -> conjgrad!((forward, inp, out) -> (out .= inp), identity, ones(5), zeros(5), zeros(5); niter=3)))
      @test isempty(printed(() -> smooth_division(x, y, [3])))
      @test isempty(printed(() -> local_similarity(x, y, [3])))
      @test isempty(printed(() -> warpscan1(x, y, time, gamma; radius=[3, 1])))
      @test isempty(printed(() -> warpscan(hcat(x, x), hcat(y, y), time, gamma; radius=[3, 1, 1])))
      @test isempty(printed(() -> abalance(x, 2 .* x, 3)))

      # verb=true reports the conjugate-gradient iterations
      @test occursin("iter", printed(() -> conjgrad(identity, identity, identity, ones(5), zeros(5); niter=3, verb=true)))
      @test occursin("iter", printed(() -> conjgrad!((forward, inp, out) -> (out .= inp), identity, ones(5), zeros(5), zeros(5); niter=3, verb=true)))
      @test occursin("iter", printed(() -> smooth_division(x, y, [3]; verb=true)))
      @test occursin("iter", printed(() -> local_similarity(x, y, [3]; verb=true)))
      @test occursin("iter", printed(() -> warpscan1(x, y, time, gamma; radius=[3, 1], verb=true)))
      @test occursin("iter", printed(() -> warpscan(hcat(x, x), hcat(y, y), time, gamma; radius=[3, 1, 1], verb=true)))
      @test occursin("iter", printed(() -> abalance(x, 2 .* x, 3; verb=true)))
      @test occursin("iter", printed(() -> abalance(hcat(x, x), hcat(y, y), [3, 1]; verb=true)))
   end
end