using LocalSignalAttributes
using Test

@testset "LocalSignalAttributes.jl" begin

# [TEST CASE 1]:  Test case for ricker function
    input = [0, 0, 0, 1, 0, 0, 0]  
    dt = 0.1                        
    f = 10.0                       

    expected_output_ricker = [-0.003977750622246395, 0.01791785195573209,  -0.11027749899418056, 
    0.19267479532138973, -0.11027749899418057, 0.017917851955732096,-0.003977750622246393 ]
    @test ricker(input; dt, f) ≈ expected_output_ricker

# [TEST CASE 2]: Test case for conjgrad function
#   forward(x)  = x
#   adjoint(x)  = x.^2
#   shaping(x)  = x

#   ϵ           = 0.1
#   d           = Float64[-1, 2, 1, 1, 0, 2, 0]
#   p0          = Float64[0, 0, 2, 0, 1, 0, 0]
#   niter       = 10
#   tolerance   = 1e-6

#   expected_output_conj = [
#      -7.373967719272078,
#      -34.70109831720396,
#      -5.373967719272078,
#      -7.869552947935355,
#      -6.373967719272078,
#      -34.70109831720396,
#      0.0
#   ]

#   @test conjgrad(forward, adjoint, shaping, d, p0; ϵ=ϵ, niter=niter, tolerance=tolerance, verb=true) ≈ expected_output_conj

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
         # in-place version matches the allocating one
         y = copy(x)
         LocalSignalAttributes.smooth!(y, nb)
         @test y ≈ smooth(x, nb)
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

# [TEST CASE 12]: Acoustic impedance to reflectivity
   @testset "ai2refl" begin
      ai = [1.0, 1.0, 3.0, 3.0, 1.0]
      @test LocalSignalAttributes.ai2refl(ai) ≈ [0.0, 0.5, 0.0, -0.5, 0.0]
      @test all(LocalSignalAttributes.ai2refl(fill(2.0, 10)) .== 0)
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
      @test isempty(printed(() -> smooth_division(x, y, [3])))
      @test isempty(printed(() -> local_similarity(x, y, [3])))
      @test isempty(printed(() -> warpscan1(x, y, time, gamma; radius=[3, 1])))
      @test isempty(printed(() -> warpscan(hcat(x, x), hcat(y, y), time, gamma; radius=[3, 1, 1])))
      @test isempty(printed(() -> abalance(x, 2 .* x, 3)))

      # verb=true reports the conjugate-gradient iterations
      @test occursin("iter", printed(() -> conjgrad(identity, identity, identity, ones(5), zeros(5); niter=3, verb=true)))
      @test occursin("iter", printed(() -> smooth_division(x, y, [3]; verb=true)))
      @test occursin("iter", printed(() -> local_similarity(x, y, [3]; verb=true)))
      @test occursin("iter", printed(() -> warpscan1(x, y, time, gamma; radius=[3, 1], verb=true)))
      @test occursin("iter", printed(() -> warpscan(hcat(x, x), hcat(y, y), time, gamma; radius=[3, 1, 1], verb=true)))
      @test occursin("iter", printed(() -> abalance(x, 2 .* x, 3; verb=true)))
      @test occursin("iter", printed(() -> abalance(hcat(x, x), hcat(y, y), [3, 1]; verb=true)))
   end
end