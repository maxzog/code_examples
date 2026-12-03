
using CUDA
using Printf
using FFTW

include("/home/maxzog/PPDPGL/src/build.jl")

mutable struct CUDAParticles
  pos::CuArray{Float32}
  fld::CuArray{Float32}
  dW1::CuArray{Float32}
  dW2::CuArray{Float32}
end

function initPartsGPU(n::Int64, ax::Mesh1D)
  pos = CUDA.rand(Float32, n) .* ax.Lx .- 0.5 * ax.Lx
  fld = CUDA.zeros(Float32, n)
  dW1 = CUDA.zeros(Float32, n)
  dW2 = CUDA.zeros(Float32, n)
  return CUDAParticles(pos, fld, dW1, dW2)
end

function main()
   
   # Simulation constants :: TKE=1
   a = Float32(4.1581517541977178)
   b = Float32(2.3544914249576689)

   # a = Float32(15.379520019471148)
   # b = Float32(8.3739639785560840)

   # a = Float32(6.781281547612347)
   # b = Float32(11.93533078902759)

   outsDir="outs"

   sig = Float32(2pi/5)  # Kernel width
   L   = Float32(pi)      # Domain x in [-L, L] 

   Np    = 45_000_000 
   nbins = 1024
   grid  = mesh(-L, L, nbins)

   t  = Float32(0.0)
   tf = Float32(5.0)
   dt = Float32(0.0001)

   # init particles
   ps = initPartsGPU(Np, grid)

   step = 0

   w1Mean =zeros(Float32, nbins)
   w2Mean =zeros(Float32, nbins)
   drift_h=zeros(Float32, nbins)
   drift_d=CuArray(drift_h)
   while t < tf

      # Advance
      integrate!(ps, dt, a, b, sig, grid, drift_d)
      t+=dt
      step+=1

      # Compute stats
      w1, w2, cs = getStats(ps, grid)
      w1Mean+=w1*dt
      w2Mean+=w2*dt

      # Compute mean drift on host and send to GPU
      drift_h.=d_dx_central(w2Mean/t, grid.dx)
      drift_d.=CuArray(drift_h)

      # Write data
      if step % 100 == 0
         stepStr=string(step, pad=6)
         # Write concentration (instantaneous)
         io=open("./$outsDir/cs_$stepStr.txt", "w")
         write(io, cs)
         close(io)
         # Write <W | r> (time averaged)
         io=open("./$outsDir/w1_$stepStr.txt", "w")
         write(io, w1Mean/t)
         close(io)
         # Write <W^2 |r > (time averaged)
         io=open("./$outsDir/w2_$stepStr.txt", "w")
         write(io, w2Mean/t)
         close(io)
         # Write drift (instantaneous) 
         io=open("./$outsDir/md_$stepStr.txt", "w")
         write(io, drift_h)
         close(io)
      end

      printProgress(step, t, dt, tf)
   end
   
   io=open("./$outsDir/w1.dat", "w")
   write(io, w1Mean/t)
   close(io)

   io=open("./$outsDir/w2.dat", "w")
   write(io, w2Mean/t)
   close(io)

   return
end

function d_dx_fft(u::Vector{T}, L::T) where T
   N = length(u)
   k = [0:N÷2; -N÷2+1:-1] * (2π / L)
   û = fft(u)
   dû = im .* k .* û
   return real(ifft(dû))
end

function d_dx_central(u::Vector{T}, dx::T) where T
   return (circshift(u, -1) .- circshift(u, 1)) ./ (2dx)
end

function integrate!(ps::CUDAParticles, dt::Float32, a::Float32, b::Float32, sig::Float32, ax::Mesh1D, drift::CuArray{Float32})
   N = length(ps.pos)
   # Generate Wiener increments before kernel call
   ps.dW1 = CUDA.randn(Float32, N)*sqrt(dt) 
   ps.dW2 = CUDA.randn(Float32, N)*sqrt(dt)
   piF32=Float32(pi)
   @cuda threads=256 blocks=ceil(Int, N/256) kernel_integrate!(ps.pos, ps.fld, ps.dW1, ps.dW2, dt, a, b, sig, 0.5*ax.Lx, ax.dx, piF32, drift)
end

function evaluateDrift(x, L, dx, drift)
      ξ = (x + L) / dx
      j = floor(Int32, ξ)
      t = ξ - Float32(j)
      
      N = length(drift)
      
      j_m1 = mod(j - 2, N) + 1
      j_0  = mod(j - 1, N) + 1
      j_1  = mod(j    , N) + 1
      j_2  = mod(j + 1, N) + 1
      
      p0 = drift[j_m1]
      p1 = drift[j_0]
      p2 = drift[j_1]
      p3 = drift[j_2]
      
      # Catmull-Rom 
      dSfdr = 0.5f0 * (
          2f0 * p1 +
          (p2 - p0) * t +
          (2f0*p0 - 5f0*p1 + 4f0*p2 - p3) * t^2 +
          (-p0 + 3f0*p1 - 3f0*p2 + p3) * t^3
      )

   return dSfdr 
end

function kernel_integrate!(pos, fld, dW1, dW2, dt, a, b, sig, L, dx, piF32, drift)
   i = (blockIdx().x - 1) * blockDim().x + threadIdx().x
   if i <= length(pos)
      # Get relative position and velocity
      x = pos[i]
      u = fld[i]

      tauR = 1.0f0/a

      # Kernel
      r = 1.0f0 - abs(x/sig)^(1.0f0/3.0f0)
      if r < 0.0f0
         r = 0.0f0
      end

      dSfdr=evaluateDrift(x, L, dx, drift)

      if dW1[i] > 0.0f0
         S = 1.0f0
      else
         S = -1.0f0
      end

      dWi = (dW1[i] - S*sqrt(dt))
      dWj = (dW2[i] - S*sqrt(dt))
      
      # Euler prediction
      xRHS = fld[i]*dt
      uRHS = dSfdr*dt - fld[i]*dt/tauR +  b * ((1.0f0 - r) * dWi + (r - 1.0f0) * dWj) / sqrt(1.0f0 + r^2)

      x=pos[i]+xRHS
      u=fld[i]+uRHS

      # Kernel
      r = 1.0f0 - abs(x/sig)^(1.0f0/3.0f0)
      if r < 0.0f0
         r = 0.0f0
      end

      dSfdr=evaluateDrift(x, L, dx, drift)

      dWi = (dW1[i] + S*sqrt(dt))
      dWj = (dW2[i] + S*sqrt(dt))
      
      # RHS at t+1 prediction
      xRHSp1 = u*dt
      uRHSp1 = dSfdr*dt - u*dt/tauR +  b * ((1.0f0 - r) * dWi + (r - 1.0f0) * dWj) / sqrt(1.0f0 + r^2)

      pos[i]=pos[i]+0.5f0*(xRHS+xRHSp1)
      fld[i]=fld[i]+0.5f0*(uRHS+uRHSp1)

      # Periodic boundary
      if abs(pos[i]) > L
         pos[i] < 0.0f0 ? (pos[i] += 2.0f0 * L) : (pos[i] -= 2.0f0 * L)
      end
   end
   return nothing
end

function getDivSf(x::Float32, sig::Float32)
   t1 = 2pi * x / sig^2
   t2 = exp(-pi * x^2 / sig^2)
   t3 = exp(0.5pi * x^2 / sig^2)
   return t1 * t2 * (t3 - 1.0)
end

# Kernel to compute binned statistics
function kernel_getStats(pos, fld, xMin, dx, w1, w2, cs)
   i = (blockIdx().x - 1) * blockDim().x + threadIdx().x
   if i <= length(pos)
      xp = pos[i] - xMin
      j = ceil(Int32, xp / dx)

      @inbounds begin
         CUDA.@atomic w1[j] = w1[j] + fld[i]
         CUDA.@atomic w2[j] = w2[j] + fld[i]^2
         CUDA.@atomic cs[j] = cs[j] + Int32(1)
      end
   end
   return
end

# Wrapper function to launch kernel
function getStats(ps::CUDAParticles, grid::Mesh1D{T}) where {T<:AbstractFloat}
   n = length(ps.pos)
   nc = grid.nCells

   w1_d = CUDA.zeros(T, nc)
   w2_d = CUDA.zeros(T, nc)
   cs_d = CUDA.zeros(Int32, nc)

   threads = 256
   blocks = cld(n, threads)

   @cuda threads=threads blocks=blocks kernel_getStats(
     ps.pos, ps.fld, grid.xMin, grid.dx, w1_d, w2_d, cs_d
   )

   # Transfer to host 
   w1 = Array(w1_d)
   w2 = Array(w2_d)
   cs = Array(cs_d)

   # Avoid divide by zero
   csf = map(x -> x == 0 ? one(T) : T(x), cs)
   return w1 ./ csf, w2 ./ csf, cs
end

function printProgress(step::Int, t::Float32, dt::Float32, tf::Float32)
   percent = 100 * t / tf
   @printf("Step: %6d  Time: %8.3f  dt: %.1e  Progress: %5.1f%%\n", step, t, dt, percent)
end

main()
