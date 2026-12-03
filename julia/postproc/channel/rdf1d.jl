
include("/home/maxzog/PPDP/src/build.jl")

function main(ARGS)
   # Create grid
   delta=3/200
   Lx=4pi*delta
   Lz=2pi*delta

   grp  = ARGS[1]
   step = parse(Int64, ARGS[2])

   suf="grp"*grp*"_"*string(step, pad=4)*".txt"

   # Load data - Bottom wall
   X, Z = load_data("../data/pos_outs_allstick/Xb_"*suf)

   computeInX(X, Z, Lx, Lz, "./outs/X_bot_"*suf)
   computeInZ(X, Z, Lx, Lz, "./outs/Z_bot_"*suf)

   # Load data - Top wall
   X, Z = load_data("../data/pos_outs_allstick/Xt_"*suf)

   computeInX(X, Z, Lx, Lz, "./outs/X_top_"*suf)
   computeInZ(X, Z, Lx, Lz, "./outs/Z_top_"*suf)
end

function computeInX(X::Vector{Float64}, Z::Vector{Float64}, Lx::Float64, Lz::Float64, fn::String)
   nbZ=64
   nbX=32
   axZ=mesh(-Lz/2,Lz/2,nbZ)
   axX=mesh(0.0, Lx, nbX)

   dXfine=Lx/nbX/2
   dXcoarse=2*dXfine

   idx=sortperm(X)
   X=X[idx]
   Z=Z[idx]

   # Compute
   rdfm=zeros(div(axZ.nCells, 2))
   for chunk in 1:2*axX.nCells
      xMin=(chunk-1)*dXfine
      xMax=xMin+dXcoarse
      ids=findall(x -> x < xMax && x > xMin, X)
      rdf = compute_rdf1d(Z[ids], axZ)
      rdfm += rdf
   end
   rdfm/=(2.0*axX.nCells)
   rv=LinRange(0.5, lastindex(rdfm)-0.5, lastindex(rdfm))*Lz/nbZ
   writedlm(fn, [rv, rdfm])
   return
end

function computeInZ(X::Vector{Float64}, Z::Vector{Float64}, Lx::Float64, Lz::Float64, fn::String)
   nbZ=32
   nbX=64
   axZ=mesh(-Lz/2,Lz/2,nbZ)
   axX=mesh(0.0, Lx, nbX)

   dZfine=Lz/nbZ/2
   dZcoarse=2*dZfine

   idx=sortperm(Z)
   X=X[idx]
   Z=Z[idx]

   # Compute
   rdfm=zeros(div(axX.nCells, 2))
   for chunk in 1:2*axZ.nCells
      zMin=(chunk-1)*dZfine
      zMax=zMin+dZcoarse
      ids=findall(z -> (z+0.5*axZ.Lx) < zMax && (z+0.5*axZ.Lx) > zMin, Z)
      rdf = compute_rdf1d(X[ids], axX)
      rdfm += rdf
   end
   rdfm/=(2.0*axZ.nCells)
   rv=LinRange(0.5, lastindex(rdfm)-0.5, lastindex(rdfm))*Lx/nbX
   writedlm(fn, [rv, rdfm])
   return
end

function compute_rdf1d(X::Vector{Float64}, ax::Mesh1D)::Vector{Float64}
   rdf=zeros(div(ax.nCells,2))
   maxSep=0.5*ax.Lx
   N=lastindex(X)

   for i in eachindex(X) 
      @inbounds x1=X[i]
      for j in (i+1):N
         @inbounds x2=X[j]

         r=abs(x1-x2)

         # Shift particle j for periodicity correction
         if r > maxSep 
            r=mod(ax.Lx, r) 
         end

         # Get index
         ir=floor(Int128, r/ax.dx)+1
         if ir > ax.nCells
            ir = ax.nCells 
         end

         @inbounds rdf[ir] += 1         
      end
   end

   rho=N/ax.Lx
   nUniform=rho*ax.dx

   rdf /= (N*nUniform)

   return rdf
end

function load_data(fn::String)
   data=readdlm(fn)
   X=data[1,:]
   Y=data[2,:]
   T=data[3,:]
   return X, Y
end

main(ARGS)
