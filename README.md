# NGA2_Examples

NGA2 is structured to be based on example cases. The source code is rarely modified. New features are often implemented on a case-by-case basis. This repository containts three example cases that I've been working with recently. 

## amr_louver_collector_lpt

This case makes use of the recent AMReX addition to NGA2. This case was setup by me with much assistance from Claude (GenAI). 

The flow geometry is an inertial particle separator. There are a number of plates used to separate particles from the bulk flow. All walls are represented using immersed boundaries with a slip wall model. Particle tracking is enabled.

GenAI was used to aid in the levelset definitions for the immersed boundaries and adapting non-AMReX code to the new AMR solvers and data structures.


## particle_channel_dns

This case was used for my 2025 PRF paper. It is Euler-Lagrange DNS of a particle-laden channel flow (one-way coupled). There was a base channel flow case with no particles that served as my starting point. I added or modified the following features to the base case:

1. Particle tracking
- An integration scheme to permit Brownian diffusion in the previously used RK2 scheme
- Particle-wall collision models. See the binary_collide and wall_collide_jkr subroutines. The soft-sphere JKR model was the one used in the paper. 
- Wall-modified drag model (see get_rhs)
- Wall-distance and collision-aware time step restrictions (see advance)
- Misc. modifications to the particle tracking code to support the above features, including a new particle data structure to hold additional particle properties and stat trackers to monitor them.

2. Particle statistics
- All statistics computation for particle quantities (see postproc_particles in simulation.f90)
- Includes reporting by particle diameter (group)

3. Fluid statistics
- All statistics computation for fluid quantities (see postproc_vel in simulation.f90)


## particle_channel_les

This case is a particle-laden channel flow (one-way coupled) using LES. The base case was a channel flow LES with no particles. I added or modified the following features to the base case:

GenAI was used to combine varying versions of the randomwalk_class.f90 file into one coherent version that I can use across cases. 

1. Particle tracking
- A heavily modified version of the particle tracking code from the particle_channel_dns case that includes a novel subgrid-scale stochastic model for use in LES
- Three integration schemes for the Langevin equation
- Appropriate reflective boundary conditions for the Langevin equation 
- Moment approximation for the Langevin equation (see update_VF and get_meanDrift)
- Tracer particle tracking enabled

2. Statistics for fluid and particle quantities (see simulation.f90)

3. Dynamic Tensor Coefficient Smagorinsky model for fluid phase (DTCSM) (see sgsmodel_class.f90)
- Doesn't work well yet in the channel (needs more careful numerical consideration when computing divergence of the sgs stress tensor). It does work well in HIT.


# Julia Examples

As I said, I use Julia for most of my postprocessing, analysis, and more simple solvers. I've provided a few examples.

I did not include a bunch of postprocessing scripts because they all follow a similar pattern: load data, compute something using that data, and write it or plot it.

## PPDP

This is the main driver that I use to load data from NGA2. It's a little more bloated than it needs to be because I did not intend to use it as long as I have (it could use a trimming).
It's main purpose is to load data into data structures that are easy to work with in other scripts or just in a terminal environment. A few convenience functions are included.

The io.jl file is the one I use daily. It provides structures to read ensight and restart data output by NGA2 (point cloud particle data or grid-based fluid data).


## SCRWCudaDriftRK2.jl

This is a GPU solver for a two-point stochastic model that I've been working on for some time. It solves the Langevin equation in a two-particle relative frame of reference. It computes moments during runtime that are needed to feed the model.

## channel/rdf1d.jl

This was used in the 2025 PRF paper to compute the 1D radial distribution function (RDF) for particle pairs in a channel flow. It is a simple script that reads in particle data and computes the RDF in streamwise and spanwise directions. It uses a windowed sort of averaging operation I came up with that averages out the RDF in streamwise or spanwise chunks. 
