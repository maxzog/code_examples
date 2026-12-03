!> Lagrangian random walk solver class
!> ----------------------------------------------------------------------------
!> Point particles (inertial or tracer) carrying a subgrid-scale (SGS) fluid
!> velocity seen, Us, governed by the Langevin equation
!>
!>    dUs_i = [ f_i - a_i (Us_i - <U_i>) ] dt + B_ij dW_j
!>
!>    a   : inverse SGS Lagrangian timescale, a = sqrt(2k/3)/(C_poz Delta)
!>          optionally damped near walls (Knorps & Pozorski 2021) and
!>          corrected for particle inertia (Wang & Stock form)
!>    B   : B B^T = 2 a tau, with tau = tau_sgs + (2/3) k I (Cholesky, SPD-repaired)
!>    f   : well-mixed drift dc * d<Us_i Us_j>/dx_j from particle-deposited raw moments,
!>          dc = 1/(1+St) when inertia corrections are enabled
!>
!> This module replaces the channel/hit/pipe forks (channel_rwalk.f90, hit_rwalk.f90,
!> pipe_rwalk.f90). See RWALK_REVIEW.md and RWALK_REFACTOR_PLAN.md.
!>
!> Usage
!>    use randomwalk_class
!>    rwalk_default_options%geometry=RW_GEOM_CHANNEL     ! module-level defaults
!>    rwalk_default_options%wall_damping=.true.
!>    rwalk_default_options%utau=0.0075_WP
!>    lp=lpt(cfg=cfg,name='particles')                   ! copies module-level defaults
!>    lp%opt%integrator=RW_INT_STRANG                    ! optional per-instance override
!>    call lp%validate_options()                         ! required before advance_acrw
!> ----------------------------------------------------------------------------
module randomwalk_class
   use precision,      only: WP
   use string,         only: str_medium
   use config_class,   only: config
   use ddadi_class,    only: ddadi
   use mpi_f08,        only: MPI_Datatype,MPI_INTEGER8,MPI_INTEGER,MPI_DOUBLE_PRECISION
   implicit none
   private

   ! Expose type/constructor/methods
   public :: lpt


   ! ===========================================================================
   ! Option selectors (module-level, public)
   ! ===========================================================================

   !> SDE integrator for the velocity seen
   integer, parameter, public :: RW_INT_EULER_MARUYAMA=1   !< Explicit Euler-Maruyama (needs dt <= 0.1/a)
   integer, parameter, public :: RW_INT_STRANG        =2   !< Exact half drift / full noise / exact half drift
   integer, parameter, public :: RW_INT_EXACT_OU      =3   !< Exact OU solution for frozen coefficients

   !> Wall geometry (wall distance, wall normal, collisions)
   integer, parameter, public :: RW_GEOM_NONE   =0         !< No walls (e.g. periodic HIT)
   integer, parameter, public :: RW_GEOM_CHANNEL=1         !< Planar walls at y = wall_y0 +/- wall_h
   integer, parameter, public :: RW_GEOM_PIPE   =2         !< Cylinder along x, radius pipe_R, centered at (pipe_yc,pipe_zc)

   !> SPD repair flags stored on particles (diagnostic)
   integer, parameter, public :: RW_REPAIR_NONE  =0        !< Cholesky succeeded as is (or isotropic by choice)
   integer, parameter, public :: RW_REPAIR_CLIP  =1        !< Clipped to isotropic diagonal
   integer, parameter, public :: RW_REPAIR_SHRINK=2        !< Shrunk toward (tr/3) I


   ! ===========================================================================
   ! Options type and module-level default
   ! ===========================================================================
   type, public :: rwalk_options
      ! --- Selectors
      integer  :: integrator=RW_INT_EXACT_OU                  !< Velocity-seen integrator
      integer  :: geometry=RW_GEOM_NONE                       !< Wall geometry
      character(len=str_medium) :: collision_model='reflect'  !< 'stick', 'reflect', or 'remove'
      logical  :: tracer=.false.                              !< Tracer particles (no drag, vel=U+Us)
      logical  :: isotropic=.false.                           !< Isotropic diffusion BB^T=2a(2k/3)I
      logical  :: wall_damping=.false.                        !< Knorps & Pozorski near-wall damping of a
      logical  :: inertia=.true.                              !< Stokes correction of a AND 1/(1+St) drift damping
      logical  :: wellmixed=.true.                            !< Include the well-mixed drift d<UsUs>/dx
      ! --- Model constants
      real(WP) :: C_poz=0.5_WP                                !< Pozorski & Apte (2009): a=sqrt(2k/3)/(C_poz Delta)
      real(WP) :: C_k=0.067_WP                                !< k=(nu_t/(rho Delta C_k))**2
      real(WP) :: beta=0.664_WP                               !< T_L/T_E for the inertial correction, 0<beta<=1
      real(WP) :: CtauInv=1.0_WP                              !< Knorps & Pozorski wall-damping constant
      real(WP) :: Avd=25.0_WP                                 !< van Driest constant
      ! --- Wall-unit parameters
      real(WP) :: utau=-1.0_WP                                !< Friction velocity (required if wall_damping)
      real(WP) :: nu_ref=-1.0_WP                              !< Kinematic viscosity for y+ (<=0: local visc/rho)
      ! --- Geometry (negative size => derived from cfg in validate_options, along with the center)
      real(WP) :: wall_h=-1.0_WP                              !< Channel half-height
      real(WP) :: wall_y0=0.0_WP                              !< Channel centerline
      real(WP) :: pipe_R=-1.0_WP                              !< Pipe radius
      real(WP) :: pipe_yc=0.0_WP                              !< Pipe axis y location
      real(WP) :: pipe_zc=0.0_WP                              !< Pipe axis z location
   end type rwalk_options

   !> Module-level default options: copied into every new lpt object by the constructor
   type(rwalk_options), public, save :: rwalk_default_options


   ! ===========================================================================
   ! Internal parameters
   ! ===========================================================================
   real(WP), parameter :: coeff_up=1.3_WP              !< Particle array size increase factor
   real(WP), parameter :: coeff_dn=0.7_WP              !< Particle array size decrease factor
   integer , parameter :: part_chunk_size=1000         !< Read 1000 particles at a time before redistributing
   real(WP), parameter :: EM_DT_FACTOR=0.1_WP          !< Euler-Maruyama stability: dt <= EM_DT_FACTOR/max(a)
   real(WP), parameter :: ST_MIN=1.0e-5_WP             !< Floor on the SGS Stokes number
   real(WP), parameter :: SPD_REL_TOL=1.0e-8_WP        !< Trace threshold relative to 2 a (2k/3)
   real(WP), parameter :: VISC_RATIO_MIN=1.0e-2_WP     !< Below nu_t/nu, diffusion is clipped to isotropic
   integer , parameter :: SHRINK_MAXIT=10              !< Max shrinkage iterations
   real(WP), parameter :: WALL_DAMP_MIN=1.0e-2_WP      !< Floor on the van Driest function
   real(WP), parameter :: oneThird=1.0_WP/3.0_WP
   real(WP), parameter :: twoThird=2.0_WP/3.0_WP


   ! ===========================================================================
   ! Particle type
   ! ===========================================================================
   !> Basic particle object definition
   !> If you change this type, update part_lblock accordingly
   type :: part
      !> MPI_INTEGER8 data
      integer(kind=8) :: id                 !< Particle ID (0: inactive/stuck, -1: frozen)
      !> MPI_DOUBLE_PRECISION data
      real(WP) :: d                         !< Particle diameter
      real(WP), dimension(3) :: pos         !< Particle center coordinates
      real(WP), dimension(3) :: vel         !< Velocity of particle
      real(WP), dimension(3) :: us          !< SGS fluid velocity seen
      real(WP), dimension(3) :: dW          !< Last standard normal increment
      real(WP), dimension(6) :: tauR        !< Last SGS stress seen (11,22,33,12,23,13), incl. 2k/3
      real(WP) :: tau_eddy                  !< Last corrected SGS timescale 1/a
      real(WP) :: taup                      !< Particle response time
      real(WP) :: St                        !< Last SGS Stokes number
      real(WP) :: tke                       !< Last SGS TKE seen
      real(WP) :: alpha                     !< Last SPD shrinkage parameter (0 if none)
      real(WP) :: dt                        !< Last sub-step size (diagnostic only)
      !> MPI_INTEGER data
      integer , dimension(3) :: ind         !< Index of cell containing particle center
      integer  :: colWall                   !< Wall collision latch (1 while in contact)
      integer  :: repair_flag               !< Last SPD repair flag (RW_REPAIR_*)
      integer  :: flag                      !< Control parameter (0=normal, 1=done->will be removed)
   end type part
   !> Number of blocks, block length, and block types in a particle
   integer, parameter                         :: part_nblock=3
   integer           , dimension(part_nblock) :: part_lblock=[1,25,6]
   type(MPI_Datatype), dimension(part_nblock) :: part_tblock=[MPI_INTEGER8,MPI_DOUBLE_PRECISION,MPI_INTEGER]
   !> MPI_PART derived datatype and size
   type(MPI_Datatype) :: MPI_PART
   integer :: MPI_PART_SIZE

   !> Legacy particle layouts (read-only, for restart files written by the old forks)
   !> hit_rwalk.f90 / pipe_rwalk.f90: 23 doubles
   type :: part_v23
      integer(kind=8) :: id
      real(WP) :: d
      real(WP), dimension(3) :: pos,vel,us,dW
      real(WP), dimension(6) :: tauR
      real(WP) :: tau_eddy,taup,dt,alpha
      integer , dimension(3) :: ind
      integer , dimension(-2:0) :: colWall
      integer  :: flag
   end type part_v23
   !> channel_rwalk.f90: 24 doubles (extra tke)
   type :: part_v24
      integer(kind=8) :: id
      real(WP) :: d
      real(WP), dimension(3) :: pos,vel,us,dW
      real(WP), dimension(6) :: tauR
      real(WP) :: tau_eddy,taup,dt,alpha,tke
      integer , dimension(3) :: ind
      integer , dimension(-2:0) :: colWall
      integer  :: flag
   end type part_v24
   type(MPI_Datatype) :: MPI_PART_V23,MPI_PART_V24
   integer :: MPI_PART_V23_SIZE,MPI_PART_V24_SIZE


   ! ===========================================================================
   ! Solver type
   ! ===========================================================================
   !> Lagrangian particle tracking solver object definition
   type :: lpt

      ! This is our underlying config
      class(config), pointer :: cfg                       !< This is the config the solver is build for

      ! Implicit solver for filtering
      type(ddadi) :: implicit                             !< Implicit solver for filtering

      ! This is the name of the solver
      character(len=str_medium) :: name='UNNAMED_LPT'     !< Solver name (default=UNNAMED_LPT)

      ! Model and integration options
      type(rwalk_options) :: opt                          !< Options (copied from rwalk_default_options)
      logical :: options_validated=.false.                !< Set by validate_options

      ! Particle data
      integer :: np                                       !< Global number of particles
      integer :: np_                                      !< Local number of particles
      integer, dimension(:), allocatable :: np_proc       !< Number of particles on each processor
      type(part), dimension(:), allocatable :: p          !< Array of particles of type part

      ! Overlap particle (i.e., ghost) data
      integer :: ng_                                      !< Local number of ghosts
      type(part), dimension(:), allocatable :: g          !< Array of ghosts of type part

      ! CFL numbers
      real(WP) :: CFLp_x,CFLp_y,CFLp_z                    !< CFL numbers

      ! Particle density
      real(WP) :: rho                                     !< Density of particle

      ! Gravitational acceleration
      real(WP), dimension(3) :: gravity=0.0_WP            !< Acceleration of gravity

      ! Solver parameters
      integer :: nstep=1                                  !< Number of sub-steps per drag response time

      ! Injection parameters
      real(WP) :: mfr                                     !< Mass flow rate for particle injection
      real(WP), dimension(3) :: inj_pos                   !< Center location to inject particles
      real(WP), dimension(3) :: inj_vel                   !< Velocity assigned during injection
      real(WP) :: inj_dmean                               !< Mean diameter assigned during injection
      real(WP) :: inj_dsd                                 !< STD diameter assigned during injection
      real(WP) :: inj_dmin                                !< Min diameter assigned during injection
      real(WP) :: inj_dmax                                !< Max diameter assigned during injection
      real(WP) :: inj_dshift                              !< Diameter shift assigned during injection
      real(WP) :: inj_D=0.0_WP                            !< Diameter to inject particles within
      real(WP) :: inj_error=0.0_WP                        !< Injected mass left over from previous step

      ! Monitoring info
      real(WP) :: dmin,dmax,dmean,dvar                    !< Diameter info
      real(WP) :: Umin,Umax,Umean,Uvar                    !< U velocity info
      real(WP) :: Vmin,Vmax,Vmean,Vvar                    !< V velocity info
      real(WP) :: Wmin,Wmax,Wmean,Wvar                    !< W velocity info
      real(WP) :: Usmin,Usmax,Usmean,Usvar                !< U velocity seen info
      real(WP) :: Vsmin,Vsmax,Vsmean,Vsvar                !< V velocity seen info
      real(WP) :: Wsmin,Wsmax,Wsmean,Wsvar                !< W velocity seen info
      integer  :: np_new,np_out                           !< Number of new and removed particles
      integer  :: ncol=0                                  !< Number of wall collisions during last advance
      real(WP), dimension(3) :: meanUn=0.0_WP             !< Mean pre-collision particle velocity at walls
      integer  :: near_wall=0                             !< Number of particles within 5 min_meshsize of a wall
      integer  :: nclip=0                                 !< Number of SPD clips during last advance
      integer  :: nshrink=0                               !< Number of SPD shrinkages during last advance

      ! Particle volume fraction and filtered velocity-seen moments
      real(WP), dimension(:,:,:), allocatable :: VF       !< Particle volume fraction, cell-centered
      real(WP), dimension(:,:,:), allocatable :: U        !< Filtered <us>
      real(WP), dimension(:,:,:), allocatable :: V        !< Filtered <vs>
      real(WP), dimension(:,:,:), allocatable :: W        !< Filtered <ws>
      real(WP), dimension(:,:,:), allocatable :: UU       !< Filtered raw moment <us us>
      real(WP), dimension(:,:,:), allocatable :: VV       !< Filtered raw moment <vs vs>
      real(WP), dimension(:,:,:), allocatable :: WW       !< Filtered raw moment <ws ws>
      real(WP), dimension(:,:,:), allocatable :: UV       !< Filtered raw moment <us vs>
      real(WP), dimension(:,:,:), allocatable :: UW       !< Filtered raw moment <us ws>
      real(WP), dimension(:,:,:), allocatable :: VW       !< Filtered raw moment <vs ws>

      ! Well-mixed drift d<Us_i Us_j>/dx_j, cell-centered
      real(WP), dimension(:,:,:), allocatable :: dTx      !< x component
      real(WP), dimension(:,:,:), allocatable :: dTy      !< y component
      real(WP), dimension(:,:,:), allocatable :: dTz      !< z component

      ! Filtering operation
      logical :: implicit_filter                          !< Solve implicitly
      real(WP) :: filter_width                            !< Characteristic filter width
      real(WP), dimension(:,:,:,:), allocatable :: div_x,div_y,div_z !< Divergence operator
      real(WP), dimension(:,:,:,:), allocatable :: grd_x,grd_y,grd_z !< Gradient operator

   contains
      procedure :: validate_options                       !< Check options, derive geometry, log; required before advance
      procedure :: advance_acrw                           !< Step forward the particle ODEs/SDEs
      procedure :: wall_info                              !< Wall distance and outward normal for the selected geometry
      procedure :: collide_wall                           !< Wall contact detection and response
      procedure :: binary_collide                         !< Wall response according to opt%collision_model
      procedure :: get_rhs                                !< Compute drag acceleration
      procedure :: get_meanDrift                          !< Compute well-mixed drift from deposited moments
      procedure :: filter                                 !< Apply volume filtering to field
      procedure :: update_VF                              !< Deposit VF and velocity-seen moments
      procedure :: inject                                 !< Inject particles at a prescribed boundary
      procedure :: get_cfl                                !< Calculate maximum CFL
      procedure :: get_max                                !< Extract various monitoring data
      procedure :: update_partmesh                        !< Update a partmesh object using current particles
      procedure :: resize                                 !< Resize particle array to given size
      procedure :: resize_ghost                           !< Resize ghost array to given size
      procedure :: recycle                                !< Recycle particle array by removing flagged particles
      procedure :: sync                                   !< Synchronize particles across interprocessor boundaries
      procedure :: share                                  !< Share particles across interprocessor boundaries
      procedure :: read                                   !< Parallel read particles from file
      procedure :: write                                  !< Parallel write particles to file
   end type lpt


   !> Declare lpt solver constructor
   interface lpt
      procedure constructor
   end interface lpt


   ! Model helpers are public so they can be unit-tested without a config
   public :: rw_tke,rw_drift_rate,rw_wall_damping,rw_inertia,rw_build_BBt,rw_factor_spd,rw_sde_step,rw_phi1


contains


   ! ===========================================================================
   ! Constructor and options
   ! ===========================================================================

   !> Default constructor for lpt solver
   function constructor(cfg,name) result(self)
      implicit none
      type(lpt) :: self
      class(config), target, intent(in) :: cfg
      character(len=*), optional :: name
      integer :: i,j,k

      ! Set the name for the solver
      if (present(name)) self%name=trim(adjustl(name))

      ! Point to pgrid object
      self%cfg=>cfg

      ! Copy module-level default options
      self%opt=rwalk_default_options
      self%options_validated=.false.

      ! Allocate variables
      allocate(self%np_proc(1:self%cfg%nproc)); self%np_proc=0
      self%np_=0; self%np=0
      call self%resize(0)
      self%np_new=0; self%np_out=0
      self%ng_=0

      ! Initialize MPI derived datatypes for a particle
      call prepare_mpi_part()

      ! Allocate fields
      allocate(self%VF(self%cfg%imino_:self%cfg%imaxo_,self%cfg%jmino_:self%cfg%jmaxo_,self%cfg%kmino_:self%cfg%kmaxo_)); self%VF=0.0_WP
      allocate(self%U (self%cfg%imino_:self%cfg%imaxo_,self%cfg%jmino_:self%cfg%jmaxo_,self%cfg%kmino_:self%cfg%kmaxo_)); self%U =0.0_WP
      allocate(self%V (self%cfg%imino_:self%cfg%imaxo_,self%cfg%jmino_:self%cfg%jmaxo_,self%cfg%kmino_:self%cfg%kmaxo_)); self%V =0.0_WP
      allocate(self%W (self%cfg%imino_:self%cfg%imaxo_,self%cfg%jmino_:self%cfg%jmaxo_,self%cfg%kmino_:self%cfg%kmaxo_)); self%W =0.0_WP
      allocate(self%UU(self%cfg%imino_:self%cfg%imaxo_,self%cfg%jmino_:self%cfg%jmaxo_,self%cfg%kmino_:self%cfg%kmaxo_)); self%UU=0.0_WP
      allocate(self%VV(self%cfg%imino_:self%cfg%imaxo_,self%cfg%jmino_:self%cfg%jmaxo_,self%cfg%kmino_:self%cfg%kmaxo_)); self%VV=0.0_WP
      allocate(self%WW(self%cfg%imino_:self%cfg%imaxo_,self%cfg%jmino_:self%cfg%jmaxo_,self%cfg%kmino_:self%cfg%kmaxo_)); self%WW=0.0_WP
      allocate(self%UV(self%cfg%imino_:self%cfg%imaxo_,self%cfg%jmino_:self%cfg%jmaxo_,self%cfg%kmino_:self%cfg%kmaxo_)); self%UV=0.0_WP
      allocate(self%UW(self%cfg%imino_:self%cfg%imaxo_,self%cfg%jmino_:self%cfg%jmaxo_,self%cfg%kmino_:self%cfg%kmaxo_)); self%UW=0.0_WP
      allocate(self%VW(self%cfg%imino_:self%cfg%imaxo_,self%cfg%jmino_:self%cfg%jmaxo_,self%cfg%kmino_:self%cfg%kmaxo_)); self%VW=0.0_WP
      allocate(self%dTx(self%cfg%imino_:self%cfg%imaxo_,self%cfg%jmino_:self%cfg%jmaxo_,self%cfg%kmino_:self%cfg%kmaxo_)); self%dTx=0.0_WP
      allocate(self%dTy(self%cfg%imino_:self%cfg%imaxo_,self%cfg%jmino_:self%cfg%jmaxo_,self%cfg%kmino_:self%cfg%kmaxo_)); self%dTy=0.0_WP
      allocate(self%dTz(self%cfg%imino_:self%cfg%imaxo_,self%cfg%jmino_:self%cfg%jmaxo_,self%cfg%kmino_:self%cfg%kmaxo_)); self%dTz=0.0_WP

      ! Allocate finite volume divergence operators
      allocate(self%div_x(0:+1,self%cfg%imin_:self%cfg%imax_,self%cfg%jmin_:self%cfg%jmax_,self%cfg%kmin_:self%cfg%kmax_)) !< Cell-centered
      allocate(self%div_y(0:+1,self%cfg%imin_:self%cfg%imax_,self%cfg%jmin_:self%cfg%jmax_,self%cfg%kmin_:self%cfg%kmax_)) !< Cell-centered
      allocate(self%div_z(0:+1,self%cfg%imin_:self%cfg%imax_,self%cfg%jmin_:self%cfg%jmax_,self%cfg%kmin_:self%cfg%kmax_)) !< Cell-centered
      ! Create divergence operator to cell center [xm,ym,zm]
      do k=self%cfg%kmin_,self%cfg%kmax_
         do j=self%cfg%jmin_,self%cfg%jmax_
            do i=self%cfg%imin_,self%cfg%imax_
               self%div_x(:,i,j,k)=self%cfg%dxi(i)*[-1.0_WP,+1.0_WP] !< Divergence from [x ,ym,zm]
               self%div_y(:,i,j,k)=self%cfg%dyi(j)*[-1.0_WP,+1.0_WP] !< Divergence from [xm,y ,zm]
               self%div_z(:,i,j,k)=self%cfg%dzi(k)*[-1.0_WP,+1.0_WP] !< Divergence from [xm,ym,z ]
            end do
         end do
      end do

      ! Allocate finite difference gradient operators
      allocate(self%grd_x(-1:0,self%cfg%imin_:self%cfg%imax_+1,self%cfg%jmin_:self%cfg%jmax_+1,self%cfg%kmin_:self%cfg%kmax_+1)) !< X-face-centered
      allocate(self%grd_y(-1:0,self%cfg%imin_:self%cfg%imax_+1,self%cfg%jmin_:self%cfg%jmax_+1,self%cfg%kmin_:self%cfg%kmax_+1)) !< Y-face-centered
      allocate(self%grd_z(-1:0,self%cfg%imin_:self%cfg%imax_+1,self%cfg%jmin_:self%cfg%jmax_+1,self%cfg%kmin_:self%cfg%kmax_+1)) !< Z-face-centered
      ! Create gradient coefficients to cell faces
      do k=self%cfg%kmin_,self%cfg%kmax_+1
         do j=self%cfg%jmin_,self%cfg%jmax_+1
            do i=self%cfg%imin_,self%cfg%imax_+1
               self%grd_x(:,i,j,k)=self%cfg%dxmi(i)*[-1.0_WP,+1.0_WP] !< Gradient in x from [xm,ym,zm] to [x,ym,zm]
               self%grd_y(:,i,j,k)=self%cfg%dymi(j)*[-1.0_WP,+1.0_WP] !< Gradient in y from [xm,ym,zm] to [xm,y,zm]
               self%grd_z(:,i,j,k)=self%cfg%dzmi(k)*[-1.0_WP,+1.0_WP] !< Gradient in z from [xm,ym,zm] to [xm,ym,z]
            end do
         end do
      end do

      ! Zero divergence in walls
      do k=self%cfg%kmin_,self%cfg%kmax_
         do j=self%cfg%jmin_,self%cfg%jmax_
            do i=self%cfg%imin_,self%cfg%imax_
               if (self%cfg%VF(i,j,k).eq.0.0_WP) then
                  self%div_x(:,i,j,k)=0.0_WP
                  self%div_y(:,i,j,k)=0.0_WP
                  self%div_z(:,i,j,k)=0.0_WP
               end if
            end do
         end do
      end do

      ! Zero out gradient to wall faces
      do k=self%cfg%kmin_,self%cfg%kmax_+1
         do j=self%cfg%jmin_,self%cfg%jmax_+1
            do i=self%cfg%imin_,self%cfg%imax_+1
               if (self%cfg%VF(i,j,k).eq.0.0_WP.or.self%cfg%VF(i-1,j,k).eq.0.0_WP) self%grd_x(:,i,j,k)=0.0_WP
               if (self%cfg%VF(i,j,k).eq.0.0_WP.or.self%cfg%VF(i,j-1,k).eq.0.0_WP) self%grd_y(:,i,j,k)=0.0_WP
               if (self%cfg%VF(i,j,k).eq.0.0_WP.or.self%cfg%VF(i,j,k-1).eq.0.0_WP) self%grd_z(:,i,j,k)=0.0_WP
            end do
         end do
      end do

      ! Adjust metrics to account for lower dimensionality
      if (self%cfg%nx.eq.1) then
         self%div_x=0.0_WP
         self%grd_x=0.0_WP
      end if
      if (self%cfg%ny.eq.1) then
         self%div_y=0.0_WP
         self%grd_y=0.0_WP
      end if
      if (self%cfg%nz.eq.1) then
         self%div_z=0.0_WP
         self%grd_z=0.0_WP
      end if

      ! Create implicit solver object for filtering
      self%implicit=ddadi(cfg=self%cfg,name='Filter',nst=7)
      self%implicit%stc(1,:)=[ 0, 0, 0]
      self%implicit%stc(2,:)=[+1, 0, 0]
      self%implicit%stc(3,:)=[-1, 0, 0]
      self%implicit%stc(4,:)=[ 0,+1, 0]
      self%implicit%stc(5,:)=[ 0,-1, 0]
      self%implicit%stc(6,:)=[ 0, 0,+1]
      self%implicit%stc(7,:)=[ 0, 0,-1]
      call self%implicit%init()

      ! Set filter width to zero by default
      self%filter_width=0.0_WP

      ! Solve implicitly by default
      self%implicit_filter=.true.

      ! Log/screen output
      logging: block
         use, intrinsic :: iso_fortran_env, only: output_unit
         use param,    only: verbose
         use messager, only: log
         use string,   only: str_long
         character(len=str_long) :: message
         if (self%cfg%amRoot) then
            write(message,'("Particle solver [",a,"] on partitioned grid [",a,"]")') trim(self%name),trim(self%cfg%name)
            if (verbose.gt.1) write(output_unit,'(a)') trim(message)
            if (verbose.gt.0) call log(message)
         end if
      end block logging

   end function constructor


   !> Validate options, derive geometry from cfg where requested, and log the option set
   !> Must be called after options are set and before advance_acrw
   subroutine validate_options(this)
      use messager, only: die,log
      use string,   only: lowercase,str_long
      use param,    only: verbose
      use, intrinsic :: iso_fortran_env, only: output_unit
      implicit none
      class(lpt), intent(inout) :: this
      character(len=str_long) :: message
      character(len=str_medium) :: int_name,geom_name

      ! Selectors
      select case (this%opt%integrator)
      case (RW_INT_EULER_MARUYAMA); int_name='euler-maruyama'
      case (RW_INT_STRANG);         int_name='strang'
      case (RW_INT_EXACT_OU);       int_name='exact-ou'
      case default; call die('[lpt validate_options] Unknown integrator')
      end select
      select case (this%opt%geometry)
      case (RW_GEOM_NONE);    geom_name='none'
      case (RW_GEOM_CHANNEL); geom_name='channel'
      case (RW_GEOM_PIPE);    geom_name='pipe'
      case default; call die('[lpt validate_options] Unknown geometry')
      end select
      this%opt%collision_model=lowercase(trim(adjustl(this%opt%collision_model)))
      select case (trim(this%opt%collision_model))
      case ('stick','reflect','remove')
      case default; call die('[lpt validate_options] collision_model must be stick, reflect, or remove')
      end select

      ! Model constants
      if (this%opt%C_poz.le.0.0_WP) call die('[lpt validate_options] C_poz must be positive')
      if (this%opt%C_k  .le.0.0_WP) call die('[lpt validate_options] C_k must be positive')
      ! beta in (0,1] guarantees that the inertial correction never decreases a
      if (this%opt%beta.le.0.0_WP.or.this%opt%beta.gt.1.0_WP) call die('[lpt validate_options] beta must be in (0,1]')
      if (this%opt%Avd  .le.0.0_WP) call die('[lpt validate_options] Avd must be positive')

      ! Wall damping requirements
      if (this%opt%wall_damping) then
         if (this%opt%geometry.eq.RW_GEOM_NONE) call die('[lpt validate_options] wall_damping requires a wall geometry')
         if (this%opt%utau.le.0.0_WP) call die('[lpt validate_options] wall_damping requires utau > 0')
      end if

      ! Geometry consistency and derivation from cfg
      select case (this%opt%geometry)
      case (RW_GEOM_CHANNEL)
         if (this%cfg%yper) call die('[lpt validate_options] Channel geometry requires a non-periodic y direction')
         if (this%opt%wall_h.le.0.0_WP) then
            this%opt%wall_h =0.5_WP*this%cfg%yL
            this%opt%wall_y0=this%cfg%y(this%cfg%jmin)+0.5_WP*this%cfg%yL
         end if
      case (RW_GEOM_PIPE)
         if (this%cfg%yper.or.this%cfg%zper) call die('[lpt validate_options] Pipe geometry requires non-periodic y and z directions')
         if (this%opt%pipe_R.le.0.0_WP) then
            this%opt%pipe_R =0.5_WP*min(this%cfg%yL,this%cfg%zL)
            this%opt%pipe_yc=this%cfg%y(this%cfg%jmin)+0.5_WP*this%cfg%yL
            this%opt%pipe_zc=this%cfg%z(this%cfg%kmin)+0.5_WP*this%cfg%zL
         end if
      end select

      ! Other solver parameters
      if (this%nstep.lt.1) call die('[lpt validate_options] nstep must be >= 1')

      this%options_validated=.true.

      ! Log the full option set
      if (this%cfg%amRoot) then
         write(message,'("Particle solver [",a,"] options:")') trim(this%name)
         call emit()
         write(message,'("   integrator=",a,", geometry=",a,", collision_model=",a)') trim(int_name),trim(geom_name),trim(this%opt%collision_model)
         call emit()
         write(message,'("   tracer=",l1,", isotropic=",l1,", wall_damping=",l1,", inertia=",l1,", wellmixed=",l1)') &
         &     this%opt%tracer,this%opt%isotropic,this%opt%wall_damping,this%opt%inertia,this%opt%wellmixed
         call emit()
         write(message,'("   C_poz=",es12.5,", C_k=",es12.5,", beta=",es12.5,", CtauInv=",es12.5,", Avd=",es12.5)') &
         &     this%opt%C_poz,this%opt%C_k,this%opt%beta,this%opt%CtauInv,this%opt%Avd
         call emit()
         write(message,'("   utau=",es12.5,", nu_ref=",es12.5)') this%opt%utau,this%opt%nu_ref
         call emit()
         select case (this%opt%geometry)
         case (RW_GEOM_CHANNEL)
            write(message,'("   channel: y0=",es12.5,", h=",es12.5)') this%opt%wall_y0,this%opt%wall_h
            call emit()
         case (RW_GEOM_PIPE)
            write(message,'("   pipe: R=",es12.5,", yc=",es12.5,", zc=",es12.5)') this%opt%pipe_R,this%opt%pipe_yc,this%opt%pipe_zc
            call emit()
         end select
      end if

   contains

      subroutine emit()
         if (verbose.gt.1) write(output_unit,'(a)') trim(message)
         if (verbose.gt.0) call log(message)
      end subroutine emit

   end subroutine validate_options


   ! ===========================================================================
   ! Main driver
   ! ===========================================================================

   !> Advance the particle equations by a specified time step dt
   !> using an (an)isotropic continuous random walk for the SGS velocity seen
   !> p%id=0  => stuck/inactive: not advanced
   !> p%id=-1 => frozen: not advanced
   subroutine advance_acrw(this,dt,U,V,W,rho,visc,visc_sgs,tau_sgs)
      use messager,  only: die
      use mpi_f08,   only: MPI_ALLREDUCE,MPI_SUM,MPI_INTEGER,MPI_IN_PLACE
      use parallel,  only: MPI_REAL_WP
      use random,    only: random_normal
      use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
      implicit none
      class(lpt), intent(inout) :: this
      real(WP), intent(inout) :: dt  !< Timestep size over which to advance
      real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:)   , intent(inout) :: U          !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
      real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:)   , intent(inout) :: V          !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
      real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:)   , intent(inout) :: W          !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
      real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:)   , intent(inout) :: rho        !< Fluid density
      real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:)   , intent(inout) :: visc       !< Fluid dynamic viscosity
      real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:)   , intent(inout) :: visc_sgs   !< SGS dynamic viscosity
      real(WP), dimension(1:,this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:), intent(inout) :: tau_sgs    !< SGS stress (11,22,33,12,23,13), deviatoric
      real(WP), dimension(3) :: acc,fvel,a,f,Us_new
      real(WP), dimension(3,3) :: Bmat
      real(WP) :: dt_done,h,dt_grid,opt_dt,k_sgs,viscratio,St,dc,alpha
      real(WP), parameter :: tiny_vel=epsilon(1.0_WP)
      integer :: i,ierr,repair
      type(part) :: myp,pold

      if (.not.this%options_validated) call die('[lpt advance_acrw] Call validate_options before advancing')

      ! Zero out counters
      this%np_out=0
      this%ncol=0
      this%meanUn=0.0_WP
      this%nclip=0
      this%nshrink=0

      ! Advance the equations
      do i=1,this%np_
         ! Skip stuck (id=0) and frozen (id=-1) particles
         if (this%p(i)%id.le.0) cycle
         ! Create local copy of particle
         myp=this%p(i)
         ! Time-integrate until dt_done=dt
         dt_done=0.0_WP
         do while (dt_done.lt.dt)

            ! 1. Relocalize, and set tracer velocity
            myp%ind=this%cfg%get_ijk_global(myp%pos,myp%ind)
            if (this%opt%tracer) then
               fvel=this%cfg%get_velocity(pos=myp%pos,i0=myp%ind(1),j0=myp%ind(2),k0=myp%ind(3),U=U,V=V,W=W)
               myp%vel=fvel+myp%Us
               myp%taup=0.0_WP
            end if

            ! 2. All sub-step size decisions are made here, before anything is advanced
            h=dt-dt_done
            dt_grid=min(this%cfg%dx(myp%ind(1))/(abs(myp%vel(1))+tiny_vel), &
            &           this%cfg%dy(myp%ind(2))/(abs(myp%vel(2))+tiny_vel), &
            &           this%cfg%dz(myp%ind(3))/(abs(myp%vel(3))+tiny_vel))
            h=min(h,dt_grid)
            acc=0.0_WP
            if (.not.this%opt%tracer) then
               call this%get_rhs(U=U,V=V,W=W,rho=rho,visc=visc,p=myp,acc=acc,opt_dt=opt_dt)
               h=min(h,opt_dt)
            end if
            if (this%opt%integrator.eq.RW_INT_EULER_MARUYAMA) then
               call get_rates(myp,a,St,k_sgs,viscratio)
               if (maxval(a).gt.0.0_WP) h=min(h,EM_DT_FACTOR/maxval(a))
            end if
            if (.not.(h.gt.0.0_WP)) call die('[lpt advance_acrw] Non-positive sub-step size')
            myp%dt=h

            ! 3. Draw the Wiener increment
            myp%dW=[random_normal(m=0.0_WP,sd=1.0_WP), &
            &       random_normal(m=0.0_WP,sd=1.0_WP), &
            &       random_normal(m=0.0_WP,sd=1.0_WP)]

            ! Remember the particle
            pold=myp

            ! 4. Predictor: half step to the midpoint
            myp%pos=pold%pos+0.5_WP*h*pold%vel
            if (.not.this%opt%tracer) myp%vel=pold%vel+0.5_WP*h*(acc+this%gravity)
            myp%ind=this%cfg%get_ijk_global(myp%pos,myp%ind)

            ! 5. SDE coefficients at the midpoint
            call get_rates(myp,a,St,k_sgs,viscratio)
            call get_diffusion(myp,a,k_sgs,viscratio,Bmat,repair,alpha)
            dc=1.0_WP
            if (this%opt%inertia) dc=1.0_WP/(1.0_WP+St)
            f=0.0_WP
            if (this%opt%wellmixed) then
               f(1)=this%cfg%get_scalar(pos=myp%pos,i0=myp%ind(1),j0=myp%ind(2),k0=myp%ind(3),S=this%dTx,bc='n')
               f(2)=this%cfg%get_scalar(pos=myp%pos,i0=myp%ind(1),j0=myp%ind(2),k0=myp%ind(3),S=this%dTy,bc='n')
               f(3)=this%cfg%get_scalar(pos=myp%pos,i0=myp%ind(1),j0=myp%ind(2),k0=myp%ind(3),S=this%dTz,bc='n')
               f=dc*f
            end if

            ! 6. Velocity-seen update (mean velocity seen <U> is zero)
            call rw_sde_step(this%opt%integrator,pold%Us,[0.0_WP,0.0_WP,0.0_WP],f,a,Bmat,myp%dW,h,Us_new)

            ! 7. Corrector: full step with midpoint rates (myp%Us is still the old value here)
            if (.not.this%opt%tracer) then
               call this%get_rhs(U=U,V=V,W=W,rho=rho,visc=visc,p=myp,acc=acc,opt_dt=opt_dt)
               myp%pos=pold%pos+h*myp%vel
               myp%vel=pold%vel+h*(acc+this%gravity)
            else
               fvel=this%cfg%get_velocity(pos=myp%pos,i0=myp%ind(1),j0=myp%ind(2),k0=myp%ind(3),U=U,V=V,W=W)
               myp%vel=fvel+pold%Us
               myp%pos=pold%pos+h*myp%vel
            end if
            myp%ind=this%cfg%get_ijk_global(myp%pos,myp%ind)

            ! 8. Store the stochastic update and diagnostics
            myp%Us=Us_new
            if (any(ieee_is_nan(myp%Us))) call die('[lpt advance_acrw] NaN in velocity seen')
            myp%St=St
            myp%tke=k_sgs
            myp%alpha=alpha
            myp%repair_flag=repair
            if (a(1).gt.0.0_WP) then
               myp%tau_eddy=1.0_WP/a(1)
            else
               myp%tau_eddy=0.0_WP
            end if
            if (repair.eq.RW_REPAIR_CLIP  ) this%nclip  =this%nclip  +1
            if (repair.eq.RW_REPAIR_SHRINK) this%nshrink=this%nshrink+1

            ! 9. Wall contact
            if (this%opt%geometry.ne.RW_GEOM_NONE) call this%collide_wall(myp)

            ! 10. Increment
            dt_done=dt_done+h

            ! Stop advancing particles that stuck or were removed
            if (myp%id.eq.0.or.myp%flag.eq.1) exit
         end do
         ! Correct the position to take into account periodicity
         if (this%cfg%xper) myp%pos(1)=this%cfg%x(this%cfg%imin)+modulo(myp%pos(1)-this%cfg%x(this%cfg%imin),this%cfg%xL)
         if (this%cfg%yper) myp%pos(2)=this%cfg%y(this%cfg%jmin)+modulo(myp%pos(2)-this%cfg%y(this%cfg%jmin),this%cfg%yL)
         if (this%cfg%zper) myp%pos(3)=this%cfg%z(this%cfg%kmin)+modulo(myp%pos(3)-this%cfg%z(this%cfg%kmin),this%cfg%zL)
         ! Handle particles that have left the domain
         if (myp%pos(1).lt.this%cfg%x(this%cfg%imin).or.myp%pos(1).gt.this%cfg%x(this%cfg%imax+1)) myp%flag=1
         if (myp%pos(2).lt.this%cfg%y(this%cfg%jmin).or.myp%pos(2).gt.this%cfg%y(this%cfg%jmax+1)) myp%flag=1
         if (myp%pos(3).lt.this%cfg%z(this%cfg%kmin).or.myp%pos(3).gt.this%cfg%z(this%cfg%kmax+1)) myp%flag=1
         ! Relocalize the particle
         myp%ind=this%cfg%get_ijk_global(myp%pos,myp%ind)
         ! Count number of particles removed
         if (myp%flag.eq.1) this%np_out=this%np_out+1
         ! Copy back to particle
         this%p(i)=myp
      end do

      ! Reduce counters
      call MPI_ALLREDUCE(MPI_IN_PLACE,this%ncol   ,1,MPI_INTEGER,MPI_SUM,this%cfg%comm,ierr)
      call MPI_ALLREDUCE(MPI_IN_PLACE,this%nclip  ,1,MPI_INTEGER,MPI_SUM,this%cfg%comm,ierr)
      call MPI_ALLREDUCE(MPI_IN_PLACE,this%nshrink,1,MPI_INTEGER,MPI_SUM,this%cfg%comm,ierr)
      call MPI_ALLREDUCE(MPI_IN_PLACE,this%meanUn ,3,MPI_REAL_WP,MPI_SUM,this%cfg%comm,ierr)
      if (this%ncol.gt.0) then
         this%meanUn=this%meanUn/real(this%ncol,WP)
      else
         this%meanUn=0.0_WP
      end if

      ! Communicate particles
      call this%sync()

      ! Update volume fraction and filtered moments, then the well-mixed drift
      call this%update_VF()
      if (this%opt%wellmixed) call this%get_meanDrift()

      ! Sum up particles removed
      call MPI_ALLREDUCE(this%np_out,i,1,MPI_INTEGER,MPI_SUM,this%cfg%comm,ierr); this%np_out=i

      ! Log/screen output
      logging: block
         use, intrinsic :: iso_fortran_env, only: output_unit
         use param,    only: verbose
         use messager, only: log
         use string,   only: str_long
         character(len=str_long) :: message
         if (this%cfg%amRoot) then
            write(message,'("Particle solver [",a,"] on partitioned grid [",a,"]: ",i0," particles were advanced (",i0," collisions, ",i0," SPD clips, ",i0," SPD shrinkages)")') &
            &     trim(this%name),trim(this%cfg%name),this%np,this%ncol,this%nclip,this%nshrink
            if (verbose.gt.1) write(output_unit,'(a)') trim(message)
            if (verbose.gt.0) call log(message)
         end if
      end block logging

   contains

      !> Drift rate a (with corrections), SGS Stokes number, SGS TKE, and nu_t/nu at the particle
      subroutine get_rates(p,a,St,k,viscratio)
         implicit none
         type(part), intent(in) :: p
         real(WP), dimension(3), intent(out) :: a
         real(WP), intent(out) :: St,k,viscratio
         real(WP) :: delta,frho,fvisc,fvisc_sgs,dist,nu,yplus
         real(WP), dimension(3) :: n_out
         ! Interpolate fluid properties
         delta    =this%cfg%get_scalar(pos=p%pos,i0=p%ind(1),j0=p%ind(2),k0=p%ind(3),S=this%cfg%vol,bc='n')**oneThird
         frho     =this%cfg%get_scalar(pos=p%pos,i0=p%ind(1),j0=p%ind(2),k0=p%ind(3),S=rho        ,bc='n')
         fvisc    =this%cfg%get_scalar(pos=p%pos,i0=p%ind(1),j0=p%ind(2),k0=p%ind(3),S=visc       ,bc='n')
         fvisc_sgs=this%cfg%get_scalar(pos=p%pos,i0=p%ind(1),j0=p%ind(2),k0=p%ind(3),S=visc_sgs   ,bc='n')
         viscratio=fvisc_sgs/max(fvisc,tiny(1.0_WP))
         ! SGS TKE and raw drift rate
         k=rw_tke(fvisc_sgs,frho,delta,this%opt%C_k)
         a=rw_drift_rate(k,delta,this%opt%C_poz)
         ! Near-wall damping
         if (this%opt%wall_damping) then
            call this%wall_info(p%pos,dist,n_out)
            if (this%opt%nu_ref.gt.0.0_WP) then
               nu=this%opt%nu_ref
            else
               nu=fvisc/max(frho,tiny(1.0_WP))
            end if
            yplus=max(dist,0.0_WP)*this%opt%utau/max(nu,tiny(1.0_WP))
            a=rw_wall_damping(a,yplus,this%opt%CtauInv,this%opt%Avd)
         end if
         ! SGS Stokes number (taup from the latest drag evaluation; 0 for tracers)
         St=max(p%taup*sum(a)*oneThird,ST_MIN)
         ! Inertial correction
         if (this%opt%inertia) a=rw_inertia(a,St,this%opt%beta)
      end subroutine get_rates

      !> Stress seen and factorized diffusion tensor B with BB^T=2 a tau
      subroutine get_diffusion(p,a,k,viscratio,Bmat,repair,alpha)
         implicit none
         type(part), intent(inout) :: p
         real(WP), dimension(3), intent(in) :: a
         real(WP), intent(in) :: k,viscratio
         real(WP), dimension(3,3), intent(out) :: Bmat
         integer , intent(out) :: repair
         real(WP), intent(out) :: alpha
         real(WP), dimension(3,3) :: tau
         integer :: n
         if (this%opt%isotropic) then
            tau=0.0_WP
            do n=1,3; tau(n,n)=twoThird*k; end do
         else
            tau(1,1)=this%cfg%get_scalar(pos=p%pos,i0=p%ind(1),j0=p%ind(2),k0=p%ind(3),S=tau_sgs(1,:,:,:),bc='n')+twoThird*k
            tau(2,2)=this%cfg%get_scalar(pos=p%pos,i0=p%ind(1),j0=p%ind(2),k0=p%ind(3),S=tau_sgs(2,:,:,:),bc='n')+twoThird*k
            tau(3,3)=this%cfg%get_scalar(pos=p%pos,i0=p%ind(1),j0=p%ind(2),k0=p%ind(3),S=tau_sgs(3,:,:,:),bc='n')+twoThird*k
            tau(1,2)=this%cfg%get_scalar(pos=p%pos,i0=p%ind(1),j0=p%ind(2),k0=p%ind(3),S=tau_sgs(4,:,:,:),bc='n')
            tau(2,3)=this%cfg%get_scalar(pos=p%pos,i0=p%ind(1),j0=p%ind(2),k0=p%ind(3),S=tau_sgs(5,:,:,:),bc='n')
            tau(1,3)=this%cfg%get_scalar(pos=p%pos,i0=p%ind(1),j0=p%ind(2),k0=p%ind(3),S=tau_sgs(6,:,:,:),bc='n')
            tau(2,1)=tau(1,2); tau(3,2)=tau(2,3); tau(3,1)=tau(1,3)
         end if
         p%tauR=[tau(1,1),tau(2,2),tau(3,3),tau(1,2),tau(2,3),tau(1,3)]
         call rw_factor_spd(rw_build_BBt(tau,a),k,a,viscratio,this%opt%isotropic,Bmat,repair,alpha)
      end subroutine get_diffusion

   end subroutine advance_acrw


   ! ===========================================================================
   ! Model helpers (module procedures, public for unit testing)
   ! ===========================================================================

   !> SGS TKE from the SGS dynamic viscosity: k = (nu_t/(rho Delta C_k))**2
   pure function rw_tke(visc_sgs,rho,delta,C_k) result(k)
      implicit none
      real(WP), intent(in) :: visc_sgs,rho,delta,C_k
      real(WP) :: k
      k=(visc_sgs/max(rho*delta*C_k,tiny(1.0_WP)))**2
   end function rw_tke


   !> Isotropic drift rate a = sqrt(2k/3)/(C_poz Delta)
   pure function rw_drift_rate(k,delta,C_poz) result(a)
      implicit none
      real(WP), intent(in) :: k,delta,C_poz
      real(WP), dimension(3) :: a
      a=sqrt(max(twoThird*k,0.0_WP))/max(C_poz*delta,tiny(1.0_WP))
   end function rw_drift_rate


   !> Knorps & Pozorski (2021) near-wall damping: a <- a CtauInv / max(1-exp(-y+/A), 0.01)
   pure function rw_wall_damping(a,yplus,CtauInv,Avd) result(a_out)
      implicit none
      real(WP), dimension(3), intent(in) :: a
      real(WP), intent(in) :: yplus,CtauInv,Avd
      real(WP), dimension(3) :: a_out
      real(WP) :: fvd
      fvd=1.0_WP-exp(-yplus/Avd)
      a_out=a*CtauInv/max(fvd,WALL_DAMP_MIN)
   end function rw_wall_damping


   !> Inertial correction (Wang & Stock form, as used in Marchioli 2017):
   !>    a <- a (1-(1-beta) g)/beta,  g=(1+St)**(-0.4(1+0.01 St))
   !> The factor is 1 at St->0 and 1/beta at St->inf. For 0<beta<=1 it is >= 1, so a grows
   !> and the SGS timescale seen shrinks with St. This direction is intended (decision D1).
   pure function rw_inertia(a,St,beta) result(a_out)
      implicit none
      real(WP), dimension(3), intent(in) :: a
      real(WP), intent(in) :: St,beta
      real(WP), dimension(3) :: a_out
      real(WP) :: g
      g=(1.0_WP+St)**(-0.4_WP*(1.0_WP+0.01_WP*St))
      a_out=a*(1.0_WP-(1.0_WP-beta)*g)/beta
   end function rw_inertia


   !> Diffusion target BB^T_ij = 2 tau_ij (a_i+a_j)/2
   pure function rw_build_BBt(tau,a) result(BBt)
      implicit none
      real(WP), dimension(3,3), intent(in) :: tau
      real(WP), dimension(3), intent(in) :: a
      real(WP), dimension(3,3) :: BBt
      integer :: i,j
      do j=1,3
         do i=1,3
            BBt(i,j)=tau(i,j)*(a(i)+a(j))
         end do
      end do
   end function rw_build_BBt


   !> Factorize BBt = Bmat Bmat^T (Bmat lower triangular), repairing non-SPD input:
   !>  1. tiny trace, nu_t/nu < VISC_RATIO_MIN, or isotropic -> isotropic diagonal sqrt(tr/3)
   !>  2. Cholesky (LAPACK dpotrf)
   !>  3. shrinkage toward (tr/3) I (trace preserving), alpha grown until Cholesky succeeds
   !>  4. isotropic diagonal fallback
   subroutine rw_factor_spd(BBt,k,a,viscratio,force_iso,Bmat,repair,alpha)
      use mathtools, only: eigensolve3
      use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
      implicit none
      real(WP), dimension(3,3), intent(in)  :: BBt
      real(WP), intent(in) :: k,viscratio
      real(WP), dimension(3), intent(in) :: a
      logical , intent(in) :: force_iso
      real(WP), dimension(3,3), intent(out) :: Bmat
      integer , intent(out) :: repair
      real(WP), intent(out) :: alpha
      real(WP), dimension(3,3) :: buf,T_iso,C,Q
      real(WP), dimension(3) :: L
      real(WP) :: tr,ref,lmin
      integer :: info,iter,n
      external :: dpotrf

      Bmat=0.0_WP; alpha=0.0_WP; repair=RW_REPAIR_NONE
      tr =BBt(1,1)+BBt(2,2)+BBt(3,3)
      ref=2.0_WP*sum(a)*oneThird*twoThird*k

      ! 1. Isotropic diagonal
      if (force_iso.or.tr.le.SPD_REL_TOL*ref.or.tr.le.0.0_WP.or.viscratio.lt.VISC_RATIO_MIN) then
         call clip_iso()
         if (.not.force_iso) repair=RW_REPAIR_CLIP
         return
      end if

      ! 2. Plain Cholesky
      buf=BBt
      call dpotrf('L',3,buf,3,info)
      if (info.eq.0.and..not.any(ieee_is_nan(buf))) then
         call store_lower(buf)
         return
      end if

      ! 3. Shrinkage toward (tr/3) I: eigenvalues of alpha/3 + (1-alpha) lambda must be >= 0
      T_iso=0.0_WP
      do n=1,3; T_iso(n,n)=tr*oneThird; end do
      C=BBt/tr
      call eigensolve3(C,Q,L)
      lmin=minval(L)
      alpha=1.0e-4_WP
      if (lmin.lt.0.0_WP) alpha=alpha-lmin/(oneThird-lmin)
      do iter=1,SHRINK_MAXIT
         if (iter.eq.SHRINK_MAXIT) alpha=1.0_WP
         alpha=min(alpha,1.0_WP)
         buf=alpha*T_iso+(1.0_WP-alpha)*BBt
         call dpotrf('L',3,buf,3,info)
         if (info.eq.0.and..not.any(ieee_is_nan(buf))) then
            call store_lower(buf)
            repair=RW_REPAIR_SHRINK
            return
         end if
         alpha=alpha+1.0e-3_WP*real(2**(iter-1),WP)
      end do

      ! 4. Fallback
      alpha=0.0_WP
      call clip_iso()
      repair=RW_REPAIR_CLIP

   contains

      subroutine clip_iso()
         integer :: m
         Bmat=0.0_WP
         do m=1,3; Bmat(m,m)=sqrt(max(tr*oneThird,0.0_WP)); end do
      end subroutine clip_iso

      subroutine store_lower(M)
         real(WP), dimension(3,3), intent(in) :: M
         Bmat=M
         Bmat(1,2)=0.0_WP; Bmat(1,3)=0.0_WP; Bmat(2,3)=0.0_WP
      end subroutine store_lower

   end subroutine rw_factor_spd


   !> phi1(x) = (1-exp(-x))/x, with phi1(0)=1
   elemental function rw_phi1(x) result(y)
      implicit none
      real(WP), intent(in) :: x
      real(WP) :: y
      if (abs(x).lt.1.0e-8_WP) then
         y=1.0_WP-0.5_WP*x
      else
         y=-expm1_wp(-x)/x
      end if
   end function rw_phi1


   !> exp(x)-1 accurate for small x
   elemental function expm1_wp(x) result(y)
      implicit none
      real(WP), intent(in) :: x
      real(WP) :: y
      if (abs(x).lt.1.0e-5_WP) then
         y=x*(1.0_WP+x*(0.5_WP+x/6.0_WP))
      else
         y=exp(x)-1.0_WP
      end if
   end function expm1_wp


   !> One step of size h of   dUs_i = [f_i - a_i (Us_i - m_i)] dt + (B dW)_i
   !> with frozen coefficients. dW is a standard normal sample.
   !>  - Euler-Maruyama: explicit, needs a h small
   !>  - Strang:         exact drift over h/2, noise over h, exact drift over h/2
   !>  - Exact OU:       exact solution; the noise is exact when a is isotropic (as here)
   pure subroutine rw_sde_step(method,Us,m,f,a,B,dW,h,Us_new)
      implicit none
      integer , intent(in) :: method
      real(WP), dimension(3), intent(in) :: Us,m,f,a,dW
      real(WP), dimension(3,3), intent(in) :: B
      real(WP), intent(in) :: h
      real(WP), dimension(3), intent(out) :: Us_new
      real(WP), dimension(3) :: noise,U1,U2
      noise=matmul(B,dW)
      select case (method)
      case (RW_INT_EULER_MARUYAMA)
         Us_new=Us+h*(f-a*(Us-m))+noise*sqrt(h)
      case (RW_INT_STRANG)
         U1=exact_drift(Us,0.5_WP*h)
         U2=U1+noise*sqrt(h)
         Us_new=exact_drift(U2,0.5_WP*h)
      case default ! RW_INT_EXACT_OU
         Us_new=exact_drift(Us,h)+noise*sqrt(h*rw_phi1(2.0_WP*a*h))
      end select
   contains
      !> Exact solution of dU/dt = f - a (U - m) over time s: U E + (f + a m) s phi1(a s)
      pure function exact_drift(U0,s) result(U)
         real(WP), dimension(3), intent(in) :: U0
         real(WP), intent(in) :: s
         real(WP), dimension(3) :: U
         U=U0*exp(-a*s)+(f+a*m)*s*rw_phi1(a*s)
      end function exact_drift
   end subroutine rw_sde_step


   ! ===========================================================================
   ! Walls and collisions
   ! ===========================================================================

   !> Wall distance (>=0 in the fluid) and OUTWARD unit normal for the selected geometry
   subroutine wall_info(this,pos,dist,n_out)
      implicit none
      class(lpt), intent(in) :: this
      real(WP), dimension(3), intent(in) :: pos
      real(WP), intent(out) :: dist
      real(WP), dimension(3), intent(out) :: n_out
      real(WP) :: s,ry,rz,r
      select case (this%opt%geometry)
      case (RW_GEOM_CHANNEL)
         s=pos(2)-this%opt%wall_y0
         dist=this%opt%wall_h-abs(s)
         n_out=[0.0_WP,sign(1.0_WP,s),0.0_WP]
      case (RW_GEOM_PIPE)
         ry=pos(2)-this%opt%pipe_yc
         rz=pos(3)-this%opt%pipe_zc
         r=sqrt(ry**2+rz**2)
         dist=this%opt%pipe_R-r
         if (r.gt.tiny(1.0_WP)) then
            n_out=[0.0_WP,ry/r,rz/r]
         else
            n_out=[0.0_WP,1.0_WP,0.0_WP]
         end if
      case default
         dist=huge(1.0_WP)
         n_out=0.0_WP
      end select
   end subroutine wall_info


   !> Detect wall contact (surface touches wall) and apply the collision model
   subroutine collide_wall(this,p)
      implicit none
      class(lpt), intent(inout) :: this
      type(part), intent(inout) :: p
      real(WP), dimension(3) :: n_out
      real(WP) :: dist,push_to
      call this%wall_info(p%pos,dist,n_out)
      if (dist.lt.0.5_WP*p%d) then
         ! New contact: apply the collision model once
         if (p%colWall.eq.0) then
            this%ncol=this%ncol+1
            this%meanUn=this%meanUn+p%vel
            call this%binary_collide(p,n_out)
            p%colWall=1
         end if
         ! Always keep the particle inside the fluid
         push_to=0.5_WP*p%d+max(0.05_WP*p%d,1.0e-3_WP*this%cfg%min_meshsize)
         p%pos=p%pos-(push_to-dist)*n_out
         p%ind=this%cfg%get_ijk_global(p%pos,p%ind)
      else
         p%colWall=0
      end if
   end subroutine collide_wall


   !> Wall response according to opt%collision_model
   !> n12 is the OUTWARD unit wall normal; e_n=-n12 points into the fluid
   subroutine binary_collide(this,p,n12)
      use random, only: random_normal
      implicit none
      class(lpt), intent(inout) :: this
      type(part), intent(inout) :: p
      real(WP), dimension(3), intent(in) :: n12

      select case (trim(this%opt%collision_model))
      case ('stick')
         ! Set id such that the particle is no longer advanced
         p%id=0
      case ('remove')
         ! Flag for removal
         p%flag=1
      case ('reflect')
         reflect_particle: block
            real(WP) :: rnv
            real(WP), dimension(3)   :: e_n,e_t1,e_t2,ref
            real(WP), dimension(3,3) :: R_cart,Q,R_local
            real(WP) :: rn33,sig_n,u_n_new,L11
            real(WP), dimension(2)   :: mu_cond,u_t_new,Zt
            real(WP), dimension(2,2) :: S_cond,Lc

            ! Elastic reflection of particle velocity
            rnv  =dot_product(p%vel,n12)
            p%vel=p%vel-2.0_WP*rnv*n12

            ! Thomson (1987)-consistent conditional re-emission of the SGS velocity seen:
            ! zero normal probability flux requires sampling the tangential components
            ! from P(U_t | U_n > 0) of the local Gaussian, not a simple reflection.

            ! Interior unit normal and orthonormal tangent basis
            e_n=-n12
            if (abs(e_n(1)).le.abs(e_n(2)).and.abs(e_n(1)).le.abs(e_n(3))) then
               ref=[1.0_WP,0.0_WP,0.0_WP]
            else if (abs(e_n(2)).le.abs(e_n(3))) then
               ref=[0.0_WP,1.0_WP,0.0_WP]
            else
               ref=[0.0_WP,0.0_WP,1.0_WP]
            end if
            e_t1=ref-dot_product(ref,e_n)*e_n
            e_t1=e_t1/norm2(e_t1)
            e_t2(1)=e_n(2)*e_t1(3)-e_n(3)*e_t1(2)
            e_t2(2)=e_n(3)*e_t1(1)-e_n(1)*e_t1(3)
            e_t2(3)=e_n(1)*e_t1(2)-e_n(2)*e_t1(1)

            ! Cartesian SGS stress from filtered particle moments
            R_cart(1,1)=this%cfg%get_scalar(pos=p%pos,i0=p%ind(1),j0=p%ind(2),k0=p%ind(3),S=this%UU,bc='n')
            R_cart(2,2)=this%cfg%get_scalar(pos=p%pos,i0=p%ind(1),j0=p%ind(2),k0=p%ind(3),S=this%VV,bc='n')
            R_cart(3,3)=this%cfg%get_scalar(pos=p%pos,i0=p%ind(1),j0=p%ind(2),k0=p%ind(3),S=this%WW,bc='n')
            R_cart(1,2)=this%cfg%get_scalar(pos=p%pos,i0=p%ind(1),j0=p%ind(2),k0=p%ind(3),S=this%UV,bc='n')
            R_cart(1,3)=this%cfg%get_scalar(pos=p%pos,i0=p%ind(1),j0=p%ind(2),k0=p%ind(3),S=this%UW,bc='n')
            R_cart(2,3)=this%cfg%get_scalar(pos=p%pos,i0=p%ind(1),j0=p%ind(2),k0=p%ind(3),S=this%VW,bc='n')
            R_cart(2,1)=R_cart(1,2); R_cart(3,1)=R_cart(1,3); R_cart(3,2)=R_cart(2,3)

            ! Rotate to local frame: R_local = Q^T R_cart Q, Q columns = [e_t1,e_t2,e_n]
            Q(:,1)=e_t1; Q(:,2)=e_t2; Q(:,3)=e_n
            R_local=matmul(transpose(Q),matmul(R_cart,Q))

            ! Wall-normal variance
            rn33 =max(R_local(3,3),0.0_WP)
            sig_n=sqrt(rn33)

            ! Step 1: wall-normal component > 0 from the flux-weighted (Rayleigh) marginal
            u_n_new=sig_n*sqrt(random_normal(m=0.0_WP,sd=1.0_WP)**2+random_normal(m=0.0_WP,sd=1.0_WP)**2)

            ! Step 2: conditional mean and covariance of the tangential components
            if (rn33.gt.1.0e-10_WP) then
               mu_cond(1) =R_local(1,3)/rn33*u_n_new
               mu_cond(2) =R_local(2,3)/rn33*u_n_new
               S_cond(1,1)=max(R_local(1,1)-R_local(1,3)**2/rn33,0.0_WP)
               S_cond(2,2)=max(R_local(2,2)-R_local(2,3)**2/rn33,0.0_WP)
               S_cond(1,2)=R_local(1,2)-R_local(1,3)*R_local(2,3)/rn33
               S_cond(2,1)=S_cond(1,2)
            else
               mu_cond    =0.0_WP
               S_cond(1,1)=max(R_local(1,1),0.0_WP)
               S_cond(2,2)=max(R_local(2,2),0.0_WP)
               S_cond(1,2)=R_local(1,2); S_cond(2,1)=S_cond(1,2)
            end if

            ! Cholesky of the 2x2 conditional covariance
            Lc=0.0_WP
            L11=sqrt(S_cond(1,1))
            Lc(1,1)=L11
            if (L11.gt.1.0e-10_WP) Lc(2,1)=S_cond(2,1)/L11
            Lc(2,2)=sqrt(max(S_cond(2,2)-Lc(2,1)**2,0.0_WP))

            ! Sample tangential components
            Zt(1)=random_normal(m=0.0_WP,sd=1.0_WP)
            Zt(2)=random_normal(m=0.0_WP,sd=1.0_WP)
            u_t_new(1)=mu_cond(1)+Lc(1,1)*Zt(1)
            u_t_new(2)=mu_cond(2)+Lc(2,1)*Zt(1)+Lc(2,2)*Zt(2)

            ! Step 3: back to the Cartesian frame
            p%us=e_t1*u_t_new(1)+e_t2*u_t_new(2)+e_n*u_n_new
         end block reflect_particle
      end select
   end subroutine binary_collide


   ! ===========================================================================
   ! Drag
   ! ===========================================================================

   !> Calculate RHS of the particle ODEs: Schiller-Naumann drag with fluid velocity U+Us
   subroutine get_rhs(this,U,V,W,rho,visc,p,acc,opt_dt)
      use messager, only: die
      implicit none
      class(lpt), intent(inout) :: this
      real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:), intent(inout) :: U         !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
      real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:), intent(inout) :: V         !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
      real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:), intent(inout) :: W         !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
      real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:), intent(inout) :: rho       !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
      real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:), intent(inout) :: visc      !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
      type(part), intent(inout) :: p
      real(WP), dimension(3), intent(out) :: acc
      real(WP), intent(out) :: opt_dt
      real(WP) :: fvisc,frho,Re,tau,corr
      real(WP), dimension(3) :: fvel

      ! Interpolate fluid quantities to particle location
      fvel=this%cfg%get_velocity(pos=p%pos,i0=p%ind(1),j0=p%ind(2),k0=p%ind(3),U=U,V=V,W=W)+p%Us
      fvisc=this%cfg%get_scalar(pos=p%pos,i0=p%ind(1),j0=p%ind(2),k0=p%ind(3),S=visc,bc='n')+epsilon(1.0_WP)
      frho =this%cfg%get_scalar(pos=p%pos,i0=p%ind(1),j0=p%ind(2),k0=p%ind(3),S=rho ,bc='n')

      ! Particle Reynolds number and Schiller-Naumann correction
      Re  =frho*norm2(p%vel-fvel)*p%d/fvisc+epsilon(1.0_WP)
      corr=1.0_WP+0.15_WP*Re**(0.687_WP)
      ! Particle response time
      tau=this%rho*p%d**2/(18.0_WP*fvisc*corr)
      if (.not.(tau.gt.0.0_WP)) call die('[lpt get_rhs] Non-positive particle response time: use opt%tracer for massless particles')
      p%taup=tau
      ! Return acceleration and optimal timestep size
      acc=(fvel-p%vel)/tau
      opt_dt=tau/real(this%nstep,WP)
   end subroutine get_rhs


   ! ===========================================================================
   ! Eulerian fields: deposition, filtering, well-mixed drift
   ! ===========================================================================

   !> Well-mixed drift d<Us_i Us_j>/dx_j at cell centers from the filtered raw moments.
   !> Face gradients (zeroed at walls) are averaged to the cell center for every term,
   !> so all three contributions are co-located (fixes the face-staggering mix of the forks).
   subroutine get_meanDrift(this)
      implicit none
      class(lpt), intent(inout) :: this
      integer :: i,j,k
      this%dTx=0.0_WP
      this%dTy=0.0_WP
      this%dTz=0.0_WP
      do k=this%cfg%kmin_,this%cfg%kmax_
         do j=this%cfg%jmin_,this%cfg%jmax_
            do i=this%cfg%imin_,this%cfg%imax_
               this%dTx(i,j,k)=ddx(this%UU,i,j,k)+ddy(this%UV,i,j,k)+ddz(this%UW,i,j,k)
               this%dTy(i,j,k)=ddx(this%UV,i,j,k)+ddy(this%VV,i,j,k)+ddz(this%VW,i,j,k)
               this%dTz(i,j,k)=ddx(this%UW,i,j,k)+ddy(this%VW,i,j,k)+ddz(this%WW,i,j,k)
            end do
         end do
      end do
      call this%cfg%sync(this%dTx)
      call this%cfg%sync(this%dTy)
      call this%cfg%sync(this%dTz)
   contains
      !> Cell-centered derivatives as the average of the two adjacent face gradients
      real(WP) function ddx(A,i,j,k)
         real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:), intent(in) :: A
         integer, intent(in) :: i,j,k
         ddx=0.5_WP*(sum(this%grd_x(:,i,j,k)*A(i-1:i,j,k))+sum(this%grd_x(:,i+1,j,k)*A(i:i+1,j,k)))
      end function ddx
      real(WP) function ddy(A,i,j,k)
         real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:), intent(in) :: A
         integer, intent(in) :: i,j,k
         ddy=0.5_WP*(sum(this%grd_y(:,i,j,k)*A(i,j-1:j,k))+sum(this%grd_y(:,i,j+1,k)*A(i,j:j+1,k)))
      end function ddy
      real(WP) function ddz(A,i,j,k)
         real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:), intent(in) :: A
         integer, intent(in) :: i,j,k
         ddz=0.5_WP*(sum(this%grd_z(:,i,j,k)*A(i,j,k-1:k))+sum(this%grd_z(:,i,j,k+1)*A(i,j,k:k+1)))
      end function ddz
   end subroutine get_meanDrift


   !> Laplacian filtering operation
   !> Implicit: (I - c L) delta = c L A, A <- A + delta  (equivalent to (I - c L) A+ = A)
   subroutine filter(this,A)
      implicit none
      class(lpt), intent(inout) :: this
      real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:), intent(inout) :: A     !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
      real(WP) :: filter_coeff
      integer :: i,j,k,n,nstep
      real(WP), dimension(:,:,:), allocatable :: FX,FY,FZ

      ! Return without filtering if filter width is zero
      if (this%filter_width.le.0.0_WP) return

      ! Recompute filter coefficient
      filter_coeff=max(this%filter_width**2-this%cfg%min_meshsize**2,0.0_WP)/(16.0_WP*log(2.0_WP))
      if (filter_coeff.le.0.0_WP) return

      ! Allocate flux arrays (needed by both forms)
      allocate(FX(this%cfg%imino_:this%cfg%imaxo_,this%cfg%jmino_:this%cfg%jmaxo_,this%cfg%kmino_:this%cfg%kmaxo_))
      allocate(FY(this%cfg%imino_:this%cfg%imaxo_,this%cfg%jmino_:this%cfg%jmaxo_,this%cfg%kmino_:this%cfg%kmaxo_))
      allocate(FZ(this%cfg%imino_:this%cfg%imaxo_,this%cfg%jmino_:this%cfg%jmaxo_,this%cfg%kmino_:this%cfg%kmaxo_))

      if (this%implicit_filter) then  !< Apply filter implicitly
         if (.not.this%implicit%setup_done) then
            ! Prepare diffusive operator (only need to do this once)
            do k=this%cfg%kmin_,this%cfg%kmax_
               do j=this%cfg%jmin_,this%cfg%jmax_
                  do i=this%cfg%imin_,this%cfg%imax_
                     this%implicit%opr(1,i,j,k)=1.0_WP-(this%div_x(+1,i,j,k)*filter_coeff*this%grd_x(-1,i+1,j,k)+&
                     &                                  this%div_x( 0,i,j,k)*filter_coeff*this%grd_x( 0,i  ,j,k)+&
                     &                                  this%div_y(+1,i,j,k)*filter_coeff*this%grd_y(-1,i,j+1,k)+&
                     &                                  this%div_y( 0,i,j,k)*filter_coeff*this%grd_y( 0,i,j  ,k)+&
                     &                                  this%div_z(+1,i,j,k)*filter_coeff*this%grd_z(-1,i,j,k+1)+&
                     &                                  this%div_z( 0,i,j,k)*filter_coeff*this%grd_z( 0,i,j,k  ))
                     this%implicit%opr(2,i,j,k)=      -(this%div_x(+1,i,j,k)*filter_coeff*this%grd_x( 0,i+1,j,k))
                     this%implicit%opr(3,i,j,k)=      -(this%div_x( 0,i,j,k)*filter_coeff*this%grd_x(-1,i  ,j,k))
                     this%implicit%opr(4,i,j,k)=      -(this%div_y(+1,i,j,k)*filter_coeff*this%grd_y( 0,i,j+1,k))
                     this%implicit%opr(5,i,j,k)=      -(this%div_y( 0,i,j,k)*filter_coeff*this%grd_y(-1,i,j  ,k))
                     this%implicit%opr(6,i,j,k)=      -(this%div_z(+1,i,j,k)*filter_coeff*this%grd_z( 0,i,j,k+1))
                     this%implicit%opr(7,i,j,k)=      -(this%div_z( 0,i,j,k)*filter_coeff*this%grd_z(-1,i,j,k  ))
                  end do
               end do
            end do
         end if
         ! Explicit part: rhs = c L A
         call compute_fluxes(filter_coeff)
         do k=this%cfg%kmin_,this%cfg%kmax_
            do j=this%cfg%jmin_,this%cfg%jmax_
               do i=this%cfg%imin_,this%cfg%imax_
                  this%implicit%rhs(i,j,k)=sum(this%div_x(:,i,j,k)*FX(i:i+1,j,k))+sum(this%div_y(:,i,j,k)*FY(i,j:j+1,k))+sum(this%div_z(:,i,j,k)*FZ(i,j,k:k+1))
               end do
            end do
         end do
         ! Implicit part
         call this%implicit%setup()
         this%implicit%sol=0.0_WP
         call this%implicit%solve()
         A=A+this%implicit%sol
         call this%cfg%sync(A)
      else  !< Apply filter explicitly
         nstep=ceiling(6.0_WP*filter_coeff/this%cfg%min_meshsize**2)
         filter_coeff=filter_coeff/real(nstep,WP)
         do n=1,nstep
            call compute_fluxes(filter_coeff)
            do k=this%cfg%kmin_,this%cfg%kmax_
               do j=this%cfg%jmin_,this%cfg%jmax_
                  do i=this%cfg%imin_,this%cfg%imax_
                     A(i,j,k)=A(i,j,k)+sum(this%div_x(:,i,j,k)*FX(i:i+1,j,k))+sum(this%div_y(:,i,j,k)*FY(i,j:j+1,k))+sum(this%div_z(:,i,j,k)*FZ(i,j,k:k+1))
                  end do
               end do
            end do
            call this%cfg%sync(A)
         end do
      end if

      ! Deallocate flux arrays
      deallocate(FX,FY,FZ)

   contains

      !> Diffusive fluxes of A on cell faces
      subroutine compute_fluxes(coeff)
         real(WP), intent(in) :: coeff
         integer :: ii,jj,kk
         do kk=this%cfg%kmin_,this%cfg%kmax_+1
            do jj=this%cfg%jmin_,this%cfg%jmax_+1
               do ii=this%cfg%imin_,this%cfg%imax_+1
                  FX(ii,jj,kk)=coeff*sum(this%grd_x(:,ii,jj,kk)*A(ii-1:ii,jj,kk))
                  FY(ii,jj,kk)=coeff*sum(this%grd_y(:,ii,jj,kk)*A(ii,jj-1:jj,kk))
                  FZ(ii,jj,kk)=coeff*sum(this%grd_z(:,ii,jj,kk)*A(ii,jj,kk-1:kk))
               end do
            end do
         end do
      end subroutine compute_fluxes

   end subroutine filter


   !> Update particle volume fraction and filtered velocity-seen moments (raw moments)
   subroutine update_VF(this)
      use mathtools, only: Pi
      implicit none
      class(lpt), intent(inout) :: this
      integer :: i
      real(WP) :: Vp,VF
      real(WP), dimension(3) :: s
      character(len=1) :: sbc

      ! Deposition BC for second moments: 'd' when walls are present, 'n' otherwise
      ! (see RWALK_REFACTOR_PLAN.md §2.2; note NGA2's 'd' is plain trilinear, no wall treatment)
      if (this%opt%geometry.eq.RW_GEOM_NONE) then
         sbc='n'
      else
         sbc='d'
      end if

      ! Reset volume fraction
      this%VF=0.0_WP
      ! Transfer particle volume
      do i=1,this%np_
         ! Skip inactive particle
         if (this%p(i)%flag.eq.1.or.this%p(i)%id.eq.0) cycle
         Vp=Pi/6.0_WP*this%p(i)%d**3
         call this%cfg%set_scalar(Sp=Vp,pos=this%p(i)%pos,i0=this%p(i)%ind(1),j0=this%p(i)%ind(2),k0=this%p(i)%ind(3),S=this%VF,bc='n')
      end do
      this%VF=this%VF/this%cfg%vol
      call this%cfg%syncsum(this%VF)
      call this%filter(this%VF)

      ! Reset filtered moments
      this%U =0.0_WP; this%V =0.0_WP; this%W =0.0_WP
      this%UU=0.0_WP; this%VV=0.0_WP; this%WW=0.0_WP; this%UV=0.0_WP; this%UW=0.0_WP; this%VW=0.0_WP
      ! Transfer volume-weighted moments
      do i=1,this%np_
         ! Skip inactive particle
         if (this%p(i)%flag.eq.1.or.this%p(i)%id.eq.0) cycle
         ! Interpolate volume fraction and skip if it vanishes
         VF=this%cfg%get_scalar(pos=this%p(i)%pos,i0=this%p(i)%ind(1),j0=this%p(i)%ind(2),k0=this%p(i)%ind(3),S=this%VF,bc='n')
         if (.not.(VF.gt.tiny(1.0_WP))) cycle
         Vp=Pi/6.0_WP*this%p(i)%d**3/VF
         s=this%p(i)%us
         call deposit(Vp*s(1)     ,this%U ,'n')
         call deposit(Vp*s(2)     ,this%V ,'n')
         call deposit(Vp*s(3)     ,this%W ,'n')
         call deposit(Vp*s(1)*s(1),this%UU,sbc)
         call deposit(Vp*s(2)*s(2),this%VV,sbc)
         call deposit(Vp*s(3)*s(3),this%WW,sbc)
         call deposit(Vp*s(1)*s(2),this%UV,sbc)
         call deposit(Vp*s(1)*s(3),this%UW,sbc)
         call deposit(Vp*s(2)*s(3),this%VW,sbc)
      end do
      call finalize(this%U ); call finalize(this%V ); call finalize(this%W )
      call finalize(this%UU); call finalize(this%VV); call finalize(this%WW)
      call finalize(this%UV); call finalize(this%UW); call finalize(this%VW)

   contains

      subroutine deposit(val,S,bc)
         real(WP), intent(in) :: val
         real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:), intent(inout) :: S
         character(len=1), intent(in) :: bc
         call this%cfg%set_scalar(Sp=val,pos=this%p(i)%pos,i0=this%p(i)%ind(1),j0=this%p(i)%ind(2),k0=this%p(i)%ind(3),S=S,bc=bc)
      end subroutine deposit

      subroutine finalize(S)
         real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:), intent(inout) :: S
         S=S/this%cfg%vol
         call this%cfg%syncsum(S)
         call this%filter(S)
      end subroutine finalize

   end subroutine update_VF


   ! ===========================================================================
   ! Utilities
   ! ===========================================================================

   !> Inject particles from a prescribed location with given mass flowrate
   !> Requires injection parameters to be set beforehand
   subroutine inject(this,dt,U,V,W)
      use mpi_f08
      use parallel,  only: MPI_REAL_WP
      use mathtools, only: Pi
      implicit none
      class(lpt), intent(inout) :: this
      real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:), intent(inout) :: U         !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
      real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:), intent(inout) :: V         !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
      real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:), intent(inout) :: W         !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
      real(WP), intent(inout) :: dt                  !< Timestep size over which to advance
      real(WP) :: Mgoal,Madded,Mtmp,buf              !< Mass flow rate parameters
      integer(kind=8) :: maxid_,maxid                !< Keep track of maximum particle id
      integer :: i,np0_,np_tmp,count,ierr

      ! Initial number of particles
      np0_=this%np_
      this%np_new=0

      ! Get the particle mass that should be added to the system
      Mgoal =this%mfr*dt+this%inj_error
      Madded=0.0_WP

      ! Determine id to assign to particle
      maxid_=0
      do i=1,this%np_
         maxid_=max(maxid_,this%p(i)%id)
      end do
      call MPI_ALLREDUCE(maxid_,maxid,1,MPI_INTEGER8,MPI_MAX,this%cfg%comm,ierr)

      ! Add new particles until desired mass is achieved
      do while (Madded.lt.Mgoal)

         if (this%cfg%amRoot) then
            ! Initialize parameters
            Mtmp=0.0_WP
            np_tmp=0
            ! Loop while the added volume is not sufficient
            do while (Mtmp.lt.Mgoal-Madded)
               ! Increment counter
               np_tmp=np_tmp+1
               count=np0_+np_tmp
               ! Create space for new particle
               call this%resize(count)
               ! Initialize every field
               this%p(count)%id         =maxid+int(np_tmp,8)
               this%p(count)%d          =get_diameter()
               this%p(count)%pos        =get_position()
               this%p(count)%Us         =0.0_WP
               this%p(count)%dW         =0.0_WP
               this%p(count)%tauR       =0.0_WP
               this%p(count)%tau_eddy   =0.0_WP
               this%p(count)%taup       =0.0_WP
               this%p(count)%St         =0.0_WP
               this%p(count)%tke        =0.0_WP
               this%p(count)%alpha      =0.0_WP
               this%p(count)%dt         =0.0_WP
               this%p(count)%colWall    =0
               this%p(count)%repair_flag=RW_REPAIR_NONE
               ! Localize the particle
               this%p(count)%ind=[this%cfg%imin,this%cfg%jmin,this%cfg%kmin]
               this%p(count)%ind=this%cfg%get_ijk_global(this%p(count)%pos,this%p(count)%ind)
               ! Give it a velocity
               this%p(count)%vel=this%cfg%get_velocity(pos=this%p(count)%pos,i0=this%p(count)%ind(1),j0=this%p(count)%ind(2), &
               &                                       k0=this%p(count)%ind(3),U=U,V=V,W=W)
               ! Make it an "official" particle
               this%p(count)%flag=0
               ! Update the added mass for the timestep
               Mtmp=Mtmp+this%rho*Pi/6.0_WP*this%p(count)%d**3
            end do
         end if
         ! Communicate particles
         call this%sync()
         ! Loop through newly created particles
         buf=0.0_WP
         do i=np0_+1,this%np_
            ! Remove if out of bounds
            if (this%cfg%VF(this%p(i)%ind(1),this%p(i)%ind(2),this%p(i)%ind(3)).le.0.0_WP) this%p(i)%flag=1
            if (this%p(i)%flag.eq.0) then
               ! Update the added mass for the timestep
               buf=buf+this%rho*Pi/6.0_WP*this%p(i)%d**3
               ! Update the max particle id
               maxid=max(maxid,this%p(i)%id)
               ! Increment counter
               this%np_new=this%np_new+1
            end if
         end do
         ! Total mass added
         call MPI_ALLREDUCE(buf,Mtmp,1,MPI_REAL_WP,MPI_SUM,this%cfg%comm,ierr); Madded=Madded+Mtmp
         ! Clean up particles
         call this%recycle()
         ! Update initial npart
         np0_=this%np_
         ! Maximum particle id
         call MPI_ALLREDUCE(maxid,maxid_,1,MPI_INTEGER8,MPI_MAX,this%cfg%comm,ierr); maxid=maxid_
      end do

      ! Remember the error
      this%inj_error=Mgoal-Madded

      ! Sum up injected particles
      call MPI_ALLREDUCE(this%np_new,i,1,MPI_INTEGER,MPI_SUM,this%cfg%comm,ierr); this%np_new=i

   contains

      ! Compute particle diameter
      function get_diameter() result(dp)
         use random, only: random_lognormal
         implicit none
         real(WP) :: dp
         dp=random_lognormal(m=this%inj_dmean-this%inj_dshift,sd=this%inj_dsd)+this%inj_dshift
         do while (dp.gt.this%inj_dmax+epsilon(1.0_WP).or.dp.lt.this%inj_dmin-epsilon(1.0_WP))
            dp=random_lognormal(m=this%inj_dmean-this%inj_dshift,sd=this%inj_dsd)+this%inj_dshift
         end do
      end function get_diameter

      ! Position for bulk injection of particles
      function get_position() result(pos)
         use random,    only: random_uniform
         use mathtools, only: twoPi
         implicit none
         real(WP), dimension(3) :: pos
         real(WP) :: rand,r,theta
         ! Set x position
         pos(1)=this%inj_pos(1)
         ! Set in y & z
         if (this%inj_D.gt.0.0_WP) then
            if (this%cfg%nz.eq.1) then
               ! Random y position within a slot
               pos(2)=random_uniform(lo=this%inj_pos(2)-0.5_WP*this%inj_D,hi=this%inj_pos(2)+0.5_WP*this%inj_D)
               pos(3)=this%cfg%zm(this%cfg%kmin_)
            else
               ! Random y & z position within a circular region
               rand=random_uniform(lo=0.0_WP,hi=1.0_WP)
               r=0.5_WP*this%inj_D*sqrt(rand) !< sqrt(rand) avoids accumulation near the center
               theta=random_uniform(lo=0.0_WP,hi=twoPi)
               pos(2)=this%inj_pos(2)+r*sin(theta)
               pos(3)=this%inj_pos(3)+r*cos(theta)
            end if
         else
            ! Random y & z position across domain width
            pos(2)=random_uniform(lo=this%cfg%y(this%cfg%jmin),hi=this%cfg%y(this%cfg%jmax+1))
            if (this%cfg%nz.eq.1) then
               pos(3)=this%cfg%zm(this%cfg%kmin_)
            else
               pos(3)=random_uniform(lo=this%cfg%z(this%cfg%kmin),hi=this%cfg%z(this%cfg%kmax+1))
            end if
         end if
      end function get_position

   end subroutine inject


   !> Calculate the CFL
   subroutine get_cfl(this,dt,cflc)
      use mpi_f08,  only: MPI_ALLREDUCE,MPI_MAX
      use parallel, only: MPI_REAL_WP
      implicit none
      class(lpt), intent(inout) :: this
      real(WP), intent(in)  :: dt
      real(WP), intent(out) :: cflc
      integer :: i,ierr
      real(WP) :: my_CFLp_x,my_CFLp_y,my_CFLp_z

      ! Set the CFLs to zero
      my_CFLp_x=0.0_WP; my_CFLp_y=0.0_WP; my_CFLp_z=0.0_WP
      do i=1,this%np_
         my_CFLp_x=max(my_CFLp_x,abs(this%p(i)%vel(1))*this%cfg%dxi(this%p(i)%ind(1)))
         my_CFLp_y=max(my_CFLp_y,abs(this%p(i)%vel(2))*this%cfg%dyi(this%p(i)%ind(2)))
         my_CFLp_z=max(my_CFLp_z,abs(this%p(i)%vel(3))*this%cfg%dzi(this%p(i)%ind(3)))
      end do
      my_CFLp_x=my_CFLp_x*dt; my_CFLp_y=my_CFLp_y*dt; my_CFLp_z=my_CFLp_z*dt

      ! Get the parallel max
      call MPI_ALLREDUCE(my_CFLp_x,this%CFLp_x,1,MPI_REAL_WP,MPI_MAX,this%cfg%comm,ierr)
      call MPI_ALLREDUCE(my_CFLp_y,this%CFLp_y,1,MPI_REAL_WP,MPI_MAX,this%cfg%comm,ierr)
      call MPI_ALLREDUCE(my_CFLp_z,this%CFLp_z,1,MPI_REAL_WP,MPI_MAX,this%cfg%comm,ierr)

      ! Return the maximum convective CFL
      cflc=max(this%CFLp_x,this%CFLp_y,this%CFLp_z)
   end subroutine get_cfl


   !> Extract various monitoring data from particle field
   subroutine get_max(this)
      use mpi_f08,  only: MPI_ALLREDUCE,MPI_MAX,MPI_MIN,MPI_SUM,MPI_INTEGER
      use parallel, only: MPI_REAL_WP
      implicit none
      class(lpt), intent(inout) :: this
      real(WP) :: buf,safe_np,dist
      real(WP), dimension(3) :: n_out
      integer :: i,ierr,ibuf

      ! Create safe np
      safe_np=real(max(this%np,1),WP)

      ! Diameter and velocity min/max/mean, near-wall count
      this%near_wall=0
      this%dmin =huge(1.0_WP); this%dmax =-huge(1.0_WP); this%dmean =0.0_WP
      this%Umin =huge(1.0_WP); this%Umax =-huge(1.0_WP); this%Umean =0.0_WP
      this%Vmin =huge(1.0_WP); this%Vmax =-huge(1.0_WP); this%Vmean =0.0_WP
      this%Wmin =huge(1.0_WP); this%Wmax =-huge(1.0_WP); this%Wmean =0.0_WP
      this%Usmin=huge(1.0_WP); this%Usmax=-huge(1.0_WP); this%Usmean=0.0_WP
      this%Vsmin=huge(1.0_WP); this%Vsmax=-huge(1.0_WP); this%Vsmean=0.0_WP
      this%Wsmin=huge(1.0_WP); this%Wsmax=-huge(1.0_WP); this%Wsmean=0.0_WP
      do i=1,this%np_
         this%dmin =min(this%dmin ,this%p(i)%d     ); this%dmax =max(this%dmax ,this%p(i)%d     ); this%dmean =this%dmean +this%p(i)%d
         this%Umin =min(this%Umin ,this%p(i)%vel(1)); this%Umax =max(this%Umax ,this%p(i)%vel(1)); this%Umean =this%Umean +this%p(i)%vel(1)
         this%Vmin =min(this%Vmin ,this%p(i)%vel(2)); this%Vmax =max(this%Vmax ,this%p(i)%vel(2)); this%Vmean =this%Vmean +this%p(i)%vel(2)
         this%Wmin =min(this%Wmin ,this%p(i)%vel(3)); this%Wmax =max(this%Wmax ,this%p(i)%vel(3)); this%Wmean =this%Wmean +this%p(i)%vel(3)
         this%Usmin=min(this%Usmin,this%p(i)%us(1) ); this%Usmax=max(this%Usmax,this%p(i)%us(1) ); this%Usmean=this%Usmean+this%p(i)%us(1)
         this%Vsmin=min(this%Vsmin,this%p(i)%us(2) ); this%Vsmax=max(this%Vsmax,this%p(i)%us(2) ); this%Vsmean=this%Vsmean+this%p(i)%us(2)
         this%Wsmin=min(this%Wsmin,this%p(i)%us(3) ); this%Wsmax=max(this%Wsmax,this%p(i)%us(3) ); this%Wsmean=this%Wsmean+this%p(i)%us(3)
         if (this%opt%geometry.ne.RW_GEOM_NONE) then
            call this%wall_info(this%p(i)%pos,dist,n_out)
            if (dist.lt.5.0_WP*this%cfg%min_meshsize) this%near_wall=this%near_wall+1
         end if
      end do
      call MPI_ALLREDUCE(this%dmin  ,buf,1,MPI_REAL_WP,MPI_MIN,this%cfg%comm,ierr); this%dmin  =buf
      call MPI_ALLREDUCE(this%dmax  ,buf,1,MPI_REAL_WP,MPI_MAX,this%cfg%comm,ierr); this%dmax  =buf
      call MPI_ALLREDUCE(this%dmean ,buf,1,MPI_REAL_WP,MPI_SUM,this%cfg%comm,ierr); this%dmean =buf/safe_np
      call MPI_ALLREDUCE(this%Umin  ,buf,1,MPI_REAL_WP,MPI_MIN,this%cfg%comm,ierr); this%Umin  =buf
      call MPI_ALLREDUCE(this%Umax  ,buf,1,MPI_REAL_WP,MPI_MAX,this%cfg%comm,ierr); this%Umax  =buf
      call MPI_ALLREDUCE(this%Umean ,buf,1,MPI_REAL_WP,MPI_SUM,this%cfg%comm,ierr); this%Umean =buf/safe_np
      call MPI_ALLREDUCE(this%Vmin  ,buf,1,MPI_REAL_WP,MPI_MIN,this%cfg%comm,ierr); this%Vmin  =buf
      call MPI_ALLREDUCE(this%Vmax  ,buf,1,MPI_REAL_WP,MPI_MAX,this%cfg%comm,ierr); this%Vmax  =buf
      call MPI_ALLREDUCE(this%Vmean ,buf,1,MPI_REAL_WP,MPI_SUM,this%cfg%comm,ierr); this%Vmean =buf/safe_np
      call MPI_ALLREDUCE(this%Wmin  ,buf,1,MPI_REAL_WP,MPI_MIN,this%cfg%comm,ierr); this%Wmin  =buf
      call MPI_ALLREDUCE(this%Wmax  ,buf,1,MPI_REAL_WP,MPI_MAX,this%cfg%comm,ierr); this%Wmax  =buf
      call MPI_ALLREDUCE(this%Wmean ,buf,1,MPI_REAL_WP,MPI_SUM,this%cfg%comm,ierr); this%Wmean =buf/safe_np
      call MPI_ALLREDUCE(this%Usmin ,buf,1,MPI_REAL_WP,MPI_MIN,this%cfg%comm,ierr); this%Usmin =buf
      call MPI_ALLREDUCE(this%Usmax ,buf,1,MPI_REAL_WP,MPI_MAX,this%cfg%comm,ierr); this%Usmax =buf
      call MPI_ALLREDUCE(this%Usmean,buf,1,MPI_REAL_WP,MPI_SUM,this%cfg%comm,ierr); this%Usmean=buf/safe_np
      call MPI_ALLREDUCE(this%Vsmin ,buf,1,MPI_REAL_WP,MPI_MIN,this%cfg%comm,ierr); this%Vsmin =buf
      call MPI_ALLREDUCE(this%Vsmax ,buf,1,MPI_REAL_WP,MPI_MAX,this%cfg%comm,ierr); this%Vsmax =buf
      call MPI_ALLREDUCE(this%Vsmean,buf,1,MPI_REAL_WP,MPI_SUM,this%cfg%comm,ierr); this%Vsmean=buf/safe_np
      call MPI_ALLREDUCE(this%Wsmin ,buf,1,MPI_REAL_WP,MPI_MIN,this%cfg%comm,ierr); this%Wsmin =buf
      call MPI_ALLREDUCE(this%Wsmax ,buf,1,MPI_REAL_WP,MPI_MAX,this%cfg%comm,ierr); this%Wsmax =buf
      call MPI_ALLREDUCE(this%Wsmean,buf,1,MPI_REAL_WP,MPI_SUM,this%cfg%comm,ierr); this%Wsmean=buf/safe_np
      call MPI_ALLREDUCE(this%near_wall,ibuf,1,MPI_INTEGER,MPI_SUM,this%cfg%comm,ierr); this%near_wall=ibuf

      ! Diameter and velocity variance
      this%dvar =0.0_WP
      this%Uvar =0.0_WP; this%Vvar =0.0_WP; this%Wvar =0.0_WP
      this%Usvar=0.0_WP; this%Vsvar=0.0_WP; this%Wsvar=0.0_WP
      do i=1,this%np_
         this%dvar =this%dvar +(this%p(i)%d     -this%dmean )**2
         this%Uvar =this%Uvar +(this%p(i)%vel(1)-this%Umean )**2
         this%Vvar =this%Vvar +(this%p(i)%vel(2)-this%Vmean )**2
         this%Wvar =this%Wvar +(this%p(i)%vel(3)-this%Wmean )**2
         this%Usvar=this%Usvar+(this%p(i)%Us(1) -this%Usmean)**2
         this%Vsvar=this%Vsvar+(this%p(i)%Us(2) -this%Vsmean)**2
         this%Wsvar=this%Wsvar+(this%p(i)%Us(3) -this%Wsmean)**2
      end do
      call MPI_ALLREDUCE(this%dvar ,buf,1,MPI_REAL_WP,MPI_SUM,this%cfg%comm,ierr); this%dvar =buf/safe_np
      call MPI_ALLREDUCE(this%Uvar ,buf,1,MPI_REAL_WP,MPI_SUM,this%cfg%comm,ierr); this%Uvar =buf/safe_np
      call MPI_ALLREDUCE(this%Vvar ,buf,1,MPI_REAL_WP,MPI_SUM,this%cfg%comm,ierr); this%Vvar =buf/safe_np
      call MPI_ALLREDUCE(this%Wvar ,buf,1,MPI_REAL_WP,MPI_SUM,this%cfg%comm,ierr); this%Wvar =buf/safe_np
      call MPI_ALLREDUCE(this%Usvar,buf,1,MPI_REAL_WP,MPI_SUM,this%cfg%comm,ierr); this%Usvar=buf/safe_np
      call MPI_ALLREDUCE(this%Vsvar,buf,1,MPI_REAL_WP,MPI_SUM,this%cfg%comm,ierr); this%Vsvar=buf/safe_np
      call MPI_ALLREDUCE(this%Wsvar,buf,1,MPI_REAL_WP,MPI_SUM,this%cfg%comm,ierr); this%Wsvar=buf/safe_np

   end subroutine get_max


   !> Update particle mesh using our current particles
   subroutine update_partmesh(this,pmesh)
      use partmesh_class, only: partmesh
      implicit none
      class(lpt), intent(inout) :: this
      class(partmesh), intent(inout) :: pmesh
      integer :: i
      ! Reset particle mesh storage
      call pmesh%reset()
      if (this%np_.gt.0) then
         ! Copy particle info
         call pmesh%set_size(this%np_)
         do i=1,this%np_
            pmesh%pos(:,i)=this%p(i)%pos
         end do
      end if
      ! Root adds a particle if there are none
      if (this%np.eq.0.and.this%cfg%amRoot) then
         call pmesh%set_size(1)
         pmesh%pos(1,1)=this%cfg%x(this%cfg%imin)
         pmesh%pos(2,1)=this%cfg%y(this%cfg%jmin)
         pmesh%pos(3,1)=this%cfg%z(this%cfg%kmin)
      end if
   end subroutine update_partmesh


   ! ===========================================================================
   ! Parallel bookkeeping and I/O
   ! ===========================================================================

   !> Creation of the MPI datatypes for the current and legacy particle layouts
   subroutine prepare_mpi_part()
      implicit none
      call make_struct_type(part_lblock,MPI_PART,MPI_PART_SIZE)
      call make_struct_type([1,23,7],MPI_PART_V23,MPI_PART_V23_SIZE)
      call make_struct_type([1,24,7],MPI_PART_V24,MPI_PART_V24_SIZE)
   end subroutine prepare_mpi_part


   !> Build a resized MPI struct type [INTEGER8, DOUBLE, INTEGER] with given block lengths
   subroutine make_struct_type(lblock,newtype,typesize)
      use mpi_f08
      use messager, only: die
      implicit none
      integer, dimension(part_nblock), intent(in) :: lblock
      type(MPI_Datatype), intent(out) :: newtype
      integer, intent(out) :: typesize
      integer(MPI_ADDRESS_KIND), dimension(part_nblock) :: disp
      integer(MPI_ADDRESS_KIND) :: lb,extent
      type(MPI_Datatype) :: tmptype
      integer :: i,mysize,ierr
      ! Prepare the displacement array
      disp(1)=0
      do i=2,part_nblock
         call MPI_Type_size(part_tblock(i-1),mysize,ierr)
         disp(i)=disp(i-1)+int(mysize,MPI_ADDRESS_KIND)*int(lblock(i-1),MPI_ADDRESS_KIND)
      end do
      ! Create and commit the new type
      call MPI_Type_create_struct(part_nblock,lblock,disp,part_tblock,tmptype,ierr)
      call MPI_Type_get_extent(tmptype,lb,extent,ierr)
      call MPI_Type_create_resized(tmptype,lb,extent,newtype,ierr)
      call MPI_Type_commit(newtype,ierr)
      if (ierr.ne.0) call die('[lpt prepare_mpi_part] MPI Particle type creation failed')
      ! Get the size of this type
      call MPI_Type_size(newtype,typesize,ierr)
   end subroutine make_struct_type


   !> Synchronize particle arrays across processors
   subroutine sync(this)
      use mpi_f08
      implicit none
      class(lpt), intent(inout) :: this
      integer, dimension(0:this%cfg%nproc-1) :: nsend_proc,nrecv_proc
      integer, dimension(0:this%cfg%nproc-1) :: nsend_disp,nrecv_disp
      integer :: n,prank,ierr
      type(part), dimension(:), allocatable :: buf_send
      ! Recycle first to minimize communication load
      call this%recycle()
      ! Prepare information about what to send
      nsend_proc=0
      do n=1,this%np_
         prank=this%cfg%get_rank(this%p(n)%ind)
         nsend_proc(prank)=nsend_proc(prank)+1
      end do
      nsend_proc(this%cfg%rank)=0
      ! Inform processors of what they will receive
      call MPI_ALLtoALL(nsend_proc,1,MPI_INTEGER,nrecv_proc,1,MPI_INTEGER,this%cfg%comm,ierr)
      ! Prepare displacements for all-to-all
      nsend_disp(0)=0
      nrecv_disp(0)=this%np_   !< Directly add particles at the end of main array
      do n=1,this%cfg%nproc-1
         nsend_disp(n)=nsend_disp(n-1)+nsend_proc(n-1)
         nrecv_disp(n)=nrecv_disp(n-1)+nrecv_proc(n-1)
      end do
      ! Allocate buffer to send particles
      allocate(buf_send(sum(nsend_proc)))
      ! Pack the particles in the send buffer
      nsend_proc=0
      do n=1,this%np_
         ! Get the rank
         prank=this%cfg%get_rank(this%p(n)%ind)
         ! Skip particles still inside
         if (prank.eq.this%cfg%rank) cycle
         ! Pack up for sending
         nsend_proc(prank)=nsend_proc(prank)+1
         buf_send(nsend_disp(prank)+nsend_proc(prank))=this%p(n)
         ! Flag particle for removal
         this%p(n)%flag=1
      end do
      ! Allocate buffer for receiving particles
      call this%resize(this%np_+sum(nrecv_proc))
      ! Perform communication
      call MPI_ALLtoALLv(buf_send,nsend_proc,nsend_disp,MPI_PART,this%p,nrecv_proc,nrecv_disp,MPI_PART,this%cfg%comm,ierr)
      ! Deallocate buffer
      deallocate(buf_send)
      ! Recycle to remove duplicate particles
      call this%recycle()
   end subroutine sync


   !> Share particles across processor boundaries (fills the ghost array g)
   subroutine share(this,nover)
      use mpi_f08
      use messager, only: die
      implicit none
      class(lpt), intent(inout) :: this
      integer, optional :: nover
      type(part), dimension(:), allocatable :: tosend
      type(part), dimension(:), allocatable :: torecv
      integer :: n,no,nsend,nrecv
      type(MPI_Status) :: status
      integer :: isrc,idst,ierr

      ! Check overlap size
      if (present(nover)) then
         no=nover
         if (no.gt.this%cfg%no) then
            call die('[lpt share] Specified overlap is larger than that of cfg')
         else if (no.le.0) then
            call die('[lpt share] Specified overlap cannot be less or equal to zero')
         else if (this%cfg%nx.gt.1.and.no.gt.this%cfg%nx_) then
            call die('[lpt share] Specified overlap spans multiple procs in x')
         else if (this%cfg%ny.gt.1.and.no.gt.this%cfg%ny_) then
            call die('[lpt share] Specified overlap spans multiple procs in y')
         else if (this%cfg%nz.gt.1.and.no.gt.this%cfg%nz_) then
            call die('[lpt share] Specified overlap spans multiple procs in z')
         end if
      else
         no=1
      end if

      ! Clean up ghost array
      call this%resize_ghost(n=0); this%ng_=0

      ! Share ghost particles in -x (no ghosts are sent here)
      nsend=0
      do n=1,this%np_
         if (this%p(n)%ind(1).lt.this%cfg%imin_+no) nsend=nsend+1
      end do
      allocate(tosend(nsend))
      nsend=0
      do n=1,this%np_
         if (this%p(n)%ind(1).lt.this%cfg%imin_+no) then
            nsend=nsend+1
            tosend(nsend)=this%p(n)
            if (this%cfg%xper.and.tosend(nsend)%ind(1).lt.this%cfg%imin+no) then
               tosend(nsend)%pos(1)=tosend(nsend)%pos(1)+this%cfg%xL
               tosend(nsend)%ind(1)=tosend(nsend)%ind(1)+this%cfg%nx
            end if
         end if
      end do
      nrecv=0
      call MPI_CART_SHIFT(this%cfg%comm,0,-1,isrc,idst,ierr)
      call MPI_SENDRECV(nsend,1,MPI_INTEGER,idst,0,nrecv,1,MPI_INTEGER,isrc,0,this%cfg%comm,status,ierr)
      allocate(torecv(nrecv))
      call MPI_SENDRECV(tosend,nsend,MPI_PART,idst,0,torecv,nrecv,MPI_PART,isrc,0,this%cfg%comm,status,ierr)
      call this%resize_ghost(this%ng_+nrecv)
      this%g(this%ng_+1:this%ng_+nrecv)=torecv
      this%ng_=this%ng_+nrecv
      if (allocated(tosend)) deallocate(tosend)
      if (allocated(torecv)) deallocate(torecv)

      ! Share ghost particles in +x (no ghosts are sent here)
      nsend=0
      do n=1,this%np_
         if (this%p(n)%ind(1).gt.this%cfg%imax_-no) nsend=nsend+1
      end do
      allocate(tosend(nsend))
      nsend=0
      do n=1,this%np_
         if (this%p(n)%ind(1).gt.this%cfg%imax_-no) then
            nsend=nsend+1
            tosend(nsend)=this%p(n)
            if (this%cfg%xper.and.tosend(nsend)%ind(1).gt.this%cfg%imax-no) then
               tosend(nsend)%pos(1)=tosend(nsend)%pos(1)-this%cfg%xL
               tosend(nsend)%ind(1)=tosend(nsend)%ind(1)-this%cfg%nx
            end if
         end if
      end do
      nrecv=0
      call MPI_CART_SHIFT(this%cfg%comm,0,+1,isrc,idst,ierr)
      call MPI_SENDRECV(nsend,1,MPI_INTEGER,idst,0,nrecv,1,MPI_INTEGER,isrc,0,this%cfg%comm,status,ierr)
      allocate(torecv(nrecv))
      call MPI_SENDRECV(tosend,nsend,MPI_PART,idst,0,torecv,nrecv,MPI_PART,isrc,0,this%cfg%comm,status,ierr)
      call this%resize_ghost(this%ng_+nrecv)
      this%g(this%ng_+1:this%ng_+nrecv)=torecv
      this%ng_=this%ng_+nrecv
      if (allocated(tosend)) deallocate(tosend)
      if (allocated(torecv)) deallocate(torecv)

      ! Share ghost particles in -y (ghosts need to be sent now)
      nsend=0
      do n=1,this%np_
         if (this%p(n)%ind(2).lt.this%cfg%jmin_+no) nsend=nsend+1
      end do
      do n=1,this%ng_
         if (this%g(n)%ind(2).lt.this%cfg%jmin_+no) nsend=nsend+1
      end do
      allocate(tosend(nsend))
      nsend=0
      do n=1,this%np_
         if (this%p(n)%ind(2).lt.this%cfg%jmin_+no) then
            nsend=nsend+1
            tosend(nsend)=this%p(n)
            if (this%cfg%yper.and.tosend(nsend)%ind(2).lt.this%cfg%jmin+no) then
               tosend(nsend)%pos(2)=tosend(nsend)%pos(2)+this%cfg%yL
               tosend(nsend)%ind(2)=tosend(nsend)%ind(2)+this%cfg%ny
            end if
         end if
      end do
      do n=1,this%ng_
         if (this%g(n)%ind(2).lt.this%cfg%jmin_+no) then
            nsend=nsend+1
            tosend(nsend)=this%g(n)
            if (this%cfg%yper.and.tosend(nsend)%ind(2).lt.this%cfg%jmin+no) then
               tosend(nsend)%pos(2)=tosend(nsend)%pos(2)+this%cfg%yL
               tosend(nsend)%ind(2)=tosend(nsend)%ind(2)+this%cfg%ny
            end if
         end if
      end do
      nrecv=0
      call MPI_CART_SHIFT(this%cfg%comm,1,-1,isrc,idst,ierr)
      call MPI_SENDRECV(nsend,1,MPI_INTEGER,idst,0,nrecv,1,MPI_INTEGER,isrc,0,this%cfg%comm,status,ierr)
      allocate(torecv(nrecv))
      call MPI_SENDRECV(tosend,nsend,MPI_PART,idst,0,torecv,nrecv,MPI_PART,isrc,0,this%cfg%comm,status,ierr)
      call this%resize_ghost(this%ng_+nrecv)
      this%g(this%ng_+1:this%ng_+nrecv)=torecv
      this%ng_=this%ng_+nrecv
      if (allocated(tosend)) deallocate(tosend)
      if (allocated(torecv)) deallocate(torecv)

      ! Share ghost particles in +y (ghosts need to be sent now - but not newly received ghosts!)
      nsend=0
      do n=1,this%np_
         if (this%p(n)%ind(2).gt.this%cfg%jmax_-no) nsend=nsend+1
      end do
      do n=1,this%ng_-nrecv
         if (this%g(n)%ind(2).gt.this%cfg%jmax_-no) nsend=nsend+1
      end do
      allocate(tosend(nsend))
      nsend=0
      do n=1,this%np_
         if (this%p(n)%ind(2).gt.this%cfg%jmax_-no) then
            nsend=nsend+1
            tosend(nsend)=this%p(n)
            if (this%cfg%yper.and.tosend(nsend)%ind(2).gt.this%cfg%jmax-no) then
               tosend(nsend)%pos(2)=tosend(nsend)%pos(2)-this%cfg%yL
               tosend(nsend)%ind(2)=tosend(nsend)%ind(2)-this%cfg%ny
            end if
         end if
      end do
      do n=1,this%ng_-nrecv
         if (this%g(n)%ind(2).gt.this%cfg%jmax_-no) then
            nsend=nsend+1
            tosend(nsend)=this%g(n)
            if (this%cfg%yper.and.tosend(nsend)%ind(2).gt.this%cfg%jmax-no) then
               tosend(nsend)%pos(2)=tosend(nsend)%pos(2)-this%cfg%yL
               tosend(nsend)%ind(2)=tosend(nsend)%ind(2)-this%cfg%ny
            end if
         end if
      end do
      nrecv=0
      call MPI_CART_SHIFT(this%cfg%comm,1,+1,isrc,idst,ierr)
      call MPI_SENDRECV(nsend,1,MPI_INTEGER,idst,0,nrecv,1,MPI_INTEGER,isrc,0,this%cfg%comm,status,ierr)
      allocate(torecv(nrecv))
      call MPI_SENDRECV(tosend,nsend,MPI_PART,idst,0,torecv,nrecv,MPI_PART,isrc,0,this%cfg%comm,status,ierr)
      call this%resize_ghost(this%ng_+nrecv)
      this%g(this%ng_+1:this%ng_+nrecv)=torecv
      this%ng_=this%ng_+nrecv
      if (allocated(tosend)) deallocate(tosend)
      if (allocated(torecv)) deallocate(torecv)

      ! Share ghost particles in -z (ghosts need to be sent now)
      nsend=0
      do n=1,this%np_
         if (this%p(n)%ind(3).lt.this%cfg%kmin_+no) nsend=nsend+1
      end do
      do n=1,this%ng_
         if (this%g(n)%ind(3).lt.this%cfg%kmin_+no) nsend=nsend+1
      end do
      allocate(tosend(nsend))
      nsend=0
      do n=1,this%np_
         if (this%p(n)%ind(3).lt.this%cfg%kmin_+no) then
            nsend=nsend+1
            tosend(nsend)=this%p(n)
            if (this%cfg%zper.and.tosend(nsend)%ind(3).lt.this%cfg%kmin+no) then
               tosend(nsend)%pos(3)=tosend(nsend)%pos(3)+this%cfg%zL
               tosend(nsend)%ind(3)=tosend(nsend)%ind(3)+this%cfg%nz
            end if
         end if
      end do
      do n=1,this%ng_
         if (this%g(n)%ind(3).lt.this%cfg%kmin_+no) then
            nsend=nsend+1
            tosend(nsend)=this%g(n)
            if (this%cfg%zper.and.tosend(nsend)%ind(3).lt.this%cfg%kmin+no) then
               tosend(nsend)%pos(3)=tosend(nsend)%pos(3)+this%cfg%zL
               tosend(nsend)%ind(3)=tosend(nsend)%ind(3)+this%cfg%nz
            end if
         end if
      end do
      nrecv=0
      call MPI_CART_SHIFT(this%cfg%comm,2,-1,isrc,idst,ierr)
      call MPI_SENDRECV(nsend,1,MPI_INTEGER,idst,0,nrecv,1,MPI_INTEGER,isrc,0,this%cfg%comm,status,ierr)
      allocate(torecv(nrecv))
      call MPI_SENDRECV(tosend,nsend,MPI_PART,idst,0,torecv,nrecv,MPI_PART,isrc,0,this%cfg%comm,status,ierr)
      call this%resize_ghost(this%ng_+nrecv)
      this%g(this%ng_+1:this%ng_+nrecv)=torecv
      this%ng_=this%ng_+nrecv
      if (allocated(tosend)) deallocate(tosend)
      if (allocated(torecv)) deallocate(torecv)

      ! Share ghost particles in +z (ghosts need to be sent now - but not newly received ghosts!)
      nsend=0
      do n=1,this%np_
         if (this%p(n)%ind(3).gt.this%cfg%kmax_-no) nsend=nsend+1
      end do
      do n=1,this%ng_-nrecv
         if (this%g(n)%ind(3).gt.this%cfg%kmax_-no) nsend=nsend+1
      end do
      allocate(tosend(nsend))
      nsend=0
      do n=1,this%np_
         if (this%p(n)%ind(3).gt.this%cfg%kmax_-no) then
            nsend=nsend+1
            tosend(nsend)=this%p(n)
            if (this%cfg%zper.and.tosend(nsend)%ind(3).gt.this%cfg%kmax-no) then
               tosend(nsend)%pos(3)=tosend(nsend)%pos(3)-this%cfg%zL
               tosend(nsend)%ind(3)=tosend(nsend)%ind(3)-this%cfg%nz
            end if
         end if
      end do
      do n=1,this%ng_-nrecv
         if (this%g(n)%ind(3).gt.this%cfg%kmax_-no) then
            nsend=nsend+1
            tosend(nsend)=this%g(n)
            if (this%cfg%zper.and.tosend(nsend)%ind(3).gt.this%cfg%kmax-no) then
               tosend(nsend)%pos(3)=tosend(nsend)%pos(3)-this%cfg%zL
               tosend(nsend)%ind(3)=tosend(nsend)%ind(3)-this%cfg%nz
            end if
         end if
      end do
      nrecv=0
      call MPI_CART_SHIFT(this%cfg%comm,2,+1,isrc,idst,ierr)
      call MPI_SENDRECV(nsend,1,MPI_INTEGER,idst,0,nrecv,1,MPI_INTEGER,isrc,0,this%cfg%comm,status,ierr)
      allocate(torecv(nrecv))
      call MPI_SENDRECV(tosend,nsend,MPI_PART,idst,0,torecv,nrecv,MPI_PART,isrc,0,this%cfg%comm,status,ierr)
      call this%resize_ghost(this%ng_+nrecv)
      this%g(this%ng_+1:this%ng_+nrecv)=torecv
      this%ng_=this%ng_+nrecv
      if (allocated(tosend)) deallocate(tosend)
      if (allocated(torecv)) deallocate(torecv)

   end subroutine share


   !> Adaptation of particle array size
   subroutine resize(this,n)
      implicit none
      class(lpt), intent(inout) :: this
      integer, intent(in) :: n
      type(part), dimension(:), allocatable :: tmp
      integer :: size_now,size_new
      ! Resize particle array to size n
      if (.not.allocated(this%p)) then
         ! Allocate directly to size n
         allocate(this%p(n))
         this%p(1:n)%flag=1
      else
         ! Update from a non-zero size to another non-zero size
         size_now=size(this%p,dim=1)
         if (n.gt.size_now) then
            size_new=max(n,int(real(size_now,WP)*coeff_up))
            allocate(tmp(size_new))
            tmp(1:size_now)=this%p
            tmp(size_now+1:)%flag=1
            call move_alloc(tmp,this%p)
         else if (n.lt.int(real(size_now,WP)*coeff_dn)) then
            allocate(tmp(n))
            tmp(1:n)=this%p(1:n)
            call move_alloc(tmp,this%p)
         end if
      end if
   end subroutine resize


   !> Adaptation of ghost array size
   subroutine resize_ghost(this,n)
      implicit none
      class(lpt), intent(inout) :: this
      integer, intent(in) :: n
      type(part), dimension(:), allocatable :: tmp
      integer :: size_now,size_new
      ! Resize ghost array to size n
      if (.not.allocated(this%g)) then
         ! Allocate directly to size n
         allocate(this%g(n))
         this%g(1:n)%flag=1
      else
         ! Update from a non-zero size to another non-zero size
         size_now=size(this%g,dim=1)
         if (n.gt.size_now) then
            size_new=max(n,int(real(size_now,WP)*coeff_up))
            allocate(tmp(size_new))
            tmp(1:size_now)=this%g
            tmp(size_now+1:)%flag=1
            call move_alloc(tmp,this%g)
         else if (n.lt.int(real(size_now,WP)*coeff_dn)) then
            allocate(tmp(n))
            tmp(1:n)=this%g(1:n)
            call move_alloc(tmp,this%g)
         end if
      end if
   end subroutine resize_ghost


   !> Clean-up of particle array by removing flag=1 particles
   subroutine recycle(this)
      use mpi_f08, only: MPI_ALLGATHER,MPI_INTEGER
      implicit none
      class(lpt), intent(inout) :: this
      integer :: new_size,i,ierr
      ! Compact all active particles at the beginning of the array
      new_size=0
      if (allocated(this%p)) then
         do i=1,size(this%p,dim=1)
            if (this%p(i)%flag.ne.1) then
               new_size=new_size+1
               if (i.ne.new_size) then
                  this%p(new_size)=this%p(i)
                  this%p(i)%flag=1
               end if
            end if
         end do
      end if
      ! Resize to new size
      call this%resize(new_size)
      ! Update number of particles
      this%np_=new_size
      call MPI_ALLGATHER(this%np_,1,MPI_INTEGER,this%np_proc,1,MPI_INTEGER,this%cfg%comm,ierr)
      this%np=sum(this%np_proc)
   end subroutine recycle


   !> Parallel write particles to file
   !> Header: (np, MPI_PART_SIZE); the size doubles as the layout identifier on read
   subroutine write(this,filename)
      use mpi_f08
      use messager, only: die
      use parallel, only: info_mpiio
      implicit none
      class(lpt), intent(inout) :: this
      character(len=*), intent(in) :: filename
      type(MPI_File) :: ifile
      type(MPI_Status):: status
      integer(kind=MPI_OFFSET_KIND) :: offset
      integer :: i,ierr,iunit

      ! Root serial-writes the file header
      if (this%cfg%amRoot) then
         ! Open the file
         open(newunit=iunit,file=trim(filename),form='unformatted',status='replace',access='stream',iostat=ierr)
         if (ierr.ne.0) call die('[lpt write] Problem encountered while serial-opening data file: '//trim(filename))
         ! Number of particles and particle object size
         write(iunit) this%np,MPI_PART_SIZE
         ! Done with the header
         close(iunit)
      end if

      ! The rest is done in parallel
      call MPI_FILE_OPEN(this%cfg%comm,trim(filename),IOR(MPI_MODE_WRONLY,MPI_MODE_APPEND),info_mpiio,ifile,ierr)
      if (ierr.ne.0) call die('[lpt write] Problem encountered while parallel-opening data file: '//trim(filename))

      ! Get current position
      call MPI_FILE_GET_POSITION(ifile,offset,ierr)

      ! Compute the offset and write
      do i=1,this%cfg%rank
         offset=offset+int(this%np_proc(i),MPI_OFFSET_KIND)*int(MPI_PART_SIZE,MPI_OFFSET_KIND)
      end do
      if (this%np_.gt.0) call MPI_FILE_WRITE_AT(ifile,offset,this%p,this%np_,MPI_PART,status,ierr)

      ! Close the file
      call MPI_FILE_CLOSE(ifile,ierr)

      ! Log/screen output
      logging: block
         use, intrinsic :: iso_fortran_env, only: output_unit
         use param,    only: verbose
         use messager, only: log
         use string,   only: str_long
         character(len=str_long) :: message
         if (this%cfg%amRoot) then
            write(message,'("Wrote ",i0," particles to file [",a,"] on partitioned grid [",a,"]")') this%np,trim(filename),trim(this%cfg%name)
            if (verbose.gt.2) write(output_unit,'(a)') trim(message)
            if (verbose.gt.1) call log(message)
         end if
      end block logging

   end subroutine write


   !> Parallel read particles from file
   !> Accepts the current layout and the legacy layouts of the channel/hit/pipe forks
   subroutine read(this,filename)
      use mpi_f08
      use messager, only: die
      use parallel, only: info_mpiio
      implicit none
      class(lpt), intent(inout) :: this
      character(len=*), intent(in) :: filename
      type(MPI_File) :: ifile
      type(MPI_Status):: status
      integer(kind=MPI_OFFSET_KIND) :: offset,header_offset
      integer :: i,j,ierr,npadd,psize,nchunk,cnt,nread,layout
      integer, dimension(:,:), allocatable :: ppp
      type(part_v23), dimension(:), allocatable :: buf23
      type(part_v24), dimension(:), allocatable :: buf24
      integer, parameter :: LAYOUT_CURRENT=0,LAYOUT_V23=23,LAYOUT_V24=24

      ! First open the file in parallel
      call MPI_FILE_OPEN(this%cfg%comm,trim(filename),MPI_MODE_RDONLY,info_mpiio,ifile,ierr)
      if (ierr.ne.0) call die('[lpt read] Problem encountered while reading data file: '//trim(filename))

      ! Read file header first
      call MPI_FILE_READ_ALL(ifile,npadd,1,MPI_INTEGER,status,ierr)
      call MPI_FILE_READ_ALL(ifile,psize,1,MPI_INTEGER,status,ierr)

      ! Remember current position
      call MPI_FILE_GET_POSITION(ifile,header_offset,ierr)

      ! Identify the particle layout from its size
      if (psize.eq.MPI_PART_SIZE) then
         layout=LAYOUT_CURRENT
      else if (psize.eq.MPI_PART_V23_SIZE) then
         layout=LAYOUT_V23
      else if (psize.eq.MPI_PART_V24_SIZE) then
         layout=LAYOUT_V24
      else
         call die('[lpt read] Particle type unreadable')
      end if

      ! Naively share reading task among all processors
      nchunk=int(npadd/(this%cfg%nproc*part_chunk_size))+1
      allocate(ppp(this%cfg%nproc,nchunk))
      ppp=int(npadd/(this%cfg%nproc*nchunk))
      cnt=0
      out:do j=1,nchunk
         do i=1,this%cfg%nproc
            cnt=cnt+1
            if (cnt.gt.mod(npadd,this%cfg%nproc*nchunk)) exit out
            ppp(i,j)=ppp(i,j)+1
         end do
      end do out

      ! Read by chunk
      do j=1,nchunk
         nread=ppp(this%cfg%rank+1,j)
         ! Find offset
         offset=header_offset+int(psize,MPI_OFFSET_KIND)*int(sum(ppp(1:this%cfg%rank,:))+sum(ppp(this%cfg%rank+1,1:j-1)),MPI_OFFSET_KIND)
         ! Resize particle array
         call this%resize(this%np_+nread)
         ! Read this chunk
         select case (layout)
         case (LAYOUT_CURRENT)
            call MPI_FILE_READ_AT(ifile,offset,this%p(this%np_+1:this%np_+nread),nread,MPI_PART,status,ierr)
         case (LAYOUT_V23)
            allocate(buf23(nread))
            call MPI_FILE_READ_AT(ifile,offset,buf23,nread,MPI_PART_V23,status,ierr)
            do i=1,nread
               this%p(this%np_+i)=from_legacy(buf23(i)%id,buf23(i)%d,buf23(i)%pos,buf23(i)%vel,buf23(i)%us,buf23(i)%dW,buf23(i)%tauR, &
               &                              buf23(i)%tau_eddy,buf23(i)%taup,buf23(i)%dt,buf23(i)%alpha,0.0_WP,buf23(i)%ind,buf23(i)%colWall(-1),buf23(i)%flag)
            end do
            deallocate(buf23)
         case (LAYOUT_V24)
            allocate(buf24(nread))
            call MPI_FILE_READ_AT(ifile,offset,buf24,nread,MPI_PART_V24,status,ierr)
            do i=1,nread
               this%p(this%np_+i)=from_legacy(buf24(i)%id,buf24(i)%d,buf24(i)%pos,buf24(i)%vel,buf24(i)%us,buf24(i)%dW,buf24(i)%tauR, &
               &                              buf24(i)%tau_eddy,buf24(i)%taup,buf24(i)%dt,buf24(i)%alpha,buf24(i)%tke,buf24(i)%ind,buf24(i)%colWall(-1),buf24(i)%flag)
            end do
            deallocate(buf24)
         end select
         ! Most general case: relocate every particle
         do i=this%np_+1,this%np_+nread
            this%p(i)%ind=this%cfg%get_ijk_global(this%p(i)%pos,this%p(i)%ind)
         end do
         ! Exchange all that
         call this%sync()
      end do

      ! Close the file
      call MPI_FILE_CLOSE(ifile,ierr)

      ! Log/screen output
      logging: block
         use, intrinsic :: iso_fortran_env, only: output_unit
         use param,    only: verbose
         use messager, only: log
         use string,   only: str_long
         character(len=str_long) :: message
         if (this%cfg%amRoot) then
            write(message,'("Read ",i0," particles from file [",a,"] on partitioned grid [",a,"]")') npadd,trim(filename),trim(this%cfg%name)
            if (verbose.gt.2) write(output_unit,'(a)') trim(message)
            if (verbose.gt.1) call log(message)
         end if
      end block logging

   contains

      !> Convert legacy particle data to the current layout
      function from_legacy(id,d,pos,vel,us,dW,tauR,tau_eddy,taup,dt,alpha,tke,ind,colWall,flag) result(q)
         integer(kind=8), intent(in) :: id
         real(WP), intent(in) :: d,tau_eddy,taup,dt,alpha,tke
         real(WP), dimension(3), intent(in) :: pos,vel,us,dW
         real(WP), dimension(6), intent(in) :: tauR
         integer, dimension(3), intent(in) :: ind
         integer, intent(in) :: colWall,flag
         type(part) :: q
         q%id=id; q%d=d; q%pos=pos; q%vel=vel; q%us=us; q%dW=dW; q%tauR=tauR
         q%tau_eddy=tau_eddy  ! NOTE: hit_rwalk.f90 stored the Stokes number here
         q%taup=taup; q%St=0.0_WP; q%tke=tke; q%alpha=alpha; q%dt=dt
         q%ind=ind; q%colWall=colWall; q%repair_flag=RW_REPAIR_NONE; q%flag=flag
      end function from_legacy

   end subroutine read


end module randomwalk_class
