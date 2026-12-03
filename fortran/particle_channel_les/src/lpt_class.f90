!> Basic Lagrangian particle solver class:
!> Provides support for Lagrangian-transported objects
module lpt_class
  use precision,      only: WP
  use string,         only: str_medium
  use config_class,   only: config
  use ddadi_class,    only: ddadi
  use mpi_f08,        only: MPI_Datatype,MPI_INTEGER8,MPI_INTEGER,MPI_DOUBLE_PRECISION
  implicit none
  private

  ! Expose type/constructor/methods
  public :: lpt

  !> Memory adaptation parameter
  real(WP), parameter :: coeff_up=1.3_WP      !< Particle array size increase factor
  real(WP), parameter :: coeff_dn=0.7_WP      !< Particle array size decrease factor

  !> I/O chunk size to read at a time
  integer, parameter :: part_chunk_size=1000  !< Read 1000 particles at a time before redistributing
  integer, parameter :: MAX_COL=0             !< Maxmimum number of particle-particle collisions

  !> Wall indices for collision checks
  integer, parameter :: XW= 0
  integer, parameter :: YW=-1
  integer, parameter :: ZW=-2 

  !> Basic particle object definition
  type :: part
     !> MPI_INTEGER8 data
     integer(kind=8) :: id                              !< Particle ID
     integer(kind=8) :: id0                             !< Pre-sticking ID 
     integer(kind=8) :: substeps                        !< Number of steps spent on the wall per sub-iter loop 
     integer(kind=8), dimension(-2:0)        :: colWall !< Wall collide IDs (one per coordinate) 
     integer(kind=8), dimension( 1:MAX_COL)  :: colId   !< Colliding neighbor particle ID
     !> MPI_DOUBLE_PRECISION data
     real(WP) :: d                               !< Particle diameter
     real(WP), dimension(3) :: pos               !< Particle center coordinates
     real(WP), dimension(3) :: vel               !< Velocity of particle
     real(WP), dimension(3) :: angVel            !< Angular velocity of particle
     real(WP), dimension(3) :: Acol              !< Collision acceleration
     real(WP), dimension(3) :: Tcol              !< Collision torque
     real(WP) :: dt                              !< Time step size for the particle
     real(WP), dimension(3,-2:MAX_COL) :: delta_t      !< Collision overlap
     real(WP), dimension(3,-2:MAX_COL) :: omega        !< Rolling displacement
     real(WP) ::  coltime                           !< Time spent on the wall
     !> MPI_INTEGER data
     integer , dimension(3) :: ind               !< Index of cell containing particle center
     integer  :: flag                            !< Control parameter (0=normal, 1=done->will be removed)
  end type part
  !> Number of blocks, block length, and block types in a particle
  integer, parameter                         :: part_nblock=3
  integer           , dimension(part_nblock) :: part_lblock=[3+3+MAX_COL,18+2*3*(MAX_COL+3),4]
  type(MPI_Datatype), dimension(part_nblock) :: part_tblock=[MPI_INTEGER8,MPI_DOUBLE_PRECISION,MPI_INTEGER]
  !> MPI_PART derived datatype and size
  type(MPI_Datatype) :: MPI_PART
  integer :: MPI_PART_SIZE

  !> Lagrangian particle tracking solver object definition
  type :: lpt

     !> Counters
     integer, dimension(:), allocatable :: on_wall
     integer, dimension(:), allocatable :: dep_wall
     integer, dimension(:), allocatable :: near_wall

     !> Diameter groups
     real(WP), dimension(:), allocatable :: group_diameters

     ! This is our underlying config
     class(config), pointer :: cfg                       !< This is the config the solver is build for

     type(ddadi) :: implicit                             !< Implicit solver for filtering

     ! This is the name of the solver
     character(len=str_medium) :: name='UNNAMED_LPT'     !< Solver name (default=UNNAMED_LPT)

     ! Particle data
     integer :: np                                       !< Global number of particles
     integer :: np_                                      !< Local number of particles
     integer, dimension(:), allocatable :: np_proc       !< Number of particles on each processor
     type(part), dimension(:), allocatable :: p          !< Array of particles of type part

     ! Overlap particle (i.e., ghost) data
     integer :: ng_                                      !< Local number of ghosts
     type(part), dimension(:), allocatable :: g          !< Array of ghosts of type part

     ! CFL numbers
     real(WP) :: CFLp_x,CFLp_y,CFLp_z,CFL_col            !< CFL numbers

     ! Particle material properties
     real(WP) :: rho                                     !< Density of particle
     real(WP) :: nu                                      !< Poisson ratio
     real(WP) :: E, Eshear                               !< Elastic moduli (Youngs and Shear)
     real(WP) :: gamma                                   !< Adhesion
     real(WP) :: sigma_y                                 !< Yield stress
     real(WP) :: impulse_ratio=0.3_WP                    !< See Eq. 13 in Bons 2017
     real(WP) :: lambda=1.59_WP                          !< Ratio of yield pressure to yield stress 
     real(WP) :: Ca=1.59_WP                              !< Constant for Marshall's 2018 hard-sphere model (Eq 16)
     real(WP) :: Trelax=1.59_WP                          !< Material relaxation time (Marshall 2018 Eq 16)
     real(WP) :: visc_f                                  !< Fluid dynamic viscosity

     ! Gravitational acceleration
     real(WP), dimension(3) :: gravity=0.0_WP            !< Acceleration of gravity

     ! Solver parameters
     real(WP) :: nstep=1                                   !< Number of substeps (default=1)
     character(len=str_medium), public :: drag_model       !< Drag model
     character(len=str_medium), public :: lift_model       !< Lift model
     character(len=str_medium), public :: collision_model  !< Hard sphere collision model
     logical, public :: hard_sphere                        !< T/F - use hard sphere collisions
     
     ! Collisional parameters
     real(WP) :: tau_col                                 !< Characteristic collision time scale
     real(WP) :: e_n=1.0_WP                              !< Normal restitution coefficient
     real(WP) :: e_w=1.0_WP                              !< Wall restitution coefficient
     real(WP) :: mu_f=0.0_WP                             !< Friction coefficient
     real(WP) :: clip_col=0.2_WP                         !< Maximum allowable overlap
     real(WP), dimension(:,:,:), allocatable :: xwall    !< Location in x of closest wall in x
     real(WP), dimension(:,:,:), allocatable :: ywall    !< Location in y of closest wall in y
     real(WP), dimension(:,:,:), allocatable :: zwall    !< Location in z of closest wall in z

     ! Injection parameters
     real(WP) :: mfr                                     !< Mass flow rate for particle injection
     real(WP), dimension(3) :: inj_pos                   !< Center location to inject particles
     real(WP), dimension(3) :: inj_vel                   !< Celocity assigned during injection
     real(WP) :: inj_dmean                               !< Mean diameter assigned during injection
     real(WP) :: inj_dsd                                 !< STD diameter assigned during injection
     real(WP) :: inj_dmin                                !< Min diameter assigned during injection
     real(WP) :: inj_dmax                                !< Max diameter assigned during injection
     real(WP) :: inj_dshift                              !< Diameter shift assigned during injection
     real(WP) :: inj_D=0.0_WP                            !< Diameter to inject particles within

     ! Monitoring info
     real(WP) :: VFmin,VFmax,VFmean,VFvar                !< Volume fraction info
     real(WP) :: dmin,dmax,dmean,dvar                    !< Diameter info
     real(WP) :: Umin,Umax,Umean,Uvar                    !< U velocity info
     real(WP) :: Vmin,Vmax,Vmean,Vvar                    !< V velocity info
     real(WP) :: Wmin,Wmax,Wmean,Wvar                    !< W velocity info
     real(WP) :: maxposy,minposy                         !< Max and min particle y-position
     integer  :: np_new,np_out                           !< Number of new and removed particles
     integer  :: maxsteps                                !< Max number of particle subiterations
     integer  :: ncol=0                                  !< Number of collisions

     ! Particle volume fraction
     real(WP), dimension(:,:,:), allocatable :: VF       !< Particle volume fraction, cell-centered

     ! Filtering operation
     logical :: implicit_filter                          !< Solve implicitly
     real(WP) :: filter_width                            !< Characteristic filter width
     real(WP), dimension(:,:,:,:), allocatable :: div_x,div_y,div_z !< Divergence operator
     real(WP), dimension(:,:,:,:), allocatable :: grd_x,grd_y,grd_z !< Gradient operator

     ! Pseudo turbulence
     real(WP), dimension(:,:,:), allocatable :: ptke     !< Pseudo-turbulent kinetic energy, cell-centered
     real(WP), dimension(:,:,:,:), allocatable :: itpr_x,itpr_y,itpr_z !< Interpolation from cell face to cell center

   contains
     procedure :: update_partmesh                        !< Update a partmesh object using current particles
     procedure :: collide                                !< Evaluate total collision force - Cundall & Strack
     procedure :: collide_jkr                            !< Evaluate total collision force - JKR
     procedure :: wall_collide_cundall                   !< Evaluate particle-wall collision force - Cundall & Strack 
     procedure :: wall_collide_jkr                       !< Evaluate particle-wall collision force - JKR  
     procedure :: advance                                !< Step forward the particle ODEs
     procedure :: get_rhs                                !< Compute rhs of particle odes
     procedure :: binary_collide                         !< Evaluate particle-wall hard-sphere collisions 
     procedure :: resize                                 !< Resize particle array to given size
     procedure :: resize_ghost                           !< Resize ghost array to given size
     procedure :: recycle                                !< Recycle particle array by removing flagged particles
     procedure :: sync                                   !< Synchronize particles across interprocessor boundaries
     procedure :: share                                  !< Share particles across interprocessor boundaries
     procedure :: read                                   !< Parallel read particles from file
     procedure :: write                                  !< Parallel write particles to file
     procedure :: get_max                                !< Extract various monitoring data
     procedure :: get_cfl                                !< Calculate maximum CFL
     procedure :: update_VF                              !< Compute particle volume fraction
     procedure :: get_ptke                               !< Compute pseudo-turbulent kinetic energy (and Reynolds stress)
     procedure :: filter                                 !< Apply volume filtering to field
     procedure :: inject                                 !< Inject particles at a prescribed boundary
  end type lpt


  !> Declare lpt solver constructor
  interface lpt
     procedure constructor
  end interface lpt

contains


  !> Default constructor for lpt solver
  function constructor(cfg,name) result(self)
    implicit none
    type(lpt) :: self
    class(config), target, intent(in) :: cfg
    character(len=*), optional :: name
    integer :: i,j,k,l

    ! Set the name for the solver
    if (present(name)) self%name=trim(adjustl(name))

    ! Point to pgrid object
    self%cfg=>cfg

    ! Allocate variables
    allocate(self%np_proc(1:self%cfg%nproc)); self%np_proc=0
    self%np_=0; self%np=0
    call self%resize(0)
    self%np_new=0; self%np_out=0

    ! Initialize MPI derived datatype for a particle
    call prepare_mpi_part()

    ! Allocate VF and PTKE on cfg mesh
    allocate(self%VF  (self%cfg%imino_:self%cfg%imaxo_,self%cfg%jmino_:self%cfg%jmaxo_,self%cfg%kmino_:self%cfg%kmaxo_)); self%VF=0.0_WP
    allocate(self%ptke(self%cfg%imino_:self%cfg%imaxo_,self%cfg%jmino_:self%cfg%jmaxo_,self%cfg%kmino_:self%cfg%kmaxo_)); self%ptke=0.0_WP

    ! Set default drag
    self%drag_model='Tenneti'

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

    ! Allocate finite difference velocity gradient operators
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

    ! Allocate finite difference density interpolation coefficients
    allocate(self%itpr_x(-1:0,self%cfg%imin_:self%cfg%imax_+1,self%cfg%jmin_:self%cfg%jmax_+1,self%cfg%kmin_:self%cfg%kmax_+1)) !< X-face-centered
    allocate(self%itpr_y(-1:0,self%cfg%imin_:self%cfg%imax_+1,self%cfg%jmin_:self%cfg%jmax_+1,self%cfg%kmin_:self%cfg%kmax_+1)) !< Y-face-centered
    allocate(self%itpr_z(-1:0,self%cfg%imin_:self%cfg%imax_+1,self%cfg%jmin_:self%cfg%jmax_+1,self%cfg%kmin_:self%cfg%kmax_+1)) !< Z-face-centered
    ! Create density interpolation coefficients to cell face
    do k=self%cfg%kmin_,self%cfg%kmax_+1
       do j=self%cfg%jmin_,self%cfg%jmax_+1
          do i=self%cfg%imin_,self%cfg%imax_+1
             self%itpr_x(:,i,j,k)=self%cfg%dxmi(i)*[self%cfg%xm(i)-self%cfg%x(i),self%cfg%x(i)-self%cfg%xm(i-1)] !< Linear interpolation in x from [xm,ym,zm] to [x,ym,zm]
             self%itpr_y(:,i,j,k)=self%cfg%dymi(j)*[self%cfg%ym(j)-self%cfg%y(j),self%cfg%y(j)-self%cfg%ym(j-1)] !< Linear interpolation in y from [xm,ym,zm] to [xm,y,zm]
             self%itpr_z(:,i,j,k)=self%cfg%dzmi(k)*[self%cfg%zm(k)-self%cfg%z(k),self%cfg%z(k)-self%cfg%zm(k-1)] !< Linear interpolation in z from [xm,ym,zm] to [xm,ym,z]
          end do
       end do
    end do
    
    ! Loop over the domain and zero divergence in walls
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

    ! Generate a wall data for collisions
    allocate(self%xwall(self%cfg%imino_:self%cfg%imaxo_,self%cfg%jmino_:self%cfg%jmaxo_,self%cfg%kmino_:self%cfg%kmaxo_)); self%xwall=huge(1.0_WP)
    allocate(self%ywall(self%cfg%imino_:self%cfg%imaxo_,self%cfg%jmino_:self%cfg%jmaxo_,self%cfg%kmino_:self%cfg%kmaxo_)); self%ywall=huge(1.0_WP)
    allocate(self%zwall(self%cfg%imino_:self%cfg%imaxo_,self%cfg%jmino_:self%cfg%jmaxo_,self%cfg%kmino_:self%cfg%kmaxo_)); self%zwall=huge(1.0_WP)
    ! Get closest wall location in x
    do k=self%cfg%kmino_,self%cfg%kmaxo_
       do j=self%cfg%jmino_,self%cfg%jmaxo_
          do i=self%cfg%imin_,self%cfg%imax_
             do l=-1,+2
                if ((self%cfg%VF(i+l-1,j,k).eq.0.0_WP.and.self%cfg%VF(i+l,j,k).eq.1.0_WP).or.&
                     &   (self%cfg%VF(i+l-1,j,k).eq.1.0_WP.and.self%cfg%VF(i+l,j,k).eq.0.0_WP)) then
                   self%xwall(i,j,k)=min(self%xwall(i,j,k),self%cfg%x(i+l))
                end if
             end do
          end do
       end do
    end do
    call self%cfg%sync(self%xwall)
    ! Get closest wall location in y
    do k=self%cfg%kmino_,self%cfg%kmaxo_
       do j=self%cfg%jmin_,self%cfg%jmax_
          do i=self%cfg%imino_,self%cfg%imaxo_
             do l=-1,+2
                if ((self%cfg%VF(i,j+l-1,k).eq.0.0_WP.and.self%cfg%VF(i,j+l,k).eq.1.0_WP).or.&
                     &   (self%cfg%VF(i,j+l-1,k).eq.1.0_WP.and.self%cfg%VF(i,j+l,k).eq.0.0_WP)) then
                   self%ywall(i,j,k)=min(self%ywall(i,j,k),self%cfg%y(j+l))
                end if
             end do
          end do
       end do
    end do
    call self%cfg%sync(self%ywall)
    ! Get closest wall location in z
    do k=self%cfg%kmin_,self%cfg%kmax_
       do j=self%cfg%jmino_,self%cfg%jmaxo_
          do i=self%cfg%imino_,self%cfg%imaxo_
             do l=-1,+2
                if ((self%cfg%VF(i,j,k+l-1).eq.0.0_WP.and.self%cfg%VF(i,j,k+l).eq.1.0_WP).or.&
                     &   (self%cfg%VF(i,j,k+l-1).eq.1.0_WP.and.self%cfg%VF(i,j,k+l).eq.0.0_WP)) then
                   self%zwall(i,j,k)=min(self%zwall(i,j,k),self%cfg%z(k+l))
                end if
             end do
          end do
       end do
    end do
    call self%cfg%sync(self%zwall)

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
  

  !> Resolve collisional interaction between particles, walls, and an optional IB level set
  !> Requires tau_col, e_n, e_w and mu_f to be set beforehand
  subroutine collide(this,dt,Gib,Nxib,Nyib,Nzib)
   implicit none
   class(lpt), intent(inout) :: this
   real(WP), intent(inout) :: dt  !< Timestep size over which to advance
   real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:), intent(inout), optional :: Gib  !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
   real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:), intent(inout), optional :: Nxib !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
   real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:), intent(inout), optional :: Nyib !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
   real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:), intent(inout), optional :: Nzib !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
   integer, dimension(:,:,:), allocatable :: npic      !< Number of particle in cell
   integer, dimension(:,:,:,:), allocatable :: ipic    !< Index of particle in cell

   ! Check if all IB parameters are present
   check_G: block
     use messager, only: die
     if (present(Gib).and.(.not.present(Nxib).or..not.present(Nyib).or..not.present(Nzib))) &
          call die('[lpt collide] IB collisions need Gib, Nxib, Nyib, AND Nzib')
   end block check_G

   ! Start by zeroing out the collision force
   zero_force: block
     integer :: i
     do i=1,this%np_
        this%p(i)%Acol=0.0_WP
        this%p(i)%Tcol=0.0_WP
     end do
   end block zero_force
   
   ! Then share particles across overlap
   call this%share()

   ! We can now assemble particle-in-cell information
   pic_prep: block
     use mpi_f08
     integer :: i,ip,jp,kp,ierr
     integer :: mymax_npic,max_npic

     ! Allocate number of particle in cell
     allocate(npic(this%cfg%imino_:this%cfg%imaxo_,this%cfg%jmino_:this%cfg%jmaxo_,this%cfg%kmino_:this%cfg%kmaxo_)); npic=0

     ! Count particles and ghosts per cell
     do i=1,this%np_
        ip=this%p(i)%ind(1); jp=this%p(i)%ind(2); kp=this%p(i)%ind(3)
        npic(ip,jp,kp)=npic(ip,jp,kp)+1
     end do
     do i=1,this%ng_
        ip=this%g(i)%ind(1); jp=this%g(i)%ind(2); kp=this%g(i)%ind(3)
        npic(ip,jp,kp)=npic(ip,jp,kp)+1
     end do

     ! Get maximum number of particle in cell
     mymax_npic=maxval(npic); call MPI_ALLREDUCE(mymax_npic,max_npic,1,MPI_INTEGER,MPI_MAX,this%cfg%comm,ierr)

     ! Allocate pic map
     allocate(ipic(1:max_npic,this%cfg%imino_:this%cfg%imaxo_,this%cfg%jmino_:this%cfg%jmaxo_,this%cfg%kmino_:this%cfg%kmaxo_)); ipic=0

     ! Assemble pic map
     npic=0
     do i=1,this%np_
        ip=this%p(i)%ind(1); jp=this%p(i)%ind(2); kp=this%p(i)%ind(3)
        npic(ip,jp,kp)=npic(ip,jp,kp)+1
        ipic(npic(ip,jp,kp),ip,jp,kp)=i
     end do
     do i=1,this%ng_
        ip=this%g(i)%ind(1); jp=this%g(i)%ind(2); kp=this%g(i)%ind(3)
        npic(ip,jp,kp)=npic(ip,jp,kp)+1
        ipic(npic(ip,jp,kp),ip,jp,kp)=-i
     end do

   end block pic_prep

   ! Finally, calculate collision force
   collision_force: block
     use mpi_f08
     use mathtools, only: Pi,normalize,cross_product
     integer :: i1,i2,ii,jj,kk,nn,ierr
     real(WP) :: d1,m1,d2,m2,d12,m12,buf, Ff_damp, Ff_slip
     real(WP), dimension(3) :: r1,v1,w1,r2,v2,w2,v12,n12,f_n,t12,f_t,delta_t
     real(WP) :: k_n,k_t,eta_n,eta_t,k_coeff,eta_coeff,k_coeff_w,eta_coeff_w,rnv,r_influ,delta_n,rtv
     real(WP), parameter :: aclipnorm=1.0e-6_WP
     real(WP), parameter :: acliptan=1.0e-9_WP
     real(WP), parameter :: rcliptan=0.05_WP

     ! Reset collision counter
     this%ncol=0

     ! Precompute coefficients for k and eta
     k_coeff=(Pi**2+log(this%e_n)**2)/this%tau_col**2
     eta_coeff=-2.0_WP*log(this%e_n)/this%tau_col
     k_coeff_w=(Pi**2+log(this%e_w)**2)/this%tau_col**2
     eta_coeff_w=-2.0_WP*log(this%e_w)/this%tau_col

     ! Loop over all local particles
     collision: do i1=1,this%np_

        ! Cycle if id<=0
        if (this%p(i1)%id.le.0) cycle collision
        
        ! Store particle data
        r1=this%p(i1)%pos
        v1=this%p(i1)%vel
        w1=this%p(i1)%angVel
        d1=this%p(i1)%d
        m1=this%rho*Pi/6.0_WP*d1**3

        ! Collide with walls in x
        d12=abs(this%xwall(this%p(i1)%ind(1),this%p(i1)%ind(2),this%p(i1)%ind(3))-this%p(i1)%pos(1))
        n12=[sign(1.0_WP,this%xwall(this%p(i1)%ind(1),this%p(i1)%ind(2),this%p(i1)%ind(3))-this%p(i1)%pos(1)),0.0_WP,0.0_WP]
        rnv=dot_product(v1,n12)
        r_influ=min(2.0_WP*abs(rnv)*dt,0.2_WP*d1)
        delta_n=min(0.5_WP*d1+r_influ-d12,this%clip_col*0.5_WP*d1)
        ! Assess if there is collision
        if (delta_n.gt.0.0_WP) then
           ! Normal collision
           k_n=m1*k_coeff_w
           eta_n=m1*eta_coeff_w
           f_n=-k_n*delta_n*n12-eta_n*rnv*n12
           ! Tangential collision
           f_t=0.0_WP
           if (this%mu_f.gt.0.0_WP) then
              t12 = v1-rnv*n12+cross_product(0.5_WP*d1*w1,n12)
              rtv = sqrt(sum(t12*t12))
              if (rnv*dt/d1.gt.aclipnorm) then
                 if (rtv/rnv.lt.rcliptan) rtv=0.0_WP
              else
                 if (rtv*dt/d1.lt.acliptan) rtv=0.0_WP
              end if
              if (rtv.gt.0.0_WP) f_t=-this%mu_f*sqrt(sum(f_n*f_n))*t12/rtv
           end if
           ! Calculate collision force
           f_n=f_n/m1; f_t=f_t/m1
           this%p(i1)%Acol=this%p(i1)%Acol+f_n+f_t
           ! Calculate collision torque
           this%p(i1)%Tcol=this%p(i1)%Tcol+cross_product(0.5_WP*d1*n12,f_t)
        end if

        ! Collide with walls in y
        d12=abs(this%ywall(this%p(i1)%ind(1),this%p(i1)%ind(2),this%p(i1)%ind(3))-this%p(i1)%pos(2))
        n12=[0.0_WP,sign(1.0_WP,this%ywall(this%p(i1)%ind(1),this%p(i1)%ind(2),this%p(i1)%ind(3))-this%p(i1)%pos(2)),0.0_WP]
        rnv=dot_product(v1,n12)
        r_influ=min(2.0_WP*abs(rnv)*dt,0.2_WP*d1)
      !   r_influ=0.0_WP
        delta_n=min(0.5_WP*d1+r_influ-d12,10.0_WP)!this%clip_col*0.5_WP*d1)
        ! Assess if there is collision
        if (delta_n.gt.0.0_WP) then
           ! Set material parameters
           eta_n=0.0_WP
           eta_t=0.0_WP
           k_n=real(100E+06,WP)
           k_t=real(100E+06,WP)
           ! Tangential velocity
           t12=v1-rnv*n12+cross_product(0.5_WP*d1*w1,n12)                       ! Tangential relative velocity at contact
           rtv=sqrt(sum(t12*t12))                                               ! Magnitude of relative tangential velocity
           ! Normal collision
           f_n=-k_n*delta_n*n12 - eta_n*rnv*n12
           ! Tangential collision
           f_t=0.0_WP
           ! Calculate collision force
           f_n=f_n/m1; f_t=f_t/m1
           this%p(i1)%Acol=this%p(i1)%Acol+f_n+f_t
           ! Calculate collision torque
           this%p(i1)%Tcol=this%p(i1)%Tcol+cross_product(0.5_WP*d1*n12,f_t)
        end if

        ! Collide with walls in z
        d12=abs(this%zwall(this%p(i1)%ind(1),this%p(i1)%ind(2),this%p(i1)%ind(3))-this%p(i1)%pos(3))
        n12=[0.0_WP,0.0_WP,sign(1.0_WP,this%zwall(this%p(i1)%ind(1),this%p(i1)%ind(2),this%p(i1)%ind(3))-this%p(i1)%pos(3))]
        rnv=dot_product(v1,n12)
        r_influ=min(2.0_WP*abs(rnv)*dt,0.2_WP*d1)
        delta_n=min(0.5_WP*d1+r_influ-d12,this%clip_col*0.5_WP*d1)
        ! Assess if there is collision
        if (delta_n.gt.0.0_WP) then
           ! Normal collision
           k_n=m1*k_coeff_w
           eta_n=m1*eta_coeff_w
           f_n=-k_n*delta_n*n12-eta_n*rnv*n12
           ! Tangential collision
           f_t=0.0_WP
           if (this%mu_f.gt.0.0_WP) then
              t12 = v1-rnv*n12+cross_product(0.5_WP*d1*w1,n12)
              rtv = sqrt(sum(t12*t12))
              if (rnv*dt/d1.gt.aclipnorm) then
                 if (rtv/rnv.lt.rcliptan) rtv=0.0_WP
              else
                 if (rtv*dt/d1.lt.acliptan) rtv=0.0_WP
              end if
              if (rtv.gt.0.0_WP) f_t=-this%mu_f*sqrt(sum(f_n*f_n))*t12/rtv
           end if
           ! Calculate collision force
           f_n=f_n/m1; f_t=f_t/m1
           this%p(i1)%Acol=this%p(i1)%Acol+f_n+f_t
           ! Calculate collision torque
           this%p(i1)%Tcol=this%p(i1)%Tcol+cross_product(0.5_WP*d1*n12,f_t)
        end if

        ! Collide with IB
        if (present(Gib)) then
           d12=this%cfg%get_scalar(pos=this%p(i1)%pos,i0=this%p(i1)%ind(1),j0=this%p(i1)%ind(2),k0=this%p(i1)%ind(3),S=Gib,bc='n')
           n12(1)=this%cfg%get_scalar(pos=this%p(i1)%pos,i0=this%p(i1)%ind(1),j0=this%p(i1)%ind(2),k0=this%p(i1)%ind(3),S=Nxib,bc='n')
           n12(2)=this%cfg%get_scalar(pos=this%p(i1)%pos,i0=this%p(i1)%ind(1),j0=this%p(i1)%ind(2),k0=this%p(i1)%ind(3),S=Nyib,bc='n')
           n12(3)=this%cfg%get_scalar(pos=this%p(i1)%pos,i0=this%p(i1)%ind(1),j0=this%p(i1)%ind(2),k0=this%p(i1)%ind(3),S=Nzib,bc='n')
           buf = sqrt(sum(n12*n12))+epsilon(1.0_WP)
           n12 = -n12/buf
           rnv=dot_product(v1,n12)
           r_influ=min(2.0_WP*abs(rnv)*dt,0.2_WP*d1)
           delta_n=min(0.5_WP*d1+r_influ-d12,this%clip_col*0.5_WP*d1)

           ! Assess if there is collision
           if (delta_n.gt.0.0_WP) then
              ! Normal collision
              k_n=m1*k_coeff_w
              eta_n=m1*eta_coeff_w
              f_n=-k_n*delta_n*n12-eta_n*rnv*n12
              ! Tangential collision
              f_t=0.0_WP
              if (this%mu_f.gt.0.0_WP) then
                 t12 = v1-rnv*n12+cross_product(0.5_WP*d1*w1,n12)
                 rtv = sqrt(sum(t12*t12))
                 if (rnv*dt/d1.gt.aclipnorm) then
                    if (rtv/rnv.lt.rcliptan) rtv=0.0_WP
                 else
                    if (rtv*dt/d1.lt.acliptan) rtv=0.0_WP
                 end if
                 if (rtv.gt.0.0_WP) f_t=-this%mu_f*sqrt(sum(f_n*f_n))*t12/rtv
              end if
              ! Calculate collision force
              f_n=f_n/m1; f_t=f_t/m1
              this%p(i1)%Acol=this%p(i1)%Acol+f_n+f_t
              ! Calculate collision torque
              this%p(i1)%Tcol=this%p(i1)%Tcol+cross_product(0.5_WP*d1*n12,f_t)
           end if
        end if

        ! Loop over nearest cells
        do kk=this%p(i1)%ind(3)-1,this%p(i1)%ind(3)+1
           do jj=this%p(i1)%ind(2)-1,this%p(i1)%ind(2)+1
              do ii=this%p(i1)%ind(1)-1,this%p(i1)%ind(1)+1

                 ! Loop over particles in that cell
                 do nn=1,npic(ii,jj,kk)

                    ! Get index of neighbor particle
                    i2=ipic(nn,ii,jj,kk)

                    ! Get relevant data from correct storage
                    if (i2.gt.0) then
                       r2=this%p(i2)%pos
                       v2=this%p(i2)%vel
                       w2=this%p(i2)%angVel
                       d2=this%p(i2)%d
                       m2=this%rho*Pi/6.0_WP*d2**3
                    else if (i2.lt.0) then
                       i2=-i2
                       r2=this%g(i2)%pos
                       v2=this%g(i2)%vel
                       w2=this%g(i2)%angVel
                       d2=this%g(i2)%d
                       m2=this%rho*Pi/6.0_WP*d2**3
                    end if

                    ! Compute relative information
                    d12=norm2(r1-r2)
                    if (d12.lt.10.0_WP*epsilon(d12)) cycle !< this should skip auto-collision
                    n12=(r2-r1)/d12
                    v12=v1-v2
                    rnv=dot_product(v12,n12)
                    r_influ=min(abs(rnv)*dt,0.1_WP*(d1+d2))
                    delta_n=min(0.5_WP*(d1+d2)+r_influ-d12,this%clip_col*0.5_WP*(d1+d2))

                    ! Assess if there is collision
                    if (delta_n.gt.0.0_WP) then
                       ! Normal collision
                       m12=m1*m2/(m1+m2)
                       k_n=m12*k_coeff
                       eta_n=m12*eta_coeff
                       f_n=-k_n*delta_n*n12-eta_n*rnv*n12
                       ! Tangential collision
                       f_t=0.0_WP
                       if (this%mu_f.gt.0.0_WP) then
                          t12 = v12-rnv*n12+cross_product(0.5_WP*(d1*w1+d2*w2),n12)
                          rtv = sqrt(sum(t12*t12))
                          if (rnv*dt*2.0_WP/(d1+d2).gt.aclipnorm) then
                             if (rtv/rnv.lt.rcliptan) rtv=0.0_WP
                          else
                             if (rtv*dt*2.0_WP/(d1+d2).lt.acliptan) rtv=0.0_WP
                          end if
                          if (rtv.gt.0.0_WP) f_t=-this%mu_f*sqrt(sum(f_n*f_n))*t12/rtv
                       end if
                       ! Calculate collision force
                       f_n=f_n/m1; f_t=f_t/m1
                       this%p(i1)%Acol=this%p(i1)%Acol+f_n+f_t
                       ! Calculate collision torque
                       this%p(i1)%Tcol=this%p(i1)%Tcol+cross_product(0.5_WP*d1*n12,f_t)
                       ! Add up the collisions
                       this%ncol=this%ncol+1
                    end if
                    
                 end do

              end do
           end do
        end do

        ! Deal with dimensionality
        if (this%cfg%nx.eq.1) then
           this%p(i1)%Acol(1)=0.0_WP
           this%p(i1)%Tcol(2)=0.0_WP
           this%p(i1)%Tcol(3)=0.0_WP
        end if
        if (this%cfg%ny.eq.1) then
           this%p(i1)%Tcol(1)=0.0_WP
           this%p(i1)%Acol(2)=0.0_WP
           this%p(i1)%Tcol(3)=0.0_WP
        end if
        if (this%cfg%nz.eq.1) then
           this%p(i1)%Tcol(1)=0.0_WP
           this%p(i1)%Tcol(2)=0.0_WP
           this%p(i1)%Acol(3)=0.0_WP
        end if

     end do collision

     ! Determine total number of collisions
     call MPI_ALLREDUCE(this%ncol,nn,1,MPI_INTEGER,MPI_SUM,this%cfg%comm,ierr); this%ncol=nn/2

   end block collision_force

   ! Clean up
   if (allocated(npic)) deallocate(npic)
   if (allocated(ipic)) deallocate(ipic)

 end subroutine collide

 !> Resolve collisional interaction with walls using Cundall & Strack soft-sphere model 
 subroutine wall_collide_cundall(this,p0,p,dt)
   implicit none
   class(lpt) , intent(inout) :: this
   class(part), intent(inout) :: p,p0
   real(WP), intent(inout) :: dt  !< Timestep size over which to advance

   ! Start by zeroing out the collision force
   p%Acol=0.0_WP
   p%Tcol=0.0_WP

   ! Compute collision forces and torques
   collision_force: block
     use mpi_f08
     use mathtools, only: Pi,normalize,cross_product
     use messager, only: die
     integer :: i,i1,i2,ii,jj,kk,nn,ierr,numiter
     real(WP) :: d1,m1,d2,m2,d12,m12,buf
     real(WP), dimension(3) :: r1,v1,w1,r2,v2,w2,v12,n12,f_n,t12,f_t,Mr
     real(WP) :: k_n,k_t,eta_n,eta_t,k_coeff,eta_coeff,k_coeff_w,eta_coeff_w,rnv,r_influ,delta_n,rtv
     real(WP), parameter :: aclipnorm=1.0e-6_WP
     real(WP), parameter :: acliptan=1.0e-9_WP
     real(WP), parameter :: rcliptan=0.05_WP
     logical :: isOverlap

     ! Exit the subroutine if id<=0
     if (p%id.le.0) return 

     ! Store particle data
     r1=p%pos
     v1=p%vel
     w1=p%angvel
     d1=p%d
     m1=this%rho*pi/6.0_WP*d1**3

     !> WALL COLLISION COMPUTATION
     !  XW, YW, ZW index the x-, y-, and z-wall collision history, respectively

     ! Collide with walls in x
     d12=abs(this%xwall(p%ind(1),p%ind(2),p%ind(3))-p%pos(1))
     n12=[sign(1.0_WP,this%xwall(p%ind(1),p%ind(2),p%ind(3))-p%pos(1)),0.0_WP,0.0_WP]
     rnv=dot_product(v1,n12)
     r_influ=min(2.0_WP*abs(rnv)*dt,0.2_WP*d1)
     delta_n=min(0.5_WP*d1+r_influ-d12,this%clip_col*0.5_WP*d1)

     ! Conditions for the collision
     isOverlap = delta_n.gt.0.0_WP                    ! Is the particle overlapped?

     ! Assess if there is collision 
     if (isOverlap) then
        p%colWall(XW)=1
        ! Stiffness and dissipation
        k_n=real(100E+06,WP)
        k_t=real(100E+06,WP)
        eta_n = 0.0_WP 
        eta_t = 0.0_WP 
        ! Normal collision
        f_n=-k_n*delta_n*n12 - eta_n*rnv*n12
        ! Tangential collision
        t12 = v1-rnv*n12+cross_product(0.5_WP*d1*w1,n12)
        f_t=0.0_WP
        ! Increment tangential overlap
        p%delta_t(:,XW)=p%delta_t(:,XW)+t12*dt
        if (norm2(p%delta_t(:,XW)).gt.0.0_WP) then
          ! Compute spring-dashpot force
          f_t=-k_t*p%delta_t(:,XW) - eta_t*t12
          ! Check if we should be using Coulomb friction instead
          if (norm2(f_t).gt.this%mu_f*norm2(f_n)) then
             ! Compute Coulomb force
             f_t=-this%mu_f*norm2(f_n)*p%delta_t(:,XW)/norm2(p%delta_t(:,XW))
             ! Set overlap s.t. the spring-dashpot force equals the Coulomb force
             p%delta_t(:,XW)=this%mu_f*norm2(f_n)/k_t*p%delta_t(:,XW)/norm2(p%delta_t(:,XW))
          end if
        else
          ! If there's no overlap (zero tangential velocity) there's no tangential force
          f_t=0.0_WP
        end if
        ! Calculate collision force
        f_n=f_n/m1; f_t=f_t/m1
        p%acol=p%acol+f_n+f_t
        ! Calculate collision torque
        p%tcol=p%tcol+cross_product(0.5_WP*d1*n12,f_t)
     else
        ! Reset collision history if not colliding 
        p%delta_t(:,XW)=0.0_WP
        p%omega(:,XW)=0.0_WP
     end if

     ! collide with walls in y
     d12=abs(this%ywall(p%ind(1),p%ind(2),p%ind(3))-p%pos(2))
     n12=[0.0_WP,sign(1.0_WP,this%ywall(p%ind(1),p%ind(2),p%ind(3))-p%pos(2)),0.0_WP]
     rnv=dot_product(v1,n12)
     r_influ=min(2.0_WP*abs(rnv)*dt,0.2_WP*d1) 
     r_influ=0.0_WP
     delta_n=min(0.5_WP*d1+r_influ-d12,this%clip_col*0.5_WP*d1)
     delta_n=0.5_WP*d1+r_influ-d12 
     ! Conditions for the collision
     isOverlap = delta_n.gt.0.0_WP            ! Is the particle overlapped?

     ! Assess if there is collision 
     if (isOverlap) then
        p%colWall(YW)=1
        ! Stiffness and dissipation
        k_n=m1*Pi**2 / this%tau_col**2
        k_t=m1*Pi**2 / this%tau_col**2
        k_n=real(1e6,WP)
        k_t=real(1e6,WP)
        eta_n = 0.0_WP 
        eta_t = 0.0_WP 
        ! Normal collision
        f_n=-k_n*delta_n*n12 - eta_n*rnv*n12
        ! Tangential collision
        t12 = v1-rnv*n12+cross_product(0.5_WP*d1*w1,n12)
        f_t=0.0_WP
        ! Increment tangential overlap
        p%delta_t(:,YW)=p0%delta_t(:,YW)+t12*dt
        if (norm2(p%delta_t(:,YW)).gt.0.0_WP) then
          ! Compute spring-dashpot force
          f_t=-k_t*p%delta_t(:,YW) - eta_t*t12
          ! Check if we should be using Coulomb friction instead
          if (norm2(f_t).gt.this%mu_f*norm2(f_n)) then
             ! Compute Coulomb force
             f_t=-this%mu_f*norm2(f_n)*p%delta_t(:,YW)/norm2(p%delta_t(:,YW))
             ! Set overlap s.t. the spring-dashpot force equals the Coulomb force
             p%delta_t(:,YW)=this%mu_f*norm2(f_n)/k_t*p%delta_t(:,YW)/norm2(p%delta_t(:,YW))
          end if
        else
          ! If there's no overlap (zero tangential velocity) there's no tangential force
          f_t=0.0_WP
        end if
        ! Calculate collision force
        f_n=f_n/m1; f_t=f_t/m1
        p%acol=p%acol+f_n+f_t
        ! Calculate collision torque
        p%tcol=p%tcol+cross_product(0.5_WP*d1*n12,f_t)
     else
        ! Reset collision history if not colliding 
        p%delta_t(:,YW)=0.0_WP
        p%omega(:,YW)=0.0_WP
     end if

     ! collide with walls in z
     d12=abs(this%zwall(p%ind(1),p%ind(2),p%ind(3))-p%pos(3))
     n12=[0.0_WP,0.0_WP,sign(1.0_WP,this%zwall(p%ind(1),p%ind(2),p%ind(3))-p%pos(3))]
     rnv=dot_product(v1,n12)
     r_influ=min(2.0_WP*abs(rnv)*dt,0.2_WP*d1)
     delta_n=min(0.5_WP*d1+r_influ-d12,this%clip_col*0.5_WP*d1)

     ! Conditions for the collision
     isOverlap = delta_n.gt.0.0_WP            ! Is the particle overlapped?

     ! Assess if there is collision 
     if (isOverlap) then
        p%colWall(ZW)=1
        ! Stiffness and dissipation
        k_n=real(100E+06,WP)
        k_t=real(100E+06,WP)
        eta_n = 0.0_WP 
        eta_t = 0.0_WP 
        ! Normal collision
        f_n=-k_n*delta_n*n12 - eta_n*rnv*n12
        ! Tangential collision
        t12 = v1-rnv*n12+cross_product(0.5_WP*d1*w1,n12)
        f_t=0.0_WP
        ! Increment tangential overlap
        p%delta_t(:,ZW)=p%delta_t(:,ZW)+t12*dt
        if (norm2(p%delta_t(:,ZW)).gt.0.0_WP) then
          ! Compute spring-dashpot force
          f_t=-k_t*p%delta_t(:,ZW) - eta_t*t12
          ! Check if we should be using Coulomb friction instead
          if (norm2(f_t).gt.this%mu_f*norm2(f_n)) then
             ! Compute Coulomb force
             f_t=-this%mu_f*norm2(f_n)*p%delta_t(:,ZW)/norm2(p%delta_t(:,ZW))
             ! Set overlap s.t. the spring-dashpot force equals the Coulomb force
             p%delta_t(:,ZW)=this%mu_f*norm2(f_n)/k_t*p%delta_t(:,ZW)/norm2(p%delta_t(:,ZW))
          end if
        else
          ! If there's no overlap (zero tangential velocity) there's no tangential force
          f_t=0.0_WP
        end if
        ! Calculate collision force
        f_n=f_n/m1; f_t=f_t/m1
        p%acol=p%acol+f_n+f_t
        ! Calculate collision torque
        p%tcol=p%tcol+cross_product(0.5_WP*d1*n12,f_t)
     else
        ! Reset collision history if not colliding 
        p%delta_t(:,ZW)=0.0_WP
        p%omega(:,ZW)=0.0_WP
     end if

     ! deal with dimensionality
     if (this%cfg%nx.eq.1) then
        p%Acol(1)=0.0_WP
        p%Tcol(2)=0.0_WP
        p%Tcol(3)=0.0_WP
     end if
     if (this%cfg%ny.eq.1) then
        p%Tcol(1)=0.0_WP
        p%Acol(2)=0.0_WP
        p%Tcol(3)=0.0_WP
     end if
     if (this%cfg%nz.eq.1) then
        p%Tcol(1)=0.0_WP
        p%Tcol(2)=0.0_WP
        p%Acol(3)=0.0_WP
     end if

   end block collision_force
 end subroutine wall_collide_cundall
  
 !> Resolve collisional interaction with walls using Marshall's JKR-based soft sphere model 
 !  Includes elastic-adhesive JKR contact (N,T), viscous dissipation (N/T), Coulomb friction (T), and rolling resistance due to adhesion 
 subroutine wall_collide_jkr(this,p,p0,dt)
   implicit none
   class(lpt) , intent(inout) :: this
   class(part), intent(inout) :: p, p0 !< myp and pold (for RK2)
   real(WP), intent(inout) :: dt  !< Timestep size over which to advance

   ! Start by zeroing out the collision force
   p%Acol=0.0_WP
   p%Tcol=0.0_WP

   ! Compute collision forces and torques
   collision_force: block
     use mpi_f08
     use mathtools, only: Pi,normalize,cross_product
     use messager, only: die
     integer :: i,i1,i2,ii,jj,kk,nn,ierr,numiter
     real(WP) :: d1,m1,d2,m2,d12,m12,buf
     real(WP), dimension(3) :: r1,v1,w1,r2,v2,w2,v12,n12,f_n,t12,f_t,Mr
     real(WP) :: k_n,k_t,eta_n,eta_t,k_coeff,eta_coeff,k_coeff_w,eta_coeff_w,rnv,r_influ,delta_n,rtv
     real(WP) :: f_c, a_c, a, delta_c, alpha, omega_crit
     real(WP), parameter :: aclipnorm=1.0e-6_WP
     real(WP), parameter :: acliptan=1.0e-9_WP
     real(WP), parameter :: rcliptan=0.05_WP
     logical :: isCol, isOverlap

     ! Exit the subroutine if id<=0
     if (p%id.le.0) return 

     ! Store particle data
     r1=p%pos
     v1=p%vel
     w1=p%angvel
     d1=p%d
     m1=this%rho*pi/6.0_WP*d1**3
     ! Critical rolling displacement - this is flexible (change constant in front of R)
     omega_crit=real(40e-3,WP)*0.5_WP*d1

     ! Precompute coefficients
     a_c = (9.0_WP*pi*this%gamma*(0.5_WP*d1)**2/this%E)**(1.0_WP/3.0_WP)
     f_c = 3.0_WP*pi*0.5_WP*d1*this%gamma
     delta_c = a_c**2/((6.0_WP)**(1.0_WP/3.0_WP)*d1)
     this%e_n=0.9_WP
     alpha = 1.2728_WP - 4.2783_WP*this%e_n + 11.087_WP*this%e_n**2 - 22.348_WP*this%e_n**3 + &
           & 27.467_WP*this%e_n**4 - 18.022_WP*this%e_n**5 + 4.8218_WP*this%e_n**6

     !> WALL COLLISION COMPUTATION
     !  XW, YW, ZW index the x-, y-, and z-wall collision history, respectively

     ! Collide with walls in x
     d12=abs(this%xwall(p%ind(1),p%ind(2),p%ind(3))-p%pos(1))
     n12=[sign(1.0_WP,this%xwall(p%ind(1),p%ind(2),p%ind(3))-p%pos(1)),0.0_WP,0.0_WP]
     rnv=dot_product(v1,n12)
     r_influ=min(2.0_WP*abs(rnv)*dt,0.2_WP*d1)
     delta_n=min(0.5_WP*d1+r_influ-d12,this%clip_col*0.5_WP*d1)

     ! Conditions for the collision
     isOverlap = delta_n.gt.0.0_WP                    ! Is the particle overlapped?
     if (delta_n.lt.-delta_c) p%colWall(XW)=0 ! Has the particle necked?
     isCol = p%colWall(XW).eq.1               ! Is the particle colliding but not overlapped?

     ! Assess if there is collision 
     if (isOverlap.or.isCol) then
        p%colWall(XW)=1
        ! Normal collision
        a = 1.0_WP
        ! Get non-dimensional contact radius
        call find_contact_radius(a, delta_n, delta_c, numiter) 
        eta_n = 2.0_WP*alpha*sqrt(m1*this%E*a*a_c/3.0_WP)
        f_n=-4.0_WP*f_c*(a**3 - a**1.5_WP)*n12
        ! Tangential collision
        t12 = v1-rnv*n12+cross_product(0.5_WP*d1*w1,n12)
        eta_t = eta_n
        k_t = 8.0_WP*this%Eshear*a*a_c
        f_t=0.0_WP
        ! Increment tangential overlap
        p%delta_t(:,XW)=p%delta_t(:,XW)+t12*dt
        if (norm2(p%delta_t(:,XW)).gt.0.0_WP) then
          ! Compute spring-dashpot force
          f_t=-k_t*p%delta_t(:,XW) - eta_t*t12
          ! Check if we should be using Coulomb friction instead
          if (norm2(f_t).gt.this%mu_f*norm2(f_n+2.0_WP*f_c*n12)) then
             ! Compute Coulomb force
             f_t=-this%mu_f*norm2(f_n+2.0_WP*f_c*n12)*p%delta_t(:,XW)/norm2(p%delta_t(:,XW))
             ! Set overlap s.t. the spring-dashpot force equals the Coulomb force
             p%delta_t(:,XW)=this%mu_f*norm2(f_n+2.0_WP*f_c*n12)/k_t*p%delta_t(:,XW)/norm2(p%delta_t(:,XW))
          end if
        else
          ! If there's no overlap (zero tangential velocity) there's no tangential force
          f_t=0.0_WP
        end if
        ! Increment rolling displacement
        p%omega(:,XW)=p%omega(:,XW)+cross_product(0.5_WP*d1*n12,w1)*dt
        if (norm2(p%omega(:,XW)).gt.omega_crit) then
           p%omega(:,XW)=omega_crit*p%omega(:,XW)/norm2(p%omega(:,XW))
        end if
        ! Compute rolling resistance due to adhesion
        Mr=4.0_WP*f_c*a**1.5_WP*cross_product(0.5_WP*d1*n12,p%omega(:,XW))
        ! Calculate collision force
        f_n=f_n - eta_n*rnv*n12 
        f_n=f_n/m1; f_t=f_t/m1
        p%acol=p%acol+f_n+f_t
        ! Calculate collision torque
        p%tcol=p%tcol+cross_product(0.5_WP*d1*n12,f_t)+Mr
     else
        ! Reset collision history if not colliding 
        p%delta_t(:,XW)=0.0_WP
        p%omega(:,XW)=0.0_WP
     end if

     ! collide with walls in y
     d12=abs(this%ywall(p%ind(1),p%ind(2),p%ind(3))-p%pos(2))
     n12=[0.0_WP,sign(1.0_WP,this%ywall(p%ind(1),p%ind(2),p%ind(3))-p%pos(2)),0.0_WP]
     rnv=dot_product(v1,n12)
     !! r_influ=min(2.0_WP*abs(rnv)*dt,0.2_WP*d1) 
     delta_n=0.5_WP*d1-d12
     
     ! Conditions for the collision
     isOverlap = delta_n.gt.0.0_WP            ! Is the particle overlapped?
     if (delta_n.lt.-delta_c) p%colWall(YW)=0 ! Has the particle necked?
     isCol = p%colWall(YW).eq.1               ! Is the particle colliding but not overlapped?

     ! Assess if there is collision 
     if (isOverlap.or.isCol) then
        p%colWall(YW)=1
        ! Normal collision
        a = 1.0_WP
        ! Get non-dimensional contact radius
        call find_contact_radius(a, delta_n, delta_c, numiter) 
        eta_n = 2.0_WP*alpha*sqrt(m1*this%E*a*a_c/3.0_WP)
        f_n=-4.0_WP*f_c*(a**3 - a**1.5_WP)*n12
        ! Tangential collision
        t12 = v1-rnv*n12+cross_product(0.5_WP*d1*w1,n12)
        eta_t = eta_n
        k_t = 8.0_WP*this%Eshear*a*a_c
        f_t=0.0_WP
        ! Increment tangential overlap
        p%delta_t(:,YW)=p0%delta_t(:,YW)+t12*dt
        if (norm2(p%delta_t(:,YW)).gt.0.0_WP) then
          ! Compute spring-dashpot force
          f_t=-k_t*p%delta_t(:,YW) - eta_t*t12
          ! Check if we should be using Coulomb friction instead
          if (norm2(f_t).gt.this%mu_f*norm2(f_n+2.0_WP*f_c*n12)) then
             ! Compute Coulomb force
             f_t=-this%mu_f*norm2(f_n+2.0_WP*f_c*n12)*p%delta_t(:,YW)/norm2(p%delta_t(:,YW))
             ! Set overlap s.t. the spring-dashpot force equals the Coulomb force
             p%delta_t(:,YW)=this%mu_f*norm2(f_n+2.0_WP*f_c*n12)/k_t*p%delta_t(:,YW)/norm2(p%delta_t(:,YW))
          end if
        else
          ! If there's no overlap (zero tangential velocity) there's no tangential force
          f_t=0.0_WP
        end if
        ! Increment rolling displacement
        p%omega(:,YW)=p0%omega(:,YW)+cross_product(0.5_WP*d1*n12,w1)*dt
        if (norm2(p%omega(:,YW)).gt.omega_crit) then
           p%omega(:,YW)=omega_crit*p%omega(:,YW)/norm2(p%omega(:,YW))
        end if
        ! Compute rolling resistance due to adhesion
        Mr=4.0_WP*f_c*a**1.5_WP*cross_product(0.5_WP*d1*n12,p%omega(:,YW))
        ! Calculate collision force
        f_n=f_n - eta_n*rnv*n12 
        f_n=f_n/m1; f_t=f_t/m1
        p%acol=p%acol+f_n+f_t
        ! Calculate collision torque
        p%tcol=p%tcol+cross_product(0.5_WP*d1*n12,f_t)+Mr/m1
     else
        ! Reset collision history if not colliding 
        p%delta_t(:,YW)=0.0_WP
        p%omega(:,YW)=0.0_WP
     end if

     ! collide with walls in z
     d12=abs(this%zwall(p%ind(1),p%ind(2),p%ind(3))-p%pos(3))
     n12=[0.0_WP,0.0_WP,sign(1.0_WP,this%zwall(p%ind(1),p%ind(2),p%ind(3))-p%pos(3))]
     rnv=dot_product(v1,n12)
     r_influ=min(2.0_WP*abs(rnv)*dt,0.2_WP*d1)
     delta_n=min(0.5_WP*d1+r_influ-d12,this%clip_col*0.5_WP*d1)

     ! Conditions for the collision
     isOverlap = delta_n.gt.0.0_WP            ! Is the particle overlapped?
     if (delta_n.lt.-delta_c) p%colWall(ZW)=0 ! Has the particle necked?
     isCol = p%colWall(ZW).eq.1               ! Is the particle colliding but not overlapped?

     ! Assess if there is collision 
     if (isOverlap.or.isCol) then
        p%colWall(ZW)=1
        ! Normal collision
        a = 1.0_WP
        ! Get non-dimensional contact radius
        call find_contact_radius(a, delta_n, delta_c, numiter) 
        eta_n = 2.0_WP*alpha*sqrt(m1*this%E*a*a_c/3.0_WP)
        f_n=-4.0_WP*f_c*(a**3 - a**1.5_WP)*n12
        ! Tangential collision
        t12 = v1-rnv*n12+cross_product(0.5_WP*d1*w1,n12)
        eta_t = eta_n
        k_t = 8.0_WP*this%Eshear*a*a_c
        f_t=0.0_WP
        ! Increment tangential overlap
        p%delta_t(:,ZW)=p%delta_t(:,ZW)+t12*dt
        if (norm2(p%delta_t(:,ZW)).gt.0.0_WP) then
          ! Compute spring-dashpot force
          f_t=-k_t*p%delta_t(:,ZW) - eta_t*t12
          ! Check if we should be using Coulomb friction instead
          if (norm2(f_t).gt.this%mu_f*norm2(f_n+2.0_WP*f_c*n12)) then
             ! Compute Coulomb force
             f_t=-this%mu_f*norm2(f_n+2.0_WP*f_c*n12)*p%delta_t(:,ZW)/norm2(p%delta_t(:,ZW))
             ! Set overlap s.t. the spring-dashpot force equals the Coulomb force
             p%delta_t(:,ZW)=this%mu_f*norm2(f_n+2.0_WP*f_c*n12)/k_t*p%delta_t(:,ZW)/norm2(p%delta_t(:,ZW))
          end if
        else
          ! If there's no overlap (zero tangential velocity) there's no tangential force
          f_t=0.0_WP
        end if
        ! Increment rolling displacement
        p%omega(:,ZW)=p%omega(:,ZW)+cross_product(0.5_WP*d1*n12,w1)*dt
        if (norm2(p%omega(:,ZW)).gt.omega_crit) then
           p%omega(:,ZW)=omega_crit*p%omega(:,ZW)/norm2(p%omega(:,ZW))
        end if
        ! Compute rolling resistance due to adhesion
        Mr=4.0_WP*f_c*a**1.5_WP*cross_product(0.5_WP*d1*n12,p%omega(:,ZW))
        ! Calculate collision force
        f_n=f_n - eta_n*rnv*n12 
        f_n=f_n/m1; f_t=f_t/m1
        p%acol=p%acol+f_n+f_t
        ! Calculate collision torque
        p%tcol=p%tcol+cross_product(0.5_WP*d1*n12,f_t)+Mr
     else
        ! Reset collision history if not colliding 
        p%delta_t(:,ZW)=0.0_WP
        p%omega(:,ZW)=0.0_WP
     end if

     ! deal with dimensionality
     if (this%cfg%nx.eq.1) then
        p%Acol(1)=0.0_WP
        p%Tcol(2)=0.0_WP
        p%Tcol(3)=0.0_WP
     end if
     if (this%cfg%ny.eq.1) then
        p%Tcol(1)=0.0_WP
        p%Acol(2)=0.0_WP
        p%Tcol(3)=0.0_WP
     end if
     if (this%cfg%nz.eq.1) then
        p%Tcol(1)=0.0_WP
        p%Tcol(2)=0.0_WP
        p%Acol(3)=0.0_WP
     end if

   end block collision_force

   contains

     ! Newton-Raphson root find of the particle contact radius
     subroutine find_contact_radius(x, delta_n, delta_c, numiter) 
      implicit none
      real(WP), intent(inout) :: x
      real(WP), intent(in) :: delta_n, delta_c
      real(WP) :: h, tolerance
      integer, intent(inout) :: numiter

      ! Set tolerance for newton raphson
      tolerance=real(1E-10, WP)

      ! Get initial error and zero out iteration counter
      numiter = 0
      h = contact(x, delta_n, delta_c) / ddx_contact(x)

      ! Loop until the zero is close enough
      do while (abs(h).gt.tolerance)
         h = contact(x, delta_n, delta_c) / ddx_contact(x)
         x = x - h
         numiter = numiter + 1
      end do
     end subroutine find_contact_radius

     ! Function whose root is the contact radius
     function contact(a, delta_n, delta_c) result(fx)
      implicit none
      real(WP), intent(in) :: delta_n, delta_c
      real(WP) :: fx, a
      fx = 6.0_WP**(1.0_WP/3.0_WP)*(2.0_WP*a**2 - 4.0_WP/3.0_WP*SQRT(a)) - delta_n/delta_c
     end function contact

     ! Derivative of the above function
     function ddx_contact(a) result(fx)
      implicit None
      real(WP) :: fx, a
      fx = 6.0_WP**(1.0_WP/3.0_WP)*(4.0_WP*a - 2.0_WP/(3.0_WP*SQRT(a)))
     end function ddx_contact

 end subroutine wall_collide_jkr

 !> Resolve collisional interaction between particles, walls, and an optional IB level set using a JKR model
 subroutine collide_jkr(this,dt,Gib,Nxib,Nyib,Nzib)
   implicit none
   class(lpt), intent(inout) :: this
   real(WP), intent(inout) :: dt  !< Timestep size over which to advance
   real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:), intent(inout), optional :: Gib  !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
   real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:), intent(inout), optional :: Nxib !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
   real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:), intent(inout), optional :: Nyib !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
   real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:), intent(inout), optional :: Nzib !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
   integer, dimension(:,:,:), allocatable :: npic      !< Number of particle in cell
   integer, dimension(:,:,:,:), allocatable :: ipic    !< Index of particle in cell

   ! Check if all IB parameters are present
   check_G: block
     use messager, only: die
     if (present(Gib).and.(.not.present(Nxib).or..not.present(Nyib).or..not.present(Nzib))) &
          call die('[lpt collide] IB collisions need Gib, Nxib, Nyib, AND Nzib')
   end block check_G

   ! Start by zeroing out the collision force
   zero_force: block
     integer :: i
     do i=1,this%np_
        this%p(i)%Acol=0.0_WP
        this%p(i)%Tcol=0.0_WP
     end do
   end block zero_force
   
   ! Then share particles across overlap
   call this%share()

   ! We can now assemble particle-in-cell information
   pic_prep: block
     use mpi_f08
     integer :: i,ip,jp,kp,ierr
     integer :: mymax_npic,max_npic

     ! Allocate number of particle in cell
     allocate(npic(this%cfg%imino_:this%cfg%imaxo_,this%cfg%jmino_:this%cfg%jmaxo_,this%cfg%kmino_:this%cfg%kmaxo_)); npic=0

     ! Count particles and ghosts per cell
     do i=1,this%np_
        ip=this%p(i)%ind(1); jp=this%p(i)%ind(2); kp=this%p(i)%ind(3)
        npic(ip,jp,kp)=npic(ip,jp,kp)+1
     end do
     do i=1,this%ng_
        ip=this%g(i)%ind(1); jp=this%g(i)%ind(2); kp=this%g(i)%ind(3)
        npic(ip,jp,kp)=npic(ip,jp,kp)+1
     end do

     ! Get maximum number of particle in cell
     mymax_npic=maxval(npic); call MPI_ALLREDUCE(mymax_npic,max_npic,1,MPI_INTEGER,MPI_MAX,this%cfg%comm,ierr)

     ! Allocate pic map
     allocate(ipic(1:max_npic,this%cfg%imino_:this%cfg%imaxo_,this%cfg%jmino_:this%cfg%jmaxo_,this%cfg%kmino_:this%cfg%kmaxo_)); ipic=0

     ! Assemble pic map
     npic=0
     do i=1,this%np_
        ip=this%p(i)%ind(1); jp=this%p(i)%ind(2); kp=this%p(i)%ind(3)
        npic(ip,jp,kp)=npic(ip,jp,kp)+1
        ipic(npic(ip,jp,kp),ip,jp,kp)=i
     end do
     do i=1,this%ng_
        ip=this%g(i)%ind(1); jp=this%g(i)%ind(2); kp=this%g(i)%ind(3)
        npic(ip,jp,kp)=npic(ip,jp,kp)+1
        ipic(npic(ip,jp,kp),ip,jp,kp)=-i
     end do

   end block pic_prep

   ! Finally, calculate collision force
   collision_force: block
     use mpi_f08
     use mathtools, only: Pi,normalize,cross_product
     use messager, only: die
     integer :: i,i1,i2,ii,jj,kk,nn,ierr,numiter
     real(WP) :: d1,m1,d2,m2,d12,m12,buf
     real(WP), dimension(3) :: r1,v1,w1,r2,v2,w2,v12,n12,f_n,t12,f_t,Ff_slip,Ff_damp
     real(WP) :: k_n,k_t,eta_n,eta_t,k_coeff,eta_coeff,k_coeff_w,eta_coeff_w,rnv,r_influ,delta_n,rtv
     real(WP) :: f_c, a_c, a, delta_c, alpha
     real(WP), parameter :: aclipnorm=1.0e-6_WP
     real(WP), parameter :: acliptan=1.0e-9_WP
     real(WP), parameter :: rcliptan=0.05_WP
     logical :: isCol, isOverlap

     ! reset collision counter
     this%ncol=0

     ! loop over all local particles
     collision: do i1=1,this%np_

        ! cycle if id<=0
        if (this%p(i1)%id.le.0) cycle collision

        ! store particle data
        r1=this%p(i1)%pos
        v1=this%p(i1)%vel
        w1=this%p(i1)%angvel
        d1=this%p(i1)%d
        m1=this%rho*pi/6.0_WP*d1**3

        ! precompute coefficients
        a_c = (9.0_WP*pi*this%gamma*0.5_WP*d1**2/this%E)**(1.0_WP/3.0_WP)
        f_c = 3.0_WP*pi*0.5_WP*d1*this%gamma
        delta_c = a_c**2/((6.0_WP)**(1.0_WP/3.0_WP)*d1)
        alpha = 1.2728_WP - 4.2783_WP*this%e_n + 11.087_WP*this%e_n**2 - 22.348_WP*this%e_n**3 + &
              & 27.467_WP*this%e_n**4 - 18.022_WP*this%e_n**5 + 4.8218_WP*this%e_n**6

        ! collide with walls in x
        d12=abs(this%xwall(this%p(i1)%ind(1),this%p(i1)%ind(2),this%p(i1)%ind(3))-this%p(i1)%pos(1))
        n12=[sign(1.0_WP,this%xwall(this%p(i1)%ind(1),this%p(i1)%ind(2),this%p(i1)%ind(3))-this%p(i1)%pos(1)),0.0_WP,0.0_WP]
        rnv=dot_product(v1,n12)
        r_influ=min(2.0_WP*abs(rnv)*dt,0.2_WP*d1)
        delta_n=min(0.5_WP*d1+r_influ-d12,this%clip_col*0.5_WP*d1)

        ! Conditions for the collision
        isOverlap = delta_n.gt.0.0_WP                    ! Is the particle overlapped?
        if (delta_n.lt.-delta_c) this%p(i1)%colWall(0)=0 ! Has the particle necked?
        isCol = this%p(i1)%colWall(0).eq.1               ! Is the particle colliding but not overlapped?

        ! assess if there is collision
        if (isOverlap.or.isCol) then
           this%p(i1)%colWall(0)=1
           ! normal collision
           a = 1.0_WP
           call find_contact_radius(a, delta_n, delta_c, numiter) 
           eta_n = 2.0_WP*alpha*SQRT(m1*this%E*a*a_c/3.0_WP)
           f_n=-4.0_WP*f_c*(a**3 - a**1.5_WP)*n12
           ! tangential collision
           f_t=0.0_WP
           if (this%mu_f.gt.0.0_WP) then
              t12 = v1-rnv*n12+cross_product(0.5_WP*d1*w1,n12)
              rtv = sqrt(sum(t12*t12))
              if (rnv*dt/d1.gt.aclipnorm) then
                 if (rtv/rnv.lt.rcliptan) rtv=0.0_WP
              else
                 if (rtv*dt/d1.lt.acliptan) rtv=0.0_WP
              end if
              if (rtv.gt.0.0_WP) f_t=-this%mu_f*sqrt(sum(((f_n+2.0_WP*f_c*n12)*(f_n+2.0_WP*f_c*n12))))*t12/rtv
           end if
           ! calculate collision force
           f_n=f_n - eta_n*rnv*n12 ! Dissipation not included in friction calculation
           f_n=f_n/m1; f_t=f_t/m1
           this%p(i1)%acol=this%p(i1)%acol+f_n+f_t
           ! calculate collision torque
           this%p(i1)%tcol=this%p(i1)%tcol+cross_product(0.5_WP*d1*n12,f_t)
        end if

        ! collide with walls in y
        d12=abs(this%ywall(this%p(i1)%ind(1),this%p(i1)%ind(2),this%p(i1)%ind(3))-this%p(i1)%pos(2))
        n12=[0.0_WP,sign(1.0_WP,this%ywall(this%p(i1)%ind(1),this%p(i1)%ind(2),this%p(i1)%ind(3))-this%p(i1)%pos(2)),0.0_WP]
        rnv=dot_product(v1,n12)
        r_influ=min(2.0_WP*abs(rnv)*dt,0.2_WP*d1) 
        delta_n=min(0.5_WP*d1+r_influ-d12,this%clip_col*0.5_WP*d1)
        
        ! Conditions for the collision
        isOverlap = delta_n.gt.0.0_WP                     ! Is the particle overlapped?
        if (delta_n.lt.-delta_c) this%p(i1)%colWall(-1)=0 ! Has the particle necked?
        isCol = this%p(i1)%colWall(-1).eq.1               ! Is the particle colliding but not overlapped?

        ! assess if there is collision 
        if (isOverlap.or.isCol) then
           this%p(i1)%colWall(-1)=1
           ! normal collision
           a = 1.0_WP
           call find_contact_radius(a, delta_n, delta_c, numiter) 
           eta_n = 2.0_WP*alpha*SQRT(m1*this%E*a*a_c/3.0_WP)
           eta_t = eta_n
           k_t = 8.0_WP*this%Eshear*a
           f_n=-4.0_WP*f_c*(a**3 - a**1.5_WP)*n12
           ! tangential collision
           f_t=0.0_WP
         !   this%p(i1)%delta_t = this%p(i1)%delta_t + t12*dt
         !   if (norm2(this%p(i1)%delta_t).gt.this%mu_f*norm2(f_n)) then
         !      if (rtv.gt.0.0_WP) then
         !         this%p(i1)%delta_t = f_n*t12/rtv
         !      end if
         !   end if
           f_t = 0.0_WP 
           ! calculate collision force
           f_n=f_n - eta_n*rnv*n12 ! Dissipation not included in friction calculation
           f_n=f_n/m1; f_t=f_t/m1
           this%p(i1)%acol=this%p(i1)%acol+f_n+f_t
           ! calculate collision torque
           this%p(i1)%tcol=this%p(i1)%tcol+cross_product(0.5_WP*d1*n12,f_t)
        end if

        ! collide with walls in z
        d12=abs(this%zwall(this%p(i1)%ind(1),this%p(i1)%ind(2),this%p(i1)%ind(3))-this%p(i1)%pos(3))
        n12=[0.0_WP,0.0_WP,sign(1.0_WP,this%zwall(this%p(i1)%ind(1),this%p(i1)%ind(2),this%p(i1)%ind(3))-this%p(i1)%pos(3))]
        rnv=dot_product(v1,n12)
        r_influ=min(2.0_WP*abs(rnv)*dt,0.2_WP*d1)
        delta_n=min(0.5_WP*d1+r_influ-d12,this%clip_col*0.5_WP*d1)
        
        ! Conditions for the collision
        isOverlap = delta_n.gt.0.0_WP                     ! Is the particle overlapped?
        if (delta_n.lt.-delta_c) this%p(i1)%colWall(-2)=0 ! Has the particle necked?
        isCol = this%p(i1)%colWall(-2).eq.1               ! Is the particle colliding but not overlapped?

        ! assess if there is collision
        if (isOverlap.or.isCol) then
           this%p(i1)%colWall(-2)=1
           ! normal collision
           a = 1.0_WP
           call find_contact_radius(a, delta_n, delta_c, numiter) 
           eta_n = 2.0_WP*alpha*SQRT(m1*this%E*a*a_c/3.0_WP)
           f_n=-4.0_WP*f_c*(a**3 - a**1.5_WP)*n12
           ! tangential collision
           f_t=0.0_WP
           if (this%mu_f.gt.0.0_WP) then
              t12 = v1-rnv*n12+cross_product(0.5_WP*d1*w1,n12)
              rtv = sqrt(sum(t12*t12))
              if (rnv*dt/d1.gt.aclipnorm) then
                 if (rtv/rnv.lt.rcliptan) rtv=0.0_WP
              else
                 if (rtv*dt/d1.lt.acliptan) rtv=0.0_WP
              end if
              if (rtv.gt.0.0_WP) f_t=-this%mu_f*sqrt(sum(((f_n+2.0_WP*f_c*n12)*(f_n+2.0_WP*f_c*n12))))*t12/rtv
           end if
           ! calculate collision force
           f_n=f_n - eta_n*rnv*n12 ! Dissipation not included in friction calculation
           f_n=f_n/m1; f_t=f_t/m1
           this%p(i1)%acol=this%p(i1)%acol+f_n+f_t
           ! calculate collision torque
           this%p(i1)%tcol=this%p(i1)%tcol+cross_product(0.5_WP*d1*n12,f_t)
        end if

        ! collide with ib
        if (present(gib)) then
           d12=this%cfg%get_scalar(pos=this%p(i1)%pos,i0=this%p(i1)%ind(1),j0=this%p(i1)%ind(2),k0=this%p(i1)%ind(3),s=gib,bc='n')
           n12(1)=this%cfg%get_scalar(pos=this%p(i1)%pos,i0=this%p(i1)%ind(1),j0=this%p(i1)%ind(2),k0=this%p(i1)%ind(3),s=nxib,bc='n')
           n12(2)=this%cfg%get_scalar(pos=this%p(i1)%pos,i0=this%p(i1)%ind(1),j0=this%p(i1)%ind(2),k0=this%p(i1)%ind(3),s=nyib,bc='n')
           n12(3)=this%cfg%get_scalar(pos=this%p(i1)%pos,i0=this%p(i1)%ind(1),j0=this%p(i1)%ind(2),k0=this%p(i1)%ind(3),s=nzib,bc='n')
           buf = sqrt(sum(n12*n12))+epsilon(1.0_WP)
           n12 = -n12/buf
           rnv=dot_product(v1,n12)
           r_influ=min(2.0_WP*abs(rnv)*dt,0.2_WP*d1)
           delta_n=min(0.5_WP*d1+r_influ-d12,this%clip_col*0.5_WP*d1)

           ! assess if there is collision
           if (delta_n.gt.0.0_WP) then
              ! normal collision
              k_n=m1*k_coeff_w
              eta_n=m1*eta_coeff_w
              f_n=-k_n*delta_n*n12-eta_n*rnv*n12
              ! tangential collision
              f_t=0.0_WP
              if (this%mu_f.gt.0.0_WP) then
                 t12 = v1-rnv*n12+cross_product(0.5_WP*d1*w1,n12)
                 rtv = sqrt(sum(t12*t12))
                 if (rnv*dt/d1.gt.aclipnorm) then
                    if (rtv/rnv.lt.rcliptan) rtv=0.0_WP
                 else
                    if (rtv*dt/d1.lt.acliptan) rtv=0.0_WP
                 end if
                 if (rtv.gt.0.0_WP) f_t=-this%mu_f*sqrt(sum(f_n*f_n))*t12/rtv
              end if
              ! calculate collision force
              f_n=f_n/m1; f_t=f_t/m1
              this%p(i1)%acol=this%p(i1)%acol+f_n+f_t
              ! calculate collision torque
              this%p(i1)%tcol=this%p(i1)%tcol+cross_product(0.5_WP*d1*n12,f_t)
           end if
        end if

        ! loop over nearest cells
        do kk=this%p(i1)%ind(3)-1,this%p(i1)%ind(3)+1
           do jj=this%p(i1)%ind(2)-1,this%p(i1)%ind(2)+1
              do ii=this%p(i1)%ind(1)-1,this%p(i1)%ind(1)+1

                 ! loop over particles in that cell
                 do nn=1,npic(ii,jj,kk)

                    ! get index of neighbor particle
                    i2=ipic(nn,ii,jj,kk)

                    ! get relevant data from correct storage
                    if (i2.gt.0) then
                       r2=this%p(i2)%pos
                       v2=this%p(i2)%vel
                       w2=this%p(i2)%angvel
                       d2=this%p(i2)%d
                       m2=this%rho*pi/6.0_WP*d2**3
                    else if (i2.lt.0) then
                       i2=-i2
                       r2=this%g(i2)%pos
                       v2=this%g(i2)%vel
                       w2=this%g(i2)%angvel
                       d2=this%g(i2)%d
                       m2=this%rho*pi/6.0_WP*d2**3
                    end if

                    ! compute relative information
                    d12=norm2(r1-r2)
                    if (d12.lt.10.0_WP*epsilon(d12)) cycle !< this should skip auto-collision
                    n12=(r2-r1)/d12
                    v12=v1-v2
                    rnv=dot_product(v12,n12)
                    r_influ=min(abs(rnv)*dt,0.1_WP*(d1+d2))
                    delta_n=min(0.5_WP*(d1+d2)+r_influ-d12,this%clip_col*0.5_WP*(d1+d2))

                    ! Conditions for the collision 
                    isOverlap = delta_n.gt.0.0_WP  ! Are the particles overlapped?

                    ! Check if the particles have been colliding
                    i = findloc(this%p(i1)%colId, value=i2, dim=1)
                    if (i.ne.0) then
                       ! Check if particles have separated
                       if (delta_n.lt.-delta_c) this%p(i1)%colId(i)=0
                       isCol = this%p(i1)%colId(i).eq.i2
                    else
                       isCol = .false.
                    end if

                    ! assess if there is collision
                    if (isOverlap.or.isCol) then
                       ! Store particle 2 ID if this is the first step of the collision
                       if (isOverlap.and..not.isCol) then
                          i = findloc(this%p(i1)%colId, value=0, dim=1)
                          if (i.eq.0) call die("[lpt collide_jkr] Error: Too many particle-particle collisions!")
                          this%p(i1)%colId(i)=i2
                       end if
                       ! normal collision
                       a = 1.0_WP
                       call find_contact_radius(a, delta_n, delta_c, numiter) 
                       eta_n = 2.0_WP*alpha*SQRT(m1*this%E*a*a_c/3.0_WP)
                       f_n=-4.0_WP*f_c*(a**3 - a**1.5_WP)*n12 - eta_n*rnv*n12
                       ! tangential collision
                       f_t=0.0_WP
                       if (this%mu_f.gt.0.0_WP) then
                          t12 = v12-rnv*n12+cross_product(0.5_WP*(d1*w1+d2*w2),n12)
                          rtv = sqrt(sum(t12*t12))
                          if (rnv*dt*2.0_WP/(d1+d2).gt.aclipnorm) then
                             if (rtv/rnv.lt.rcliptan) rtv=0.0_WP
                          else
                             if (rtv*dt*2.0_WP/(d1+d2).lt.acliptan) rtv=0.0_WP
                          end if
                          if (rtv.gt.0.0_WP) f_t=-this%mu_f*sqrt(sum(f_n*f_n))*t12/rtv
                       end if
                       ! calculate collision force
                       f_n=f_n/m1; f_t=f_t/m1
                       this%p(i1)%acol=this%p(i1)%acol+f_n+f_t
                       ! calculate collision torque
                       this%p(i1)%tcol=this%p(i1)%tcol+cross_product(0.5_WP*d1*n12,f_t)
                       ! add up the collisions
                       this%ncol=this%ncol+1
                    end if
                    
                 end do

              end do
           end do
        end do

        ! deal with dimensionality
        if (this%cfg%nx.eq.1) then
           this%p(i1)%acol(1)=0.0_WP
           this%p(i1)%tcol(2)=0.0_WP
           this%p(i1)%tcol(3)=0.0_WP
        end if
        if (this%cfg%ny.eq.1) then
           this%p(i1)%tcol(1)=0.0_WP
           this%p(i1)%acol(2)=0.0_WP
           this%p(i1)%tcol(3)=0.0_WP
        end if
        if (this%cfg%nz.eq.1) then
           this%p(i1)%tcol(1)=0.0_WP
           this%p(i1)%tcol(2)=0.0_WP
           this%p(i1)%acol(3)=0.0_WP
        end if

     end do collision

     ! determine total number of collisions
     call mpi_allreduce(this%ncol,nn,1,mpi_integer,mpi_sum,this%cfg%comm,ierr); this%ncol=nn/2

   end block collision_force

   ! clean up
   if (allocated(npic)) deallocate(npic)
   if (allocated(ipic)) deallocate(ipic)

   contains

     ! Newton-Raphson root find of the particle contact radius
     subroutine find_contact_radius(x, delta_n, delta_c, numiter) 
      implicit none
      real(WP), intent(inout) :: x
      real(WP), intent(in) :: delta_n, delta_c
      real(WP) :: h, tolerance
      integer, intent(inout) :: numiter

      ! Set tolerance for newton raphson
      tolerance=real(1E-10, WP)

      ! Get initial error and zero out iteration counter
      numiter = 0
      h = contact(x, delta_n, delta_c) / ddx_contact(x)

      ! Loop until the zero is close enough
      do while (abs(h).gt.tolerance)
         h = contact(x, delta_n, delta_c) / ddx_contact(x)
         x = x - h
         numiter = numiter + 1
      end do
     end subroutine find_contact_radius

     ! Function whose root is the contact radius
     function contact(a, delta_n, delta_c) result(fx)
      implicit none
      real(WP), intent(in) :: delta_n, delta_c
      real(WP) :: fx, a
      fx = 6.0_WP**(1.0_WP/3.0_WP)*(2.0_WP*a**2 - 4.0_WP/3.0_WP*SQRT(a)) - delta_n/delta_c
     end function contact

     ! Derivative of the above function
     function ddx_contact(a) result(fx)
      implicit None
      real(WP) :: fx, a
      fx = 6.0_WP**(1.0_WP/3.0_WP)*(4.0_WP*a - 2.0_WP/(3.0_WP*SQRT(a)))
     end function ddx_contact

 end subroutine collide_jkr

  !> Advance the particle equations by a specified time step dt
  !> p%id=0 => no coll, no solve
  !> p%id=-1=> no coll, no move
  subroutine advance(this,dt,U,V,W,temp_f,rho,stress_x,stress_y,stress_z,srcU,srcV,srcW,vort,visc)
    use mpi_f08,   only: MPI_SUM,MPI_INTEGER
    use mathtools, only: Pi
    use messager,  only: die
    use random,    only: random_normal, random_uniform
    implicit none
    class(lpt), intent(inout) :: this
    real(WP), intent(inout) :: dt  !< Timestep size over which to advance
    real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:),   intent(inout) :: U         !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
    real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:),   intent(inout) :: V         !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
    real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:),   intent(inout) :: W         !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
    real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:),   intent(inout) :: rho       !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
    real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:),   intent(inout) :: visc      !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
    real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:),   intent(inout), optional :: stress_x  !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
    real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:),   intent(inout), optional :: stress_y  !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
    real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:),   intent(inout), optional :: stress_z  !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
    real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:),   intent(inout), optional :: srcU   !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
    real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:),   intent(inout), optional :: srcV   !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
    real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:),   intent(inout), optional :: srcW   !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
    real(WP), dimension(:,this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:), intent(inout), optional :: vort         !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
    real(WP), intent(in) :: temp_f
    type(part) :: myp,pold
    real(WP), dimension(3) :: n12,dW,k1x,k1u,k1o
    real(WP) :: mydt,dt_done,dt_grid,dt_diam,Ip,m1,d12,rnv,r_influ,delta_n,dt0,tau,S,Kboltz,Kbrown,factor
    real(WP), dimension(3) :: acc,dmom
    real(WP), dimension(this%cfg%imino_:this%cfg%imaxo_,this%cfg%jmino_:this%cfg%jmaxo_,this%cfg%kmino_:this%cfg%kmaxo_) :: sx,sy,sz
    integer :: i,ierr,tmp
    logical :: hasntCol

    Kboltz=real(1.380649e-23, WP)

    ! Zero out source term arrays
    if (present(srcU)) srcU=0.0_WP
    if (present(srcV)) srcV=0.0_WP
    if (present(srcW)) srcW=0.0_WP

    ! Get fluid stress
    if (present(stress_x)) then
       sx=stress_x
    else
       sx=0.0_WP
    end if
    if (present(stress_y)) then
       sy=stress_y
    else
       sy=0.0_WP
    end if
    if (present(stress_z)) then
       sz=stress_z
    else
       sz=0.0_WP
    end if

    if (.not.present(vort)) then
       vort=0.0_WP
    end if

    ! Zero out counters 
    this%np_out=0

    ! Advance the equations
    do i=1,this%np_
       if (.not.this%hard_sphere) then
          if (this%p(i)%d.lt.real(30e-6, WP)) cycle
       end if
       ! Avoid particles with id=0
       if (this%p(i)%id.eq.0) then
          this%p(i)%coltime=this%p(i)%coltime+dt
          cycle
       end if
       ! Create local copy of particle
       myp=this%p(i)
       ! Reset loop counter
       myp%substeps=0
       ! Time-integrate until dt_done=dt
       dt_done=0.0_WP
       do while (dt_done.lt.dt)

          ! Count sub-iteration loops per particle
          myp%substeps=myp%substeps+1
         
          ! Decide the timestep size based on mesh traversal
          dt_grid=min(abs(this%cfg%dx(myp%ind(1))/(myp%vel(1)+epsilon(1.0_WP))),  & 
          &           abs(this%cfg%dy(myp%ind(2))/(myp%vel(2)+epsilon(1.0_WP))),  &
          &           abs(this%cfg%dz(myp%ind(3))/(myp%vel(3)+epsilon(1.0_WP))))
          dt_diam=huge(1.0_WP)
          ! Also restrict based on particle diameter if near the wall
          d12=abs(myp%pos(2)-0.5_WP*this%cfg%yL)
          d12=d12-0.5_WP*myp%d
          if (d12.lt.20.0_WP*myp%d) then ! If distance between the bottom of the particle and the wall is less than one diameter
             dt_diam=0.1_WP*myp%d/(norm2(myp%vel)+epsilon(1.0_WP))
          end if
          ! Really clamp down on things if the particle is colliding (soft sphere only)
          if (.not.this%hard_sphere) then
             if (d12.lt.5.0_WP*myp%d) dt_diam=min(real(1e-9, WP), 0.01_WP*dt_diam)
             if (myp%colWall(YW).eq.1) then
                dt_diam=min(real(1e-9, WP),dt_diam)
             end if
          end if
          ! Get min of all computed timesteps
          mydt=min(myp%dt,dt_grid,dt_diam,dt-dt_done)

          ! Wall collisions - hard sphere
          if (this%hard_sphere) then
             ! collide with walls in y
             d12=abs(this%ywall(myp%ind(1),myp%ind(2),myp%ind(3))-myp%pos(2))
             n12=[0.0_WP,sign(1.0_WP,this%ywall(myp%ind(1),myp%ind(2),myp%ind(3))-myp%pos(2)),0.0_WP]
             rnv=dot_product(myp%vel,n12)
             r_influ=min(2.0_WP*abs(rnv)*mydt,0.2_WP*myp%d)
             delta_n=0.5_WP*myp%d-d12
             if (delta_n.gt.0.0_WP.and.myp%colWall(YW).eq.0) then
               call this%binary_collide(myp,n12)
               myp%colWall(YW)=1
               myp%pos(2)=sign(1.0_WP,myp%pos(2))*(0.5_WP*this%cfg%yL-0.5_WP*myp%d)
             elseif (delta_n.lt.0.0_WP) then
               myp%colWall(YW)=0
             end if
          end if

          !! Advance particle ODEs using a modified Improved Euler/Heun's method

          ! Compute Weiner increment
          dW = [random_normal(m=0.0_WP, sd=1.0_WP), &
             &  random_normal(m=0.0_WP, sd=1.0_WP), &
             &  random_normal(m=0.0_WP, sd=1.0_WP)]
          dW = dW*sqrt(mydt)
          
          ! Sample S rv for S in Uniform{-1, +1}
          S=random_uniform(-1.0_WP,+1.0_WP)
          S=sign(1.0_WP, S)

          ! Remember the particle
          pold=myp
          
          ! Particle moment of inertia per unit mass
          Ip = 0.1_WP*myp%d**2
          ! Particle mass
          m1 = this%rho*PI*myp%d**3/6.0_WP

          ! Euler prediction of RHS
          call this%get_rhs(U=U,V=V,W=W,rho=rho,visc=visc,stress_x=sx,stress_y=sy,stress_z=sz, &
               &            vort=vort,p=myp,acc=acc,opt_dt=myp%dt,tau=tau)
          dt0=0.0_WP
          ! Compute soft-sphere wall collisions
          if (.not.this%hard_sphere) then
             call this%wall_collide_jkr(myp,pold,dt0)
          end if
          ! Compute diffusion coefficient
          factor=2.0_WP*Kboltz/(m1*tau)
          Kbrown=sqrt(factor*temp_f)
          k1x=mydt*myp%vel
          k1u=mydt*(acc+this%gravity+myp%Acol)+(dW-S*sqrt(mydt))*Kbrown 
          k1o=mydt*(myp%Tcol/Ip)
          ! Advance using Euler prediction
          myp%pos=pold%pos+k1x
          myp%vel=pold%vel+k1u
          myp%angVel=pold%angVel+k1o

          ! Compute RHS at the advanced state
          call this%get_rhs(U=U,V=V,W=W,rho=rho,visc=visc,stress_x=sx,stress_y=sy,stress_z=sz, & 
               &            vort=vort,p=myp,acc=acc,opt_dt=myp%dt,tau=tau)
          ! Compute soft-sphere wall collisions
          if (.not.this%hard_sphere) then
             call this%wall_collide_jkr(myp,pold,mydt)
          end if
          ! Compute diffusion coefficient
          factor=2.0_WP*Kboltz/(m1*tau)
          Kbrown=sqrt(factor*temp_f)
          ! Average RHS contributions at n and n+1
          myp%pos=pold%pos+0.5_WP*(mydt*myp%vel+k1x)
          myp%vel=pold%vel+0.5_WP*(mydt*(acc+this%gravity+myp%Acol)+(dW+S*sqrt(mydt))*Kbrown+k1u)
          myp%angVel=pold%angVel+0.5_WP*(mydt*myp%Tcol/Ip+k1o)

          ! Soft sphere
          if (.not.this%hard_sphere) then
             if (myp%colWall(YW).ne.0) then
                myp%coltime=myp%coltime+mydt
             else
                myp%coltime=0.0_WP
             end if
          end if

          ! Track time spent on wall and move particle back 
          if (myp%id.eq.0) then
             myp%coltime=myp%coltime+mydt
             myp%pos=pold%pos
             myp%vel=pold%vel
             myp%angVel=pold%angVel
          end if

          ! Relocalize
          myp%ind=this%cfg%get_ijk_global(myp%pos,myp%ind)
          ! Increment
          dt_done=dt_done+mydt
       end do
       ! Correct the position to take into account periodicity
       if (this%cfg%xper) myp%pos(1)=this%cfg%x(this%cfg%imin)+modulo(myp%pos(1)-this%cfg%x(this%cfg%imin),this%cfg%xL)
       if (this%cfg%yper) myp%pos(2)=this%cfg%y(this%cfg%jmin)+modulo(myp%pos(2)-this%cfg%y(this%cfg%jmin),this%cfg%yL)
       if (this%cfg%zper) myp%pos(3)=this%cfg%z(this%cfg%kmin)+modulo(myp%pos(3)-this%cfg%z(this%cfg%kmin),this%cfg%zL)
       ! Handle particles that have left the domain
       if (myp%pos(1).lt.this%cfg%x(this%cfg%imin).or.myp%pos(1).gt.this%cfg%x(this%cfg%imax+1)) myp%flag=1
       if (myp%pos(2).lt.this%cfg%y(this%cfg%jmin).or.myp%pos(2).gt.this%cfg%y(this%cfg%jmax+1)) myp%flag=1
       if (myp%pos(3).lt.this%cfg%z(this%cfg%kmin).or.myp%pos(3).gt.this%cfg%z(this%cfg%kmax+1)) myp%flag=1
       ! Wall collisions - hard sphere
       !if (myp%pos(2).lt.this%cfg%y(this%cfg%jmin).or.myp%pos(2).gt.this%cfg%y(this%cfg%jmax+1)) then
       if (this%hard_sphere.and.myp%flag.eq.1) then
          ! collide with walls in y
          n12=[0.0_WP,sign(1.0_WP,myp%pos(2)),0.0_WP]
          rnv=dot_product(myp%vel,n12)
          if (myp%colWall(YW).eq.0) then
            call this%binary_collide(myp,n12)
            myp%colWall(YW)=1
            myp%pos(2)=sign(1.0_WP,myp%pos(2))*(0.5_WP*this%cfg%yL-0.5_WP*myp%d)
          elseif (delta_n.lt.0.0_WP) then
            myp%colWall(YW)=0
          end if
          myp%pos(2)=sign(1.0_WP,myp%pos(2))*(0.5_WP*this%cfg%yL-0.5_WP*myp%d)
          myp%flag=0
       end if
       if (myp%flag.eq.1) then
          print *, "========================="
          print *, "ID  :: ", myp%id
          print *, "IND :: ", myp%ind(2)
          print *, "POS0:: ", this%p(i)%pos
          print *, "POS :: ", myp%pos
          print *, "VEL :: ", myp%vel
          print *, "VEL0:: ", this%p(i)%vel
          print *, "DT  :: ", mydt
          print *, "delta_n :: ", delta_n
          print *, "DIA :: ", myp%d
          print *, "NUM :: ", myp%colWall(YW)
          print *, "========================="
          call die("[lpt advance] Particle left domain")
       end if
       ! Relocalize the particle
       myp%ind=this%cfg%get_ijk_global(myp%pos,myp%ind)
       ! Count number of particles removed
       if (myp%flag.eq.1) this%np_out=this%np_out+1
       ! Copy back to particle
       if (myp%id.ne.-1) this%p(i)=myp
    end do

    ! Communicate particles
    call this%sync()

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
         write(message,'("Particle solver [",a,"] on partitioned grid [",a,"]: ",i0," particles were advanced")') trim(this%name),trim(this%cfg%name),this%np
         if (verbose.gt.1) write(output_unit,'(a)') trim(message)
         if (verbose.gt.0) call log(message)
      end if
    end block logging
    
    contains

    !> Compute the distance from the particle to the nearest wall
    subroutine get_wall_distance(dmin)
       implicit none
       real(WP), intent(inout) :: dmin
       real(WP), dimension(3)  :: nmin
       real(WP) :: dist
       dmin=huge(1.0_WP)
       ! Check distance to walls in x
       dist=abs(this%xwall(myp%ind(1),myp%ind(2),myp%ind(3))-myp%pos(1))
       if (dist.lt.dmin) then
          dmin=dist
       end if
       ! Check distance to walls in y
       dist=abs(this%ywall(myp%ind(1),myp%ind(2),myp%ind(3))-myp%pos(2))
       if (dist.lt.dmin) then
          dmin=dist
       end if
       ! Check distance to walls in z
       dist=abs(this%zwall(myp%ind(1),myp%ind(2),myp%ind(3))-myp%pos(3))
       if (dist.lt.dmin) then
          dmin=dist
       end if
    end subroutine get_wall_distance
  end subroutine advance


  !> Calculate RHS of the particle ODEs
  subroutine get_rhs(this,U,V,W,rho,visc,stress_x,stress_y,stress_z,vort,gradu,p,acc,opt_dt,tau)
    implicit none
    class(lpt), intent(inout) :: this
    real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:  ), intent(inout) :: U         !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
    real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:  ), intent(inout) :: V         !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
    real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:  ), intent(inout) :: W         !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
    real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:  ), intent(inout) :: rho       !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
    real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:  ), intent(inout) :: visc      !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
    real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:  ), intent(inout) :: stress_x  !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
    real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:  ), intent(inout) :: stress_y  !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
    real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:  ), intent(inout) :: stress_z  !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
    real(WP), dimension(:,this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:), intent(inout) :: vort      !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
    real(WP), dimension(:,:,this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:), intent(inout), optional :: gradu   !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
    type(part), intent(inout) :: p
    real(WP), dimension(3), intent(out) :: acc
    real(WP), intent(out) :: opt_dt,tau
    real(WP) :: fvisc,frho,pVF,fVF
    real(WP), dimension(3) :: fvel,fstress,fvort

    ! Interpolate fluid quantities to particle location
    interpolate: block
      ! Interpolate the fluid phase velocity to the particle location
      fvel=this%cfg%get_velocity(pos=p%pos,i0=p%ind(1),j0=p%ind(2),k0=p%ind(3),U=U,V=V,W=W)
      ! Interpolate the fluid phase stress to the particle location
      fstress=this%cfg%get_velocity(pos=p%pos,i0=p%ind(1),j0=p%ind(2),k0=p%ind(3),U=stress_x,V=stress_y,W=stress_z)
      ! Interpolate the fluid phase viscosity to the particle location
      fvisc=this%cfg%get_scalar(pos=p%pos,i0=p%ind(1),j0=p%ind(2),k0=p%ind(3),S=visc,bc='n')
      fvisc=fvisc+epsilon(1.0_WP)
      ! Interpolate the fluid phase vorticity to the particle location
      fvort(1)=this%cfg%get_scalar(pos=p%pos,i0=p%ind(1),j0=p%ind(2),k0=p%ind(3),S=vort(1,:,:,:),bc='n')
      fvort(2)=this%cfg%get_scalar(pos=p%pos,i0=p%ind(1),j0=p%ind(2),k0=p%ind(3),S=vort(2,:,:,:),bc='n')
      fvort(3)=this%cfg%get_scalar(pos=p%pos,i0=p%ind(1),j0=p%ind(2),k0=p%ind(3),S=vort(3,:,:,:),bc='n')
      ! Interpolate the fluid phase density to the particle location
      frho=this%cfg%get_scalar(pos=p%pos,i0=p%ind(1),j0=p%ind(2),k0=p%ind(3),S=rho,bc='n')
      ! Interpolate the particle volume fraction to the particle location
      pVF=this%cfg%get_scalar(pos=p%pos,i0=p%ind(1),j0=p%ind(2),k0=p%ind(3),S=this%VF,bc='n')
      fVF=1.0_WP-pVF
    end block interpolate

    ! Compute acceleration due to drag
    compute_drag: block
      real(WP) :: Re,corr,b1,b2,alpha,beta,h
      ! Particle Reynolds number
      Re=frho*norm2(p%vel-fvel)*p%d/fvisc+epsilon(1.0_WP)
      ! Drag correction
      select case(trim(this%drag_model))
      case('None','none')
         corr=epsilon(1.0_WP)
      case('Stokes')
         corr=1.0_WP
      case('Schiller-Naumann','Schiller Naumann','SN')
         corr=1.0_WP+0.15_WP*Re**(0.687_WP)
      case('Bala 2009', 'Zeng 2009', 'Bala')
         h=0.5_WP*this%cfg%yL-abs(p%pos(2))
         h=h/p%d-0.5_WP ! Dimensionless distance between particle and wall
         h=max(0.0_WP, h)
         alpha=0.15_WP-0.046_WP*(1.0_WP-0.16_WP*h**2)*exp(-0.7_WP*h)
         beta=0.687_WP+0.066_WP*(1.0_WP-0.76_WP*h**2)*exp(-h**0.9_WP)
         corr=(1.0_WP+0.137_WP*exp(-2.0_WP*h)+9.0_WP/(16.0_WP*(1.0_WP+2.0_WP*h)))*(1.0_WP+alpha*Re**beta)
      case('Tenneti')
         ! Tenneti and Subramaniam (2011)
         b1=5.81_WP*pVF/fVF**3+0.48_WP*pVF**(1.0_WP/3.0_WP)/fVF**4
         b2=pVF**3*Re*(0.95_WP+0.61_WP*pVF**3/fVF**2)
         corr=fVF*(1.0_WP+0.15_WP*Re**(0.687_WP)/fVF**3+b1+b2)           
      case default
         corr=1.0_WP
      end select
      ! Particle response time
      tau=this%rho*p%d**2/(18.0_WP*fvisc*corr)
      ! Return acceleration and optimal timestep size
      acc=(fvel-p%vel)/tau+fstress/this%rho
      opt_dt=tau/real(this%nstep,WP)
      p%delta_t(:,ZW)=acc
    end block compute_drag

    ! Compute acceleration due to Saffman lift
    compute_lift: block
      use mathtools, only: Pi,cross_product
      real(WP) :: omegag,Cl,Reg,Reh,G,h,delta,alpha,beta,lambda,CLSw,CLS
      real(WP), dimension(3) :: accl
      omegag=sqrt(sum(fvort**2))
      if (omegag.gt.0.0_WP) then
        Reg=p%d**2*omegag*frho/fvisc
        select case(trim(this%lift_model))
        case('Saffman')
           Cl=9.69_WP/Pi/p%d**2/this%rho*fvisc*sqrt(Reg)
           accl=Cl*cross_product(fvel-p%vel,fvort/omegag)
        case('Bala')
           call get_shear_rate(h,G)
           Reh=frho*p%d*G*h/fvisc
           delta=h/p%d-0.5_WP
           alpha=-exp(-0.3_WP+0.025_WP*Reh)
           beta=0.8_WP+0.01_WP*Reh
           lambda=(1.0_WP-exp(-delta))*(Reh/250.0_WP)**2.5_WP
           CLSw=3.663_WP/(Reh**2+0.1173_WP)**0.22_WP
           CLS=CLSw*exp(-0.5_WP*delta*(Reh/250.0_WP)**(4.0_WP/3.0_WP))*(exp(alpha*delta**beta)-lambda)
           accl=0.75_WP*frho/this%rho*CLS*cross_product(fvel-p%vel,fvort)
        end select
        acc =acc +accl
        opt_dt=min(opt_dt,1.0_WP/(Cl*real(this%nstep,WP)))
        p%delta_t(:,XW)=accl
      end if
    end block compute_lift

    contains

    !> Compute the distance from the particle to the nearest wall
    subroutine get_wall_distance(dmin)
       implicit none
       real(WP), intent(inout) :: dmin
       real(WP), dimension(3) :: n12,nmin
       real(WP) :: d12
       dmin=huge(1.0_WP)
       ! Check distance to walls in x
       d12=abs(this%xwall(p%ind(1),p%ind(2),p%ind(3))-p%pos(1))
       if (d12.lt.dmin) then
          dmin=d12
       end if
       ! Check distance to walls in y
       d12=abs(this%ywall(p%ind(1),p%ind(2),p%ind(3))-p%pos(2))
       if (d12.lt.dmin) then
          dmin=d12
       end if
       ! Check distance to walls in z
       d12=abs(this%zwall(p%ind(1),p%ind(2),p%ind(3))-p%pos(3))
       if (d12.lt.dmin) then
          dmin=d12
       end if
    end subroutine get_wall_distance

    !> Compute minimum wall distance and wall-normal shear rate
    subroutine get_shear_rate(dmin,shear_rate)
       implicit none
       real(WP), intent(inout)  :: dmin,shear_rate
       real(WP), dimension(3,3) :: fgradu
       real(WP), dimension(3)   :: n12,nmin
       real(WP) :: d12
       integer :: i,j
       dmin=huge(1.0_WP)
       nmin=0.0_WP

       !! Find the nearest wall and the associate wall-normal vector
       ! Check distance to walls in x
       d12=abs(this%xwall(p%ind(1),p%ind(2),p%ind(3))-p%pos(1))
       n12=[sign(1.0_WP,this%xwall(p%ind(1),p%ind(2),p%ind(3))-p%pos(1)),0.0_WP,0.0_WP]
       if (d12.lt.dmin) then
          dmin=d12
          nmin=n12
       end if
       ! Check distance to walls in y
       d12=abs(this%ywall(p%ind(1),p%ind(2),p%ind(3))-p%pos(2))
       n12=[0.0_WP,sign(1.0_WP,this%ywall(p%ind(1),p%ind(2),p%ind(3))-p%pos(2)),0.0_WP]
       if (d12.lt.dmin) then
          dmin=d12
          nmin=n12
       end if
       ! Check distance to walls in z
       d12=abs(this%zwall(p%ind(1),p%ind(2),p%ind(3))-p%pos(3))
       n12=[0.0_WP,0.0_WP,sign(1.0_WP,this%zwall(p%ind(1),p%ind(2),p%ind(3))-p%pos(3))]
       if (d12.lt.dmin) then
          dmin=d12
          nmin=n12
       end if
       
       !! Compute shear rate using velocity gradient
       ! Interpolate velocity gradient to particle location
       fgradu(1,1)=this%cfg%get_scalar(pos=p%pos,i0=p%ind(1),j0=p%ind(2),k0=p%ind(3),S=gradu(1,1,:,:,:),bc='n')
       fgradu(1,2)=this%cfg%get_scalar(pos=p%pos,i0=p%ind(1),j0=p%ind(2),k0=p%ind(3),S=gradu(1,2,:,:,:),bc='n')
       fgradu(1,3)=this%cfg%get_scalar(pos=p%pos,i0=p%ind(1),j0=p%ind(2),k0=p%ind(3),S=gradu(1,3,:,:,:),bc='n')
       fgradu(2,1)=this%cfg%get_scalar(pos=p%pos,i0=p%ind(1),j0=p%ind(2),k0=p%ind(3),S=gradu(2,1,:,:,:),bc='n')
       fgradu(2,2)=this%cfg%get_scalar(pos=p%pos,i0=p%ind(1),j0=p%ind(2),k0=p%ind(3),S=gradu(2,2,:,:,:),bc='n')
       fgradu(2,3)=this%cfg%get_scalar(pos=p%pos,i0=p%ind(1),j0=p%ind(2),k0=p%ind(3),S=gradu(2,3,:,:,:),bc='n')
       fgradu(3,1)=this%cfg%get_scalar(pos=p%pos,i0=p%ind(1),j0=p%ind(2),k0=p%ind(3),S=gradu(3,1,:,:,:),bc='n')
       fgradu(3,2)=this%cfg%get_scalar(pos=p%pos,i0=p%ind(1),j0=p%ind(2),k0=p%ind(3),S=gradu(3,2,:,:,:),bc='n')
       fgradu(3,3)=this%cfg%get_scalar(pos=p%pos,i0=p%ind(1),j0=p%ind(2),k0=p%ind(3),S=gradu(3,3,:,:,:),bc='n')

       ! Project gradU onto the wall-normal and extract wall-normal components
       shear_rate=0.0_WP
       do j=1,3
         do i=1,3
            shear_rate = shear_rate + nmin(i)*fgradu(i,j)*nmin(j)
         end do
       end do
    end subroutine get_shear_rate

  end subroutine get_rhs

  !> Hard-sphere wall collision using model specified by lpt%collision_model
  subroutine binary_collide(this,p,n12)
    use mathtools, only: PI
    use string, only: lowercase
    implicit none
    class(lpt), intent(inout) :: this
    class(part), intent(inout) :: p
    real(WP), dimension(3), intent(in) :: n12

    select case(lowercase(this%collision_model))
    case('allstick','stick')
      ! Store id for post-proc purposes 
      p%id0=p%id
      ! Set id s.t. the particle ODEs are no longer updated
      p%id=0
    case('reflect','elastic')
      reflect_particle: block
         real(WP) :: rnv
         rnv=dot_product(p%vel,n12)
         p%vel=p%vel-2.0_WP*rnv*n12
      end block reflect_particle
    case('bons','osu')
      bons_model: block
         real(WP), dimension(3) :: t12
         real(WP) :: a_bons,b_bons,c_bons
         real(WP) :: m,vol,ell,rnv,rtv,KEn1,KEn2,Ecrit,wel,wcrit,wmax,Acont,Uout_ideal,Uout,Utan,theta
         real(WP) :: utau,rhof
         ! Parameters for fit (from Bons)
         a_bons = 0.1_WP
         b_bons = 1.0_WP/7.0_WP
         c_bons = 0.5_WP
         ! Particle properties
         ell = 2.0_WP/3.0_WP*p%d
         Acont = PI*p%d**2/4.0_WP
         vol=PI*p%d**3/6.0_WP
         m=this%rho*vol
         ! Normal velocity
         rnv = dot_product(n12,p%vel)
         ! Tangential velocity and angle of incidence (measured from the wall)
         t12 = p%vel-rnv*n12
         rtv = sqrt(sum(t12*t12))
         if (rtv.gt.0.0_WP) then
            theta = atan(rnv/rtv)
         else
            theta = 0.5_WP*PI
         end if
         ! Initial normal kinetic energy
         KEn1 = 0.5_WP*m*rnv**2
         ! Deformation
         wel   = sqrt(16.0_WP*KEn1/(3.0_WP*PI*p%d*this%E))
         wcrit = this%sigma_y*ell/this%E
         ! Max elastic energy available for rebound
         Ecrit = 0.5_WP*(this%E*Acont/ell)*wcrit**2
         ! If plastic deformation occurs
         if (wel.gt.wcrit) then
            wmax = ell - exp(log(ell - wcrit) - (KEn1 - Ecrit)/(this%sigma_y*vol))
            Acont = Acont*(a_bons + b_bons*(wmax/wcrit)**c_bons) ! Contact area modified by adhesion
            KEn2 = Ecrit - this%gamma*Acont*sin(theta)           ! Remove work of adhesion from available energy
            Uout_ideal = sqrt(2.0_WP*Ecrit/m)
         else
            Acont = Acont*(a_bons + b_bons*(wel/wcrit)**c_bons)
            KEn2 = KEn1 - this%gamma*Acont*sin(theta)
            Uout_ideal = sqrt(2.0_WP*KEn1/m)
         end if
         ! Compute rebound velocity (check for sticking)
         if (KEn2.lt.0.0_WP) then
            Uout = 0.0_WP
         else
            Uout = sqrt(2.0_WP*KEn2/m)
         end if
         ! Tangential rebound velocity 
         Utan = rtv - cos(theta)**2*this%impulse_ratio*(rnv + Uout_ideal)*(Uout/Uout_ideal)
         ! Set rebound velocity
         if (rtv.gt.0.0_WP) then
!!            p%vel = p%vel - (rnv + Uout)*n12 - (rtv + Utan)*t12/rtv
            p%vel = -Uout*n12 + Utan*t12/rtv
         else
            p%vel = p%vel - (rnv + Uout)*n12 
         end if
         ! If the particle sticks don't move it!
         if (Uout.lt.10.0_WP*epsilon(1.0_WP)) then
            p%id=0
            p%vel=0.0_WP
         end if
      end block bons_model
    case('thornton','ning','tn')
      thornton_model: block
         real(WP), dimension(3) :: t12
         real(WP) :: e_n,e_t,theta,rnv,rtv,vyvi,vcvi,vcrit,vyield,py
         ! Normal velocity
         rnv = dot_product(n12,p%vel)
         ! Collision parameters
         py = this%lambda*this%sigma_y                                                              ! Yield pressure at contact
         vcrit  = 1.84_WP*( (2.0_WP*this%gamma/p%d)**5 / (this%rho**3*this%E**2) )**(1.0_WP/6.0_WP) ! Sticking velocity
         vyield = 1.56_WP*sqrt( py**5 / (this%E**4*this%rho) )                                      ! Yielding velocity
         ! Tangential velocity and angle of incidence (measured from the wall)
         t12 = p%vel-rnv*n12
         rtv = sqrt(sum(t12*t12))
         if (rtv.gt.0.0_WP) then
            theta = atan(rnv/rtv)
         else
            theta = 0.5_WP*PI
         end if
         if (rnv.gt.0.0_WP) then
            vcvi = vcrit/rnv
            vyvi = vyield/rnv
         else
            print *, "[lpt binary_collide] Collide called for stationary particle"
            print *, rnv, p%vel(2)
            vcvi=0.0_WP
            vyvi=0.0_WP
         end if
         if (rnv.lt.vcrit) then
            e_n = 0.0_WP               
         else if (rnv.lt.vyield) then
            e_n = 1.0_WP - vcvi**2
            if (e_n.lt.0.0_WP) print *, e_n
            e_n = sqrt(e_n)
         else
            e_n = 6.0_WP*sqrt(3.0_WP)/5.0_WP*(1.0_WP - 1.0_WP/6.0_WP*vyvi**2)*sqrt(vyvi/(vyvi + 2.0_WP*sqrt(1.2_WP - 0.2_WP*vyvi**2))) - vcvi**2
            if (e_n.lt.0.0_WP) e_n=0.0_WP
            e_n = sqrt(e_n)
         end if
         e_t = 1.0_WP - this%mu_f*(1.0_WP + e_n)*tan(theta)
         e_t = 1.0_WP
         ! Set rebound velocity
         if (rtv.gt.0.0_WP) then
!!            p%vel = p%vel - (rnv + e_n*rnv)*n12 - (rtv + e_t*rtv)*t12/rtv
            p%vel = p%vel - (rnv + e_n*rnv)*n12!! - (rtv + e_t*rtv)*t12/rtv
         else
            p%vel = p%vel - (rnv + e_n*rnv)*n12 
         end if
         ! If the particle sticks don't move it!
         if (e_n.lt.10.0_WP*epsilon(1.0_WP)) then
            p%id=0
            p%vel=0.0_WP
         end if
      end block thornton_model
    case('marshall')
      marshall_model: block
         real(WP), dimension(3) :: t12
         real(WP) :: rnv,rtv,theta,K,vol,m,d1,d2,d3,d4,d5,vstari,bve,e_ve,W0,e_vea,e_p,e_n,e_t,Avisc,vyield,vstick,vyvi,py
         real(WP) :: Stkc, delta_gap, x0
         ! Normal velocity
         rnv=dot_product(p%vel,n12)
         ! Tangential velocity and angle of incidence (measured from the wall)
         t12 = p%vel-rnv*n12
         rtv = sqrt(sum(t12*t12))
         if (rtv.gt.0.0_WP) then
            theta = atan(rnv/rtv)
         else
            theta = 0.5_WP*PI
         end if
         ! Squeeze-film
         Stkc=this%rho*rnv*p%d/(9.0_WP*this%visc_f)
         delta_gap=0.001_WP
         x0=0.01_WP
         ! Stiffness and mass
         K=4.0_WP*this%E*sqrt(0.5_WP*p%d)/3.0_WP
         ! K=2.0_WP/3.0_WP*this%E/(1.0_WP - this%nu**2)*sqrt(0.5_WP*p%d)
         vol=PI*p%d**3/6.0_WP
         m=this%rho*vol
         py=this%lambda*this%sigma_y
         vyield=1.56_WP*sqrt(py**5/(this%E**4*this%rho))
         vstick=sqrt(14.18_WP/m)*(this%gamma**5*(0.5_WP*p%d)**4/this%E**2)**(1.0_WP/6.0_WP)
         vyvi=vyield/rnv
         Avisc=this%Ca*this%Trelax/this%nu**2
         ! Coefficients for dissipation CoR approximant
         d1=2.583_WP
         d2=3.583_WP
         d3=2.983_WP
         d4=1.148_WP
         d5=0.326_WP
         ! Dissipation CoR
         vstari=sqrt(PI)/(50.0_WP**0.2_WP)*gamma(3.0_WP/5.0_WP)/gamma(21.0_WP/10.0_WP)*1.5_WP*Avisc*(K/m)**(0.4_WP)
         bve=vstari*rnv**0.2_WP
         e_ve=(1.0_WP + d1*bve)/(1.0_WP + d2*bve + d3*bve**2 + d4*bve**3 + d5*bve**4)
         ! Work of adhesion
         W0=0.5782_WP*(3.0_WP**5.0_WP*9.0_WP*PI**5*this%gamma**5*(0.5_WP*p%d)**4/(16.0_WP*this%E**2))**(1.0_WP/3.0_WP)
         ! Combined dissipation and adhesion CoR
         e_vea=e_ve**2 - 2.0_WP*W0/(m*rnv**2)*sin(theta)
         if (e_vea.lt.0.0_WP) then
            e_vea=0.0_WP
         else
            e_vea=sqrt(e_vea)
         end if
         ! Thornton & Ning plastic deformation CoR (no adhesion)
         if (vyvi.lt.1.0_WP) then
            e_p=sqrt(6.0_WP*sqrt(3.0_WP)/5.0_WP)*sqrt(1.0_WP - 1.0_WP/6.0_WP*vyvi**2)*(vyvi/(vyvi + 2.0_WP/sqrt(5.0)*sqrt(6.0_WP - vyvi**2)))**(0.25_WP)
         else
            e_p=1.0_WP
         end if
         ! Total coefficient of restitution
         ! Check if the particle sticks (e_n < 0)
         e_n=e_vea**2 + e_p**2 - 1.0_WP
         if (e_n.lt.0.0_WP) then
            e_n=0.0_WP
         else
            e_n=sqrt(e_n)
         end if
         ! Tangential coefficient of restitution
         e_t=1.0_WP - this%mu_f*(1.0_WP + e_n)*tan(theta)
         e_t=1.0_WP
         ! If the particle rebounds, apply squeeze-film reduction
         if (e_n.gt.epsilon(1.0_WP)) e_n=e_n + (1.0_WP + e_n)/Stkc*log(delta_gap/x0)
         ! Set rebound velocity
         if (rtv.gt.0.0_WP.and.e_n.gt.10.0_WP*epsilon(1.0_WP)) then
            p%vel = p%vel - (rnv + e_n*rnv)*n12!! - (rtv + e_t*rtv)*t12/rtv
!!            p%vel = -e_n*rnv*n12 + e_t*rtv*t12/rtv
         else
            p%vel = p%vel - (rnv + e_n*rnv)*n12 
         end if
         ! If the particle sticks don't move it!
         if (e_n.lt.10.0_WP*epsilon(1.0_WP)) then
            p%id=0
            p%vel=p%vel/vstick
         end if
      end block marshall_model
    end select
  end subroutine binary_collide

  !> Update particle volume fraction using our current particles
  subroutine update_VF(this)
    use mathtools, only: Pi
    implicit none
    class(lpt), intent(inout) :: this
    integer :: i
    real(WP) :: Vp
    ! Reset volume fraction
    this%VF=0.0_WP
    ! Transfer particle volume
    do i=1,this%np_
       ! Skip inactive particle
       if (this%p(i)%flag.eq.1.or.this%p(i)%id.eq.0) cycle
       ! Transfer particle volume
       Vp=Pi/6.0_WP*this%p(i)%d**3
       call this%cfg%set_scalar(Sp=Vp,pos=this%p(i)%pos,i0=this%p(i)%ind(1),j0=this%p(i)%ind(2),k0=this%p(i)%ind(3),S=this%VF,bc='n')
    end do
    this%VF=this%VF/this%cfg%vol
    ! Sum at boundaries
    call this%cfg%syncsum(this%VF)
    ! Apply volume filter
    call this%filter(this%VF)
  end subroutine update_VF


  !> Compute pseudo-turbulent kinetic energy and Reynolds stresses
  !> Mehrabadi et al. (2015) "Pseudo-turbulent gas-phase velocity 
  !> fluctuations in homogeneous gas–solid flow:
  !> fixed particle assemblies and freely evolving suspensions"
  subroutine get_ptke(this,dt,Ui,Vi,Wi,visc,rho,srcU,srcV,srcW)
    use mathtools, only: Pi
    use messager, only: die
    implicit none
    class(lpt), intent(inout) :: this
    real(WP), intent(inout) :: dt  !< Timestep size over which to advance
    real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:), intent(inout) :: Ui     !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
    real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:), intent(inout) :: Vi     !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
    real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:), intent(inout) :: Wi     !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
    real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:), intent(inout) :: rho    !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
    real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:), intent(inout) :: visc   !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
    real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:), intent(inout), optional :: srcU   !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
    real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:), intent(inout), optional :: srcV   !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
    real(WP), dimension(this%cfg%imino_:,this%cfg%jmino_:,this%cfg%kmino_:), intent(inout), optional :: srcW   !< Needs to be (imino_:imaxo_,jmino_:jmaxo_,kmino_:kmaxo_)
    real(WP), dimension(:,:,:), allocatable :: slip_x,slip_y,slip_z,Re
    real(WP), dimension(:,:,:,:), allocatable :: PTRS
    real(WP), dimension(:,:,:), allocatable :: FX,FY,FZ
    integer :: i,j,k
    real(WP) :: Vp,frho,fvisc,pVF,Rep,b_par,b_perp
    real(WP), dimension(3) :: fvel,slip
    real(WP), parameter :: a=0.523_WP,b=0.305_WP,c=0.144_WP,d=3.511_WP,e=1.801_WP,f=0.005_WP

    ! Rotation variables
    integer :: ind
    real(WP), parameter :: one_third=1.0_WP/3.0_WP
    real(WP) :: U1_dot,U2_dot,U3_dot,rhoK
    real(WP), dimension(3) :: U1,U2,U3
    real(WP), dimension(3,3) :: Q,temp,bij

    allocate(slip_x(this%cfg%imino_:this%cfg%imaxo_,this%cfg%jmino_:this%cfg%jmaxo_,this%cfg%kmino_:this%cfg%kmaxo_)); slip_x=0.0_WP
    allocate(slip_y(this%cfg%imino_:this%cfg%imaxo_,this%cfg%jmino_:this%cfg%jmaxo_,this%cfg%kmino_:this%cfg%kmaxo_)); slip_y=0.0_WP
    allocate(slip_z(this%cfg%imino_:this%cfg%imaxo_,this%cfg%jmino_:this%cfg%jmaxo_,this%cfg%kmino_:this%cfg%kmaxo_)); slip_z=0.0_WP
    allocate(Re(this%cfg%imino_:this%cfg%imaxo_,this%cfg%jmino_:this%cfg%jmaxo_,this%cfg%kmino_:this%cfg%kmaxo_)); Re=0.0_WP
    allocate(PTRS(1:6,this%cfg%imino_:this%cfg%imaxo_,this%cfg%jmino_:this%cfg%jmaxo_,this%cfg%kmino_:this%cfg%kmaxo_))

    ! Loop over all particles
    do i=1,this%np_
       ! Skip inactive particle
       if (this%p(i)%flag.eq.1.or.this%p(i)%id.eq.0) cycle

       ! Interpolate fluid quantities to particle location
       fvel(1)=this%cfg%get_scalar(pos=this%p(i)%pos,i0=this%p(i)%ind(1),j0=this%p(i)%ind(2),k0=this%p(i)%ind(3),S=Ui,bc='n')
       fvel(2)=this%cfg%get_scalar(pos=this%p(i)%pos,i0=this%p(i)%ind(1),j0=this%p(i)%ind(2),k0=this%p(i)%ind(3),S=Vi,bc='n')
       fvel(3)=this%cfg%get_scalar(pos=this%p(i)%pos,i0=this%p(i)%ind(1),j0=this%p(i)%ind(2),k0=this%p(i)%ind(3),S=Wi,bc='n')
       fvisc=this%cfg%get_scalar(pos=this%p(i)%pos,i0=this%p(i)%ind(1),j0=this%p(i)%ind(2),k0=this%p(i)%ind(3),S=visc,bc='n')
       fvisc=fvisc+epsilon(1.0_WP)
       frho=this%cfg%get_scalar(pos=this%p(i)%pos,i0=this%p(i)%ind(1),j0=this%p(i)%ind(2),k0=this%p(i)%ind(3),S=rho,bc='n')
       pVF=this%cfg%get_scalar(pos=this%p(i)%pos,i0=this%p(i)%ind(1),j0=this%p(i)%ind(2),k0=this%p(i)%ind(3),S=this%VF,bc='n')
       pVF=pVF+epsilon(1.0_WP)

       ! Compute particle slip and Reynolds number
       slip=this%p(i)%vel-fvel
       Rep=(1.0_WP-pVF)*frho*norm2(slip)*this%p(i)%d/fvisc

       ! Transfer to the grid
       Vp=Pi/6.0_WP*this%p(i)%d**3
       call this%cfg%set_scalar(Sp=Vp*slip(1)/pVF,pos=this%p(i)%pos,i0=this%p(i)%ind(1),j0=this%p(i)%ind(2),k0=this%p(i)%ind(3),S=slip_x,bc='n')
       call this%cfg%set_scalar(Sp=Vp*slip(2)/pVF,pos=this%p(i)%pos,i0=this%p(i)%ind(1),j0=this%p(i)%ind(2),k0=this%p(i)%ind(3),S=slip_y,bc='n')
       call this%cfg%set_scalar(Sp=Vp*slip(3)/pVF,pos=this%p(i)%pos,i0=this%p(i)%ind(1),j0=this%p(i)%ind(2),k0=this%p(i)%ind(3),S=slip_z,bc='n')
       call this%cfg%set_scalar(Sp=Vp*Rep/pVF    ,pos=this%p(i)%pos,i0=this%p(i)%ind(1),j0=this%p(i)%ind(2),k0=this%p(i)%ind(3),S=Re    ,bc='n')
    end do
    slip_x=slip_x/this%cfg%vol
    slip_y=slip_y/this%cfg%vol
    slip_z=slip_z/this%cfg%vol
    Re=Re/this%cfg%vol
    ! Sum at boundaries
    call this%cfg%syncsum(slip_x)
    call this%cfg%syncsum(slip_y)
    call this%cfg%syncsum(slip_z)
    call this%cfg%syncsum(Re)
    ! Apply volume filter
    call this%filter(slip_x)
    call this%filter(slip_y)
    call this%filter(slip_z)
    call this%filter(Re)

    PTRS=0.0_WP
    do k=this%cfg%kmino_,this%cfg%kmaxo_
       do j=this%cfg%jmino_,this%cfg%jmaxo_
          do i=this%cfg%imino_,this%cfg%imaxo_
             ! Get Eulerian particle data (remove volume fraction)
             slip(1)=slip_x(i,j,k)
             slip(2)=slip_y(i,j,k)
             slip(3)=slip_z(i,j,k)
             Rep=Re(i,j,k)
             pVF=this%VF(i,j,k)

             ! Compute PTKE
             this%ptke(i,j,k) = 0.5_WP*sum(slip**2)*(2.0_WP*pVF + 2.5_WP*pVF*(1.0_WP-pVF)**3*exp(-pVF*sqrt(Rep)))
             
             !  Assume isotropic in 2D
             if (this%cfg%nx.eq.1) then
                bij = 0.0_WP
                bij(2,2) = 0.5_WP
                bij(3,3) = 0.5_WP
             else if (this%cfg%ny.eq.1) then
                bij = 0.0_WP
                bij(1,1) = 0.5_WP
                bij(3,3) = 0.5_WP
             else if (this%cfg%nz.eq.1) then
                bij = 0.0_WP
                bij(1,1) = 0.5_WP
                bij(2,2) = 0.5_WP
             else
                ! Apply rotation in 3D
                b_par  = a/(1.0_WP+b*exp(-c*Rep))*exp(-d*pVF/(1.0_WP+e*exp(-f*Rep)))
                b_perp = -0.5_WP*b_par

                ! Add trace
                b_par  = b_par  + one_third
                b_perp = b_perp + one_third

                ! Compute the reference axes
                U1 = slip
                U1_dot = dot_product(U1,U1)+epsilon(1.0_WP)

                ! Generate an orthonormal set based on max slip component
                ind = maxloc(abs(U1),dim=1)
                select case (ind)
                case(1)
                   ! Max slip in x-direction
                   U2     = -(U1(2)/U1_dot)*U1
                   U2(2)  = 1.0_WP + U2(2)
                   U2_dot = dot_product(U2,U2)+epsilon(1.0_WP)
                case(2)
                   ! Max slip in y-direction
                   U2     = -(U1(1)/U1_dot)*U1
                   U2(1)  = 1.0_WP + U2(1)
                   U2_dot = dot_product(U2,U2)+epsilon(1.0_WP)
                case(3)
                   ! Max slip in z-direction
                   U2     = -(U1(1)/U1_dot)*U1
                   U2(1)  = 1.0_WP + U2(1)
                   U2_dot = dot_product(U2,U2)+epsilon(1.0_WP)                
                end select

                ! U3 right-hand coordinate system (cross product)
                U3(1) = U1(2)*U2(3) - U1(3)*U2(2)
                U3(2) = U1(3)*U2(1) - U1(1)*U2(3)
                U3(3) = U1(1)*U2(2) - U1(2)*U2(1)
                U3_dot = dot_product(U3,U3)+epsilon(1.0_WP)

                ! Normalize basis vectors
                U1 = U1/sqrt(U1_dot)
                U2 = U2/sqrt(U2_dot)
                U3 = U3/sqrt(U3_dot)

                ! Construct rotation matrices
                Q(:,1) = U1
                Q(:,2) = U2
                Q(:,3) = U3

                ! Multiply Q by b^dag
                temp(1,1) = Q(1,1)*b_par
                temp(2,1) = Q(2,1)*b_par
                temp(3,1) = Q(3,1)*b_par

                temp(1,2) = Q(1,2)*b_perp
                temp(2,2) = Q(2,2)*b_perp
                temp(3,2) = Q(3,2)*b_perp

                temp(1,3) = Q(1,3)*b_perp
                temp(2,3) = Q(2,3)*b_perp
                temp(3,3) = Q(3,3)*b_perp

                ! Multiply Q*b^dag (temp) by Q^T  to get bij tensor
                bij(1,1) = temp(1,1)*Q(1,1) + temp(1,2)*Q(1,2) + temp(1,3)*Q(1,3)
                bij(1,2) = temp(1,1)*Q(2,1) + temp(1,2)*Q(2,2) + temp(1,3)*Q(2,3)
                bij(1,3) = temp(1,1)*Q(3,1) + temp(1,2)*Q(3,2) + temp(1,3)*Q(3,3)

                bij(2,1) = temp(2,1)*Q(1,1) + temp(2,2)*Q(1,2) + temp(2,3)*Q(1,3)
                bij(2,2) = temp(2,1)*Q(2,1) + temp(2,2)*Q(2,2) + temp(2,3)*Q(2,3)
                bij(2,3) = temp(2,1)*Q(3,1) + temp(2,2)*Q(3,2) + temp(2,3)*Q(3,3)

                bij(3,1) = temp(3,1)*Q(1,1) + temp(3,2)*Q(1,2) + temp(3,3)*Q(1,3)
                bij(3,2) = temp(3,1)*Q(2,1) + temp(3,2)*Q(2,2) + temp(3,3)*Q(2,3)
                bij(3,3) = temp(3,1)*Q(3,1) + temp(3,2)*Q(3,2) + temp(3,3)*Q(3,3)

             end if

             ! Store the Reynolds stress
             rhoK=(1.0_WP-pVF)*rho(i,j,k)*this%ptke(i,j,k)
             PTRS(1,i,j,k) = 2.0_WP*rhoK*bij(1,1)
             PTRS(2,i,j,k) = 2.0_WP*rhoK*bij(2,2)
             PTRS(3,i,j,k) = 2.0_WP*rhoK*bij(3,3)
             PTRS(4,i,j,k) = 2.0_WP*rhoK*bij(1,2)
             PTRS(5,i,j,k) = 2.0_WP*rhoK*bij(2,3)
             PTRS(6,i,j,k) = 2.0_WP*rhoK*bij(1,3)
          end do
       end do
    end do

    ! Return source terms
    if (present(srcU)) then
       allocate(FX(this%cfg%imino_:this%cfg%imaxo_,this%cfg%jmino_:this%cfg%jmaxo_,this%cfg%kmino_:this%cfg%kmaxo_))
       allocate(FY(this%cfg%imino_:this%cfg%imaxo_,this%cfg%jmino_:this%cfg%jmaxo_,this%cfg%kmino_:this%cfg%kmaxo_))
       allocate(FZ(this%cfg%imino_:this%cfg%imaxo_,this%cfg%jmino_:this%cfg%jmaxo_,this%cfg%kmino_:this%cfg%kmaxo_))
       ! Interpolate PTRS to cell face
       do k=this%cfg%kmin_,this%cfg%kmax_+1
          do j=this%cfg%jmin_,this%cfg%jmax_+1
             do i=this%cfg%imin_,this%cfg%imax_+1
                FX(i,j,k)=sum(this%itpr_x(:,i,j,k)*PTRS(1,i-1:i,j,k))
                FY(i,j,k)=sum(this%itpr_y(:,i,j,k)*PTRS(4,i,j-1:j,k))
                FZ(i,j,k)=sum(this%itpr_z(:,i,j,k)*PTRS(6,i,j,k-1:k))
             end do
          end do
       end do
       ! Take divergence
       do k=this%cfg%kmin_,this%cfg%kmax_
          do j=this%cfg%jmin_,this%cfg%jmax_
             do i=this%cfg%imin_,this%cfg%imax_
                srcU(i,j,k)=-dt*(sum(this%div_x(:,i,j,k)*FX(i:i+1,j,k))+sum(this%div_y(:,i,j,k)*FY(i,j:j+1,k))+sum(this%div_z(:,i,j,k)*FZ(i,j,k:k+1)))
             end do
          end do
       end do
       call this%cfg%sync(srcU)
       deallocate(FX,FY,FZ)
    end if
    if (present(srcV)) then
       allocate(FX(this%cfg%imino_:this%cfg%imaxo_,this%cfg%jmino_:this%cfg%jmaxo_,this%cfg%kmino_:this%cfg%kmaxo_))
       allocate(FY(this%cfg%imino_:this%cfg%imaxo_,this%cfg%jmino_:this%cfg%jmaxo_,this%cfg%kmino_:this%cfg%kmaxo_))
       allocate(FZ(this%cfg%imino_:this%cfg%imaxo_,this%cfg%jmino_:this%cfg%jmaxo_,this%cfg%kmino_:this%cfg%kmaxo_))
       ! Interpolate PTRS to cell face
       do k=this%cfg%kmin_,this%cfg%kmax_+1
          do j=this%cfg%jmin_,this%cfg%jmax_+1
             do i=this%cfg%imin_,this%cfg%imax_+1
                FX(i,j,k)=sum(this%itpr_x(:,i,j,k)*PTRS(4,i-1:i,j,k))
                FY(i,j,k)=sum(this%itpr_y(:,i,j,k)*PTRS(2,i,j-1:j,k))
                FZ(i,j,k)=sum(this%itpr_z(:,i,j,k)*PTRS(5,i,j,k-1:k))
             end do
          end do
       end do
       ! Take divergence
       do k=this%cfg%kmin_,this%cfg%kmax_
          do j=this%cfg%jmin_,this%cfg%jmax_
             do i=this%cfg%imin_,this%cfg%imax_
                srcV(i,j,k)=-dt*(sum(this%div_x(:,i,j,k)*FX(i:i+1,j,k))+sum(this%div_y(:,i,j,k)*FY(i,j:j+1,k))+sum(this%div_z(:,i,j,k)*FZ(i,j,k:k+1)))
             end do
          end do
       end do
       call this%cfg%sync(srcV)
       deallocate(FX,FY,FZ)
    end if
    if (present(srcW)) then
       allocate(FX(this%cfg%imino_:this%cfg%imaxo_,this%cfg%jmino_:this%cfg%jmaxo_,this%cfg%kmino_:this%cfg%kmaxo_))
       allocate(FY(this%cfg%imino_:this%cfg%imaxo_,this%cfg%jmino_:this%cfg%jmaxo_,this%cfg%kmino_:this%cfg%kmaxo_))
       allocate(FZ(this%cfg%imino_:this%cfg%imaxo_,this%cfg%jmino_:this%cfg%jmaxo_,this%cfg%kmino_:this%cfg%kmaxo_))
       ! Interpolate PTRS to cell face
       do k=this%cfg%kmin_,this%cfg%kmax_+1
          do j=this%cfg%jmin_,this%cfg%jmax_+1
             do i=this%cfg%imin_,this%cfg%imax_+1
                FX(i,j,k)=sum(this%itpr_x(:,i,j,k)*PTRS(6,i-1:i,j,k))
                FY(i,j,k)=sum(this%itpr_y(:,i,j,k)*PTRS(5,i,j-1:j,k))
                FZ(i,j,k)=sum(this%itpr_z(:,i,j,k)*PTRS(3,i,j,k-1:k))
             end do
          end do
       end do
       ! Take divergence
       do k=this%cfg%kmin_,this%cfg%kmax_
          do j=this%cfg%jmin_,this%cfg%jmax_
             do i=this%cfg%imin_,this%cfg%imax_
                srcW(i,j,k)=-dt*(sum(this%div_x(:,i,j,k)*FX(i:i+1,j,k))+sum(this%div_y(:,i,j,k)*FY(i,j:j+1,k))+sum(this%div_z(:,i,j,k)*FZ(i,j,k:k+1)))
             end do
          end do
       end do
       call this%cfg%sync(srcW)
       deallocate(FX,FY,FZ)
    end if

    ! Clean up
    deallocate(slip_x,slip_y,slip_z,Re,PTRS)
  end subroutine get_ptke


  !> Laplacian filtering operation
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
       ! Solve the linear system
       call this%implicit%setup()
       this%implicit%rhs=A
       this%implicit%sol=0.0_WP
       call this%implicit%solve()
       A=this%implicit%sol
       call this%cfg%sync(A)
       
    else  !< Apply filter explicitly
       ! Allocate flux arrays
       allocate(FX(this%cfg%imino_:this%cfg%imaxo_,this%cfg%jmino_:this%cfg%jmaxo_,this%cfg%kmino_:this%cfg%kmaxo_))
       allocate(FY(this%cfg%imino_:this%cfg%imaxo_,this%cfg%jmino_:this%cfg%jmaxo_,this%cfg%kmino_:this%cfg%kmaxo_))
       allocate(FZ(this%cfg%imino_:this%cfg%imaxo_,this%cfg%jmino_:this%cfg%jmaxo_,this%cfg%kmino_:this%cfg%kmaxo_))
       nstep=ceiling(6.0_WP*filter_coeff/this%cfg%min_meshsize**2)
       filter_coeff=filter_coeff/real(nstep,WP)
       do n=1,nstep
          ! Diffusive flux of A
          do k=this%cfg%kmin_,this%cfg%kmax_+1
             do j=this%cfg%jmin_,this%cfg%jmax_+1
                do i=this%cfg%imin_,this%cfg%imax_+1
                   FX(i,j,k)=filter_coeff*sum(this%grd_x(:,i,j,k)*A(i-1:i,j,k))
                   FY(i,j,k)=filter_coeff*sum(this%grd_y(:,i,j,k)*A(i,j-1:j,k))
                   FZ(i,j,k)=filter_coeff*sum(this%grd_z(:,i,j,k)*A(i,j,k-1:k))
                end do
             end do
          end do
          ! Divergence of fluxes
          do k=this%cfg%kmin_,this%cfg%kmax_
             do j=this%cfg%jmin_,this%cfg%jmax_
                do i=this%cfg%imin_,this%cfg%imax_
                   A(i,j,k)=A(i,j,k)+sum(this%div_x(:,i,j,k)*FX(i:i+1,j,k))+sum(this%div_y(:,i,j,k)*FY(i,j:j+1,k))+sum(this%div_z(:,i,j,k)*FZ(i,j,k:k+1))
                end do
             end do
          end do
          ! Sync A
          call this%cfg%sync(A)
       end do
       ! Deallocate flux arrays
       deallocate(FX,FY,FZ)
    end if

  end subroutine filter


  !> Inject particles from a prescribed location with given mass flowrate
  !> Requires injection parameters to be set beforehand
  subroutine inject(this,dt,avoid_overlap)
    use mpi_f08
    use parallel, only: MPI_REAL_WP
    use mathtools, only: Pi
    implicit none
    class(lpt), intent(inout) :: this
    real(WP), intent(inout) :: dt                  !< Timestep size over which to advance
    logical, intent(in), optional :: avoid_overlap !< Option to avoid overlap during injection
    real(WP) :: inj_min(3),inj_max(3)              !< Min/max extents of injection
    real(WP) :: Mgoal,Madded,Mtmp,buf              !< Mass flow rate parameters
    real(WP), save :: previous_error=0.0_WP        !< Store mass left over from previous timestep
    integer(kind=8) :: maxid_,maxid                !< Keep track of maximum particle id
    integer :: i,j,np0_,np2,np_tmp,count,ierr
    integer, dimension(:), allocatable :: nrecv
    type(part), dimension(:), allocatable :: p2
    type(MPI_Status) :: status
    logical :: avoid_overlap_,overlap
    
    ! Initial number of particles
    np0_=this%np_
    this%np_new=0

    ! Get the particle mass that should be added to the system
    Mgoal  = this%mfr*dt+previous_error
    Madded = 0.0_WP

    ! Determine id to assign to particle
    maxid_=0
    do i=1,this%np_
       maxid_=max(maxid_,this%p(i)%id)
    end do
    call MPI_ALLREDUCE(maxid_,maxid,1,MPI_INTEGER8,MPI_MAX,this%cfg%comm,ierr)

    ! Communicate nearby particles to check for overlap
    avoid_overlap_=.false.
    if (present(avoid_overlap)) avoid_overlap_=avoid_overlap
    if (avoid_overlap_) then
       allocate(nrecv(this%cfg%nproc))
       count=0
       inj_min(1)=this%cfg%x(this%cfg%imino)
       inj_max(1)=this%inj_pos(1)+this%inj_dmax
       inj_min(2)=this%inj_pos(2)-0.5_WP*this%inj_D-this%inj_dmax
       inj_max(2)=this%inj_pos(2)+0.5_WP*this%inj_D+this%inj_dmax
       inj_min(3)=this%inj_pos(3)-0.5_WP*this%inj_D-this%inj_dmax
       inj_max(3)=this%inj_pos(3)+0.5_WP*this%inj_D+this%inj_dmax
       do i=1,this%np_
          if ( this%p(i)%pos(1).gt.inj_min(1).and.this%p(i)%pos(1).lt.inj_max(1) .and.&
               this%p(i)%pos(2).gt.inj_min(2).and.this%p(i)%pos(2).lt.inj_max(2) .and.&
               this%p(i)%pos(3).gt.inj_min(3).and.this%p(i)%pos(3).lt.inj_max(3)) count=count+1
       end do
       call MPI_GATHER(count,1,MPI_INTEGER,nrecv,1,MPI_INTEGER,0,this%cfg%comm,ierr)
       if (this%cfg%amRoot) then
          np2=sum(nrecv)
          allocate(p2(np2))
       else
          allocate(p2(count))
       end if
       count=0
       do i=1,this%np_
          if ( this%p(i)%pos(1).gt.inj_min(1).and.this%p(i)%pos(1).lt.inj_max(1) .and.&
               this%p(i)%pos(2).gt.inj_min(2).and.this%p(i)%pos(2).lt.inj_max(2) .and.&
               this%p(i)%pos(3).gt.inj_min(3).and.this%p(i)%pos(3).lt.inj_max(3)) then
             count=count+1
             p2(count)=this%p(i)
          end if
       end do
       if (this%cfg%amRoot) then
          do i=2,this%cfg%nproc
             if (nrecv(i).gt.0) then
                call MPI_recv(p2(sum(nrecv(1:i-1))+1:sum(nrecv(1:i))),nrecv(i),MPI_PART,i-1,0,this%cfg%comm,status,ierr)
             end if
          end do
       else
          if (count.gt.0) call MPI_send(p2,count,MPI_PART,0,0,this%cfg%comm,ierr)
       end if
       deallocate(nrecv)
    end if

    ! Add new particles until desired mass is achieved
    do while (Madded.lt.Mgoal)

       if (this%cfg%amRoot) then
          ! Initialize parameters
          Mtmp = 0.0_WP
          np_tmp = 0
          ! Loop while the added volume is not sufficient
          do while (Mtmp.lt.Mgoal-Madded)
             ! Increment counter
             np_tmp=np_tmp+1
             count = np0_+np_tmp
             ! Create space for new particle
             call this%resize(count)
             ! Generate a diameter
             this%p(count)%d=get_diameter()
             ! Set various parameters for the particle
             this%p(count)%id    =maxid+int(np_tmp,8)
             this%p(count)%dt    =0.0_WP
             this%p(count)%Acol  =0.0_WP
             this%p(count)%Tcol  =0.0_WP
             this%p(count)%angVel=0.0_WP
             ! Give a position at the injector to the particle
             this%p(count)%pos=get_position()
             overlap=.false.
             ! Check overlap with particles recently injected
             if (avoid_overlap_) then
                do j=1,np_tmp-1
                   if (norm2(this%p(count)%pos-this%p(j)%pos).lt.0.5_WP*(this%p(count)%d+this%p(j)%d)) overlap=.true.
                end do
                ! Check overlap with all other particles
                if (.not.overlap) then
                   do j=1,np2
                      if (norm2(this%p(count)%pos-p2(j)%pos).lt.0.5_WP*(this%p(count)%d+p2(j)%d)) overlap=.true.
                   end do
                end if
             end if

             if (overlap) then
                ! Try again
                np_tmp=np_tmp-1
             else
                ! Localize the particle
                this%p(count)%ind(1)=this%cfg%imin; this%p(count)%ind(2)=this%cfg%jmin; this%p(count)%ind(3)=this%cfg%kmin
                this%p(count)%ind=this%cfg%get_ijk_global(this%p(count)%pos,this%p(count)%ind)
                ! Give it a velocity
                this%p(count)%vel=this%inj_vel
                ! Make it an "official" particle
                this%p(count)%flag=0
                ! Update the added mass for the timestep
                Mtmp = Mtmp + this%rho*Pi/6.0_WP*this%p(count)%d**3
             end if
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
             buf = buf + this%rho*Pi/6.0_WP*this%p(i)%d**3
             ! Update the max particle id
             maxid = max(maxid,this%p(i)%id)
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
    previous_error = Mgoal-Madded

    ! Sum up injected particles
    call MPI_ALLREDUCE(this%np_new,i,1,MPI_INTEGER,MPI_SUM,this%cfg%comm,ierr); this%np_new=i

    if (allocated(p2)) deallocate(p2)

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
      use random, only: random_uniform
      use mathtools, only: twoPi
      implicit none
      real(WP), dimension(3) :: pos
      real(WP) :: rand,r,theta
      ! Set x position
      pos(1) = this%inj_pos(1)
      ! Set in y & z
      if (this%inj_D.gt.0.0_WP) then
         ! Random y & z position within a circular region
         if (this%cfg%nz.eq.1) then
            pos(2)=random_uniform(lo=this%inj_pos(2)-0.5_WP*this%inj_D,hi=this%inj_pos(3)+0.5_WP*this%inj_D)
            pos(3) = this%cfg%zm(this%cfg%kmin_)
         else
            rand=random_uniform(lo=0.0_WP,hi=1.0_WP)
            r=0.5_WP*this%inj_D*sqrt(rand) !< sqrt(rand) avoids accumulation near the center
            call random_number(rand)
            theta=random_uniform(lo=0.0_WP,hi=twoPi)
            pos(2) = this%inj_pos(2)+r*sin(theta)
            pos(3) = this%inj_pos(3)+r*cos(theta)
         end if
      else
         ! Random y & z position across domain width
         pos(2)=random_uniform(lo=this%cfg%y(this%cfg%jmin),hi=this%cfg%y(this%cfg%jmax+1))
         if (this%cfg%nz.eq.1) then
            pos(3) = this%cfg%zm(this%cfg%kmin_)
         else
            pos(3)=random_uniform(lo=this%cfg%z(this%cfg%kmin),hi=this%cfg%z(this%cfg%kmax+1))
         end if
      end if
      
    end function get_position

  end subroutine inject
  
  !> Calculate the CFL
  subroutine get_cfl(this,dt,cflc,cfl)
    use mpi_f08,  only: MPI_ALLREDUCE,MPI_MAX
    use parallel, only: MPI_REAL_WP
    implicit none
    class(lpt), intent(inout) :: this
    real(WP), intent(in)  :: dt
    real(WP), intent(out) :: cflc
    real(WP), optional :: cfl
    integer :: i,ierr
    real(WP) :: my_CFLp_x,my_CFLp_y,my_CFLp_z,my_CFL_col

    ! Set the CFLs to zero
    my_CFLp_x=0.0_WP; my_CFLp_y=0.0_WP; my_CFLp_z=0.0_WP; my_CFL_col=0.0_WP
    do i=1,this%np_
       my_CFLp_x=max(my_CFLp_x,abs(this%p(i)%vel(1))*this%cfg%dxi(this%p(i)%ind(1)))
       my_CFLp_y=max(my_CFLp_y,abs(this%p(i)%vel(2))*this%cfg%dyi(this%p(i)%ind(2)))
       my_CFLp_z=max(my_CFLp_z,abs(this%p(i)%vel(3))*this%cfg%dzi(this%p(i)%ind(3)))
       my_CFL_col=max(my_CFL_col,sqrt(sum(this%p(i)%vel**2))/this%p(i)%d)
    end do
    my_CFLp_x=my_CFLp_x*dt; my_CFLp_y=my_CFLp_y*dt; my_CFLp_z=my_CFLp_z*dt

    ! Get the parallel max
    call MPI_ALLREDUCE(my_CFLp_x,this%CFLp_x,1,MPI_REAL_WP,MPI_MAX,this%cfg%comm,ierr)
    call MPI_ALLREDUCE(my_CFLp_y,this%CFLp_y,1,MPI_REAL_WP,MPI_MAX,this%cfg%comm,ierr)
    call MPI_ALLREDUCE(my_CFLp_z,this%CFLp_z,1,MPI_REAL_WP,MPI_MAX,this%cfg%comm,ierr)

    ! Return the maximum convective CFL
    cflc=max(this%CFLp_x,this%CFLp_y,this%CFLp_z)

    ! Compute collision CFL
    my_CFL_col=10.0_WP*my_CFL_col*dt
    call MPI_ALLREDUCE(my_CFL_col,this%CFL_col,1,MPI_REAL_WP,MPI_MAX,this%cfg%comm,ierr)

    ! If asked for, also return the maximum overall CFL
    if (present(CFL)) cfl=max(cflc,this%CFL_col)
    
  end subroutine get_cfl


  !> Extract various monitoring data from particle field
  subroutine get_max(this)
    use mpi_f08,  only: MPI_ALLREDUCE,MPI_MAX,MPI_MIN,MPI_SUM
    use parallel, only: MPI_REAL_WP
    implicit none
    class(lpt), intent(inout) :: this
    real(WP) :: buf,safe_np
    integer, dimension(:), allocatable :: intbuf
    integer :: i,j,k,grp,ibuf,ierr

    allocate(intbuf(1:size(this%group_diameters))); intbuf=0

    ! Create safe np
    safe_np=real(max(this%np,1),WP)

    ! Reset near-wall counters
    this%dep_wall=this%on_wall
    this%near_wall=0
    this%on_wall=0

    ! Reset iteration
    this%maxsteps=0

    ! piameter and velocity min/max/mean
    this%dmin=huge(1.0_WP); this%dmax=-huge(1.0_WP); this%dmean=0.0_WP
    this%Umin=huge(1.0_WP); this%Umax=-huge(1.0_WP); this%Umean=0.0_WP
    this%Vmin=huge(1.0_WP); this%Vmax=-huge(1.0_WP); this%Vmean=0.0_WP
    this%Wmin=huge(1.0_WP); this%Wmax=-huge(1.0_WP); this%Wmean=0.0_WP
    this%minposy=huge(1.0_WP); this%maxposy=-huge(1.0_WP)
    do i=1,this%np_
       this%dmin=min(this%dmin,this%p(i)%d     ); this%dmax=max(this%dmax,this%p(i)%d     ); this%dmean=this%dmean+this%p(i)%d
       this%Umin=min(this%Umin,this%p(i)%vel(1)); this%Umax=max(this%Umax,this%p(i)%vel(1)); this%Umean=this%Umean+this%p(i)%vel(1)
       this%Vmin=min(this%Vmin,this%p(i)%vel(2)); this%Vmax=max(this%Vmax,this%p(i)%vel(2)); this%Vmean=this%Vmean+this%p(i)%vel(2)
       this%Wmin=min(this%Wmin,this%p(i)%vel(3)); this%Wmax=max(this%Wmax,this%p(i)%vel(3)); this%Wmean=this%Wmean+this%p(i)%vel(3)
       this%minposy=min(this%minposy,this%p(i)%pos(2))
       this%maxposy=max(this%maxposy,this%p(i)%pos(2))
       this%maxsteps=max(this%maxsteps,this%p(i)%substeps)
       ! Get the particle diameter group ID
       grp=1
       do j=1,size(this%group_diameters)
          if (abs(this%p(i)%d - this%group_diameters(j)).lt.epsilon(1.0_WP)) then
             grp=j
          end if
       end do
       ! Count up particles on/near wall according to their group ID
       if (this%p(i)%ind(2).lt.this%cfg%jmin+2.or.this%p(i)%ind(2).gt.this%cfg%jmax-2) this%near_wall(grp)=this%near_wall(grp)+1
       if (this%hard_sphere) then
         if (this%p(i)%id.eq.0) this%on_wall(grp)=this%on_wall(grp)+1
       else
         if (this%p(i)%colWall(YW).eq.1) this%on_wall(grp)=this%on_wall(grp)+1
       end if
    end do
    call MPI_ALLREDUCE(this%dmin ,buf,1,MPI_REAL_WP,MPI_MIN,this%cfg%comm,ierr); this%dmin =buf
    call MPI_ALLREDUCE(this%dmax ,buf,1,MPI_REAL_WP,MPI_MAX,this%cfg%comm,ierr); this%dmax =buf
    call MPI_ALLREDUCE(this%dmean,buf,1,MPI_REAL_WP,MPI_SUM,this%cfg%comm,ierr); this%dmean=buf/safe_np
    call MPI_ALLREDUCE(this%Umin ,buf,1,MPI_REAL_WP,MPI_MIN,this%cfg%comm,ierr); this%Umin =buf
    call MPI_ALLREDUCE(this%Umax ,buf,1,MPI_REAL_WP,MPI_MAX,this%cfg%comm,ierr); this%Umax =buf
    call MPI_ALLREDUCE(this%Umean,buf,1,MPI_REAL_WP,MPI_SUM,this%cfg%comm,ierr); this%Umean=buf/safe_np
    call MPI_ALLREDUCE(this%Vmin ,buf,1,MPI_REAL_WP,MPI_MIN,this%cfg%comm,ierr); this%Vmin =buf
    call MPI_ALLREDUCE(this%Vmax ,buf,1,MPI_REAL_WP,MPI_MAX,this%cfg%comm,ierr); this%Vmax =buf
    call MPI_ALLREDUCE(this%Vmean,buf,1,MPI_REAL_WP,MPI_SUM,this%cfg%comm,ierr); this%Vmean=buf/safe_np
    call MPI_ALLREDUCE(this%Wmin ,buf,1,MPI_REAL_WP,MPI_MIN,this%cfg%comm,ierr); this%Wmin =buf
    call MPI_ALLREDUCE(this%Wmax ,buf,1,MPI_REAL_WP,MPI_MAX,this%cfg%comm,ierr); this%Wmax =buf
    call MPI_ALLREDUCE(this%Wmean,buf,1,MPI_REAL_WP,MPI_SUM,this%cfg%comm,ierr); this%Wmean=buf/safe_np
    call MPI_ALLREDUCE(this%maxposy ,buf,1,MPI_REAL_WP,MPI_MAX,this%cfg%comm,ierr); this%maxposy =buf
    call MPI_ALLREDUCE(this%minposy ,buf,1,MPI_REAL_WP,MPI_MIN,this%cfg%comm,ierr); this%minposy =buf
    call MPI_ALLREDUCE(this%near_wall,intbuf,size(this%group_diameters),MPI_INTEGER,MPI_SUM,this%cfg%comm,ierr); this%near_wall=intbuf
    call MPI_ALLREDUCE(this%on_wall  ,intbuf,size(this%group_diameters),MPI_INTEGER,MPI_SUM,this%cfg%comm,ierr); this%on_wall  =intbuf
    call MPI_ALLREDUCE(this%maxsteps,ibuf,1,MPI_INTEGER,MPI_MAX,this%cfg%comm,ierr); this%maxsteps=ibuf 
    ! Get the number of newly deposited particles 
    this%dep_wall=this%on_wall-this%dep_wall

    ! Diameter and velocity variance
    this%dvar=0.0_WP
    this%Uvar=0.0_WP
    this%Vvar=0.0_WP
    this%Wvar=0.0_WP
    do i=1,this%np_
       this%dvar=this%dvar+(this%p(i)%d     -this%dmean)**2.0_WP
       this%Uvar=this%Uvar+(this%p(i)%vel(1)-this%Umean)**2.0_WP
       this%Vvar=this%Vvar+(this%p(i)%vel(2)-this%Vmean)**2.0_WP
       this%Wvar=this%Wvar+(this%p(i)%vel(3)-this%Wmean)**2.0_WP
    end do
    call MPI_ALLREDUCE(this%dvar,buf,1,MPI_REAL_WP,MPI_SUM,this%cfg%comm,ierr); this%dvar=buf/safe_np
    call MPI_ALLREDUCE(this%Uvar,buf,1,MPI_REAL_WP,MPI_SUM,this%cfg%comm,ierr); this%Uvar=buf/safe_np
    call MPI_ALLREDUCE(this%Vvar,buf,1,MPI_REAL_WP,MPI_SUM,this%cfg%comm,ierr); this%Vvar=buf/safe_np
    call MPI_ALLREDUCE(this%Wvar,buf,1,MPI_REAL_WP,MPI_SUM,this%cfg%comm,ierr); this%Wvar=buf/safe_np

    ! Get mean, max, and min volume fraction
    this%VFmean=0.0_WP
    this%VFmax =-huge(1.0_WP)
    this%VFmin =+huge(1.0_WP)
    do k=this%cfg%kmin_,this%cfg%kmax_
       do j=this%cfg%jmin_,this%cfg%jmax_
          do i=this%cfg%imin_,this%cfg%imax_
             this%VFmean=this%VFmean+this%cfg%VF(i,j,k)*this%cfg%vol(i,j,k)*this%VF(i,j,k)
             this%VFmax =max(this%VFmax,this%VF(i,j,k))
             this%VFmin =min(this%VFmin,this%VF(i,j,k))
          end do
       end do
    end do
    call MPI_ALLREDUCE(this%VFmean,buf,1,MPI_REAL_WP,MPI_SUM,this%cfg%comm,ierr); this%VFmean=buf/this%cfg%fluid_vol
    call MPI_ALLREDUCE(this%VFmax ,buf,1,MPI_REAL_WP,MPI_MAX,this%cfg%comm,ierr); this%VFmax =buf
    call MPI_ALLREDUCE(this%VFmin ,buf,1,MPI_REAL_WP,MPI_MIN,this%cfg%comm,ierr); this%VFmin =buf

    ! Get volume fraction variance
    this%VFvar=0.0_WP
    do k=this%cfg%kmin_,this%cfg%kmax_
       do j=this%cfg%jmin_,this%cfg%jmax_
          do i=this%cfg%imin_,this%cfg%imax_
             this%VFvar=this%VFvar+this%cfg%VF(i,j,k)*this%cfg%vol(i,j,k)*(this%VF(i,j,k)-this%VFmean)**2
          end do
       end do
    end do
    call MPI_ALLREDUCE(this%VFvar,buf,1,MPI_REAL_WP,MPI_SUM,this%cfg%comm,ierr); this%VFvar=buf/this%cfg%fluid_vol

    ! Clean up buffers
    deallocate(intbuf)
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


  !> Creation of the MPI datatype for particle
  subroutine prepare_mpi_part()
    use mpi_f08
    use messager, only: die
    implicit none
    integer(MPI_ADDRESS_KIND), dimension(part_nblock) :: disp
    integer(MPI_ADDRESS_KIND) :: lb,extent
    type(MPI_Datatype) :: MPI_PART_TMP
    integer :: i,mysize,ierr
    ! Prepare the displacement array
    disp(1)=0
    do i=2,part_nblock
       call MPI_Type_size(part_tblock(i-1),mysize,ierr)
       disp(i)=disp(i-1)+int(mysize,MPI_ADDRESS_KIND)*int(part_lblock(i-1),MPI_ADDRESS_KIND)
    end do
    ! Create and commit the new type
    call MPI_Type_create_struct(part_nblock,part_lblock,disp,part_tblock,MPI_PART_TMP,ierr)
    call MPI_Type_get_extent(MPI_PART_TMP,lb,extent,ierr)
    call MPI_Type_create_resized(MPI_PART_TMP,lb,extent,MPI_PART,ierr)
    call MPI_Type_commit(MPI_PART,ierr)
    ! If a problem was encountered, say it
    if (ierr.ne.0) call die('[lpt prepare_mpi_part] MPI Particle type creation failed')
    ! Get the size of this type
    call MPI_type_size(MPI_PART,MPI_PART_SIZE,ierr)
  end subroutine prepare_mpi_part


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


   !> Share particles across processor boundaries
   subroutine share(this,nover)
      use mpi_f08
      use messager, only: warn,die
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
            call warn('[lpt_class share] Specified overlap is larger than that of cfg - reducing no')
            no=this%cfg%no
         else if (no.le.0) then
            call die('[lpt_class share] Specified overlap cannot be less or equal to zero')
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


  !> Parallel read particles to file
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
    integer :: i,j,ierr,npadd,psize,nchunk,cnt
    integer, dimension(:,:), allocatable :: ppp

    ! First open the file in parallel
    call MPI_FILE_OPEN(this%cfg%comm,trim(filename),MPI_MODE_RDONLY,info_mpiio,ifile,ierr)
    if (ierr.ne.0) call die('[lpt read] Problem encountered while reading data file: '//trim(filename))

    ! Read file header first
    call MPI_FILE_READ_ALL(ifile,npadd,1,MPI_INTEGER,status,ierr)
    call MPI_FILE_READ_ALL(ifile,psize,1,MPI_INTEGER,status,ierr)

    ! Remember current position
    call MPI_FILE_GET_POSITION(ifile,header_offset,ierr)

    ! Check compatibility of particle type
    if (psize.ne.MPI_PART_SIZE) call die('[lpt read] Particle type unreadable')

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
       ! Find offset
       offset=header_offset+int(MPI_PART_SIZE,MPI_OFFSET_KIND)*int(sum(ppp(1:this%cfg%rank,:))+sum(ppp(this%cfg%rank+1,1:j-1)),MPI_OFFSET_KIND)
       ! Resize particle array
       call this%resize(this%np_+ppp(this%cfg%rank+1,j))
       ! Read this file
       call MPI_FILE_READ_AT(ifile,offset,this%p(this%np_+1:this%np_+ppp(this%cfg%rank+1,j)),ppp(this%cfg%rank+1,j),MPI_PART,status,ierr)
       ! Most general case: relocate every droplet
       do i=this%np_+1,this%np_+ppp(this%cfg%rank+1,j)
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

  end subroutine read


end module lpt_class
