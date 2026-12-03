!> Various definitions and tools for running an NGA2 simulation
module simulation
   use precision,         only: WP
   use geometry,          only: cfg
   use fft2d_class,       only: fft2d
   use ddadi_class,       only: ddadi
   use incomp_class,      only: incomp
   use lpt_class,         only: lpt
   use datafile_class,    only: datafile
   use timetracker_class, only: timetracker
   use ensight_class,     only: ensight
   use partmesh_class,    only: partmesh
   use event_class,       only: event
   use monitor_class,     only: monitor
   implicit none
   private

   !> Single-phase incompressible flow solver and corresponding time tracker
   type(incomp),      public :: fs
   type(timetracker), public :: time
   type(fft2d),       public :: ps
   type(ddadi),       public :: vs
   type(lpt),         public :: lp
   type(datafile),    public :: df

   !> Ensight postprocessing
   type(partmesh) :: pmesh
   type(ensight)  :: ens_out
   type(event)    :: ens_evt

   !> Simulation monitor file
   type(monitor) :: mfile,cflfile,forcefile,lptfile,statfile,timefile

   public :: simulation_init,simulation_run,simulation_final

   !> Private work arrays
   real(WP), dimension(:,:,:), allocatable :: resU,resV,resW
   real(WP), dimension(:,:,:), allocatable :: Ui,Vi,Wi
   real(WP), dimension(:,:,:), allocatable :: S_
   real(WP), dimension(:,:,:,:), allocatable :: SR,vort
   real(WP), dimension(:,:,:,:,:), allocatable :: gradu
   
   !> Fluid statistics
   real(WP), dimension(:), allocatable :: vol,vol_
   real(WP), dimension(:), allocatable :: Uavg,Uavg_,U2,U2_
   real(WP), dimension(:), allocatable :: Vavg,Vavg_,V2,V2_
   real(WP), dimension(:), allocatable :: Wavg,Wavg_,W2,W2_

   !> Particle statistics
   real(WP), dimension(:)  , allocatable :: N_avg,N_inst
   real(WP), dimension(:,:), allocatable :: c,c_,c_inst,c_inst_
   real(WP), dimension(:,:), allocatable :: pUavg,pVavg,pWavg,pU2,pV2,pW2
   real(WP), dimension(:,:), allocatable :: pUavg_,pVavg_,pWavg_,pU2_,pV2_,pW2_
   real(WP), dimension(:,:), allocatable :: counter, counter_
   
   !> Fluid viscosity and temperature
   real(WP) :: visc
   real(WP) :: temp

   !> Channel forcing
   real(WP) :: Ubulk,Wbulk
   real(WP) :: meanU,meanW

   !> Event for post-processing
   type(event) :: ppevt

   !> Misc
   logical :: restarted
   type(event) :: save_evt

   !> Particles
   integer  :: ngroups,np_per_group,np

   !> Timers
   type :: timer
      real(WP) :: time
      real(WP) :: percent
   end type timer
   type(timer) :: walltime_total, walltime_lp, walltime_fs, walltime_ps

contains

   !> Specialized subroutine that outputs particle concentration statistics
   subroutine postproc_particles()
      use string,    only: str_medium,str_long
      use mpi_f08,   only: MPI_ALLREDUCE,MPI_SUM
      use parallel,  only: MPI_REAL_WP
      use mathtools, only: PI
      implicit none
      integer :: iunit,ierr,i,j,k,grp
      character(len=str_long) :: grp_name,filename,timestamp


      do grp=1,ngroups
         c_inst=0.0_WP; c_inst_=0.0_WP

         ! Get expected density
         do i=1,fs%cfg%ny
            N_avg(i) = N_avg(i) + np_per_group * fs%cfg%dy(i) / fs%cfg%yL * time%dt
            N_inst(i) = np_per_group * fs%cfg%dy(i) / fs%cfg%yL * time%dt
         end do

         ! Accumulate particles
         do i=1,lp%np_
            if (abs(lp%p(i)%d-lp%group_diameters(grp)).gt.epsilon(1.0_WP)) cycle
            k=lp%p(i)%ind(2)
            if (k.lt.1.or.k.gt.192) print *, lp%p(i)%vel
            if (k.lt.1.or.k.gt.192) print *, lp%p(i)%pos
            c_inst_(grp,k)  = c_inst_(grp,k) + time%dt
            c_(grp,k)       = c_(grp,k) + time%dt
            counter_(grp,k) = counter_(grp,k) + time%dt
            pUavg_(grp,k)   = pUavg_(grp,k) + time%dt * lp%p(i)%vel(1)
            pVavg_(grp,k)   = pVavg_(grp,k) + time%dt * lp%p(i)%vel(2)
            pWavg_(grp,k)   = pWavg_(grp,k) + time%dt * lp%p(i)%vel(3)
            pU2_(grp,k)     = pU2_(grp,k)   + time%dt * lp%p(i)%vel(1)**2
            pV2_(grp,k)     = pV2_(grp,k)   + time%dt * lp%p(i)%vel(2)**2
            pW2_(grp,k)     = pW2_(grp,k)   + time%dt * lp%p(i)%vel(3)**2
         end do

         ! All-reduce the data
         call MPI_ALLREDUCE(c_inst_ ,c_inst ,fs%cfg%ny*ngroups,MPI_REAL_WP,MPI_SUM,fs%cfg%comm,ierr)
         call MPI_ALLREDUCE(c_      ,c      ,fs%cfg%ny*ngroups,MPI_REAL_WP,MPI_SUM,fs%cfg%comm,ierr)
         call MPI_ALLREDUCE(pUavg_  ,pUavg  ,fs%cfg%ny*ngroups,MPI_REAL_WP,MPI_SUM,fs%cfg%comm,ierr)
         call MPI_ALLREDUCE(pVavg_  ,pVavg  ,fs%cfg%ny*ngroups,MPI_REAL_WP,MPI_SUM,fs%cfg%comm,ierr)
         call MPI_ALLREDUCE(pWavg_  ,pWavg  ,fs%cfg%ny*ngroups,MPI_REAL_WP,MPI_SUM,fs%cfg%comm,ierr)
         call MPI_ALLREDUCE(pU2_    ,pU2    ,fs%cfg%ny*ngroups,MPI_REAL_WP,MPI_SUM,fs%cfg%comm,ierr)
         call MPI_ALLREDUCE(pV2_    ,pV2    ,fs%cfg%ny*ngroups,MPI_REAL_WP,MPI_SUM,fs%cfg%comm,ierr)
         call MPI_ALLREDUCE(pW2_    ,pW2    ,fs%cfg%ny*ngroups,MPI_REAL_WP,MPI_SUM,fs%cfg%comm,ierr)
         call MPI_ALLREDUCE(counter_,counter,fs%cfg%ny*ngroups,MPI_REAL_WP,MPI_SUM,fs%cfg%comm,ierr)

         do j=fs%cfg%jmin,fs%cfg%jmax
            if (counter(grp,j).gt.0.0_WP) then
               pUavg(grp,j)=pUavg(grp,j)/counter(grp,j)
               pVavg(grp,j)=pVavg(grp,j)/counter(grp,j)
               pWavg(grp,j)=pWavg(grp,j)/counter(grp,j)
               pU2(grp,j)  =pU2(grp,j)  /counter(grp,j)
               pV2(grp,j)  =pV2(grp,j)  /counter(grp,j)
               pW2(grp,j)  =pW2(grp,j)  /counter(grp,j)
            else
               pUavg(grp,j)=0.0_WP
               pVavg(grp,j)=0.0_WP
               pWavg(grp,j)=0.0_WP
               pU2(grp,j)  =0.0_WP
               pV2(grp,j)  =0.0_WP
               pW2(grp,j)  =0.0_WP
            end if
            if (N_avg(j).gt.0.0_WP) then
               c(grp,j) = c(grp,j) / N_avg(j)
            else
               c(grp,j) = 1.0_WP
            end if
            if (N_inst(j).gt.0.0_WP) then
               c_inst(grp,j) = c_inst(grp,j) / N_inst(j)
            else
               c_inst(grp,j) = 1.0_WP
            end if
            
         end do
         
         ! If root, print it out
         if (fs%cfg%amRoot.and.ppevt%occurs()) then
            filename='./outs/ConcentrationGroup_'
            write(grp_name, '(A,I0,A)') trim(filename), grp, '_'  
            write(timestamp,'(es12.5)') time%t
            open(newunit=iunit,file=trim(adjustl(grp_name))//trim(adjustl(timestamp)),form='formatted',status='replace',access='stream',iostat=ierr)
            write(iunit,'(a12,3x,a12,3x,a12,3x,a12,3x,a12,3x,a12,3x,a12,3x,a12,3x,a12)') 'Height','c','c_inst','U','V','W','UU','VV','WW'
            do j=fs%cfg%jmin,fs%cfg%jmax
               write(iunit,'(es12.5,3x,es12.5,3x,es12.5,3x,es12.5,3x,es12.5,3x,es12.5,3x,es12.5,3x,es12.5,3x,es12.5)') & 
                  & fs%cfg%ym(j),c(grp,j),c_inst(grp,j),pUavg(grp,j),pVavg(grp,j),pWavg(grp,j),pU2(grp,j)-pUavg(grp,j)**2,pV2(grp,j)-pVavg(grp,j)**2,pW2(grp,j)-pWavg(grp,j)**2
            end do
            close(iunit)
         end if

      end do
   end subroutine postproc_particles

   !> Specialized subroutine that outputs the velocity distribution
   subroutine postproc_vel()
      use string,    only: str_medium
      use mpi_f08,   only: MPI_ALLREDUCE,MPI_SUM
      use parallel,  only: MPI_REAL_WP
      implicit none
      integer :: iunit,ierr,i,j,k
      character(len=str_medium) :: filename,timestamp
      ! Integrate all data over x and z
      do k=fs%cfg%kmin_,fs%cfg%kmax_
         do j=fs%cfg%jmin_,fs%cfg%jmax_
            do i=fs%cfg%imin_,fs%cfg%imax_
               vol_(j) = vol_(j)+fs%cfg%vol(i,j,k)*time%dt

               Uavg_(j)=Uavg_(j)+fs%cfg%vol(i,j,k)*Ui(i,j,k)*time%dt
               Vavg_(j)=Vavg_(j)+fs%cfg%vol(i,j,k)*Vi(i,j,k)*time%dt
               Wavg_(j)=Wavg_(j)+fs%cfg%vol(i,j,k)*Wi(i,j,k)*time%dt

               U2_(j)=U2_(j)+fs%cfg%vol(i,j,k)*Ui(i,j,k)**2*time%dt
               V2_(j)=V2_(j)+fs%cfg%vol(i,j,k)*Vi(i,j,k)**2*time%dt
               W2_(j)=W2_(j)+fs%cfg%vol(i,j,k)*Wi(i,j,k)**2*time%dt
            end do
         end do
      end do
      ! All-reduce the data
      call MPI_ALLREDUCE( vol_, vol,fs%cfg%ny,MPI_REAL_WP,MPI_SUM,fs%cfg%comm,ierr)
      call MPI_ALLREDUCE(Uavg_,Uavg,fs%cfg%ny,MPI_REAL_WP,MPI_SUM,fs%cfg%comm,ierr)
      call MPI_ALLREDUCE(Vavg_,Vavg,fs%cfg%ny,MPI_REAL_WP,MPI_SUM,fs%cfg%comm,ierr)
      call MPI_ALLREDUCE(Wavg_,Wavg,fs%cfg%ny,MPI_REAL_WP,MPI_SUM,fs%cfg%comm,ierr)
      call MPI_ALLREDUCE(U2_,U2,fs%cfg%ny,MPI_REAL_WP,MPI_SUM,fs%cfg%comm,ierr)
      call MPI_ALLREDUCE(V2_,V2,fs%cfg%ny,MPI_REAL_WP,MPI_SUM,fs%cfg%comm,ierr)
      call MPI_ALLREDUCE(W2_,W2,fs%cfg%ny,MPI_REAL_WP,MPI_SUM,fs%cfg%comm,ierr)
      do j=fs%cfg%jmin,fs%cfg%jmax
         if (vol(j).gt.0.0_WP) then
            U2(j)=U2(j)/vol(j)
            V2(j)=V2(j)/vol(j)
            W2(j)=W2(j)/vol(j)
            Uavg(j)=Uavg(j)/vol(j)
            Vavg(j)=Vavg(j)/vol(j)
            Wavg(j)=Wavg(j)/vol(j)
         else
            Uavg(j)=0.0_WP
            Vavg(j)=0.0_WP
            Wavg(j)=0.0_WP
            U2(j)=0.0_WP
            V2(j)=0.0_WP
            W2(j)=0.0_WP
         end if
      end do
      ! If root, print it out
      if (fs%cfg%amRoot.and.ppevt%occurs()) then
         call execute_command_line('mkdir -p outs')
         filename='./outs/Uavg_'
         write(timestamp,'(es12.5)') time%t
         open(newunit=iunit,file=trim(adjustl(filename))//trim(adjustl(timestamp)),form='formatted',status='replace',access='stream',iostat=ierr)
         write(iunit,'(a12,3x,a12,3x,a12,3x,a12,3x,a12,3x,a12,3x,a12)') 'Height','Uavg','U2','Vavg','V2','Wavg','W2'
         do j=fs%cfg%jmin,fs%cfg%jmax
            write(iunit,'(es12.5,3x,es12.5,3x,es12.5,3x,es12.5,3x,es12.5,3x,es12.5,3x,es12.5)') fs%cfg%ym(j),Uavg(j),U2(j)-Uavg(j)**2,Vavg(j),V2(j)-Vavg(j)**2,Wavg(j),W2(j)-Wavg(j)**2
         end do
         close(iunit)
      end if
     end subroutine postproc_vel

   !> Initialization of problem solver
   subroutine simulation_init
      use param, only: param_read,param_getsize
      implicit none


      ! Allocate work arrays
      allocate_work_arrays: block
         allocate(resU(cfg%imino_:cfg%imaxo_,cfg%jmino_:cfg%jmaxo_,cfg%kmino_:cfg%kmaxo_))
         allocate(resV(cfg%imino_:cfg%imaxo_,cfg%jmino_:cfg%jmaxo_,cfg%kmino_:cfg%kmaxo_))
         allocate(resW(cfg%imino_:cfg%imaxo_,cfg%jmino_:cfg%jmaxo_,cfg%kmino_:cfg%kmaxo_))
         allocate(Ui  (cfg%imino_:cfg%imaxo_,cfg%jmino_:cfg%jmaxo_,cfg%kmino_:cfg%kmaxo_))
         allocate(Vi  (cfg%imino_:cfg%imaxo_,cfg%jmino_:cfg%jmaxo_,cfg%kmino_:cfg%kmaxo_))
         allocate(Wi  (cfg%imino_:cfg%imaxo_,cfg%jmino_:cfg%jmaxo_,cfg%kmino_:cfg%kmaxo_))
         allocate(SR(6,cfg%imino_:cfg%imaxo_,cfg%jmino_:cfg%jmaxo_,cfg%kmino_:cfg%kmaxo_))
         allocate(S_(  cfg%imino_:cfg%imaxo_,cfg%jmino_:cfg%jmaxo_,cfg%kmino_:cfg%kmaxo_))
         allocate(vort(3,cfg%imino_:cfg%imaxo_,cfg%jmino_:cfg%jmaxo_,cfg%kmino_:cfg%kmaxo_))
         ! Allocate postproc arrays
         allocate(Uavg (cfg%jmin:cfg%jmax)); Uavg =0.0_WP
         allocate(Uavg_(cfg%jmin:cfg%jmax)); Uavg_=0.0_WP
         allocate(U2   (cfg%jmin:cfg%jmax)); U2   =0.0_WP
         allocate(U2_  (cfg%jmin:cfg%jmax)); U2_  =0.0_WP
         allocate(Vavg (cfg%jmin:cfg%jmax)); Vavg =0.0_WP
         allocate(Vavg_(cfg%jmin:cfg%jmax)); Vavg_=0.0_WP
         allocate(V2   (cfg%jmin:cfg%jmax)); V2   =0.0_WP
         allocate(V2_  (cfg%jmin:cfg%jmax)); V2_  =0.0_WP
         allocate(Wavg (cfg%jmin:cfg%jmax)); Wavg =0.0_WP
         allocate(Wavg_(cfg%jmin:cfg%jmax)); Wavg_=0.0_WP
         allocate(W2   (cfg%jmin:cfg%jmax)); W2   =0.0_WP
         allocate(W2_  (cfg%jmin:cfg%jmax)); W2_  =0.0_WP
         allocate(vol_ (cfg%jmin:cfg%jmax)); vol_ =0.0_WP
         allocate(vol  (cfg%jmin:cfg%jmax)); vol  =0.0_WP
         allocate(gradu(3,3,cfg%imino_:cfg%imaxo_,cfg%jmino_:cfg%jmaxo_,cfg%kmino_:cfg%kmaxo_)); gradu=0.0_WP
      end block allocate_work_arrays


      ! Initialize time tracker with 2 subiterations
      initialize_timetracker: block
         time=timetracker(amRoot=cfg%amRoot)
         call param_read('Max timestep size',time%dtmax)
         call param_read('Max cfl number',time%cflmax)
         call param_read('Max time',time%tmax)
         time%dt=time%dtmax
         time%itmax=2
      end block initialize_timetracker

      ! Handle restart/saves here
      restart_and_save: block
        use string, only: str_medium
        character(len=str_medium) :: timestamp
        ! Create event for saving restart files
        save_evt=event(time,'Restart output')
        call param_read('Restart output period',save_evt%tper)
        ! Check if we are restarting
        call param_read(tag='Restart from',val=timestamp,short='r',default='')
        restarted=.false.; if (len_trim(timestamp).gt.0) restarted=.true.
        if (restarted) then
           ! If we are, read the name of the directory
           call param_read('Restart from',timestamp,'r')
           ! Read the datafile
           df=datafile(pg=cfg,fdata='restart/data_'//trim(adjustl(timestamp)))
        else
           ! If we are not restarting, we will still need a datafile for saving restart files
           df=datafile(pg=cfg,filename=trim(cfg%name),nval=2,nvar=4)
           df%valname(1)='t'
           df%valname(2)='dt'
           df%varname(1)='U'
           df%varname(2)='V'
           df%varname(3)='W'
           df%varname(4)='P'
        end if
      end block restart_and_save

      ! Revisit timetracker to adjust time and time step values if this is a restart
      update_timetracker: block
!!         if (restarted) then
!!            call df%pullval(name='t' ,val=time%t )
!!            call df%pullval(name='dt',val=time%dt)
!!            time%told=time%t-time%dt
!!         end if
      end block update_timetracker

      ! Init timers
      initialize_timer: block
         walltime_total%time=0.0_WP; walltime_total%percent=0.0_WP
         walltime_lp%time =0.0_WP; walltime_lp%percent =0.0_WP
         walltime_fs%time =0.0_WP; walltime_fs%percent =0.0_WP
         walltime_ps%time =0.0_WP; walltime_ps%percent =0.0_WP
      end block initialize_timer

      ! Create a single-phase flow solver without bconds
      create_and_initialize_flow_solver: block
        use incomp_class,   only: dirichlet, bcond
         use mathtools, only: twoPi
         use random, only: random_normal,random_uniform
         integer :: i,j,k,n
         real(WP) :: amp,vel
         real(WP), dimension(2) :: flucs
         type(bcond), pointer :: mybc
         ! Create flow solver
         fs=incomp(cfg=cfg,name='NS solver')
         ! Assign constant viscosity
         call param_read('Dynamic viscosity',visc); fs%visc=visc
         ! Get fluid temperature
         call param_read('Temperature [K]',temp)
         ! Assign constant density
         call param_read('Density',fs%rho)
         ! Configure pressure solver
         ps=fft2d(cfg=cfg,name='Pressure',nst=7)
         ! Configure implicit velocity solver
         vs=ddadi(cfg=cfg,name='Velocity',nst=7)
         ! Setup the solver
         call fs%setup(pressure_solver=ps,implicit_solver=vs)
         ! Initialize velocity based on specified bulk
         call param_read('Ubulk',Ubulk)
         call param_read('Wbulk',Wbulk)
         where (fs%umask.eq.0) fs%U=Ubulk
         where (fs%wmask.eq.0) fs%W=Wbulk
         meanU=Ubulk
         meanW=Wbulk
         ! To facilitate transition
         call param_read('Perturbation',amp)
         vel=sqrt(Ubulk**2+Wbulk**2)
         if (restarted) then
            call df%pullvar(name='U',var=fs%U)
            call df%pullvar(name='V',var=fs%V)
            call df%pullvar(name='W',var=fs%W)
            call df%pullvar(name='P',var=fs%P)
         else
            do k=fs%cfg%kmino_,fs%cfg%kmaxo_
               do j=fs%cfg%jmino_,fs%cfg%jmaxo_
                  do i=fs%cfg%imino_,fs%cfg%imaxo_
                     if (fs%umask(i,j,k).eq.0) fs%U(i,j,k)=fs%U(i,j,k)+amp*vel*cos(16.0_WP*twoPi*fs%cfg%zm(k)/fs%cfg%zL)
                     if (fs%wmask(i,j,k).eq.0) fs%W(i,j,k)=fs%W(i,j,k)+amp*vel*cos(16.0_WP*twoPi*fs%cfg%xm(i)/fs%cfg%xL)
                  end do
               end do
            end do
         end if
         ! Calculate cell-centered velocities and divergence
         call fs%interp_vel(Ui,Vi,Wi)
         call fs%get_div()
      end block create_and_initialize_flow_solver
      

      ! Initialize LPT solver
      initialize_lpt: block
         use string, only: str_medium
         use random, only: random_uniform, random_normal
         real(WP) :: dp, Eratio
         integer :: i,group
         character(len=str_medium) :: timestamp
         ! Create solver
         lp=lpt(cfg=cfg,name='LPT')
         ! Choose drag model
         call param_read('Drag model',lp%drag_model)
         ! Choose lift model
         call param_read('Lift model',lp%lift_model)
         ! Choose collision model
         call param_read('Collision model',lp%collision_model)
         ! Use hard sphere collisions?
         call param_read('Use hard sphere',lp%hard_sphere)
         ! Material properties
         call param_read('Particle density',lp%rho)
         call param_read('Friction coefficient',lp%mu_f)
         call param_read('Elastic modulus',lp%E)
         call param_read('Free surface energy',lp%gamma)
         call param_read('Yield strength',lp%sigma_y)
         call param_read('Poisson ratio',lp%nu)
         call param_read('Mod/Real elastic ratio',Eratio)
         lp%E=lp%E*Eratio
         lp%gammaT=lp%gamma
         lp%gamma=lp%gamma*Eratio**0.4_WP
         ! Compute shear modulus
         lp%Eshear=0.5_WP*lp%E/(1.0_WP + lp%nu)
         ! Parameters for Marshall (2018) model
         lp%Trelax=real(1E-07,WP)
         lp%Ca=real(1.5E-08,WP)
         lp%visc_f=visc
         ! Yield stress to contact pressure ratio
         lp%lambda=1.59_WP
         ! Get number of particle groups
         ngroups=param_getsize('Particle diameters')
         ! Allocate diameter array
         allocate(lp%group_diameters(1:ngroups))
         allocate(lp%near_wall(1:ngroups))
         allocate(lp%on_wall(1:ngroups))
         allocate(lp%dep_wall(1:ngroups))
         ! Get particle diameters
         call param_read('Particle diameters',lp%group_diameters)
         ! Get number of particles per group
         call param_read('Particles per group',np_per_group)
         ! Compute total number of particles
         np=ngroups*np_per_group
         ! No particles start on the wall
         lp%on_wall=0
         lp%near_wall=0
         lp%dep_wall=0
         if (restarted) then
            call param_read('Restart from',timestamp,'r')
            ! Read the part file
            call lp%read(filename='restart/part_'//trim(adjustl(timestamp)))
         else
            ! Initialize group index
            group=0
            ! Randomly distribute particles w/o checking for overlap
            if (lp%cfg%amRoot) then
               call lp%resize(np)
               do i=1,np
                  ! Give id
                  lp%p(i)%id=int(i,8)
                  ! Increment group counter
                  if (mod(i,np_per_group).eq.1) group=group+1
                  ! Get diameter
                  dp=lp%group_diameters(group)
                  ! Give zero ncol
                  lp%p(i)%id0=int(i,8)
                  lp%p(i)%substeps=0
                  lp%p(i)%colWall=0
                  lp%p(i)%colId=0
                  lp%p(i)%delta_t=0.0_WP
                  lp%p(i)%omega=0.0_WP
                  lp%p(i)%coltime=0.0_WP
                  ! Set the diameter
                  lp%p(i)%d=dp
                  ! Assign random position in the domain
                  lp%p(i)%pos=[random_uniform(lp%cfg%x(lp%cfg%imin),lp%cfg%x(lp%cfg%imax)),&
                  &            random_uniform(lp%cfg%y(lp%cfg%jmin),lp%cfg%y(lp%cfg%jmax)),&
                  &            random_uniform(lp%cfg%z(lp%cfg%kmin),lp%cfg%z(lp%cfg%kmax))]
                  lp%p(i)%vel=epsilon(1.0_WP)
                  ! Give zero rotation
                  lp%p(i)%angVel=0.0_WP
                  ! Give zero dt
                  lp%p(i)%dt=0.0_WP
                  ! Locate the particle on the mesh
                  lp%p(i)%ind=lp%cfg%get_ijk_global(lp%p(i)%pos,[lp%cfg%imin,lp%cfg%jmin,lp%cfg%kmin])
                  ! Activate the particle
                  lp%p(i)%flag=0
                  if (lp%p(i)%ind(2).lt.cfg%jmin+2.or.lp%p(i)%ind(2).gt.cfg%jmax-2) lp%near_wall=lp%near_wall+1
               end do
            end if
         end if
         ! Distribute particles
         call lp%sync()
      end block initialize_lpt
      
      allocate_stat_arrays: block
         ! Allocate concentration arrays
         allocate(N_avg  (1:cfg%ny)); N_avg =0.0_WP
         allocate(N_inst (1:cfg%ny)); N_inst=0.0_WP
         allocate(c      (ngroups,1:cfg%ny)); c      =0.0_WP
         allocate(c_     (ngroups,1:cfg%ny)); c_     =0.0_WP
         allocate(c_inst (ngroups,1:cfg%ny)); c_inst =0.0_WP
         allocate(c_inst_(ngroups,1:cfg%ny)); c_inst_=0.0_WP
         ! Allocate particle velocity stats
         allocate(pUavg (ngroups,1:cfg%ny)); pUavg =0.0_WP
         allocate(pVavg (ngroups,1:cfg%ny)); pVavg =0.0_WP
         allocate(pWavg (ngroups,1:cfg%ny)); pWavg =0.0_WP
         allocate(pUavg_(ngroups,1:cfg%ny)); pUavg_=0.0_WP
         allocate(pVavg_(ngroups,1:cfg%ny)); pVavg_=0.0_WP
         allocate(pWavg_(ngroups,1:cfg%ny)); pWavg_=0.0_WP
         allocate(pU2   (ngroups,1:cfg%ny)); pU2   =0.0_WP
         allocate(pV2   (ngroups,1:cfg%ny)); pV2   =0.0_WP
         allocate(pW2   (ngroups,1:cfg%ny)); pW2   =0.0_WP
         allocate(pU2_  (ngroups,1:cfg%ny)); pU2_  =0.0_WP
         allocate(pV2_  (ngroups,1:cfg%ny)); pV2_  =0.0_WP
         allocate(pW2_  (ngroups,1:cfg%ny)); pW2_  =0.0_WP
         allocate(counter (ngroups,1:cfg%ny)); counter =0.0_WP
         allocate(counter_(ngroups,1:cfg%ny)); counter_=0.0_WP
      end block allocate_stat_arrays

      ! Create partmesh object for Lagrangian particle output
      create_pmesh: block
         integer :: i
         pmesh=partmesh(nvar=4,nvec=3,name='lpt')
         pmesh%varname(1)="id"
         pmesh%varname(2)="id0"
         pmesh%varname(3)="dp"
         pmesh%varname(4)="coltime"
         pmesh%vecname(1)="vel"
         pmesh%vecname(2)="fld"
         pmesh%vecname(3)="ang"
         call lp%resize(np)
         call lp%update_partmesh(pmesh)
         do i = 1,lp%np_
            pmesh%var(1,i) = lp%p(i)%id
            pmesh%var(2,i) = lp%p(i)%id0
            pmesh%var(3,i) = lp%p(i)%d
            pmesh%var(4,i) = lp%p(i)%coltime
            pmesh%vec(:,1,i) = lp%p(i)%vel
            pmesh%vec(:,2,i) = lp%cfg%get_velocity(pos=lp%p(i)%pos,i0=lp%p(i)%ind(1),j0=lp%p(i)%ind(2),k0=lp%p(i)%ind(3),U=fs%U,V=fs%V,W=fs%W)
            pmesh%vec(:,3,i) = lp%p(i)%angVel 
         end do
      end block create_pmesh

      ! Add Ensight output
      create_ensight: block
         ! Create Ensight output from cfg
         ens_out=ensight(cfg=cfg,name='channel')
         ! Create event for Ensight output
         ens_evt=event(time=time,name='Ensight output')
         call param_read('Ensight output period',ens_evt%tper)
         ! Add variables to output
         call ens_out%add_vector('velocity',Ui,Vi,Wi)
         call ens_out%add_vector('velocityFluc',resU,resV,resW)
         call ens_out%add_particle('particles',pmesh)
         ! Output to ensight
         if (ens_evt%occurs()) call ens_out%write_data(time%t)
      end block create_ensight


      ! Create a monitor file
      create_monitor: block
         integer :: i
         character(len=20) :: col_name
         ! Prepare some info about fields
         call fs%get_cfl(time%dt,time%cfl)
         call fs%get_max()
         ! Create simulation monitor
         mfile=monitor(fs%cfg%amRoot,'simulation')
         call mfile%add_column(time%n,'Timestep number')
         call mfile%add_column(time%t,'Time')
         call mfile%add_column(time%dt,'Timestep size')
         call mfile%add_column(time%cfl,'Maximum CFL')
         call mfile%add_column(fs%Umax,'Umax')
         call mfile%add_column(fs%Vmax,'Vmax')
         call mfile%add_column(fs%Wmax,'Wmax')
         call mfile%add_column(fs%Pmax,'Pmax')
         call mfile%add_column(fs%divmax,'Maximum divergence')
         call mfile%add_column(fs%psolv%it,'Pressure iteration')
         call mfile%add_column(fs%psolv%rerr,'Pressure error')
         call mfile%write()
         ! Create CFL monitor
         cflfile=monitor(fs%cfg%amRoot,'cfl')
         call cflfile%add_column(time%n,'Timestep number')
         call cflfile%add_column(time%t,'Time')
         call cflfile%add_column(fs%CFLc_x,'Convective xCFL')
         call cflfile%add_column(fs%CFLc_y,'Convective yCFL')
         call cflfile%add_column(fs%CFLc_z,'Convective zCFL')
         call cflfile%add_column(fs%CFLv_x,'Viscous xCFL')
         call cflfile%add_column(fs%CFLv_y,'Viscous yCFL')
         call cflfile%add_column(fs%CFLv_z,'Viscous zCFL')
         call cflfile%write()
         ! Create forcing monitor
         forcefile=monitor(fs%cfg%amRoot,'forcing')
         call forcefile%add_column(time%n,'Timestep number')
         call forcefile%add_column(time%t,'Time')
         call forcefile%add_column(meanU,'Bulk U')
         call forcefile%add_column(meanW,'Bulk W')
         call forcefile%write()
         ! Create LPT monitor
         call lp%get_max()
         lptfile=monitor(amroot=lp%cfg%amRoot,name='lpt')
         call lptfile%add_column(time%n,'Timestep number')
         call lptfile%add_column(time%t,'Time')
         call lptfile%add_column(lp%np,'Particle number')
         call lptfile%add_column(lp%ncol,'Collisions')
         call lptfile%add_column(lp%minposy,'Particle Ymin')
         call lptfile%add_column(lp%maxposy,'Particle Ymax')
         call lptfile%add_column(lp%Umin,'Particle Umin')
         call lptfile%add_column(lp%Umax,'Particle Umax')
         call lptfile%add_column(lp%Vmin,'Particle Vmin')
         call lptfile%add_column(lp%Vmax,'Particle Vmax')
         call lptfile%add_column(lp%Wmin,'Particle Wmin')
         call lptfile%add_column(lp%Wmax,'Particle Wmax')
         call lptfile%add_column(lp%dmin,'Particle dmin')
         call lptfile%add_column(lp%dmax,'Particle dmax')
         call lptfile%write()
         ! Create stat monitor
         statfile=monitor(fs%cfg%amRoot,'stat')
         call statfile%add_column(time%n,'Timestep number')
         call statfile%add_column(time%t,'Time')
         call statfile%add_column(lp%maxsteps,'Max steps LPT')
         do i=1,ngroups
            write(col_name, '(A,I0)') 'On wall ', i  
            call statfile%add_column(lp%on_wall(i), trim(adjustl(col_name)))
            write(col_name, '(A,I0)') 'Dep wall ', i  
            call statfile%add_column(lp%dep_wall(i), trim(adjustl(col_name)))
            write(col_name, '(A,I0)') 'Near wall ', i  
            call statfile%add_column(lp%near_wall(i), trim(adjustl(col_name)))
         end do
         call statfile%write()
         ! Create time file
         timefile=monitor(fs%cfg%amRoot,'timers')
         call timefile%add_column(time%n,'Timestep number')
         call timefile%add_column(time%t,'Time')
         call timefile%add_column(walltime_total%time,    'Total [s]')
         call timefile%add_column(walltime_lp%time,    'LPT [s]')
         call timefile%add_column(walltime_lp%percent, 'LPT [%]')
         call timefile%add_column(walltime_fs%time,    'Flow [s]')
         call timefile%add_column(walltime_fs%percent, 'Flow [%]')
         call timefile%add_column(walltime_ps%time,    'Pressure [s]')
         call timefile%add_column(walltime_ps%percent, 'Pressure [%]')
         call timefile%write()
      end block create_monitor

      ! Create a specialized post-processing file
      create_postproc: block
         ! Create event for data postprocessing
         ppevt=event(time=time,name='Postproc output')
         call param_read('Postproc output period',ppevt%tper)
         ! Perform the output
         call postproc_vel()
         call postproc_particles()
      end block create_postproc

   end subroutine simulation_init


   !> Time integrate our problem
   subroutine simulation_run
      use parallel, only: parallel_time
      implicit none

      ! Save pre-sticking ids for history tracking
      set_ids: block
         use random, only: random_uniform
         integer :: i
         real(WP) :: d12
         do i=1,lp%np_
            if (lp%p(i)%id.ne.0) lp%p(i)%id0=lp%p(i)%id
            d12=abs(lp%p(i)%pos(2))+0.5_WP*lp%p(i)%d
            if (d12.gt.0.5_WP*lp%cfg%yL) then
               lp%p(i)%pos(2) = sign(1.0_WP,lp%p(i)%pos(2))*(0.5_WP*lp%cfg%yL-0.5_WP*lp%p(i)%d)
            end if
            lp%p(i)%colWall=0
            lp%p(i)%ind=lp%cfg%get_ijk_global(lp%p(i)%pos,lp%p(i)%ind)
            ! if (lp%p(i)%d.lt.30e-6_WP) lp%p(i)%flag=1
         end do
         call lp%recycle()
         call lp%sync()
      end block set_ids

      ! Perform time integration
      do while (.not.time%done())

         ! Total time tracker init
         walltime_total%time=parallel_time()

         ! Increment time
         call fs%get_cfl(time%dt,time%cfl)
         call time%adjust_dt()
         call time%increment()

         ! Remember old velocity
         fs%Uold=fs%U
         fs%Vold=fs%V
         fs%Wold=fs%W

         ! Compute vorticity
         call fs%get_vorticity(vort)

         ! Advance particles - NOTE: Wall collisions computed in lp%advance
         fs%visc=visc; resU=fs%rho; resV=fs%visc
         walltime_lp%time=parallel_time()
         call lp%advance(dt=time%dt,U=fs%U,V=fs%V,W=fs%W,rho=resU,visc=resV,vort=vort,temp_f=temp)
         walltime_lp%time=parallel_time()-walltime_lp%time

         ! Perform sub-iterations
         do while (time%it.le.time%itmax)

            ! Build mid-time velocity
            fs%U=0.5_WP*(fs%U+fs%Uold)
            fs%V=0.5_WP*(fs%V+fs%Vold)
            fs%W=0.5_WP*(fs%W+fs%Wold)

            ! Explicit calculation of drho*u/dt from NS
            call fs%get_dmomdt(resU,resV,resW)

            ! Assemble explicit residual
            resU=-2.0_WP*(fs%rho*fs%U-fs%rho*fs%Uold)+time%dt*resU
            resV=-2.0_WP*(fs%rho*fs%V-fs%rho*fs%Vold)+time%dt*resV
            resW=-2.0_WP*(fs%rho*fs%W-fs%rho*fs%Wold)+time%dt*resW

            ! Add body forcing
            forcing: block
               use mpi_f08,  only: MPI_SUM,MPI_ALLREDUCE
               use parallel, only: MPI_REAL_WP
               integer :: i,j,k,ierr
               real(WP) :: myU,myUvol,myW,myWvol,Uvol,Wvol
               myU=0.0_WP; myUvol=0.0_WP; myW=0.0_WP; myWvol=0.0_WP
               do k=fs%cfg%kmin_,fs%cfg%kmax_
                  do j=fs%cfg%jmin_,fs%cfg%jmax_
                     do i=fs%cfg%imin_,fs%cfg%imax_
                        if (fs%umask(i,j,k).eq.0) then
                           myU   =myU   +fs%cfg%dxm(i)*fs%cfg%dy(j)*fs%cfg%dz(k)*(2.0_WP*fs%U(i,j,k)-fs%Uold(i,j,k))
                           myUvol=myUvol+fs%cfg%dxm(i)*fs%cfg%dy(j)*fs%cfg%dz(k)
                        end if
                        if (fs%wmask(i,j,k).eq.0) then
                           myW   =myW   +fs%cfg%dx(i)*fs%cfg%dy(j)*fs%cfg%dzm(k)*(2.0_WP*fs%W(i,j,k)-fs%Wold(i,j,k))
                           myWvol=myWvol+fs%cfg%dx(i)*fs%cfg%dy(j)*fs%cfg%dzm(k)
                        end if
                     end do
                  end do
               end do
               call MPI_ALLREDUCE(myUvol,Uvol ,1,MPI_REAL_WP,MPI_SUM,fs%cfg%comm,ierr)
               call MPI_ALLREDUCE(myU   ,meanU,1,MPI_REAL_WP,MPI_SUM,fs%cfg%comm,ierr); meanU=meanU/Uvol
               where (fs%umask.eq.0) resU=resU+fs%rho*(Ubulk-meanU)
               call MPI_ALLREDUCE(myWvol,Wvol ,1,MPI_REAL_WP,MPI_SUM,fs%cfg%comm,ierr)
               call MPI_ALLREDUCE(myW   ,meanW,1,MPI_REAL_WP,MPI_SUM,fs%cfg%comm,ierr); meanW=meanW/Wvol
               where (fs%wmask.eq.0) resW=resW+fs%rho*(Wbulk-meanW)
            end block forcing

            ! Form implicit residuals
            call fs%solve_implicit(time%dt,resU,resV,resW)

            ! Apply these residuals
            fs%U=2.0_WP*fs%U-fs%Uold+resU
            fs%V=2.0_WP*fs%V-fs%Vold+resV
            fs%W=2.0_WP*fs%W-fs%Wold+resW

            ! Apply other boundary conditions on the resulting fields
            call fs%apply_bcond(time%t,time%dt)

            ! Solve Poisson equation
            call fs%correct_mfr()
            call fs%get_div()
            fs%psolv%rhs=-fs%cfg%vol*fs%div*fs%rho/time%dt
            fs%psolv%sol=0.0_WP
            call fs%psolv%solve()
            call fs%shift_p(fs%psolv%sol)

            ! Correct velocity
            call fs%get_pgrad(fs%psolv%sol,resU,resV,resW)
            fs%P=fs%P+fs%psolv%sol
            fs%U=fs%U-time%dt*resU/fs%rho
            fs%V=fs%V-time%dt*resV/fs%rho
            fs%W=fs%W-time%dt*resW/fs%rho

            ! Increment sub-iteration counter
            time%it=time%it+1

         end do

         ! Recompute interpolated velocity and divergence
         call fs%interp_vel(Ui,Vi,Wi)
         call fs%get_div()

         walltime_total%time=parallel_time()-walltime_total%time

         walltime_total%percent=100.0_WP
         walltime_lp%percent=walltime_lp%time/walltime_total%time*100.0_WP

         output_ens: block
            integer :: ii,jj,kk
            ! Output to ensight
            if (ens_evt%occurs()) then
               ! Compute fluctuations on grid
               do kk=fs%cfg%kmin_,fs%cfg%kmax_
                  do jj=fs%cfg%jmin_,fs%cfg%jmax_
                     do ii=fs%cfg%imin_,fs%cfg%imax_
                        resU(ii,jj,kk)=Ui(ii,jj,kk)-Uavg(jj)
                        resV(ii,jj,kk)=Vi(ii,jj,kk)-Vavg(jj)
                        resW(ii,jj,kk)=Wi(ii,jj,kk)-Wavg(jj)
                     end do
                  end do
               end do
               ! Update particle mesh
               call lp%update_partmesh(pmesh)
               do ii = 1,lp%np_
                  pmesh%var(1,ii) = lp%p(ii)%id
                  pmesh%var(2,ii) = lp%p(ii)%id0
                  pmesh%var(3,ii) = lp%p(ii)%d
                  pmesh%var(4,ii) = lp%p(ii)%coltime
                  pmesh%vec(:,1,ii) = lp%p(ii)%vel
                  pmesh%vec(:,2,ii) = lp%cfg%get_velocity(pos=lp%p(ii)%pos,i0=lp%p(ii)%ind(1),j0=lp%p(ii)%ind(2),k0=lp%p(ii)%ind(3),U=fs%U,V=fs%V,W=fs%W)
                  pmesh%vec(:,3,ii) = lp%p(ii)%angVel 
               end do
               call ens_out%write_data(time%t)
            end if
         end block output_ens

         ! Perform and output monitoring
         call fs%get_max()
         call lp%get_max()
         call mfile%write()
         call cflfile%write()
         call forcefile%write()
         call lptfile%write()
         call statfile%write()
         call timefile%write()

         walltime_total%time=0.0_WP; walltime_total%percent=0.0_WP
         walltime_lp%time   =0.0_WP; walltime_lp%percent   =0.0_WP
         walltime_fs%time   =0.0_WP; walltime_fs%percent   =0.0_WP
         walltime_ps%time   =0.0_WP; walltime_ps%percent   =0.0_WP

         ! Fluid phase post-processing 
         call postproc_vel()
         call postproc_particles()

         ! Finally, see if it's time to save restart files
         if (save_evt%occurs()) then
            save_restart: block
              use string, only: str_medium
              character(len=str_medium) :: timestamp
              ! Prefix for files
              write(timestamp,'(es12.5)') time%t
              ! Prepare a new directory
              if (fs%cfg%amRoot) call execute_command_line('mkdir -p restart')
              ! Populate df and write it
              call df%pushval(name='t' ,val=time%t     )
              call df%pushval(name='dt',val=time%dt    )
              call df%pushvar(name='U' ,var=fs%U       )
              call df%pushvar(name='V' ,var=fs%V       )
              call df%pushvar(name='W' ,var=fs%W       )
              call df%pushvar(name='P' ,var=fs%P       )
              call df%write(fdata='restart/data_'//trim(adjustl(timestamp)))
              ! Write particle file
              call lp%write(filename='restart/part_'//trim(adjustl(timestamp)))
            end block save_restart
         end if

      end do

   end subroutine simulation_run


   !> Finalize the NGA2 simulation
   subroutine simulation_final
      implicit none

      ! Get rid of all objects - need destructors
      ! monitor
      ! ensight
      ! bcond
      ! timetracker

      ! Deallocate work arrays
      deallocate(resU,resV,resW,Ui,Vi,Wi,SR)
      ! Deallocate work arrays
      deallocate(Uavg,Uavg_,U2,U2_,vol,vol_)

   end subroutine simulation_final





end module simulation
