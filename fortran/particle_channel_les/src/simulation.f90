
module simulation
   use precision,         only: WP
   use geometry,          only: cfg
   use fft2d_class,       only: fft2d
   use ddadi_class,       only: ddadi
   use incomp_class,      only: incomp
   use randomwalk_class,  only: lpt,rwalk_default_options,                             &
   &                            RW_INT_EULER_MARUYAMA,RW_INT_STRANG,RW_INT_EXACT_OU,  &
   &                            RW_GEOM_NONE,RW_GEOM_CHANNEL,RW_GEOM_PIPE
   use datafile_class,    only: datafile
   use timetracker_class, only: timetracker
   use ensight_class,     only: ensight
   use partmesh_class,    only: partmesh
   use event_class,       only: event
   use monitor_class,     only: monitor
   use sgsmodel_class,    only: sgsmodel
   implicit none
   private

   !> Single-phase incompressible flow solver and corresponding time tracker
   type(incomp),      public :: fs
   type(timetracker), public :: time
   type(fft2d),       public :: ps
   type(ddadi),       public :: vs
   type(lpt),         public :: lp
   type(datafile),    public :: df
   type(sgsmodel),    public :: sgs

   !> Ensight postprocessing
   type(partmesh) :: pmesh
   type(ensight)  :: ens_out
   type(event)    :: ens_evt

   !> Simulation monitor file
   type(monitor) :: mfile,cflfile,forcefile,lptfile,timefile

   public :: simulation_init,simulation_run,simulation_final

   !> Private work arrays
   real(WP), dimension(:,:,:), allocatable :: resU,resV,resW
   real(WP), dimension(:,:,:), allocatable :: srcU,srcV,srcW
   real(WP), dimension(:,:,:), allocatable :: Ui,Vi,Wi
   real(WP), dimension(:,:,:), allocatable :: S_
   real(WP), dimension(:,:,:,:), allocatable :: SR,vort
   real(WP), dimension(:,:,:,:,:), allocatable :: gradu
   
   !> Fluid statistics
   real(WP) :: utau
   real(WP), dimension(:), allocatable :: Uavg,Uavg_
   real(WP), dimension(:), allocatable :: Vavg,Vavg_
   real(WP), dimension(:), allocatable :: Wavg,Wavg_
   real(WP), dimension(:), allocatable :: U2,U2_
   real(WP), dimension(:), allocatable :: V2,V2_
   real(WP), dimension(:), allocatable :: W2,W2_
   real(WP), dimension(:), allocatable :: UV,UV_
   real(WP), dimension(:), allocatable :: VW,VW_
   real(WP), dimension(:), allocatable :: UW,UW_
   real(WP), dimension(:), allocatable :: vol,vol_

   !> SGS statistics
   real(WP), dimension(:), allocatable :: nu_sgs_,nu_sgs
   real(WP), dimension(:,:), allocatable :: tau_,tau
   integer :: itMax=0

   !> Particle statistics
   real(WP), dimension(:)  , allocatable :: N_avg,N_inst
   real(WP), dimension(:,:), allocatable :: c,c_,c_inst,c_inst_
   real(WP), dimension(:,:), allocatable :: pUavg,pVavg,pWavg,pU2,pV2,pW2,pUV,pVW,pUW
   real(WP), dimension(:,:), allocatable :: pUavg_,pVavg_,pWavg_,pU2_,pV2_,pW2_,pUV_,pVW_,pUW_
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

   !> SGS
   integer :: model_type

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
      real(WP) :: ufluc, vfluc, wfluc
      character(len=str_long) :: grp_name,filename,timestamp

      c_inst=0.0_WP
      c_inst_=0.0_WP

      do grp=1,ngroups
         ! Get expected density
         do i=1,fs%cfg%ny
            N_avg(i) = N_avg(i) + np_per_group * fs%cfg%dy(i) / fs%cfg%yL * time%dt
            N_inst(i) = np_per_group * fs%cfg%dy(i) / fs%cfg%yL * time%dt
         end do

         ! Accumulate particles
         do i=1,lp%np_
            k=lp%p(i)%ind(2)
            if (k.lt.cfg%jmin.or.k.gt.cfg%jmax) print *, lp%p(i)%vel
            if (k.lt.cfg%jmin.or.k.gt.cfg%jmax) print *, lp%p(i)%pos
            c_inst_(grp,k)  = c_inst_(grp,k) + time%dt
            c_(grp,k)       = c_(grp,k) + time%dt
            counter_(grp,k) = counter_(grp,k) + time%dt
            pUavg_(grp,k)   = pUavg_(grp,k) + time%dt * lp%p(i)%Us(1)
            pVavg_(grp,k)   = pVavg_(grp,k) + time%dt * lp%p(i)%Us(2)
            pWavg_(grp,k)   = pWavg_(grp,k) + time%dt * lp%p(i)%Us(3)
            pU2_(grp,k)     = pU2_(grp,k)   + time%dt * lp%p(i)%Us(1)**2
            pV2_(grp,k)     = pV2_(grp,k)   + time%dt * lp%p(i)%Us(2)**2
            pW2_(grp,k)     = pW2_(grp,k)   + time%dt * lp%p(i)%Us(3)**2
         end do

         call MPI_ALLREDUCE(pUavg_  ,pUavg  ,fs%cfg%ny*ngroups,MPI_REAL_WP,MPI_SUM,fs%cfg%comm,ierr)
         call MPI_ALLREDUCE(pVavg_  ,pVavg  ,fs%cfg%ny*ngroups,MPI_REAL_WP,MPI_SUM,fs%cfg%comm,ierr)
         call MPI_ALLREDUCE(pWavg_  ,pWavg  ,fs%cfg%ny*ngroups,MPI_REAL_WP,MPI_SUM,fs%cfg%comm,ierr)
         call MPI_ALLREDUCE(pU2_    ,pU2    ,fs%cfg%ny*ngroups,MPI_REAL_WP,MPI_SUM,fs%cfg%comm,ierr)
         call MPI_ALLREDUCE(pV2_    ,pV2    ,fs%cfg%ny*ngroups,MPI_REAL_WP,MPI_SUM,fs%cfg%comm,ierr)
         call MPI_ALLREDUCE(pW2_    ,pW2    ,fs%cfg%ny*ngroups,MPI_REAL_WP,MPI_SUM,fs%cfg%comm,ierr)
         call MPI_ALLREDUCE(counter_,counter,fs%cfg%ny*ngroups,MPI_REAL_WP,MPI_SUM,fs%cfg%comm,ierr)
         call MPI_ALLREDUCE(c_inst_ ,c_inst ,fs%cfg%ny*ngroups,MPI_REAL_WP,MPI_SUM,fs%cfg%comm,ierr)
         call MPI_ALLREDUCE(c_      ,c      ,fs%cfg%ny*ngroups,MPI_REAL_WP,MPI_SUM,fs%cfg%comm,ierr)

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

         ! Accumulate particles (again) for cross-terms
         do i=1,lp%np_
            k = lp%p(i)%ind(2)
            ufluc = lp%p(i)%Us(1) - pUavg(grp,k)
            vfluc = lp%p(i)%Us(2) - pVavg(grp,k)
            wfluc = lp%p(i)%Us(3) - pWavg(grp,k)
            pUV_(grp,k) = pUV_(grp,k) + time%dt*ufluc*vfluc 
            pVW_(grp,k) = pVW_(grp,k) + time%dt*vfluc*wfluc
            pUW_(grp,k) = pUW_(grp,k) + time%dt*ufluc*wfluc
         end do

         ! All-reduce the data
         call MPI_ALLREDUCE(pUV_    ,pUV    ,fs%cfg%ny*ngroups,MPI_REAL_WP,MPI_SUM,fs%cfg%comm,ierr)
         call MPI_ALLREDUCE(pVW_    ,pVW    ,fs%cfg%ny*ngroups,MPI_REAL_WP,MPI_SUM,fs%cfg%comm,ierr)
         call MPI_ALLREDUCE(pUW_    ,pUW    ,fs%cfg%ny*ngroups,MPI_REAL_WP,MPI_SUM,fs%cfg%comm,ierr)

         do j=fs%cfg%jmin,fs%cfg%jmax
            if (counter(grp,j).gt.0.0_WP) then
               pUV(grp,j) = pUV(grp,j)/counter(grp,j)
               pVW(grp,j) = pVW(grp,j)/counter(grp,j)
               pUW(grp,j) = pUW(grp,j)/counter(grp,j)
            else            
               pUV(grp,j) = 0.0_WP
               pVW(grp,j) = 0.0_WP
               pUW(grp,j) = 0.0_WP
            end if
         end do
         
         ! If root, print it out
         if (fs%cfg%amRoot.and.ppevt%occurs()) then
            filename='./outs/ConcentrationGroup_'
            write(grp_name, '(A,I0,A)') trim(filename), grp, '_'  
            write(timestamp,'(es12.5)') time%t
            open(newunit=iunit,file=trim(adjustl(grp_name))//trim(adjustl(timestamp)),form='formatted',status='replace',access='stream',iostat=ierr)
            write(iunit,'(a12,3x,a12,3x,a12,3x,a12,3x,a12,3x,a12,3x,a12,3x,a12,3x,a12,3x,a12,3x,a12,3x,a12)')'Height','c','c_inst','U','V','W','UU','VV','WW','UV','VW','UW'
            do j=fs%cfg%jmin,fs%cfg%jmax
               write(iunit,'(es12.5,3x,es12.5,3x,es12.5,3x,es12.5,3x,es12.5,3x,es12.5,3x,es12.5,3x,es12.5,3x,es12.5,3x,es12.5,3x,es12.5,3x,es12.5)') & 
                  & fs%cfg%ym(j),c(grp,j),c_inst(grp,j),pUavg(grp,j),pVavg(grp,j),pWavg(grp,j),pU2(grp,j)-pUavg(grp,j)**2,pV2(grp,j)-pVavg(grp,j)**2,pW2(grp,j)-pWavg(grp,j)**2, &
                  & pUV(grp,j), pVW(grp,j), pUW(grp,j)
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
            end do
         end do
      end do
      ! All-reduce the data
      call MPI_ALLREDUCE( vol_, vol,fs%cfg%ny,MPI_REAL_WP,MPI_SUM,fs%cfg%comm,ierr)
      call MPI_ALLREDUCE(Uavg_,Uavg,fs%cfg%ny,MPI_REAL_WP,MPI_SUM,fs%cfg%comm,ierr)
      call MPI_ALLREDUCE(Vavg_,Vavg,fs%cfg%ny,MPI_REAL_WP,MPI_SUM,fs%cfg%comm,ierr)
      call MPI_ALLREDUCE(Wavg_,Wavg,fs%cfg%ny,MPI_REAL_WP,MPI_SUM,fs%cfg%comm,ierr)
      ! Normalize by volume
      do j= fs%cfg%jmin,fs%cfg%jmax
         if (vol(j).gt.0.0_WP) then
            Uavg(j)=Uavg(j)/vol(j)
            Vavg(j)=Vavg(j)/vol(j)
            Wavg(j)=Wavg(j)/vol(j)
         else
            Uavg(j)=0.0_WP
            Vavg(j)=0.0_WP
            Wavg(j)=0.0_WP
         end if
      end do 
      utau=sqrt(visc/fs%rho * (Uavg(2)-Uavg(1))/fs%cfg%dym(1))
      ! Integrate all data over x and z
      do k=fs%cfg%kmin_,fs%cfg%kmax_
         do j=fs%cfg%jmin_,fs%cfg%jmax_
            do i=fs%cfg%imin_,fs%cfg%imax_
               U2_(j)=U2_(j)+fs%cfg%vol(i,j,k)*(Ui(i,j,k)-Uavg(j))**2*time%dt
               V2_(j)=V2_(j)+fs%cfg%vol(i,j,k)*(Vi(i,j,k)-Vavg(j))**2*time%dt
               W2_(j)=W2_(j)+fs%cfg%vol(i,j,k)*(Wi(i,j,k)-Wavg(j))**2*time%dt
               UV_(j)=UV_(j)+fs%cfg%vol(i,j,k)*(Ui(i,j,k)-Uavg(j))*(Vi(i,j,k)-Vavg(j))*time%dt
               VW_(j)=VW_(j)+fs%cfg%vol(i,j,k)*(Vi(i,j,k)-Vavg(j))*(Wi(i,j,k)-Wavg(j))*time%dt
               UW_(j)=UW_(j)+fs%cfg%vol(i,j,k)*(Ui(i,j,k)-Uavg(j))*(Wi(i,j,k)-Wavg(j))*time%dt
            end do
         end do
      end do
      ! Reduce
      call MPI_ALLREDUCE(U2_,U2,fs%cfg%ny,MPI_REAL_WP,MPI_SUM,fs%cfg%comm,ierr)
      call MPI_ALLREDUCE(V2_,V2,fs%cfg%ny,MPI_REAL_WP,MPI_SUM,fs%cfg%comm,ierr)
      call MPI_ALLREDUCE(W2_,W2,fs%cfg%ny,MPI_REAL_WP,MPI_SUM,fs%cfg%comm,ierr)
      call MPI_ALLREDUCE(UV_,UV,fs%cfg%ny,MPI_REAL_WP,MPI_SUM,fs%cfg%comm,ierr)
      call MPI_ALLREDUCE(VW_,VW,fs%cfg%ny,MPI_REAL_WP,MPI_SUM,fs%cfg%comm,ierr)
      call MPI_ALLREDUCE(UW_,UW,fs%cfg%ny,MPI_REAL_WP,MPI_SUM,fs%cfg%comm,ierr)
      ! Normalize by volume
      do j= fs%cfg%jmin,fs%cfg%jmax
         if (vol(j).gt.0.0_WP) then
            U2(j)=U2(j)/vol(j)
            V2(j)=V2(j)/vol(j)
            W2(j)=W2(j)/vol(j)
            UV(j)=UV(j)/vol(j)
            VW(j)=VW(j)/vol(j)
            UW(j)=UW(j)/vol(j)
         else
            U2(j)=0.0_WP
            V2(j)=0.0_WP
            W2(j)=0.0_WP
            UV(j)=0.0_WP
            VW(j)=0.0_WP
            UW(j)=0.0_WP
         end if
      end do 
      ! If root, print it out
      if (fs%cfg%amRoot.and.ppevt%occurs()) then
         call execute_command_line('mkdir -p outs')
         filename='./outs/FldStat_'
         write(timestamp,'(es12.5)') time%t
         open(newunit=iunit,file=trim(adjustl(filename))//trim(adjustl(timestamp)),form='formatted',status='replace',access='stream',iostat=ierr)
         write(iunit,'(a12,3x,a12,3x,a12,3x,a12,3x,a12,3x,a12,3x,a12,3x,a12,3x,a12,3x,a12)') 'Height','Uavg','Vavg','Wavg','U2','V2','W2','UV','VW','UW'
         do j=fs%cfg%jmin,fs%cfg%jmax
            write(iunit,'(es12.5,3x,es12.5,3x,es12.5,3x,es12.5,3x,es12.5,3x,es12.5,3x,es12.5,3x,es12.5,3x,es12.5,3x,es12.5)') & 
            & fs%cfg%ym(j),Uavg(j),Vavg(j),Wavg(j),U2(j),V2(j),W2(j),UV(j),VW(j),UW(j)
         end do
         close(iunit)
      end if
   end subroutine postproc_vel

   !> Specialized subroutine that outputs the subgrid scale quantities 
   subroutine postproc_sgs()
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
               !tau_(:,j)=tau_(:,j)+sgs%tau_sgs(:,i,j,k)*fs%cfg%vol(i,j,k)*time%dt
               nu_sgs_(j)=nu_sgs_(j)+sgs%visc(i,j,k)*fs%cfg%vol(i,j,k)*time%dt
            end do
         end do
      end do
      ! All-reduce the data
      call MPI_ALLREDUCE(tau_,tau,6*fs%cfg%ny,MPI_REAL_WP,MPI_SUM,fs%cfg%comm,ierr)
      call MPI_ALLREDUCE(nu_sgs_,nu_sgs,fs%cfg%ny,MPI_REAL_WP,MPI_SUM,fs%cfg%comm,ierr)
      ! Normalize by volume - computed in postproc_vel, so we can reuse it here
      do j= fs%cfg%jmin,fs%cfg%jmax
         if (vol(j).gt.0.0_WP) then
            !tau(:,j)=tau(:,j)/vol(j)
            nu_sgs(j)=nu_sgs(j)/vol(j)
         else
            !tau(:,j)=0.0_WP
            nu_sgs(j)=0.0_WP
         end if
      end do 
      ! If root, print it out
      if (fs%cfg%amRoot.and.ppevt%occurs()) then
         call execute_command_line('mkdir -p outs')
         filename='./outs/SgsStat_'
         write(timestamp,'(es12.5)') time%t
         open(newunit=iunit,file=trim(adjustl(filename))//trim(adjustl(timestamp)),form='formatted',status='replace',access='stream',iostat=ierr)
         write(iunit,'(a12,3x,a12,3x,a12,3x,a12,3x,a12,3x,a12,3x,a12,3x,a12)') &
         &   'Height','visc','tau_xx','tau_yy','tau_zz','tau_xy','tau_yz','tau_xz'
         do j=fs%cfg%jmin,fs%cfg%jmax
            write(iunit,'(es12.5,3x,es12.5,3x,es12.5,3x,es12.5,3x,es12.5,3x,es12.5,3x,es12.5,3x,es12.5)') & 
            & fs%cfg%ym(j),nu_sgs(j),tau(1,j),tau(2,j),tau(3,j),tau(4,j),tau(5,j),tau(6,j)
         end do
         close(iunit)
      end if
   end subroutine postproc_sgs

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
         allocate(srcU(cfg%imino_:cfg%imaxo_,cfg%jmino_:cfg%jmaxo_,cfg%kmino_:cfg%kmaxo_))
         allocate(srcV(cfg%imino_:cfg%imaxo_,cfg%jmino_:cfg%jmaxo_,cfg%kmino_:cfg%kmaxo_))
         allocate(srcW(cfg%imino_:cfg%imaxo_,cfg%jmino_:cfg%jmaxo_,cfg%kmino_:cfg%kmaxo_))
         ! Allocate postproc arrays
         allocate(Uavg (cfg%jmin:cfg%jmax)); Uavg =0.0_WP
         allocate(Uavg_(cfg%jmin:cfg%jmax)); Uavg_=0.0_WP
         allocate(Vavg (cfg%jmin:cfg%jmax)); Vavg =0.0_WP
         allocate(Vavg_(cfg%jmin:cfg%jmax)); Vavg_=0.0_WP
         allocate(Wavg (cfg%jmin:cfg%jmax)); Wavg =0.0_WP
         allocate(Wavg_(cfg%jmin:cfg%jmax)); Wavg_=0.0_WP
         allocate(U2   (cfg%jmin:cfg%jmax)); U2   =0.0_WP
         allocate(U2_  (cfg%jmin:cfg%jmax)); U2_  =0.0_WP
         allocate(V2   (cfg%jmin:cfg%jmax)); V2   =0.0_WP
         allocate(V2_  (cfg%jmin:cfg%jmax)); V2_  =0.0_WP
         allocate(W2   (cfg%jmin:cfg%jmax)); W2   =0.0_WP
         allocate(W2_  (cfg%jmin:cfg%jmax)); W2_  =0.0_WP
         allocate(UV   (cfg%jmin:cfg%jmax)); UV   =0.0_WP
         allocate(UV_  (cfg%jmin:cfg%jmax)); UV_  =0.0_WP
         allocate(VW   (cfg%jmin:cfg%jmax)); VW   =0.0_WP
         allocate(VW_  (cfg%jmin:cfg%jmax)); VW_  =0.0_WP
         allocate(UW   (cfg%jmin:cfg%jmax)); UW   =0.0_WP
         allocate(UW_  (cfg%jmin:cfg%jmax)); UW_  =0.0_WP
         allocate(vol_ (cfg%jmin:cfg%jmax)); vol_ =0.0_WP
         allocate(vol  (cfg%jmin:cfg%jmax)); vol  =0.0_WP
         allocate(nu_sgs_(cfg%jmin:cfg%jmax)); nu_sgs_ =0.0_WP
         allocate(nu_sgs (cfg%jmin:cfg%jmax)); nu_sgs  =0.0_WP
         allocate(tau_ (6,cfg%jmin:cfg%jmax)); tau_   =0.0_WP
         allocate(tau  (6,cfg%jmin:cfg%jmax)); tau    =0.0_WP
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

      ! ! Revisit timetracker to adjust time and time step values if this is a restart
      ! update_timetracker: block
      !   if (restarted) then
      !      call df%pullval(name='t' ,val=time%t )
      !      call df%pullval(name='dt',val=time%dt)
      !      time%told=time%t-time%dt
      !   end if
      ! end block update_timetracker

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
                     if (fs%umask(i,j,k).eq.0) fs%U(i,j,k)=fs%U(i,j,k)+random_uniform(lo=-0.5_WP*amp,hi=0.5_WP*amp)+amp*cos(8.0_WP*twoPi*fs%cfg%xm(i)/fs%cfg%xL)*cos(8.0_WP*twoPi*fs%cfg%zm(k)/fs%cfg%zL)
                     if (fs%wmask(i,j,k).eq.0) fs%W(i,j,k)=fs%W(i,j,k)+random_uniform(lo=-0.5_WP*amp,hi=0.5_WP*amp)+amp*cos(8.0_WP*twoPi*fs%cfg%xm(i)/fs%cfg%xL)*cos(8.0_WP*twoPi*fs%cfg%zm(k)/fs%cfg%zL)
                  end do
               end do
            end do
         end if

         call fs%cfg%sync(fs%U)
         call fs%cfg%sync(fs%W)

         ! Calculate cell-centered velocities and divergence
         call fs%interp_vel(Ui,Vi,Wi)
         call fs%get_div()
      end block create_and_initialize_flow_solver

      create_and_initialize_sgsmodel: block
         ! Initialize the LES model
         sgs=sgsmodel(cfg=fs%cfg,umask=fs%umask,vmask=fs%vmask,wmask=fs%wmask)
         model_type=1
      end block create_and_initialize_sgsmodel
      
      ! Initialize LPT solver
      initialize_lpt: block
         use string,   only: str_medium,lowercase
         use random,   only: random_uniform, random_normal
         use messager, only: die
         real(WP) :: dp, u1, u2, u3
         integer :: i
         character(len=str_medium) :: timestamp,int_name,geom_name
         ! Set module-level random walk options from the input file (copied into lp by the constructor)
         set_rwalk_options: block
            ! SDE integrator for the velocity seen
            call param_read('Integrator',int_name,default='exact-ou')
            select case (lowercase(trim(adjustl(int_name))))
            case ('euler-maruyama','em');  rwalk_default_options%integrator=RW_INT_EULER_MARUYAMA
            case ('strang');               rwalk_default_options%integrator=RW_INT_STRANG
            case ('exact-ou','ou');        rwalk_default_options%integrator=RW_INT_EXACT_OU
            case default; call die('[simulation_init] Integrator must be euler-maruyama, strang, or exact-ou')
            end select
            ! Wall geometry
            rwalk_default_options%geometry=RW_GEOM_CHANNEL
            ! Collision model, tracers, isotropic diffusion
            call param_read('Collision model',rwalk_default_options%collision_model,default='reflect')
            call param_read('Use tracers'    ,rwalk_default_options%tracer,default=.true.)
            call param_read('Use isotropic'  ,rwalk_default_options%isotropic,default=.false.)
            ! Model corrections
            call param_read('Use wall damping',rwalk_default_options%wall_damping,default=.true.)
            call param_read('Use inertia'     ,rwalk_default_options%inertia,default=.false.)
            call param_read('Use well-mixed'  ,rwalk_default_options%wellmixed,default=.true.)
            ! Model constants
            call param_read('RW C_poz'  ,rwalk_default_options%C_poz  ,default=0.5_WP)
            call param_read('RW C_k'    ,rwalk_default_options%C_k    ,default=0.067_WP)
            call param_read('RW beta'   ,rwalk_default_options%beta   ,default=0.664_WP)
            call param_read('RW CtauInv',rwalk_default_options%CtauInv,default=1.0_WP)
            call param_read('RW Avd'    ,rwalk_default_options%Avd    ,default=25.0_WP)
            ! Wall units for near-wall damping (nu_ref<=0 => local visc/rho)
            call param_read('RW utau'  ,rwalk_default_options%utau  ,default=-1.0_WP)
            call param_read('RW nu_ref',rwalk_default_options%nu_ref,default=visc/fs%rho)
         end block set_rwalk_options
         ! Create solver
         lp=lpt(cfg=cfg,name='LPT')
         ! Set filter
         lp%filter_width=cfg%min_meshsize*2.0_WP
         ! Check options, derive channel geometry from cfg, and log the option set
         call lp%validate_options()
         ! Material properties
         call param_read('Particle density',lp%rho)
         ! Get particle diameter
         call param_read('Particle diameter', dp)
         ! Get number of particles
         call param_read('Number of particles', np)
         ngroups=1
         np_per_group=np
         if (.false.) then
            call param_read('Restart from',timestamp,'r')
            ! Read the part file
            call lp%read(filename='restart/part_'//trim(adjustl(timestamp)))
         else
            ! Randomly distribute particles w/o checking for overlap
            if (lp%cfg%amRoot) then
               call lp%resize(np)
               do i=1,np
                  ! Give id
                  lp%p(i)%id=int(i,8)
                  ! Give diameter
                  lp%p(i)%d=dp
                  ! Give zero ncol
                  lp%p(i)%colWall=0
                  ! Set the diameter
                  lp%p(i)%d=dp
                  ! Assign random position in the domain
                  lp%p(i)%pos=[random_uniform(lp%cfg%xm(lp%cfg%imin),lp%cfg%xm(lp%cfg%imax)),&
                  &            random_uniform(lp%cfg%ym(lp%cfg%jmin),lp%cfg%ym(lp%cfg%jmax)),&
                  &            random_uniform(lp%cfg%zm(lp%cfg%kmin),lp%cfg%zm(lp%cfg%kmax))]
                  lp%p(i)%vel=[epsilon(1.0_WP),epsilon(1.0_WP),epsilon(1.0_WP)]
                  ! Give zero dt
                  lp%p(i)%dt=0.5_WP*time%dtmax
                  ! Locate the particle on the mesh
                  lp%p(i)%ind=lp%cfg%get_ijk_global(lp%p(i)%pos,[lp%cfg%imin,lp%cfg%jmin,lp%cfg%kmin])
                  ! Set us to zero
                  lp%p(i)%Us=[0.0_WP,0.0_WP,0.0_WP]
                  ! Activate the particle
                  lp%p(i)%flag=0
                  ! Set dW to zero
                  lp%p(i)%dW=0.0_WP
                  ! Set taup
                  lp%p(i)%taup=0.0_WP
                  ! Set SPD shrinkage parameter and repair flag
                  lp%p(i)%alpha=0.0_WP
                  lp%p(i)%repair_flag=0
                  ! Set residual stresses
                  lp%p(i)%tauR=0.0_WP
                  ! Set SGS diagnostics (overwritten on the first advance)
                  lp%p(i)%tau_eddy=0.0_WP
                  lp%p(i)%St=0.0_WP
                  lp%p(i)%tke=0.0_WP
               end do
            end if
         end if
         ! Distribute particles
         call lp%sync()
         do i=1,lp%np_
            ! Locate the particle on the mesh
            u1=fs%cfg%get_scalar(pos=lp%p(i)%pos,i0=lp%p(i)%ind(1),j0=lp%p(i)%ind(2),k0=lp%p(i)%ind(3),S=sgs%tau_sgs(1,:,:,:),bc='d')
            u2=fs%cfg%get_scalar(pos=lp%p(i)%pos,i0=lp%p(i)%ind(1),j0=lp%p(i)%ind(2),k0=lp%p(i)%ind(3),S=sgs%tau_sgs(2,:,:,:),bc='d')
            u3=fs%cfg%get_scalar(pos=lp%p(i)%pos,i0=lp%p(i)%ind(1),j0=lp%p(i)%ind(2),k0=lp%p(i)%ind(3),S=sgs%tau_sgs(3,:,:,:),bc='d')
            ! Set Us to a random value based on the local SGS stresses 
            ! (tau_sgs is deviatoric and can be negative, so clip before the sqrt)
            lp%p(i)%Us=[random_normal(0.0_WP,sqrt(max(u1,0.0_WP))),random_normal(0.0_WP,sqrt(max(u2,0.0_WP))),random_normal(0.0_WP,sqrt(max(u3,0.0_WP)))]
         end do
         call lp%sync()
         ! Deposit moments so the well-mixed drift is available on the first step
         ! (advance_acrw refreshes both at the end of every call)
         call lp%update_VF()
         if (lp%opt%wellmixed) call lp%get_meanDrift()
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
         allocate(pUV   (ngroups,1:cfg%ny)); pUV   =0.0_WP
         allocate(pVW   (ngroups,1:cfg%ny)); pVW   =0.0_WP
         allocate(pUW   (ngroups,1:cfg%ny)); pUW   =0.0_WP
         allocate(pUV_  (ngroups,1:cfg%ny)); pUV_  =0.0_WP
         allocate(pVW_  (ngroups,1:cfg%ny)); pVW_  =0.0_WP
         allocate(pUW_  (ngroups,1:cfg%ny)); pUW_  =0.0_WP
         allocate(counter (ngroups,1:cfg%ny)); counter =0.0_WP
         allocate(counter_(ngroups,1:cfg%ny)); counter_=0.0_WP
      end block allocate_stat_arrays

      ! Create partmesh object for Lagrangian particle output
      create_pmesh: block
         integer :: i
         pmesh=partmesh(nvar=2,nvec=3,name='lpt')
         pmesh%varname(1)="id"
         pmesh%varname(2)="alpha"
         pmesh%vecname(1)="vel"
         pmesh%vecname(2)="fld"
         pmesh%vecname(3)="us"
         call lp%resize(np)
         call lp%update_partmesh(pmesh)
         do i = 1,lp%np_
            pmesh%var(1,i) = lp%p(i)%id
            pmesh%var(2,i) = lp%p(i)%alpha
            pmesh%vec(:,1,i) = lp%p(i)%vel
            pmesh%vec(:,2,i) = lp%cfg%get_velocity(pos=lp%p(i)%pos,i0=lp%p(i)%ind(1),j0=lp%p(i)%ind(2),k0=lp%p(i)%ind(3),U=fs%U,V=fs%V,W=fs%W)
            pmesh%vec(:,3,i) = lp%p(i)%us 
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
         !call ens_out%add_vector('tau_ii',sgs%tau_sgs(1,:,:,:),sgs%tau_sgs(2,:,:,:),sgs%tau_sgs(3,:,:,:))
         !call ens_out%add_vector('tau_ij',sgs%tau_sgs(4,:,:,:),sgs%tau_sgs(5,:,:,:),sgs%tau_sgs(6,:,:,:))
         call ens_out%add_vector('sr_ii',SR(1,:,:,:),SR(2,:,:,:),SR(3,:,:,:))
         call ens_out%add_vector('sr_ij',SR(4,:,:,:),SR(5,:,:,:),SR(6,:,:,:))
         call ens_out%add_scalar('divergence',fs%div)
         call ens_out%add_scalar('visc_sgs',sgs%visc)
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
         call mfile%add_column(utau,'utau')
         call mfile%add_column(itMax,'utau iterations')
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
         call lptfile%add_column(lp%near_wall,'Near Wall')
         call lptfile%add_column(lp%ncol,'Collisions')
         call lptfile%add_column(lp%nclip,'SPD clips')
         call lptfile%add_column(lp%nshrink,'SPD shrinks')
         call lptfile%add_column(lp%Umin,'Particle Umin')
         call lptfile%add_column(lp%Umax,'Particle Umax')
         call lptfile%add_column(lp%Vmin,'Particle Vmin')
         call lptfile%add_column(lp%Vmax,'Particle Vmax')
         call lptfile%add_column(lp%Wmin,'Particle Wmin')
         call lptfile%add_column(lp%Wmax,'Particle Wmax')
         call lptfile%add_column(lp%Usmin,'Particle Usmin')
         call lptfile%add_column(lp%Usmax,'Particle Usmax')
         call lptfile%add_column(lp%Usvar,'UsVar')
         call lptfile%add_column(lp%Vsmin,'Particle Vsmin')
         call lptfile%add_column(lp%Vsmax,'Particle Vsmax')
         call lptfile%add_column(lp%Vsvar,'VsVar')
         call lptfile%add_column(lp%Wsmin,'Particle Wsmin')
         call lptfile%add_column(lp%Wsmax,'Particle Wsmax')
         call lptfile%add_column(lp%Wsvar,'WsVar')
         call lptfile%write()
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
         call postproc_sgs()
         call postproc_particles()
      end block create_postproc

   end subroutine simulation_init


   !> Time integrate our problem
   subroutine simulation_run
      use parallel, only: parallel_time
      implicit none

      ! Perform time integration
      do while (.not.time%done())

         ! Total time tracker init
         walltime_total%time=parallel_time()

         obtain_cfl: block
            real(WP) :: cflc
            ! Increment time
            call fs%get_cfl(dt=time%dt,cflc=cflc,cfl=time%cfl)
            !call fs%get_cfl(dt=time%dt,cflc=time%cfl)
            call time%adjust_dt()
            call time%increment()
         end block obtain_cfl

         ! Remember old velocity
         fs%Uold=fs%U
         fs%Vold=fs%V
         fs%Wold=fs%W

         ! Compute vorticity
         call fs%get_vorticity(vort)

         subgrid: block
            use sgsmodel_class, only: vreman, dynamic_tensor, wale, constant_smag, dynamic_smag
            integer :: i
            ! Get terms
            call fs%interp_vel(Ui,Vi,Wi)
            call fs%get_strainrate(SR=SR)
            call fs%get_gradu(gradU)
            fs%visc=visc; resU=fs%rho; resV=fs%visc

            srcU=0.0_WP; srcV=0.0_WP; srcW=0.0_WP
            call sgs%get_visc(dynamic_smag,time%dt,resU,Ui,Vi,Wi,SR,gradU)
            fs%visc=fs%visc+sgs%visc
            ! dtcsm for particles
            do i=1,6
               sgs%tau_sgs(i,:,:,:)=-2.0_WP*sgs%visc*SR(i,:,:,:)
            end do
         end block subgrid

         ! Advance particles
         call lp%advance_acrw(dt=time%dt,                             &
                        &     U=fs%U,V=fs%V,W=fs%W,                   &
                        &     rho=resU,visc=resV,                     &      
                        &     visc_sgs=sgs%visc,tau_sgs=sgs%tau_sgs)

         ! Perform sub-iterations
         do while (time%it.le.time%itmax)

            ! Build mid-time velocity
            fs%U=0.5_WP*(fs%U+fs%Uold)
            fs%V=0.5_WP*(fs%V+fs%Vold)
            fs%W=0.5_WP*(fs%W+fs%Wold)

            ! Explicit calculation of drho*u/dt from NS
            call fs%get_dmomdt(resU,resV,resW)

            ! Assemble explicit residual
            resU=-2.0_WP*(fs%rho*fs%U-fs%rho*fs%Uold)+time%dt*(resU+srcU)
            resV=-2.0_WP*(fs%rho*fs%V-fs%rho*fs%Vold)+time%dt*(resV+srcV)
            resW=-2.0_WP*(fs%rho*fs%W-fs%rho*fs%Wold)+time%dt*(resW+srcW)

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
            integer :: ii
            ! Output to ensight
            if (ens_evt%occurs()) then
               call lp%update_partmesh(pmesh)
               do ii = 1,lp%np_
                  pmesh%var(1,ii) = lp%p(ii)%id
                  pmesh%var(2,ii) = lp%p(ii)%alpha
                  pmesh%vec(:,1,ii) = lp%p(ii)%vel
                  pmesh%vec(:,2,ii) = lp%cfg%get_velocity(pos=lp%p(ii)%pos,i0=lp%p(ii)%ind(1),j0=lp%p(ii)%ind(2),k0=lp%p(ii)%ind(3),U=fs%U,V=fs%V,W=fs%W)
                  pmesh%vec(:,3,ii) = lp%p(ii)%us 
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
         call timefile%write()

         walltime_total%time=0.0_WP; walltime_total%percent=0.0_WP
         walltime_lp%time   =0.0_WP; walltime_lp%percent   =0.0_WP
         walltime_fs%time   =0.0_WP; walltime_fs%percent   =0.0_WP
         walltime_ps%time   =0.0_WP; walltime_ps%percent   =0.0_WP

         ! Fluid phase post-processing 
         call postproc_vel()
         call postproc_sgs()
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


   !> Algebraic equilibrium wall model (Cabot & Moin, Flow Turb. Combust. 2000)
   !> Adds a source-term correction to srcU/srcW at the first off-wall cells
   !> so that the net wall stress equals the wall-modeled value:
   !>   tau_w = rho * u_tau^2  (directed opposite to the wall-parallel velocity)
   !> The correction replaces the resolved viscous wall stress with the modeled one:
   !>   src = (tau_resolved - tau_modeled) / dy
   !> Uses Spalding's law of the wall for a smooth viscous-to-log-layer blend.
   subroutine apply_wallmodel()
      use mpi_f08,  only: MPI_INTEGER,MPI_MAX,MPI_ALLREDUCE
      implicit none
      integer  :: i, k, j, it, itMax_, ierr
      real(WP) :: Uloc, Wloc, Upar, dw, ut, nu_mol
      real(WP) :: tau_wm, visc_U, visc_W
      real(WP), parameter :: kappa = 0.41_WP, Bwm = 5.0_WP

      itMax_=-1
      nu_mol = visc / fs%rho

      ! --- Bottom wall (y = y(jmin)) ---
      if (fs%cfg%jmin_ .eq. fs%cfg%jmin) then
         j  = fs%cfg%jmin
         dw = fs%cfg%ym(j) - fs%cfg%y(j)
         do k = fs%cfg%kmin_, fs%cfg%kmax_
            do i = fs%cfg%imin_, fs%cfg%imax_
               ! Cell-centered velocity for wall-parallel speed and Spalding solve
               Uloc = Ui(i,j,k)
               Wloc = Wi(i,j,k)
               Upar = sqrt(Uloc**2 + Wloc**2)
               if (Upar .gt. 1.0e-10_WP) then
                  call spalding_utau(Upar, dw, nu_mol, kappa, Bwm, ut, it)
                  if (it.gt.itMax_) itMax_=it 
                  tau_wm = fs%rho * ut**2
                  ! Interpolate visc to wall face matching get_dmomdt (itp_xy for U, itp_yz for W)
                  ! After wall masking, only the first fluid row survives → x-avg for U, z-avg for W
                  visc_U = 0.5_WP*(fs%visc(i-1,j,k) + fs%visc(i,j,k))
                  visc_W = 0.5_WP*(fs%visc(i,j,k-1) + fs%visc(i,j,k))
                  srcU(i,j,k) = srcU(i,j,k) + (visc_U*fs%U(i,j,k)/dw - tau_wm*Uloc/Upar) / fs%cfg%dy(j)
                  srcW(i,j,k) = srcW(i,j,k) + (visc_W*fs%W(i,j,k)/dw - tau_wm*Wloc/Upar) / fs%cfg%dy(j)
               end if
            end do
         end do
      end if

      ! --- Top wall (y = y(jmax+1)) ---
      if (fs%cfg%jmax_ .eq. fs%cfg%jmax) then
         j  = fs%cfg%jmax
         dw = fs%cfg%y(j+1) - fs%cfg%ym(j)
         do k = fs%cfg%kmin_, fs%cfg%kmax_
            do i = fs%cfg%imin_, fs%cfg%imax_
               Uloc = Ui(i,j,k)
               Wloc = Wi(i,j,k)
               Upar = sqrt(Uloc**2 + Wloc**2)
               if (Upar .gt. 1.0e-10_WP) then
                  call spalding_utau(Upar, dw, nu_mol, kappa, Bwm, ut, it)
                  if (it.gt.itMax_) itMax_=it 
                  tau_wm = fs%rho * ut**2
                  visc_U = 0.5_WP*(fs%visc(i-1,j,k) + fs%visc(i,j,k))
                  visc_W = 0.5_WP*(fs%visc(i,j,k-1) + fs%visc(i,j,k))
                  srcU(i,j,k) = srcU(i,j,k) + (visc_U*fs%U(i,j,k)/dw - tau_wm*Uloc/Upar) / fs%cfg%dy(j)
                  srcW(i,j,k) = srcW(i,j,k) + (visc_W*fs%W(i,j,k)/dw - tau_wm*Wloc/Upar) / fs%cfg%dy(j)
               end if
            end do
         end do
      end if

      call MPI_ALLREDUCE(itMax_,itMax,1,MPI_INTEGER,MPI_MAX,fs%cfg%comm,ierr)

      call fs%cfg%sync(srcU)
      call fs%cfg%sync(srcW)
   end subroutine apply_wallmodel


   !> Solve Spalding's law of the wall for u_tau via Newton iteration.
   !>   y+ = u+ + (1/E)[exp(kappa*u+) - 1 - kappa*u+ - (kappa*u+)^2/2 - (kappa*u+)^3/6]
   !> with  u+ = Upar/u_tau ,  y+ = dw*u_tau/nu ,  E = exp(kappa*B).
   subroutine spalding_utau(Upar, dw, nu, kappa, B, ut, it)
      implicit none
      real(WP), intent(in)  :: Upar, dw, nu, kappa, B
      real(WP), intent(out) :: ut
      integer, intent(out)   :: it
      real(WP) :: yp, up, ka, eka, Einv, f, fp
      integer  :: iter

      ! 1/E = exp(-kappa*B)
      Einv = exp(-kappa * B)

      ! Initial guess from the viscous-sublayer relation  u_tau ~ sqrt(nu*Upar/dw)
      ut = sqrt(nu * Upar / dw)
      ut = 0.05_WP

      ! Newton iteration  (typically converges in < 10 iterations)
      do iter = 1, 50
         up  = Upar / ut
         yp  = dw * ut / nu
         ka  = min(kappa * up, 50.0_WP)   ! cap to prevent overflow
         eka = exp(ka)
         ! F(ut) = spalding(u+) - y+
         f  = up + Einv*(eka - 1.0_WP - ka - 0.5_WP*ka**2 - ka**3/6.0_WP) - yp
         ! dF/dut  (chain rule through u+ and y+)
         fp = (-up/ut)*(1.0_WP + Einv*(kappa*eka - kappa      &
            &           - kappa**2*up - 0.5_WP*kappa**3*up**2)) &
            & - dw/nu
         ut = ut - f / fp
         ut = max(ut, 1.0e-10_WP)
         if (abs(f) .lt. 1.0e-6_WP*(yp + 1.0_WP)) exit
      end do
      it = iter
   end subroutine spalding_utau



end module simulation
