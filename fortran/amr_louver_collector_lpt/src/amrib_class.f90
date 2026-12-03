!> Lightweight immersed-boundary (IB) helper class.
!>
!> Usage:
!>   type(amrib) :: ibw
!>   call ibw%initialize(amr, Gfunc=my_levelset, name='ib_walls')
!>   call ibw%add_tagging(tol=1.0e-3_WP)        ! optional: refine near the interface
!>   ...
!>   call ibw%update_wall_model(U=fs%U, V=fs%V, W=fs%W)  ! once per timestep
!>   call ibw%apply_IB(U=fs%U, V=fs%V, W=fs%W)           ! as often as needed
module amrib_class
   use precision,        only: WP
   use amrgrid_class,    only: amrgrid
   use amrdata_class,    only: amrdata, interp_reinit, interp_none
   use amrex_amr_module, only: amrex_boxarray, amrex_distromap
   implicit none
   private

   public :: amrib

   !> Wall-model coefficients
   real(WP), parameter :: Cslip  = +1.09787_WP   !< 1st-order (du/dn) coefficient
   real(WP), parameter :: Cslip2 = -0.37597_WP   !< 2nd-order (d^2u/dn^2) coefficient

   !> User-supplied level set: positive in the fluid, negative in the solid
   abstract interface
      pure function ib_levelset_iface(x,y,z) result(G)
         import :: WP
         real(WP), intent(in) :: x,y,z
         real(WP) :: G
      end function ib_levelset_iface
   end interface

   !> Lightweight IB helper: owns a level set (Gib) and a sharp volume
   !> fraction (VF) computed from it by marching tetrahedra, plus an
   !> explicit-slip wall model (Nib, dudn, dudn2) and an optional
   !> interface-refinement tagger.
   type :: amrib
      class(amrgrid), pointer :: amr => null()
      character(len=:), allocatable :: name
      type(amrdata) :: Gib                                !< Level set (positive in fluid)
      type(amrdata) :: VF                                  !< Fluid volume fraction (sharp)
      type(amrdata) :: Nib                                 !< Unit IB normal (points fluid->solid), 3 comp
      type(amrdata) :: dudn                                !< Wall-normal d(U,V,W)/dn at cell centers, 3 comp
      type(amrdata) :: dudn2                               !< Wall-normal d^2(U,V,W)/dn^2 at cell centers, 3 comp
      procedure(ib_levelset_iface), pointer, nopass :: Gfunc => null()
      real(WP) :: tagging_tol = -1.0_WP                    !< |Gib|<tol gets refined (if add_tagging was called)
   contains
      procedure :: initialize
      procedure :: finalize
      procedure :: apply_IB
      procedure :: update_wall_model
      procedure :: add_tagging
   end type amrib

contains

   !> Initialize: register Gib/VF/Nib as reinit-mode amrdata fields driven by
   !> Gfunc, and allocate the dudn/dudn2 wall-model workspace (interp_none:
   !> fully recomputed by update_wall_model(), never interpolated on regrid)
   subroutine initialize(this, amr, Gfunc, name, ng)
      class(amrib), target, intent(inout) :: this
      class(amrgrid), target, intent(in) :: amr
      procedure(ib_levelset_iface) :: Gfunc
      character(len=*), intent(in), optional :: name
      integer, intent(in), optional :: ng
      integer :: ng_

      ng_ = 1; if (present(ng)) ng_ = ng

      this%amr => amr
      this%name = 'UNNAMED_IB'; if (present(name)) this%name = trim(name)
      this%Gfunc => Gfunc

      call this%Gib%initialize(amr, name=trim(this%name)//'_Gib', ncomp=1, ng=ng_, interp=interp_reinit)
      this%Gib%user_init => dispatch_init_Gib
      this%Gib%parent => this
      call this%Gib%register()

      call this%VF%initialize(amr, name=trim(this%name)//'_VF', ncomp=1, ng=ng_, interp=interp_reinit)
      this%VF%user_init => dispatch_init_VF
      this%VF%parent => this
      call this%VF%register()

      call this%Nib%initialize(amr, name=trim(this%name)//'_Nib', ncomp=3, ng=ng_, interp=interp_reinit)
      this%Nib%user_init => dispatch_init_Nib
      this%Nib%parent => this
      call this%Nib%register()

      call this%dudn%initialize(amr, name=trim(this%name)//'_dudn', ncomp=3, ng=max(ng_,1), interp=interp_none)
      call this%dudn%register()

      call this%dudn2%initialize(amr, name=trim(this%name)//'_dudn2', ncomp=3, ng=max(ng_,1), interp=interp_none)
      call this%dudn2%register()
   end subroutine initialize

   !> Finalize
   subroutine finalize(this)
      class(amrib), intent(inout) :: this
      call this%dudn2%finalize()
      call this%dudn%finalize()
      call this%Nib%finalize()
      call this%VF%finalize()
      call this%Gib%finalize()
      nullify(this%amr)
      nullify(this%Gfunc)
   end subroutine finalize

   ! ============================================================================
   ! DISPATCHERS (module-level) - recover the owning amrib instance via %parent
   ! ============================================================================

   !> Fill Gib directly from Gfunc, at every valid AND ghost cell (no FillPatch)
   subroutine dispatch_init_Gib(this, lvl, time, ba, dm)
      use amrex_amr_module, only: amrex_mfiter, amrex_box, amrex_mfiter_build, amrex_mfiter_destroy
      use messager,         only: die
      class(amrdata), intent(inout) :: this
      integer, intent(in) :: lvl
      real(WP), intent(in) :: time
      type(amrex_boxarray), intent(in) :: ba
      type(amrex_distromap), intent(in) :: dm
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pGib
      real(WP) :: x,y,z
      integer :: i,j,k
      class(amrib), pointer :: owner

      select type (p => this%parent)
       type is (amrib)
         owner => p
       class default
         call die('[amrib dispatch_init_Gib] Gib%parent is not an amrib instance')
      end select

      call amrex_mfiter_build(mfi, ba, dm, tiling=.false.)
      do while (mfi%next())
         bx = mfi%growntilebox(this%ng)
         pGib => this%mf(lvl)%dataptr(mfi)
         do k = bx%lo(3), bx%hi(3)
            z = this%amr%zlo + (real(k,WP)+0.5_WP)*this%amr%dz(lvl)
            do j = bx%lo(2), bx%hi(2)
               y = this%amr%ylo + (real(j,WP)+0.5_WP)*this%amr%dy(lvl)
               do i = bx%lo(1), bx%hi(1)
                  x = this%amr%xlo + (real(i,WP)+0.5_WP)*this%amr%dx(lvl)
                  pGib(i,j,k,1) = owner%Gfunc(x,y,z)
               end do
            end do
         end do
      end do
      call amrex_mfiter_destroy(mfi)
   end subroutine dispatch_init_Gib

   !> Fill VF by marching tetrahedra on Gfunc, at every valid AND ghost cell
   subroutine dispatch_init_VF(this, lvl, time, ba, dm)
      use amrex_amr_module, only: amrex_mfiter, amrex_box, amrex_mfiter_build, amrex_mfiter_destroy
      use mms_geom,         only: marching_tets
      use messager,         only: die
      class(amrdata), intent(inout) :: this
      integer, intent(in) :: lvl
      real(WP), intent(in) :: time
      type(amrex_boxarray), intent(in) :: ba
      type(amrex_distromap), intent(in) :: dm
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pVF
      real(WP), dimension(3,8) :: hex
      real(WP), dimension(8) :: G
      real(WP), dimension(3) :: v_cent,a_cent
      real(WP) :: dx,dy,dz,vol,area
      integer :: i,j,k,n,si,sj,sk
      real(WP), parameter :: VFlo=1.0e-12_WP
      class(amrib), pointer :: owner

      select type (p => this%parent)
       type is (amrib)
         owner => p
       class default
         call die('[amrib dispatch_init_VF] VF%parent is not an amrib instance')
      end select

      dx = this%amr%dx(lvl); dy = this%amr%dy(lvl); dz = this%amr%dz(lvl)
      call amrex_mfiter_build(mfi, ba, dm, tiling=.false.)
      do while (mfi%next())
         bx = mfi%growntilebox(this%ng)
         pVF => this%mf(lvl)%dataptr(mfi)
         do k = bx%lo(3), bx%hi(3); do j = bx%lo(2), bx%hi(2); do i = bx%lo(1), bx%hi(1)
            n = 0
            do sk = 0,1; do sj = 0,1; do si = 0,1
               n = n+1
               hex(:,n) = [this%amr%xlo+real(i+si,WP)*dx, this%amr%ylo+real(j+sj,WP)*dy, this%amr%zlo+real(k+sk,WP)*dz]
               G(n) = owner%Gfunc(hex(1,n), hex(2,n), hex(3,n))
            end do; end do; end do
            call marching_tets(hex, G, vol, area, v_cent, a_cent)
            pVF(i,j,k,1) = vol/(dx*dy*dz)
            if (pVF(i,j,k,1).lt.VFlo) pVF(i,j,k,1) = 0.0_WP
            if (pVF(i,j,k,1).gt.1.0_WP-VFlo) pVF(i,j,k,1) = 1.0_WP
            pVF(i,j,k,1) = max(pVF(i,j,k,1), epsilon(1.0_WP))
         end do; end do; end do
      end do
      call amrex_mfiter_destroy(mfi)
   end subroutine dispatch_init_VF

   subroutine dispatch_init_Nib(this, lvl, time, ba, dm)
      use amrex_amr_module, only: amrex_mfiter, amrex_box, amrex_mfiter_build, amrex_mfiter_destroy
      use messager,         only: die
      class(amrdata), intent(inout) :: this
      integer, intent(in) :: lvl
      real(WP), intent(in) :: time
      type(amrex_boxarray), intent(in) :: ba
      type(amrex_distromap), intent(in) :: dm
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pNib
      real(WP), dimension(3) :: Gx,Gy,Gz
      real(WP) :: x,y,z,dx,dy,dz,Gc,norm,norm_test
      integer :: i,j,k,ii,jj,kk,stx,sty,stz
      class(amrib), pointer :: owner

      select type (p => this%parent)
       type is (amrib)
         owner => p
       class default
         call die('[amrib dispatch_init_Nib] Nib%parent is not an amrib instance')
      end select

      dx = this%amr%dx(lvl); dy = this%amr%dy(lvl); dz = this%amr%dz(lvl)
      call amrex_mfiter_build(mfi, ba, dm, tiling=.false.)
      do while (mfi%next())
         bx = mfi%growntilebox(this%ng)
         pNib => this%mf(lvl)%dataptr(mfi)
         do k = bx%lo(3), bx%hi(3)
            z = this%amr%zlo + (real(k,WP)+0.5_WP)*dz
            do j = bx%lo(2), bx%hi(2)
               y = this%amr%ylo + (real(j,WP)+0.5_WP)*dy
               do i = bx%lo(1), bx%hi(1)
                  x = this%amr%xlo + (real(i,WP)+0.5_WP)*dx
                  Gc = owner%Gfunc(x,y,z)
                  ! Three candidate stencils per direction: centered, backward, forward
                  Gx(1) = (owner%Gfunc(x+dx,y,z)-owner%Gfunc(x-dx,y,z))/(2.0_WP*dx)
                  Gx(2) = (Gc-owner%Gfunc(x-dx,y,z))/dx
                  Gx(3) = (owner%Gfunc(x+dx,y,z)-Gc)/dx
                  Gy(1) = (owner%Gfunc(x,y+dy,z)-owner%Gfunc(x,y-dy,z))/(2.0_WP*dy)
                  Gy(2) = (Gc-owner%Gfunc(x,y-dy,z))/dy
                  Gy(3) = (owner%Gfunc(x,y+dy,z)-Gc)/dy
                  Gz(1) = (owner%Gfunc(x,y,z+dz)-owner%Gfunc(x,y,z-dz))/(2.0_WP*dz)
                  Gz(2) = (Gc-owner%Gfunc(x,y,z-dz))/dz
                  Gz(3) = (owner%Gfunc(x,y,z+dz)-Gc)/dz
                  ! Pick the direction combination closest to unit norm
                  norm = huge(1.0_WP); stx=1; sty=1; stz=1
                  do kk=1,3; do jj=1,3; do ii=1,3
                     norm_test = sqrt(Gx(ii)**2+Gy(jj)**2+Gz(kk)**2)
                     if (abs(norm_test-1.0_WP).lt.abs(norm-1.0_WP)) then
                        norm = norm_test; stx=ii; sty=jj; stz=kk
                     end if
                  end do; end do; end do
                  norm = max(norm, epsilon(1.0_WP))
                  ! Negate: Gfunc is positive=fluid, so -grad(Gfunc) points fluid->solid
                  pNib(i,j,k,1) = -Gx(stx)/norm
                  pNib(i,j,k,2) = -Gy(sty)/norm
                  pNib(i,j,k,3) = -Gz(stz)/norm
               end do
            end do
         end do
      end do
      call amrex_mfiter_destroy(mfi)
   end subroutine dispatch_init_Nib

   ! ============================================================================
   ! PHYSICS
   ! ============================================================================

   !> Compute the wall-model's wall-normal velocity derivatives (dudn,
   !> dudn2) from the current resolved velocity field. Expensive (one
   !> velocity-gradient pass per level); call once per timestep, using a
   !> velocity field with valid ghost cells (e.g. right after fill_velocity).
   !> apply_IB() then reuses these cached fields on every call until the
   !> next update_wall_model() call.
   !>
   !> If second_order=.false. (default), dudn2 is left at zero and apply_IB
   !> uses the 1st-order slip model only (matches wm_reference's validated
   !> production setup: FD Scalar=1, SD Scalar=0).
   subroutine update_wall_model(this, U, V, W, second_order)
      use amrex_amr_module, only: amrex_mfiter, amrex_box
      class(amrib), intent(inout) :: this
      type(amrdata), intent(in) :: U, V, W
      logical, intent(in), optional :: second_order
      logical :: do_2nd
      integer :: lvl,i,j,k
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pU,pV,pW,pNib,pdudn,pdudn2
      real(WP), dimension(1:3,1:3) :: gradU
      real(WP) :: dx,dy,dz,dxi,dyi,dzi

      do_2nd = .false.; if (present(second_order)) do_2nd = second_order

      call this%dudn%setval(0.0_WP)
      call this%dudn2%setval(0.0_WP)

      ! First derivative: dudn(comp,i,j,k) = -gradU(:,comp).Nib(:,i,j,k)
      do lvl = 0, this%amr%clvl()
         dx = this%amr%dx(lvl); dxi = 1.0_WP/dx
         dy = this%amr%dy(lvl); dyi = 1.0_WP/dy
         dz = this%amr%dz(lvl); dzi = 1.0_WP/dz
         call this%amr%mfiter_build(lvl, mfi)
         do while (mfi%next())
            pU => U%mf(lvl)%dataptr(mfi)
            pV => V%mf(lvl)%dataptr(mfi)
            pW => W%mf(lvl)%dataptr(mfi)
            pNib  => this%Nib%mf(lvl)%dataptr(mfi)
            pdudn => this%dudn%mf(lvl)%dataptr(mfi)
            bx = mfi%tilebox()
            do k = bx%lo(3), bx%hi(3); do j = bx%lo(2), bx%hi(2); do i = bx%lo(1), bx%hi(1)
               ! Cell-centered velocity gradient tensor from staggered U/V/W
               gradU(1,1)=        dxi*   (pU(i+1,j,k,1)      -pU(i,j,k,1)        )
               gradU(2,1)=0.25_WP*dyi*sum(pU(i:i+1,j:j+1,k,1)-pU(i:i+1,j-1:j,k,1))
               gradU(3,1)=0.25_WP*dzi*sum(pU(i:i+1,j,k:k+1,1)-pU(i:i+1,j,k-1:k,1))
               gradU(1,2)=0.25_WP*dxi*sum(pV(i:i+1,j:j+1,k,1)-pV(i-1:i,j:j+1,k,1))
               gradU(2,2)=        dyi*   (pV(i,j+1,k,1)      -pV(i,j,k,1)        )
               gradU(3,2)=0.25_WP*dzi*sum(pV(i,j:j+1,k:k+1,1)-pV(i,j:j+1,k-1:k,1))
               gradU(1,3)=0.25_WP*dxi*sum(pW(i:i+1,j,k:k+1,1)-pW(i-1:i,j,k:k+1,1))
               gradU(2,3)=0.25_WP*dyi*sum(pW(i,j:j+1,k:k+1,1)-pW(i,j-1:j,k:k+1,1))
               gradU(3,3)=        dzi*   (pW(i,j,k+1,1)      -pW(i,j,k,1)        )
               pdudn(i,j,k,1) = -sum(gradU(:,1)*pNib(i,j,k,:))
               pdudn(i,j,k,2) = -sum(gradU(:,2)*pNib(i,j,k,:))
               pdudn(i,j,k,3) = -sum(gradU(:,3)*pNib(i,j,k,:))
            end do; end do; end do
         end do
         call this%amr%mfiter_destroy(mfi)
      end do
      call this%dudn%sync()

      if (.not.do_2nd) return

      ! Second derivative: dudn2(comp,i,j,k) = -grad(dudn(comp,:,:,:)).Nib(:,i,j,k)
      do lvl = 0, this%amr%clvl()
         dx = this%amr%dx(lvl); dy = this%amr%dy(lvl); dz = this%amr%dz(lvl)
         call this%amr%mfiter_build(lvl, mfi)
         do while (mfi%next())
            pNib   => this%Nib%mf(lvl)%dataptr(mfi)
            pdudn  => this%dudn%mf(lvl)%dataptr(mfi)
            pdudn2 => this%dudn2%mf(lvl)%dataptr(mfi)
            bx = mfi%tilebox()
            do k = bx%lo(3), bx%hi(3); do j = bx%lo(2), bx%hi(2); do i = bx%lo(1), bx%hi(1)
               pdudn2(i,j,k,:) = -( pNib(i,j,k,1)*(pdudn(i+1,j,k,:)-pdudn(i-1,j,k,:))/(2.0_WP*dx) &
               &                   +pNib(i,j,k,2)*(pdudn(i,j+1,k,:)-pdudn(i,j-1,k,:))/(2.0_WP*dy) &
               &                   +pNib(i,j,k,3)*(pdudn(i,j,k+1,:)-pdudn(i,j,k-1,:))/(2.0_WP*dz) )
            end do; end do; end do
         end do
         call this%amr%mfiter_destroy(mfi)
      end do
      call this%dudn2%sync()
   end subroutine update_wall_model

   !> Reconstruct face velocities at the IB using an explicit slip-velocity
   !> wall model, blended with the resolved interior solution by the
   !> face-averaged volume fraction:
   !>   U <- vf_face*U + (1-vf_face)*(Cslip*delta*dudn + Cslip2*delta^2*dudn2)
   !> with delta=(vf_face*cell_vol)^(1/3) a local near-wall length scale
   !> (same for V,W). Without a prior update_wall_model() call, dudn/dudn2
   !> are zero and this degenerates to plain no-slip penalization (U<-vf*U).
   subroutine apply_IB(this, U, V, W)
      use amrex_amr_module, only: amrex_mfiter, amrex_box
      class(amrib), intent(inout) :: this
      type(amrdata), intent(inout) :: U, V, W
      integer :: lvl,i,j,k
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pU,pV,pW,pVF,pdudn,pdudn2
      real(WP) :: vf_face,delta,cell_vol

      do lvl = 0, this%amr%clvl()
         cell_vol = this%amr%cell_vol(lvl)
         call this%amr%mfiter_build(lvl, mfi)
         do while (mfi%next())
            pVF    => this%VF%mf(lvl)%dataptr(mfi)
            pdudn  => this%dudn%mf(lvl)%dataptr(mfi)
            pdudn2 => this%dudn2%mf(lvl)%dataptr(mfi)

            bx = mfi%nodaltilebox(1)
            pU => U%mf(lvl)%dataptr(mfi)
            do k = bx%lo(3), bx%hi(3); do j = bx%lo(2), bx%hi(2); do i = bx%lo(1), bx%hi(1)
               vf_face = 0.5_WP*(pVF(i-1,j,k,1)+pVF(i,j,k,1))
               delta = (vf_face*cell_vol)**(1.0_WP/3.0_WP)
               pU(i,j,k,1) = vf_face*pU(i,j,k,1)+(1.0_WP-vf_face)*( &
               &  Cslip *delta   *0.5_WP*(pdudn (i-1,j,k,1)+pdudn (i,j,k,1)) &
               & +Cslip2*delta**2*0.5_WP*(pdudn2(i-1,j,k,1)+pdudn2(i,j,k,1)))
            end do; end do; end do

            bx = mfi%nodaltilebox(2)
            pV => V%mf(lvl)%dataptr(mfi)
            do k = bx%lo(3), bx%hi(3); do j = bx%lo(2), bx%hi(2); do i = bx%lo(1), bx%hi(1)
               vf_face = 0.5_WP*(pVF(i,j-1,k,1)+pVF(i,j,k,1))
               delta = (vf_face*cell_vol)**(1.0_WP/3.0_WP)
               pV(i,j,k,1) = vf_face*pV(i,j,k,1)+(1.0_WP-vf_face)*( &
               &  Cslip *delta   *0.5_WP*(pdudn (i,j-1,k,2)+pdudn (i,j,k,2)) &
               & +Cslip2*delta**2*0.5_WP*(pdudn2(i,j-1,k,2)+pdudn2(i,j,k,2)))
            end do; end do; end do

            bx = mfi%nodaltilebox(3)
            pW => W%mf(lvl)%dataptr(mfi)
            do k = bx%lo(3), bx%hi(3); do j = bx%lo(2), bx%hi(2); do i = bx%lo(1), bx%hi(1)
               vf_face = 0.5_WP*(pVF(i,j,k-1,1)+pVF(i,j,k,1))
               delta = (vf_face*cell_vol)**(1.0_WP/3.0_WP)
               pW(i,j,k,1) = vf_face*pW(i,j,k,1)+(1.0_WP-vf_face)*( &
               &  Cslip *delta   *0.5_WP*(pdudn (i,j,k-1,3)+pdudn (i,j,k,3)) &
               & +Cslip2*delta**2*0.5_WP*(pdudn2(i,j,k-1,3)+pdudn2(i,j,k,3)))
            end do; end do; end do
         end do
         call this%amr%mfiter_destroy(mfi)
      end do
   end subroutine apply_IB

   ! ============================================================================
   ! TAGGING (optional convenience)
   ! ============================================================================

   !> Register a generic "refine near the interface" tagger with the grid:
   !> tags fluid cells with |Gib| < tol (near, but outside, the solid).
   subroutine add_tagging(this, tol)
      use iso_c_binding, only: c_loc
      class(amrib), target, intent(inout) :: this
      real(WP), intent(in) :: tol
      this%tagging_tol = tol
      select type (this)
       type is (amrib)
         call this%amr%add_tagging(dispatch_tagging, c_loc(this))
      end select
   end subroutine add_tagging

   !> amrgrid-registered tagging dispatcher: signature must be (ctx,lvl,time,tags)
   subroutine dispatch_tagging(ctx, lvl, time, tags_ptr)
      use iso_c_binding,    only: c_ptr, c_f_pointer, c_char
      use amrex_amr_module, only: amrex_mfiter, amrex_box, amrex_tagboxarray
      use amrgrid_class,    only: SETtag
      type(c_ptr), intent(in) :: ctx
      integer, intent(in) :: lvl
      real(WP), intent(in) :: time
      type(c_ptr), intent(in) :: tags_ptr
      type(amrib), pointer :: this
      type(amrex_tagboxarray) :: tags
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      character(kind=c_char), dimension(:,:,:,:), contiguous, pointer :: tagarr
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pGib
      real(WP) :: dx,dy,dz,delta,check
      integer :: i,j,k

      call c_f_pointer(ctx, this)
      tags = tags_ptr

      dx = this%amr%dx(lvl); dy = this%amr%dy(lvl); dz = this%amr%dz(lvl)
      delta=(dx*dy*dz)**(1.0_WP/3.0_WP)

      call this%amr%mfiter_build(lvl, mfi)
      do while (mfi%next())
         bx = mfi%tilebox()
         tagarr => tags%dataPtr(mfi)
         pGib => this%Gib%mf(lvl)%dataptr(mfi)
         do k = bx%lo(3), bx%hi(3); do j = bx%lo(2), bx%hi(2); do i = bx%lo(1), bx%hi(1)
            check=abs(pGib(i,j,k,1))/delta
            if (check.lt.this%tagging_tol .and. pGib(i,j,k,1).gt.0.0_WP) tagarr(i,j,k,1) = SETtag
         end do; end do; end do
      end do
      call this%amr%mfiter_destroy(mfi)
   end subroutine dispatch_tagging

end module amrib_class
