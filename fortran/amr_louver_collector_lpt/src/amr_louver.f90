!> Test amrincomp solver - advection test with time loop
module mod_louver
   use precision,         only: WP
   use amrviz_class,      only: amrviz
   use amrlpt_class,      only: amrlpt
   use amrlptviz_class,   only: amrlptviz
   use amrgrid_class,     only: amrgrid
   use amrincomp_class,   only: amrincomp
   use amrdata_class,     only: amrdata, interp_none
   use amrib_class,       only: amrib
   use timetracker_class, only: timetracker
   use event_class,       only: event
   use monitor_class,     only: monitor
   use messager,          only: log
   use string,            only: itoa, rtoa, str_medium
   use amrio_class,       only: amrio
   implicit none
   private

   public :: louver_simulation 

   ! Grid
   type(amrgrid), allocatable, target :: amr

   ! Solver data
   type(timetracker) :: time
   type(amrincomp), allocatable, target :: fs
   type(amrlpt),      target :: lp
   type(amrib), allocatable :: ibw
   type(amrdata),   allocatable :: resU, resV, resW

   ! CRW (particle SGS stochastic model) support fields: visc_sgs is the
   ! SGS-only dynamic viscosity (fs%visc minus the constant molecular part),
   ! tau_sgs is the resulting SGS Reynolds-stress-like tensor tau_ij=-2*nu_t*S_ij
   ! (6 comps: 1=11,2=22,3=33,4=12,5=23,6=13; see compute_tau_sgs/amrlpt_class%get_B)
   type(amrdata), allocatable :: visc_sgs, tau_sgs

   ! Visualization
   type(amrviz), allocatable :: viz
   type(amrlptviz) :: lptviz
   type(event) :: viz_evt, slice_evt, regrid_evt

   ! Flow conditions
   real(WP) :: Ubulk       !< Bulk velocity
   real(WP) :: visc_molecular !< Constant molecular (dynamic) viscosity
   
   ! Regrid
   real(WP) :: gib_tagging_tol       !< Tagging tolerance for levelset
   real(WP) :: tagging_threshold     !< Tagging tolerance for flow variable-based taggers 
   real(WP) :: re_tagging_threshold  !< Tagging tolerance for flow variable-based taggers 

   ! Geometry - louver blade array lives in the xy plane and is extruded along z.
   ! x remains the open, periodic-free streamwise (inlet/outlet) direction.
   integer  :: n_blades                        !< Number of blades
   real(WP) :: blade_L                         !< Long leg centerline length
   real(WP) :: blade_A                         !< Short foot centerline length
   real(WP) :: blade_thickness                 !< Blade thickness (measured normal to each leg)
   real(WP) :: blade_pitch                     !< Spacing between successive feet along the baseline
   real(WP) :: blade_theta                     !< Foot angle from +x [rad]
   real(WP) :: blade_phi                       !< Bend angle from foot to leg [rad]
   real(WP) :: blade_origin_x, blade_origin_y  !< First foot's starting centerline point
   real(WP), allocatable :: bladeX(:,:), bladeY(:,:)  !< Precomputed blade polygon vertices (6,n_blades)

   ! Open collector wall: one nonconvex polygon in xy, extruded along z.
   ! The cavity/mouth remain fluid; an optional angled lip extends into it.
   real(WP), allocatable :: collectorX(:), collectorY(:)
   logical :: lip_enabled = .false. !< Optional flush downward collector plate
   real(WP) :: lip_length, lip_angle, lip_thickness !< Metres, radians, metres
   real(WP), allocatable :: lipX(:), lipY(:)

   ! Channel/duct walls (y lateral sides, z top/bottom) are represented via the
   ! level-set (Gib), not domain BCs. "Min/Max y" and "Min/Max z" from the
   ! input specify the FLUID duct bounds; the AMR domain itself is grown
   ! outward by "Wall thickness" on each side, so the duct height/width is
   ! unaffected by the chosen wall thickness. y is periodic at the AMR level;
   ! z is NOT (see "Drain diameter" below: the z-lo wall has a drilled drain
   ! hole for actual outflow, which periodicity would otherwise defeat).
   real(WP) :: wall_thickness       !< Solid wall thickness (applied on each side, y and z)
   real(WP) :: duct_ylo, duct_yhi   !< Fluid duct bounds in y (user-specified channel height)
   real(WP) :: duct_zlo, duct_zhi   !< Fluid duct bounds in z (user-specified channel width)

   ! Drain: a circular hole drilled through the z-lo wall (only that wall;
   ! the duct interior, z-hi wall, and y walls are untouched), through which
   ! flow and particles can actually leave the domain at z-lo. Defaults
   ! (sentinel huge(1.0_WP), resolved once the collector geometry is known)
   ! center it on the collector footprint; can be overridden in the input.
   real(WP) :: drain_diameter      !< Drain hole diameter (m)
   real(WP) :: drain_radius        !< = 0.5*drain_diameter, precomputed once
   real(WP) :: drain_x, drain_y    !< Drain hole center (m), in the xy plane

   ! Particle injection
   real(WP) :: inj_mfr,inj_dmean,inj_dsd,inj_dmin,inj_dmax,inj_dshift,inj_d
   real(WP) :: inj_residual=0.0_WP
   real(WP) :: injectStart
   real(WP), dimension(3) :: inj_pos,inj_vel

   ! Math constant
   real(WP), parameter :: pi = acos(-1.0_WP)

   ! Restart/checkpoint data (flow fields only; LPT restart is not supported)
   type(amrio) :: io
   type(event) :: save_evt
   character(len=str_medium) :: restart_dir
   logical :: restarted
   real(WP) :: restart_time

   ! Monitoring
   type(monitor) :: mfile, cflfile, consfile, gridfile, lptfile

contains

   !> Fill fs%visc uniformly with the constant molecular viscosity on every
   !> currently active level (fs%visc is a spatially-resolved amrdata field;
   !> new/changed levels are reset to zero by amrincomp on init/regrid)
   subroutine set_viscosity()
      integer :: lvl
      do lvl = 0, amr%clvl()
         call fs%visc%setval(val=visc_molecular, lvl=lvl)
      end do
   end subroutine set_viscosity

   !> Compute the SGS Reynolds-stress-like tensor tau_sgs_ij=-2*nu_t*S_ij
   !> (component order 1=11,2=22,3=33,4=12,5=23,6=13, matching
   !> amrlpt_class%get_B's expected tau_sgs convention) at cell centers from
   !> the current (mid-time) resolved velocity field and the SGS-only
   !> kinematic eddy viscosity nu_t=visc_sgs/fs%rho. Must be called AFTER
   !> visc_sgs has been updated for this timestep (visc_sgs=fs%visc-visc_molecular,
   !> i.e. after fs%add_vreman). The velocity-gradient stencil mirrors the
   !> one used internally by the Vreman SGS model (amrsgs::get_vreman).
   subroutine compute_tau_sgs()
      use amrex_amr_module, only: amrex_mfiter, amrex_box
      integer :: lvl,i,j,k
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pU,pV,pW,pViscSgs,pTau
      real(WP) :: dxi,dyi,dzi,nut
      real(WP), dimension(3,3) :: gradU
      do lvl = 0, amr%clvl()
         dxi=1.0_WP/amr%dx(lvl); dyi=1.0_WP/amr%dy(lvl); dzi=1.0_WP/amr%dz(lvl)
         call amr%mfiter_build(lvl, mfi)
         do while (mfi%next())
            pU=>fs%U%mf(lvl)%dataptr(mfi); pV=>fs%V%mf(lvl)%dataptr(mfi); pW=>fs%W%mf(lvl)%dataptr(mfi)
            pViscSgs=>visc_sgs%mf(lvl)%dataptr(mfi)
            pTau=>tau_sgs%mf(lvl)%dataptr(mfi)
            bx=mfi%tilebox()
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
               ! Cell-centered velocity gradient tensor from staggered U/V/W
               ! (identical stencil to the Vreman model): gradU(dir,comp)=d(u_comp)/dx_dir
               gradU(1,1)=        dxi*   (pU(i+1,j,k,1)      -pU(i,j,k,1)        )
               gradU(2,1)=0.25_WP*dyi*sum(pU(i:i+1,j:j+1,k,1)-pU(i:i+1,j-1:j,k,1))
               gradU(3,1)=0.25_WP*dzi*sum(pU(i:i+1,j,k:k+1,1)-pU(i:i+1,j,k-1:k,1))
               gradU(1,2)=0.25_WP*dxi*sum(pV(i:i+1,j:j+1,k,1)-pV(i-1:i,j:j+1,k,1))
               gradU(2,2)=        dyi*   (pV(i,j+1,k,1)      -pV(i,j,k,1)        )
               gradU(3,2)=0.25_WP*dzi*sum(pV(i,j:j+1,k:k+1,1)-pV(i,j:j+1,k-1:k,1))
               gradU(1,3)=0.25_WP*dxi*sum(pW(i:i+1,j,k:k+1,1)-pW(i-1:i,j,k:k+1,1))
               gradU(2,3)=0.25_WP*dyi*sum(pW(i,j:j+1,k:k+1,1)-pW(i,j-1:j,k:k+1,1))
               gradU(3,3)=        dzi*   (pW(i,j,k+1,1)      -pW(i,j,k,1)        )
               ! SGS kinematic eddy viscosity
               nut=pViscSgs(i,j,k,1)/fs%rho
               ! tau_ij=-2*nu_t*S_ij, S_ij=0.5*(dui/dxj+duj/dxi)
               pTau(i,j,k,1)=-2.0_WP*nut* gradU(1,1)
               pTau(i,j,k,2)=-2.0_WP*nut* gradU(2,2)
               pTau(i,j,k,3)=-2.0_WP*nut* gradU(3,3)
               pTau(i,j,k,4)=-2.0_WP*nut*0.5_WP*(gradU(2,1)+gradU(1,2))
               pTau(i,j,k,5)=-2.0_WP*nut*0.5_WP*(gradU(3,2)+gradU(2,3))
               pTau(i,j,k,6)=-2.0_WP*nut*0.5_WP*(gradU(3,1)+gradU(1,3))
            end do; end do; end do
         end do
         call amr%mfiter_destroy(mfi)
      end do
      ! Fill ghosts so particle-position trilinear interpolation near AMR
      ! level/box boundaries reads valid data
      call tau_sgs%fill(time=time%t)
   end subroutine compute_tau_sgs

   !> Dirichlet velocity BC hook for the inflow (x-lo, face=1) only. y/z are
   !> periodic (walls represented by the level-set/VF penalization instead),
   !> and x-hi is foextrap, so face=1 is the only face ever passed here.
   subroutine velocity_bc(solver,lvl,time,face,bx,comp,p)
      use amrex_amr_module, only: amrex_box
      class(amrincomp), intent(in) :: solver
      integer, intent(in) :: lvl
      real(WP), intent(in) :: time
      integer, intent(in) :: face
      type(amrex_box), intent(in) :: bx
      character(len=1), intent(in) :: comp
      real(WP), dimension(:,:,:,:), contiguous, pointer :: p
      integer :: i,j,k
      select case(comp)
      case ('U')
         do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
            p(i,j,k,1)=0.5_WP*(cell_VF(lvl,i-1,j,k)+cell_VF(lvl,i,j,k))*Ubulk
         end do; end do; end do
      case ('V','W')
         do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
            p(i,j,k,1)=0.0_WP
         end do; end do; end do
      end select
   end subroutine velocity_bc

   ! ============================================================================
   ! LOUVER + DUCT-WALL GEOMETRY (pure level-set function for amrib_class)
   ! ============================================================================

   ! Compute the distance between a point x and a line segment v1--v2
   pure real(WP) function point_segment_distance(x, y, v1, v2)
      implicit none
      real(WP), intent(in) :: x, y
      real(WP), intent(in) :: v1(2), v2(2)
      real(WP) :: seg(2), t, proj(2), dx(2)
      seg = v2 - v1
      if (dot_product(seg, seg) == 0.0) then
         ! Degenerate segment (point)
         point_segment_distance = sqrt(sum(([x,y] - v1)**2))
         return
      end if
      t = dot_product([x,y] - v1, seg) / dot_product(seg, seg)
      t = max(0.0_WP, min(1.0_WP, t))
      proj = v1 + t * seg
      dx = [x,y] - proj
      point_segment_distance = sqrt(sum(dx**2))
   end function point_segment_distance

   ! Ray casting algorithm: returns .true. if point is inside polygon
   pure logical function is_inside_polygon(x, y, Xv, Yv, nvert)
      implicit none
      real(WP), intent(in) :: x, y
      real(WP), intent(in) :: Xv(:), Yv(:)
      integer, intent(in) :: nvert
      integer :: i, j
      logical :: c
      real(WP) :: x1, y1, x2, y2, xcross
      c = .false.
      j = nvert
      do i = 1, nvert
         x1 = Xv(i); y1 = Yv(i)
         x2 = Xv(j); y2 = Yv(j)
         if ( ((y1 > y) .neqv. (y2 > y)) ) then
            xcross = x1 + (y - y1) * (x2 - x1) / (y2 - y1)
            if (xcross > x) c = .not. c
         end if
         j = i
      end do
      is_inside_polygon = c
   end function is_inside_polygon

   ! Signed distance to a (possibly non-convex) polygon: negative inside
   ! (solid), positive outside (fluid); magnitude is distance to the nearest
   ! edge. Mirrors polygon_distance in louver.jl.
   pure real(WP) function polygon_distance(x, y, Xv, Yv, nvert)
      implicit none
      real(WP), intent(in) :: x, y
      real(WP), intent(in) :: Xv(:), Yv(:)
      integer, intent(in) :: nvert
      real(WP) :: d
      integer :: ii, jj
      d = huge(1.0_WP)
      jj = nvert
      do ii = 1, nvert
         d = min(d, point_segment_distance(x, y, [Xv(jj),Yv(jj)], [Xv(ii),Yv(ii)]))
         jj = ii
      end do
      if (is_inside_polygon(x, y, Xv, Yv, nvert)) then
         polygon_distance = -d
      else
         polygon_distance = d
      end if
   end function polygon_distance

   ! Returns .true. if segments a--b and c--d intersect (inclusive of touching endpoints)
   pure logical function edges_intersect(a, b, c, d)
      implicit none
      real(WP), intent(in) :: a(2), b(2), c(2), d(2)
      real(WP) :: ab(2), cd(2), s1, s2, s3, s4
      logical :: boxes_overlap
      ab = b - a; cd = d - c
      s1 = ab(1)*(c(2)-a(2)) - ab(2)*(c(1)-a(1))
      s2 = ab(1)*(d(2)-a(2)) - ab(2)*(d(1)-a(1))
      s3 = cd(1)*(a(2)-c(2)) - cd(2)*(a(1)-c(1))
      s4 = cd(1)*(b(2)-c(2)) - cd(2)*(b(1)-c(1))
      boxes_overlap = max(min(a(1),b(1)),min(c(1),d(1))) .le. min(max(a(1),b(1)),max(c(1),d(1))) .and. &
      &               max(min(a(2),b(2)),min(c(2),d(2))) .le. min(max(a(2),b(2)),max(c(2),d(2)))
      edges_intersect = boxes_overlap .and. &
      &  ((s1 .le. 0.0_WP .and. 0.0_WP .le. s2) .or. (s2 .le. 0.0_WP .and. 0.0_WP .le. s1)) .and. &
      &  ((s3 .le. 0.0_WP .and. 0.0_WP .le. s4) .or. (s4 .le. 0.0_WP .and. 0.0_WP .le. s3))
   end function edges_intersect

   ! Returns .true. if polygons (Xa,Ya) and (Xb,Yb) overlap or touch
   pure logical function polygons_overlap(Xa, Ya, na, Xb, Yb, nb)
      implicit none
      real(WP), intent(in) :: Xa(:), Ya(:), Xb(:), Yb(:)
      integer, intent(in) :: na, nb
      integer :: ii, jj, ni, nj
      polygons_overlap = .false.
      do ii = 1, na
         ni = mod(ii, na) + 1
         do jj = 1, nb
            nj = mod(jj, nb) + 1
            if (edges_intersect([Xa(ii),Ya(ii)], [Xa(ni),Ya(ni)], [Xb(jj),Yb(jj)], [Xb(nj),Yb(nj)])) then
               polygons_overlap = .true.
               return
            end if
         end do
      end do
      if (polygon_distance(Xa(1), Ya(1), Xb, Yb, nb) .le. 0.0_WP) polygons_overlap = .true.
      if (polygon_distance(Xb(1), Yb(1), Xa, Ya, na) .le. 0.0_WP) polygons_overlap = .true.
   end function polygons_overlap

   !> One-time setup: validate the louver parameters (mirrors the LouverArray
   !> constructor in louver.jl), precompute each blade's hexagonal outline
   !> (6 vertices), and reject overlapping/touching blades. Must be called
   !> once, before ibw%initialize, so that louver_levelset (a PURE function)
   !> has bladeX/bladeY ready to read.
   subroutine setup_louver_geometry()
      use messager, only: die
      real(WP) :: h, ux, uy, vx, vy, nux, nuy, nvx, nvy, miterx, mitery
      real(WP) :: px, py, elbowx, elbowy, tipx, tipy
      integer :: kb, jb

      if (n_blades .lt. 1) call die('[setup_louver_geometry] Number of blades must be a positive integer')
      if (min(blade_L, blade_A, blade_thickness, blade_pitch) .le. 0.0_WP) &
      &  call die('[setup_louver_geometry] blade lengths (L, A, thickness, pitch) must be positive')
      if (abs(blade_phi) .ge. pi) call die('[setup_louver_geometry] blade bend angle phi must lie strictly between -180 and 180 degrees')
      h = 0.5_WP*blade_thickness
      ux = cos(blade_theta);                 uy = sin(blade_theta)
      vx = cos(blade_theta+blade_phi);       vy = sin(blade_theta+blade_phi)
      nux = -uy; nuy = ux
      nvx = -vy; nvy = vx
      if (h*abs(tan(0.5_WP*blade_phi)) .ge. min(blade_A, blade_L)) &
      &  call die('[setup_louver_geometry] blade thickness is too large for this bend and leg lengths')
      miterx = (h/(1.0_WP+(ux*vx+uy*vy)))*(nux+nvx)
      mitery = (h/(1.0_WP+(ux*vx+uy*vy)))*(nuy+nvy)

      if (allocated(bladeX)) deallocate(bladeX, bladeY)
      allocate(bladeX(6,n_blades), bladeY(6,n_blades))
      do kb = 1, n_blades
         px = blade_origin_x + real(kb-1,WP)*blade_pitch*ux
         py = blade_origin_y + real(kb-1,WP)*blade_pitch*uy
         elbowx = px + blade_A*ux; elbowy = py + blade_A*uy
         tipx = elbowx + blade_L*vx; tipy = elbowy + blade_L*vy
         bladeX(1,kb) = px     + h*nux;  bladeY(1,kb) = py     + h*nuy
         bladeX(2,kb) = elbowx + miterx; bladeY(2,kb) = elbowy + mitery
         bladeX(3,kb) = tipx   + h*nvx;  bladeY(3,kb) = tipy   + h*nvy
         bladeX(4,kb) = tipx   - h*nvx;  bladeY(4,kb) = tipy   - h*nvy
         bladeX(5,kb) = elbowx - miterx; bladeY(5,kb) = elbowy - mitery
         bladeX(6,kb) = px     - h*nux;  bladeY(6,kb) = py     - h*nuy
      end do

      ! Reject overlapping/touching blades
      do kb = 1, n_blades
         do jb = kb+1, n_blades
            if (polygons_overlap(bladeX(:,kb), bladeY(:,kb), 6, bladeX(:,jb), bladeY(:,jb), 6)) &
            &  call die('[setup_louver_geometry] louver blades '//itoa(kb)//' and '//itoa(jb)//' overlap or touch; increase pitch or change geometry')
         end do
      end do
   end subroutine setup_louver_geometry

   subroutine setup_collector_geometry(xleft, xright, ybottom, rleft, rright, thickness, narc)
      use messager, only: die
      real(WP), intent(in) :: xleft, xright, ybottom, rleft, rright, thickness
      integer, intent(in) :: narc ! segments per quarter-circle
      real(WP) :: cx(2), cy(2), radius(2), h, angle, rr
      integer :: side, k, n, arc, j, kb
      ! xleft/xright are lip CENTERLINE x coordinates.
      ! ybottom is the common bottom CENTERLINE y coordinate.
      ! Centers make the bottom connector tangent to both quarter-circles.
      h = 0.5_WP*thickness
      if (narc < 1 .or. thickness <= 0.0_WP) &
         call die('[setup_collector_geometry] Invalid collector resolution/thickness')
      if (min(rleft,rright) <= h) &
         call die('[setup_collector_geometry] Collector inner radius must be positive')
      if (xright-xleft <= rleft+rright) &
         call die('[setup_collector_geometry] Collector bottom connector must have positive length')
      cx = [xleft+rleft, xright-rright]
      cy = [ybottom+rleft, ybottom+rright]
      radius = [rleft, rright]
      if (allocated(collectorX)) deallocate(collectorX, collectorY)
      allocate(collectorX(4*(narc+1)),collectorY(4*(narc+1)))
      n = 0
      ! Outer contour: left lip -> left arc -> bottom line -> right arc -> right lip.
      ! Inner contour: right lip -> right arc reversed -> bottom line -> left arc reversed.
      ! Implicit edges between arcs are the two bottom straight segments.
      ! Transition outer->inner and final closure provide the two lip end caps.
      do side=1,2
         do k=1,2*(narc+1)
            if (side==1) then
               j=k
               rr=h
            else
               j=2*(narc+1)+1-k
               rr=-h
            end if
            arc=(j-1)/(narc+1)+1
            angle=pi+real(arc-1,WP)*pi/2.0_WP &
                 +real(mod(j-1,narc+1),WP)*pi/(2.0_WP*real(narc,WP))
            n=n+1
            collectorX(n)=cx(arc)+(radius(arc)+rr)*cos(angle)
            collectorY(n)=cy(arc)+(radius(arc)+rr)*sin(angle)
         end do
      end do
      ! Reject unintended clipping and blade contact. Upper lip intentionally
      ! overlaps the upper duct wall, but stays within the grown AMR domain.
      if (minval(collectorX) <= amr%xlo .or. maxval(collectorX) >= amr%xhi .or. &
          minval(collectorY) <= duct_ylo .or. maxval(collectorY) > amr%yhi) &
         call die('[setup_collector_geometry] Collector does not fit in the domain')
      do kb=1,n_blades
         if (polygons_overlap(collectorX,collectorY,size(collectorX),bladeX(:,kb),bladeY(:,kb),6)) &
            call die('[setup_collector_geometry] Collector overlaps or touches a blade')
      end do
   end subroutine setup_collector_geometry

   ! Clip a convex polygon to one coordinate half-plane (at most 8 vertices).
   subroutine clip_lip_polygon(q, n, axis, bound, keep_below)
      real(WP), intent(inout) :: q(2,8)
      integer, intent(inout) :: n
      integer, intent(in) :: axis
      real(WP), intent(in) :: bound
      logical, intent(in) :: keep_below
      real(WP) :: out(2,8), a(2), b(2), point(2), t
      logical :: ain, bin
      integer :: i, m
      m=0
      out=0.0_WP
      a=q(:,n)
      do i=1,n
         b=q(:,i)
         if (keep_below) then
            ain=a(axis)<=bound; bin=b(axis)<=bound
         else
            ain=a(axis)>=bound; bin=b(axis)>=bound
         end if
         if (ain .neqv. bin) then
            t=(bound-a(axis))/(b(axis)-a(axis))
            point=a+t*(b-a)
            point(axis)=bound
            m=m+1; out(:,m)=point
         end if
         if (bin) then
            m=m+1; out(:,m)=b
         end if
         a=b
      end do
      n=m
      q=out
   end subroutine clip_lip_polygon

   ! Match the Julia preview: rectangular plate, clipped flush at the mouth.
   ! Only the attachment overlaps the collector. The geometry is extruded in z.
   subroutine setup_collector_lip(xleft, ylip, collector_thickness)
      use messager, only: die
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      real(WP), intent(in) :: xleft, ylip, collector_thickness
      real(WP) :: u(2), normal(2), origin(2), a(2), b(2), hn(2)
      real(WP) :: q(2,8), freeq(2,4), allowance
      integer :: n, kb
      if (allocated(lipX)) deallocate(lipX,lipY)
      if (.not. lip_enabled) return
      if (.not. all(ieee_is_finite([lip_length,lip_angle,lip_thickness]))) &
         call die('[setup_collector_lip] Lip parameters must be finite')
      if (min(lip_length,lip_thickness)<=0.0_WP) &
         call die('[setup_collector_lip] Lip length and thickness must be positive')
      if (lip_angle<=-pi/2.0_WP .or. lip_angle>=0.0_WP) &
         call die('[setup_collector_lip] Lip angle must be between -90 and 0 degrees')
      u=[cos(lip_angle),sin(lip_angle)]
      normal=[-u(2),u(1)]
      origin=[xleft,ylip]
      hn=0.5_WP*lip_thickness*normal
      a=origin-collector_thickness*u
      b=origin+lip_length*u
      q=0.0_WP
      q(:,1)=a+hn; q(:,2)=b+hn; q(:,3)=b-hn; q(:,4)=a-hn
      n=4
      call clip_lip_polygon(q,n,2,ylip,.true.)
      if (n<3) call die('[setup_collector_lip] Degenerate clipped lip')
      call clip_lip_polygon(q,n,1,xleft-0.5_WP*collector_thickness,.false.)
      if (n<3) call die('[setup_collector_lip] Degenerate clipped lip')
      allocate(lipX(n),lipY(n))
      lipX=q(1,1:n); lipY=q(2,1:n)
      if (minval(lipX)<=amr%xlo .or. maxval(lipX)>=amr%xhi .or. &
          minval(lipY)<=duct_ylo .or. maxval(lipY)>=duct_yhi) &
         call die('[setup_collector_lip] Lip must fit inside the fluid duct')
      if (.not. polygons_overlap(lipX,lipY,n,collectorX,collectorY,size(collectorX))) &
         call die('[setup_collector_lip] Lip is disconnected from collector')
      allowance=2.0_WP*max(collector_thickness,lip_thickness)
      if (lip_length>allowance) then
         a=origin+allowance*u
         freeq(:,1)=a+hn; freeq(:,2)=b+hn
         freeq(:,3)=b-hn; freeq(:,4)=a-hn
         if (polygons_overlap(freeq(1,:),freeq(2,:),4,collectorX,collectorY,size(collectorX))) &
            call die('[setup_collector_lip] Lip hits collector away from its joint; shorten or raise it')
      end if
      do kb=1,n_blades
         if (polygons_overlap(lipX,lipY,n,bladeX(:,kb),bladeY(:,kb),6)) &
            call die('[setup_collector_lip] Lip overlaps or touches a blade')
      end do
   end subroutine setup_collector_lip

   !> Level set for amrib_class: positive in the fluid, negative in the
   !> solid. Union of the louver blade array (see louver.jl) living in the xy
   !> plane and extruded along z, the open collector wall, and the duct walls at the fluid bounds
   !> (duct_ylo/yhi, duct_zlo/zhi); x is left open as the streamwise
   !> (inlet/outlet) direction. A circular drain hole is then cut through the
   !> z-lo wall only (see drain_x/drain_y/drain_radius), by CSG union (max)
   !> with a cylinder-intersect-halfspace "hole" primitive: this leaves the
   !> base geometry above untouched and composes cleanly regardless of how
   !> d_blade/d_wall/collector/lip combine.
   pure function louver_levelset(x,y,z) result(G)
      real(WP), intent(in) :: x,y,z
      real(WP) :: G
      real(WP) :: d_blade, d_wall, d_hole
      integer :: kb
      d_blade = polygon_distance(x, y, bladeX(:,1), bladeY(:,1), 6)
      do kb = 2, n_blades
         d_blade = min(d_blade, polygon_distance(x, y, bladeX(:,kb), bladeY(:,kb), 6))
      end do
      d_wall = min(y - duct_ylo, duct_yhi - y)
      d_wall = min(d_wall, z - duct_zlo)
      d_wall = min(d_wall, duct_zhi - z)
      ! MIN gives the solid union (negative in any solid component).
      G = min(d_blade, d_wall, &
              polygon_distance(x,y,collectorX,collectorY,size(collectorX)))
      if (lip_enabled) G=min(G,polygon_distance(x,y,lipX,lipY,size(lipX)))
      ! Drain hole: intersection (MIN) of "inside the drain circle in xy" and
      ! "at or below the z-lo wall" (z<=duct_zlo), so it can only ever open
      ! the z-lo wall band, never the duct interior, z-hi wall, or y walls.
      ! Unioned (MAX) with the base geometry to carve it open regardless of
      ! what it overlaps (wall, blade, or collector).
      d_hole = min(drain_radius - sqrt((x-drain_x)**2+(y-drain_y)**2), duct_zlo - z)
      G = max(G, d_hole)
   end function louver_levelset

   !> Exact cell volume fraction at (lvl,i,j,k), re-evaluated directly from
   !> louver_levelset via marching tetrahedra - identical formula to
   !> amrib_class's VF field, so BC fills and the IB stay consistent without
   !> having to cross-reference ibw%VF's multifab/mfiter from here.
   function cell_VF(lvl,i,j,k) result(vf)
      use mms_geom, only: marching_tets
      integer, intent(in) :: lvl,i,j,k
      real(WP) :: vf
      real(WP), dimension(3,8) :: hex
      real(WP), dimension(8) :: G
      real(WP), dimension(3) :: v_cent,a_cent
      real(WP) :: dx,dy,dz,vol,area
      integer :: n,si,sj,sk
      dx=amr%dx(lvl); dy=amr%dy(lvl); dz=amr%dz(lvl)
      n=0
      do sk=0,1; do sj=0,1; do si=0,1
         n=n+1
         hex(:,n)=[amr%xlo+real(i+si,WP)*dx, amr%ylo+real(j+sj,WP)*dy, amr%zlo+real(k+sk,WP)*dz]
         G(n)=louver_levelset(hex(1,n),hex(2,n),hex(3,n))
      end do; end do; end do
      call marching_tets(hex,G,vol,area,v_cent,a_cent)
      vf=vol/(dx*dy*dz)
   end function cell_VF

   !! LPT !!
   subroutine louver_inject(this,dt)
      use amrlpt_class, only: amrlpt,part,PART_MOVES,PART_COLLIDES,PART_EXCHANGES
      use precision,    only: I8
      use mathtools,    only: Pi,twoPi
      use random,       only: random_uniform,random_lognormal
      use messager,     only: warn
      implicit none
      class(amrlpt), intent(inout) :: this
      real(WP), intent(in) :: dt
      real(WP) :: Mgoal,Madded,dp,r,theta
      real(WP), dimension(3) :: pos,glo,ghi
      integer(I8) :: n_inj,ncap,j,ngather,ntries
      integer(I8), parameter :: max_tries=10000
      type(part), dimension(:), allocatable :: pnew,tmp
      real(WP), dimension(:,:), allocatable :: near   !< x,y,z,d of existing particles near the disk
      real(WP) :: ySample, zSample
      logical :: overlap
      if (inj_mfr.le.0.0_WP) return
      if (time%t.lt.injectStart) return
      Mgoal=inj_mfr*dt+inj_residual; Madded=0.0_WP; n_inj=0
      ! Existing particles near the injection disk
      glo=[inj_pos(1)-inj_dmax,duct_ylo+inj_dmax,duct_zlo-inj_dmax]
      ghi=[inj_pos(1)+inj_dmax,duct_yhi-inj_dmax,duct_zhi+inj_dmax]
      ! Gathered inline as plain doubles: gfortran 11 mishandles amrlpt%gather_region's allocatable
      ! intent(out) array of the bind(C) part type (wrong size on return, heap corruption; stock example too)
      gather_near: block
         use mpi_f08,          only: MPI_ALLGATHER,MPI_ALLGATHERV,MPI_INTEGER
         use parallel,         only: MPI_REAL_WP
         use amrex_amr_module, only: amrex_mfiter
         type(amrex_mfiter) :: mfi
         type(part), dimension(:), pointer :: p
         real(WP), dimension(:,:), allocatable :: buf
         integer, dimension(:), allocatable :: rc,rd
         integer(I8) :: np_,m
         integer :: lvl,nloc,ntot,ierr,i,pass
         nloc=0
         do pass=1,2
            if (pass.eq.2) then
               allocate(buf(4,max(nloc,1))); nloc=0
            end if
            do lvl=0,this%amr%clvl()
               call this%mfiter_build(lvl,mfi)
               do while (mfi%next())
                  call this%get_particles(lvl,mfi,p,np_)
                  do m=1,np_
                     if (any(p(m)%pos.lt.glo).or.any(p(m)%pos.gt.ghi)) cycle
                     nloc=nloc+1
                     if (pass.eq.2) buf(:,nloc)=[p(m)%pos,p(m)%d]
                  end do
               end do
               call this%mfiter_destroy(mfi)
            end do
         end do
         allocate(rc(this%amr%nproc),rd(this%amr%nproc))
         call MPI_ALLGATHER(4*nloc,1,MPI_INTEGER,rc(1),1,MPI_INTEGER,this%amr%comm,ierr)
         rd(1)=0
         do i=2,this%amr%nproc
            rd(i)=rd(i-1)+rc(i-1)
         end do
         ntot=sum(rc)/4
         allocate(near(4,max(ntot,1)))
         ! First elements, not whole arrays: Cray MPICH's mpi_f08 corrupts gfortran 11 array descriptors
         call MPI_ALLGATHERV(buf(1,1),4*nloc,MPI_REAL_WP,near(1,1),rc,rd,MPI_REAL_WP,this%amr%comm,ierr)
         ngather=int(ntot,I8)
      end block gather_near
      ! Root creates the particles
      if (this%amr%amRoot) then
         ncap=100; allocate(pnew(ncap))
         inject_loop: do while (Madded.lt.Mgoal)
            n_inj=n_inj+1
            if (n_inj.gt.ncap) then
               ncap=2*ncap; allocate(tmp(ncap)); tmp(1:n_inj-1)=pnew(1:n_inj-1); call move_alloc(tmp,pnew)
            end if
            ! Log-normal diameter clipped to [dmin,dmax]
            dp=random_lognormal(m=inj_dmean-inj_dshift,sd=inj_dsd)+inj_dshift
            do while (dp.gt.inj_dmax+epsilon(1.0_WP).or.dp.lt.inj_dmin-epsilon(1.0_WP))
               dp=random_lognormal(m=inj_dmean-inj_dshift,sd=inj_dsd)+inj_dshift
            end do
            ! Position uniform in duct (x fixed), rejected if overlapping
            ntries=0
            retry: do
               ntries=ntries+1
               ySample=random_uniform(lo=duct_ylo+20.0_WP*dp,hi=duct_yhi-20.0_WP*dp)
               zSample=random_uniform(lo=duct_zlo+20.0_WP*dp,hi=duct_zhi-20.0_WP*dp)
               pos=[inj_pos(1),inj_pos(2)+ySample,inj_pos(3)+zSample]
               overlap=.false.
               do j=1,n_inj-1
                  if (norm2(pos-pnew(j)%pos).lt.0.5_WP*(dp+pnew(j)%d)) then; overlap=.true.; exit; end if
               end do
               if (.not.overlap) then
                  do j=1,ngather
                     if (norm2(pos-near(1:3,j)).lt.0.5_WP*(dp+near(4,j))) then; overlap=.true.; exit; end if
                  end do
               end if
               if (.not.overlap) exit retry
               if (ntries.ge.max_tries) exit retry
            end do retry
            if (overlap) then
               call warn('[plume_inject] injector saturated, remaining mass deferred')
               n_inj=n_inj-1_I8; exit inject_loop
            end if
            pnew(n_inj)%d=dp
            pnew(n_inj)%pos=pos
            pnew(n_inj)%vel=inj_vel
            pnew(n_inj)%angVel=0.0_WP
            pnew(n_inj)%Us=0.0_WP
            pnew(n_inj)%Acol=0.0_WP
            pnew(n_inj)%Tcol=0.0_WP
            pnew(n_inj)%dt=0.0_WP
            pnew(n_inj)%flag=PART_MOVES+PART_COLLIDES+PART_EXCHANGES
            Madded=Madded+this%rho*Pi/6.0_WP*dp**3
         end do inject_loop
         this%np_new_loc=this%np_new_loc+int(n_inj); this%Vp_new_loc=this%Vp_new_loc+Madded/this%rho
         inj_residual=Mgoal-Madded
      end if
      if (allocated(near)) deallocate(near)
      if (.not.allocated(pnew)) allocate(pnew(0))
      call this%append(pnew,n_inj)
      call this%redistribute()
   end subroutine louver_inject

   !> Velocity gradient magnitude tagger: refine where |∇u| > threshold
   !> |∇u| = sqrt(sum of all (dui/dxj)²) - captures all gradients equally
   subroutine gradU_tagger(solver, lvl, time, tags_ptr)
      use iso_c_binding,    only: c_ptr, c_char
      use amrex_amr_module, only: amrex_mfiter, amrex_box, amrex_tagboxarray
      use amrgrid_class,    only: SETtag
      class(amrincomp), intent(inout) :: solver
      integer, intent(in) :: lvl
      type(c_ptr), intent(in) :: tags_ptr
      real(WP), intent(in) :: time
      type(amrex_tagboxarray) :: tags
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      character(kind=c_char), dimension(:,:,:,:), contiguous, pointer :: tagarr
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pU, pV, pW
      real(WP) :: dx, dy, dz
      real(WP) :: dudx, dudy, dudz, dvdx, dvdy, dvdz, dwdx, dwdy, dwdz, gradU_mag
      integer :: i, j, k
      dx = solver%amr%dx(lvl); dy = solver%amr%dy(lvl); dz = solver%amr%dz(lvl)
      tags = tags_ptr
      call solver%amr%mfiter_build(lvl, mfi)
      do while (mfi%next())
         bx = mfi%tilebox()
         tagarr => tags%dataPtr(mfi)
         pU => solver%U%mf(lvl)%dataptr(mfi)
         pV => solver%V%mf(lvl)%dataptr(mfi)
         pW => solver%W%mf(lvl)%dataptr(mfi)
         do k = bx%lo(3), bx%hi(3); do j = bx%lo(2), bx%hi(2); do i = bx%lo(1), bx%hi(1)
            ! Diagonal gradients
            dudx = (pU(i+1,j,k,1) - pU(i,j,k,1)) / dx
            dvdy = (pV(i,j+1,k,1) - pV(i,j,k,1)) / dy
            dwdz = (pW(i,j,k+1,1) - pW(i,j,k,1)) / dz
            ! Off-diagonal gradients
            dudy = 0.25_WP*(pU(i,j+1,k,1)+pU(i+1,j+1,k,1)-pU(i,j-1,k,1)-pU(i+1,j-1,k,1))/(2.0_WP*dy)
            dudz = 0.25_WP*(pU(i,j,k+1,1)+pU(i+1,j,k+1,1)-pU(i,j,k-1,1)-pU(i+1,j,k-1,1))/(2.0_WP*dz)
            dvdx = 0.25_WP*(pV(i+1,j,k,1)+pV(i+1,j+1,k,1)-pV(i-1,j,k,1)-pV(i-1,j+1,k,1))/(2.0_WP*dx)
            dvdz = 0.25_WP*(pV(i,j,k+1,1)+pV(i,j+1,k+1,1)-pV(i,j,k-1,1)-pV(i,j+1,k-1,1))/(2.0_WP*dz)
            dwdx = 0.25_WP*(pW(i+1,j,k,1)+pW(i+1,j,k+1,1)-pW(i-1,j,k,1)-pW(i-1,j,k+1,1))/(2.0_WP*dx)
            dwdy = 0.25_WP*(pW(i,j+1,k,1)+pW(i,j+1,k+1,1)-pW(i,j-1,k,1)-pW(i,j-1,k+1,1))/(2.0_WP*dy)
            ! |∇u| = sqrt(sum of all gradients squared)
            gradU_mag = sqrt(dudx**2 + dudy**2 + dudz**2 + &
            &                dvdx**2 + dvdy**2 + dvdz**2 + &
            &                dwdx**2 + dwdy**2 + dwdz**2)
            if (gradU_mag .gt. tagging_threshold) tagarr(i,j,k,1) = SETtag
         end do; end do; end do
      end do
      call solver%amr%mfiter_destroy(mfi)
   end subroutine gradU_tagger

   !> Local Reynolds number tagger 
   subroutine Re_tagger(solver, lvl, time, tags_ptr)
      use iso_c_binding,    only: c_ptr, c_char
      use amrex_amr_module, only: amrex_mfiter, amrex_box, amrex_tagboxarray
      use amrgrid_class,    only: SETtag
      class(amrincomp), intent(inout) :: solver
      integer, intent(in) :: lvl
      type(c_ptr), intent(in) :: tags_ptr
      real(WP), intent(in) :: time
      type(amrex_tagboxarray) :: tags
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      character(kind=c_char), dimension(:,:,:,:), contiguous, pointer :: tagarr
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pU, pV, pW
      real(WP) :: dx, dy, dz
      real(WP) :: dudx, dudy, dudz, dvdx, dvdy, dvdz, dwdx, dwdy, dwdz, gradU_mag, Re_cell
      integer :: i, j, k
      dx = solver%amr%dx(lvl); dy = solver%amr%dy(lvl); dz = solver%amr%dz(lvl)
      tags = tags_ptr
      call solver%amr%mfiter_build(lvl, mfi)
      do while (mfi%next())
         bx = mfi%tilebox()
         tagarr => tags%dataPtr(mfi)
         pU => solver%U%mf(lvl)%dataptr(mfi)
         pV => solver%V%mf(lvl)%dataptr(mfi)
         pW => solver%W%mf(lvl)%dataptr(mfi)
         do k = bx%lo(3), bx%hi(3); do j = bx%lo(2), bx%hi(2); do i = bx%lo(1), bx%hi(1)
            ! Diagonal gradients
            dudx = (pU(i+1,j,k,1) - pU(i,j,k,1)) / dx
            dvdy = (pV(i,j+1,k,1) - pV(i,j,k,1)) / dy
            dwdz = (pW(i,j,k+1,1) - pW(i,j,k,1)) / dz
            ! Off-diagonal gradients
            dudy = 0.25_WP*(pU(i,j+1,k,1)+pU(i+1,j+1,k,1)-pU(i,j-1,k,1)-pU(i+1,j-1,k,1))/(2.0_WP*dy)
            dudz = 0.25_WP*(pU(i,j,k+1,1)+pU(i+1,j,k+1,1)-pU(i,j,k-1,1)-pU(i+1,j,k-1,1))/(2.0_WP*dz)
            dvdx = 0.25_WP*(pV(i+1,j,k,1)+pV(i+1,j+1,k,1)-pV(i-1,j,k,1)-pV(i-1,j+1,k,1))/(2.0_WP*dx)
            dvdz = 0.25_WP*(pV(i,j,k+1,1)+pV(i,j+1,k+1,1)-pV(i,j,k-1,1)-pV(i,j+1,k-1,1))/(2.0_WP*dz)
            dwdx = 0.25_WP*(pW(i+1,j,k,1)+pW(i+1,j,k+1,1)-pW(i-1,j,k,1)-pW(i-1,j,k+1,1))/(2.0_WP*dx)
            dwdy = 0.25_WP*(pW(i,j+1,k,1)+pW(i,j+1,k+1,1)-pW(i,j-1,k,1)-pW(i,j-1,k+1,1))/(2.0_WP*dy)
            ! |∇u| = sqrt(sum of all gradients squared)
            gradU_mag = sqrt(dudx**2 + dudy**2 + dudz**2 + &
            &                dvdx**2 + dvdy**2 + dvdz**2 + &
            &                dwdx**2 + dwdy**2 + dwdz**2)
            ! Normalize into a local Reynolds number
            Re_cell=solver%rho*gradU_mag*solver%amr%min_meshsize(lvl)**2/visc_molecular
            if (Re_cell .gt. re_tagging_threshold) tagarr(i,j,k,1) = SETtag
         end do; end do; end do
      end do
      call solver%amr%mfiter_destroy(mfi)
   end subroutine Re_tagger

   !> Main routine
   subroutine louver_simulation()
      implicit none

      ! Create amrgrid
      create_amrgrid: block
         use param, only: param_read
         use messager, only: die
         allocate(amr)
         amr%name = 'ib_test'
         call param_read('Base nx',amr%nx)
         call param_read('Base ny',amr%ny)
         call param_read('Base nz',amr%nz)
         call param_read('Min x',amr%xlo)
         call param_read('Max x',amr%xhi)
         ! "Min/Max y" and "Min/Max z" are the fluid duct bounds (unaffected by
         ! wall thickness); the AMR domain is grown outward by "Wall thickness"
         ! on each side to make room for the IB-represented walls.
         call param_read('Min y', duct_ylo)
         call param_read('Max y', duct_yhi)
         call param_read('Min z', duct_zlo)
         call param_read('Max z', duct_zhi)
         call param_read('Wall thickness', wall_thickness)
         ! y is periodic (see below), so a wall thickness of zero would leave
         ! no solid barrier at all between the duct and its periodic image,
         ! "leaking" flow straight through; it must be strictly positive. z is
         ! non-periodic (see below: the z-lo wall has a drilled drain hole
         ! that must actually let flow/particles leave the domain rather than
         ! wrap around), so this constraint is strictly only required for y,
         ! but is kept for both for a uniform, generously-sized wall band.
         if (wall_thickness .le. 0.0_WP) call die('[create_amrgrid] Wall thickness must be strictly positive')
         amr%ylo = duct_ylo - wall_thickness; amr%yhi = duct_yhi + wall_thickness
         amr%zlo = duct_zlo - wall_thickness; amr%zhi = duct_zhi + wall_thickness
         ! x stays open (inflow/outflow); y is periodic at the AMR level, with
         ! its walls represented entirely by the level-set (Gib) and VF volume
         ! penalization, not by the domain boundary condition. z is NOT
         ! periodic: the z-lo wall has a drain hole (see "Drain diameter"
         ! below) through which flow/particles must physically leave the
         ! domain, which periodic wrap-around would prevent; the z-hi face
         ! still has no true physical role (it sits deep inside the IB wall,
         ! same as the "irrelevant" x-hi wall-direction entries), so it uses
         ! the same zero-gradient (foextrap) BC as the drain for simplicity.
         amr%xper = .false.; amr%yper = .true.; amr%zper = .false.
         call param_read('Max level',amr%maxlvl)
         call param_read('Max grid size',amr%nmax,default=32)
         call param_read('Blocking factor',amr%nbloc,default=8)
         call amr%initialize()
      end block create_amrgrid

      ! Handle restart/saves here
      handle_restart: block
         use param, only: param_read
         integer :: restart_step
         ! Initialize IO object
         call io%initialize(amr=amr,nfiles=1)
         ! Check if restarting
         call param_read('Restart from',restart_dir,default='')
         restarted=(len_trim(restart_dir).gt.0)
         ! If restarting, read header
         if (restarted) call io%read_header(dirname=trim(restart_dir),time=restart_time,step=restart_step)
      end block handle_restart

      ! Initialize time tracker
      initialize_timetracker: block
         use param, only: param_read
         time = timetracker(amRoot=amr%amRoot)
         call param_read('Max time',time%tmax)
         call param_read('Max dt',time%dtmax)
         call param_read('Max CFL',time%cflmax)
         time%dt = time%dtmax
         time%itmax=2
         if (restarted) then
            call io%get_scalar('dt',time%dt)
            time%t=restart_time
         end if
      end block initialize_timetracker

      ! Initialize forcing
      initialize_forcing: block
         use param, only: param_read
         call param_read('Bulk velocity', Ubulk)
      end block initialize_forcing

      ! Create flow solver
      create_flow_solver: block
         use amrex_amr_module, only: amrex_bc_ext_dir,amrex_bc_foextrap,amrex_bc_reflect_odd
         use param, only: param_read
         allocate(fs)
         call param_read('Density',fs%rho)
         call param_read('Viscosity',visc_molecular)
         call param_read('Re tag threshold',re_tagging_threshold)
         fs%psolver%max_iter = 20
         fs%psolver%tol_rel = 1.0e-7_WP
         fs%user_tagging => Re_tagger
         call fs%initialize(amr, name='advect_fs')
         ! x: ext_dir inflow at x-lo, foextrap (zero-gradient) outflow at
         ! x-hi. y stays periodic (walls represented by the level-set/VF
         ! penalization, not a domain BC) so its entries are irrelevant. z is
         ! non-periodic: foextrap at both faces. z-hi has no true physical
         ! role (it sits deep inside the IB wall, same rationale as the
         ! "irrelevant" y entries, just needing SOME valid BC now that z is
         ! non-periodic); z-lo is the actual drain outflow (through the
         ! circular hole in the z-lo wall; see "Drain diameter" below) and
         ! relies on fs%correct_outflow() to meter the correct velocity
         ! through its small VF-weighted open area.
         fs%U%lo_bc(1,1)=amrex_bc_ext_dir; fs%U%hi_bc(1,1)=amrex_bc_foextrap
         fs%V%lo_bc(1,1)=amrex_bc_ext_dir; fs%V%hi_bc(1,1)=amrex_bc_foextrap
         fs%W%lo_bc(1,1)=amrex_bc_ext_dir; fs%W%hi_bc(1,1)=amrex_bc_foextrap
         fs%U%lo_bc(3,1)=amrex_bc_foextrap; fs%U%hi_bc(3,1)=amrex_bc_foextrap
         fs%V%lo_bc(3,1)=amrex_bc_foextrap; fs%V%hi_bc(3,1)=amrex_bc_foextrap
         fs%W%lo_bc(3,1)=amrex_bc_foextrap; fs%W%hi_bc(3,1)=amrex_bc_foextrap
         fs%user_bc => velocity_bc
      end block create_flow_solver

      ! Initialize IB and fill signed distance function/volume fraction at
      ! the coarsest level (amrib_class handles on_init/on_coarse/on_remake
      ! internally via interp=interp_reinit, so no manual callback wiring or
      ! box-iteration boilerplate is needed here)
      create_coarse_walls: block
         use param, only: param_read
         use messager, only: die
         real(WP) :: collector_left, collector_right, collector_bottom
         allocate(ibw)
         ! Louver blade array geometry parameters (see louver.jl for definitions)
         call param_read('Number of blades', n_blades, default=7)
         call param_read('Blade leg length', blade_L, default=1.0_WP)
         call param_read('Blade foot length', blade_A, default=0.25_WP)
         call param_read('Blade thickness', blade_thickness, default=0.06_WP)
         call param_read('Blade pitch', blade_pitch, default=1.3_WP)
         call param_read('Blade foot angle', blade_theta, default=10.0_WP)
         call param_read('Blade bend angle', blade_phi, default=50.0_WP)
         call param_read('Blade origin x', blade_origin_x, default=0.0_WP)
         call param_read('Blade origin y', blade_origin_y, default=0.0_WP)
         ! Angles are given in degrees in the input file; convert to radians
         blade_theta = blade_theta*pi/180.0_WP
         blade_phi   = blade_phi*pi/180.0_WP
         ! Optional downward plate. Angles are degrees in input, metres for lengths.
         ! Default false preserves cases with no Lip enabled entry.
         call param_read('Lip enabled', lip_enabled, default=.false.)
         call param_read('Lip length', lip_length, default=7.0e-3_WP)
         call param_read('Lip angle', lip_angle, default=-30.0_WP)
         call param_read('Lip thickness', lip_thickness, default=1.0e-3_WP)
         lip_angle=lip_angle*pi/180.0_WP
         call param_read('Levelset tagging tol', gib_tagging_tol)
         ! Validate parameters and precompute blade vertices (once), then
         ! hand the resulting pure level-set function to amrib_class
         call setup_louver_geometry()
         ! Qualitative two-arc collector approximation, with a 1 mm wall.
         ! The upstream lip clears the final blade by 1.5 mm in x; the
         ! downstream lip center meets duct_yhi. All dimensions are metres.
         ! collector_left = maxval(bladeX(:,n_blades)) + 1.5e-3_WP
         ! collector_right = collector_left + 19.6e-3_WP
         ! collector_bottom = duct_yhi - 10.7e-3_WP + 0.5e-3_WP
         ! call setup_collector_geometry(collector_left,collector_right,collector_bottom, &
         !      4.0e-3_WP,10.2e-3_WP,1.0e-3_WP,24)

         collector_left = maxval(bladeX(:,n_blades)) + 0.0015_WP
         collector_right = collector_left + 0.0196_WP
         collector_bottom = duct_yhi - 0.0107_WP + 0.0005_WP
         call setup_collector_geometry(collector_left,collector_right,collector_bottom, &
             0.00851179489057536_WP,0.0102_WP,0.001_WP,24)
         ! collectorY(1) is the actual upstream arc centerline height
         call setup_collector_lip(collector_left,collectorY(1),0.001_WP)

         ! Drain hole through the z-lo wall (see louver_levelset): diameter
         ! and center are independently adjustable; unspecified center
         ! coordinates (sentinel huge(1.0_WP)) default to the collector
         ! footprint's centroid-of-extent, i.e. "approximately in the middle
         ! of the collector", computed from the ACTUAL collector geometry
         ! above rather than a hardcoded guess.
         call param_read('Drain diameter', drain_diameter, default=6.4e-3_WP)
         call param_read('Drain center x', drain_x, default=huge(1.0_WP))
         call param_read('Drain center y', drain_y, default=huge(1.0_WP))
         if (drain_diameter .le. 0.0_WP) call die('[create_coarse_walls] Drain diameter must be strictly positive')
         if (drain_x .ge. huge(1.0_WP)) drain_x = 0.5_WP*(minval(collectorX)+maxval(collectorX))
         if (drain_y .ge. huge(1.0_WP)) drain_y = 0.5_WP*(minval(collectorY)+maxval(collectorY))
         drain_radius = 0.5_WP*drain_diameter
         ! The hole only ever opens the z-lo wall, so it is harmless in z,
         ! but it must still fit within the duct's lateral (y) extent and the
         ! AMR domain's x extent, or it would instead carve into the y walls
         ! or poke out the x boundaries.
         if (drain_y-drain_radius .le. duct_ylo .or. drain_y+drain_radius .ge. duct_yhi) &
            call die('[create_coarse_walls] Drain hole does not fit within the duct y bounds')
         if (drain_x-drain_radius .le. amr%xlo .or. drain_x+drain_radius .ge. amr%xhi) &
            call die('[create_coarse_walls] Drain hole does not fit within the domain x bounds')

         call ibw%initialize(amr, Gfunc=louver_levelset, name='ib_walls')
         if (gib_tagging_tol .gt. 0.0_WP) call ibw%add_tagging(tol=gib_tagging_tol)
      end block create_coarse_walls

      ! Create workspace arrays
      create_workspace: block
         use amrex_amr_module, only: amrex_bc_foextrap
         allocate(resU); call resU%initialize(amr, name='resU', ncomp=1, ng=0, nodal=[.true., .false., .false.], interp=interp_none); call resU%register()
         allocate(resV); call resV%initialize(amr, name='resV', ncomp=1, ng=0, nodal=[.false., .true., .false.], interp=interp_none); call resV%register()
         allocate(resW); call resW%initialize(amr, name='resW', ncomp=1, ng=0, nodal=[.false., .false., .true.], interp=interp_none); call resW%register()
         ! CRW support fields (see compute_tau_sgs): ghosted/interpolated
         ! like any other physical field (NOT interp_none), since particles
         ! read these via trilinear interpolation near AMR level/box boundaries.
         ! BC types must reflect actual domain periodicity (x,z non-periodic
         ! here; see create_amrgrid) - amrdata defaults to periodic (int_dir)
         ! on every direction regardless, which would otherwise make
         ! FillPatchInterp read across the non-periodic x/z boundaries as if
         ! they wrapped, corrupting ghost data (crash/garbage), exactly like
         ! every other non-geometry field here (fs%visc, fs%P, VF, src, ...).
         allocate(visc_sgs); call visc_sgs%initialize(amr, name='visc_sgs', ncomp=1, ng=lp%nover); call visc_sgs%register()
         allocate(tau_sgs);  call tau_sgs%initialize(amr, name='tau_sgs',  ncomp=6, ng=lp%nover); call tau_sgs%register()
         if (.not.amr%xper) then; visc_sgs%lo_bc(1,:)=amrex_bc_foextrap; visc_sgs%hi_bc(1,:)=amrex_bc_foextrap; end if
         if (.not.amr%yper) then; visc_sgs%lo_bc(2,:)=amrex_bc_foextrap; visc_sgs%hi_bc(2,:)=amrex_bc_foextrap; end if
         if (.not.amr%zper) then; visc_sgs%lo_bc(3,:)=amrex_bc_foextrap; visc_sgs%hi_bc(3,:)=amrex_bc_foextrap; end if
         if (.not.amr%xper) then; tau_sgs%lo_bc(1,:)=amrex_bc_foextrap; tau_sgs%hi_bc(1,:)=amrex_bc_foextrap; end if
         if (.not.amr%yper) then; tau_sgs%lo_bc(2,:)=amrex_bc_foextrap; tau_sgs%hi_bc(2,:)=amrex_bc_foextrap; end if
         if (.not.amr%zper) then; tau_sgs%lo_bc(3,:)=amrex_bc_foextrap; tau_sgs%hi_bc(3,:)=amrex_bc_foextrap; end if
      end block create_workspace

      ! Particle solver
      create_lpt: block
         use amrlpt_class, only: AMRLPT_WALL,AMRLPT_OPEN
         use param, only: param_read
         call lp%initialize(amr,name='LPT',crw=.true.)
         ! Use the full anisotropic SGS Reynolds-stress tensor (tau_sgs,
         ! computed each step by compute_tau_sgs) rather than the isotropic-
         ! only fallback, since both visc_sgs and tau_sgs are supplied below.
         lp%isotropic=.true.
         call param_read('Particle density',lp%rho)
         call param_read('Gravity',lp%gravity)
         call param_read('Particle timestep size',lp%dtmax,default=huge(1.0_WP))
         lp%dt=lp%dtmax
         lp%cflmax=time%cflmax
         call param_read('Collision timescale',lp%tau_col,default=15.0_WP*lp%dtmax)
         call param_read('Coefficient of restitution',lp%e_n)
         call param_read('Wall restitution',lp%e_w)
         call param_read('Friction coefficient',lp%mu_f)
         ! Filter width: 3.5 finest cell sizes by default (3.5*cfg%min_meshsize in the uniform case);
         ! an explicit width lets the AMR run use the uniform run's physical value
         call param_read('Particle filter width',lp%filter_width,default=3.5_WP*amr%min_meshsize(amr%maxlvl))
         ! Walls everywhere except the outflow
         lp%lo_bc=AMRLPT_OPEN; lp%hi_bc=AMRLPT_OPEN
         ! Injection
         call param_read('Particle mass flow rate',inj_mfr)
         call param_read('Particle velocity',inj_vel)
         call param_read('Particle mean diameter',inj_dmean)
         call param_read('Particle standard deviation',inj_dsd,default=0.0_WP)
         call param_read('Particle min diameter',inj_dmin,default=tiny(1.0_WP))
         call param_read('Particle max diameter',inj_dmax,default=huge(1.0_WP))
         call param_read('Particle diameter shift',inj_dshift,default=0.0_WP)
         injectStart=0.0_WP 
         if (inj_dsd.le.epsilon(1.0_WP)) then; inj_dmin=inj_dmean; inj_dmax=inj_dmean; end if
         inj_pos=[amr%xlo+inj_dmax,0.0_WP,0.0_WP]
         lp%inject=>louver_inject
         if (restarted) lp%t=restart_time
      end block create_lpt

      ! Initialize grid (from scratch, or restore the box layout + flow
      ! fields from a checkpoint). amrib_class's Gib/VF/Nib use
      ! interp=interp_reinit, so they are automatically recomputed from
      ! Gfunc at whichever grid layout gets built here - no restart
      ! handling is needed for them. Particle (LPT) state is NOT restored.
      initialize: block
         if (restarted) then
            call amr%init_from_checkpoint(dirname=trim(restart_dir),time=time%t)
            call fs%restore_checkpoint(io=io,dirname=trim(restart_dir),time=time%t)
            ! init_from_checkpoint (unlike init_from_scratch/amr%regrid) does
            ! not fire post_regrid, so the pressure solver's operator is
            ! never rebuilt for the restored grid; do it explicitly here
            ! (mirrors what amrincomp%post_regrid does after every regrid)
            call fs%psolver%setup()
         else
            call amr%init_from_scratch(time=time%t)
         end if
      end block initialize

      ! Initialize checkpoint save event
      init_checkpoint: block
         use param, only: param_read
         ! Create checkpoint save event
         save_evt=event(time=time,name='Checkpoint')
         call param_read('Checkpoint period',save_evt%tper,default=-1.0_WP)
         ! Let solver self-register for checkpointing (saves U/V/W/P)
         call fs%register_checkpoint(io)
         ! Add dt to checkpoint save
         call io%add_scalar(name='dt',value=time%dt)
      end block init_checkpoint

      ! Initialize visualization
      create_visualization: block
         use param, only: param_read
         ! Create visualization object
         allocate(viz); call viz%initialize(amr, 'test_advect')
         call viz%add_scalar(fs%P, 1, 'pressure')
         call viz%add_scalar(fs%div, 1, 'divergence')
         call viz%add_scalar(fs%U, 1, 'U', recenter=.true.)
         call viz%add_scalar(fs%V, 1, 'V', recenter=.true.)
         call viz%add_scalar(fs%W, 1, 'W', recenter=.true.)
         call viz%add_scalar(fs%visc, 1, 'visc')
         call viz%add_scalar(visc_sgs, 1, 'visc_sgs')
         call viz%add_scalar(ibw%Gib, 1, 'Gib')
         call viz%add_scalar(ibw%VF, 1, 'VFw')
         call viz%add_scalar(lp%VF, 1, 'VFp')
         call lptviz%initialize(lp,'louver')
         call lptviz%select_comp('Us',.true.)
         ! Vertical mid-plane slices 
         slice_evt=event(time=time,name='Slice output')
         call param_read('Slice period',slice_evt%tper,default=-1.0_WP)
         if (slice_evt%occurs()) call write_slice()
         ! Create visualization output event
         viz_evt = event(time=time, name='Visualization output')
         call param_read('Output period', viz_evt%tper)
         ! Write initial state
         if (viz_evt%occurs()) then 
            call viz%write(time=time%t); call lptviz%write(time=time%t)
         end if
      end block create_visualization

      ! Create monitor
      create_monitor: block
         ! Get solver info and cfl
         call fs%get_info()
         call fs%get_cfl(time%dt,time%cfl)
         ! Create simulation monitor
         mfile = monitor(amRoot=amr%amRoot, name='simulation')
         call mfile%add_column(time%n, 'Timestep')
         call mfile%add_column(time%t, 'Time')
         call mfile%add_column(time%dt, 'dt')
         call mfile%add_column(fs%CFL, 'CFL')
         call mfile%add_column(fs%Umax, 'Umax')
         call mfile%add_column(fs%Vmax, 'Vmax')
         call mfile%add_column(fs%Wmax, 'Wmax')
         call mfile%add_column(fs%Pmax, 'Pmax')
         call mfile%add_column(fs%psolver%niter, 'Iter')
         call mfile%add_column(fs%divmax, 'Divergence')
         call mfile%write()
         ! Create CFL monitor
         cflfile = monitor(amRoot=amr%amRoot, name='cfl')
         call cflfile%add_column(time%n, 'Timestep')
         call cflfile%add_column(time%t, 'Time')
         call cflfile%add_column(time%dt, 'dt')
         call cflfile%add_column(fs%CFLc_x, 'CFLc_x')
         call cflfile%add_column(fs%CFLc_y, 'CFLc_y')
         call cflfile%add_column(fs%CFLc_z, 'CFLc_z')
         call cflfile%add_column(fs%CFLv_x, 'CFLv_x')
         call cflfile%add_column(fs%CFLv_y, 'CFLv_y')
         call cflfile%add_column(fs%CFLv_z, 'CFLv_z')
         call cflfile%write()
         lptfile=monitor(amroot=amr%amRoot,name='lpt')
         call lptfile%add_column(time%n,'Timestep number')
         call lptfile%add_column(time%t,'Time')
         call lptfile%add_column(lp%dt,'Particle dt')
         call lptfile%add_column(lp%np,'Particle number')
         call lptfile%add_column(lp%np_new,'Np injected')
         call lptfile%add_column(lp%np_out,'Np out')
         call lptfile%add_column(lp%np_out_drain,'Np out drain')
         call lptfile%add_column(lp%np_out_flow,'Np out flow')
         call lptfile%add_column(lp%Vp_new,'Vp injected')
         call lptfile%add_column(lp%Vp_out,'Vp out')
         call lptfile%add_column(lp%VFmean,'VFp mean')
         call lptfile%add_column(lp%VFmax,'VFp max')
         call lptfile%add_column(lp%Umin,'Particle Umin')
         call lptfile%add_column(lp%Umax,'Particle Umax')
         call lptfile%add_column(lp%Vmin,'Particle Vmin')
         call lptfile%add_column(lp%Vmax,'Particle Vmax')
         call lptfile%add_column(lp%Wmin,'Particle Wmin')
         call lptfile%add_column(lp%Wmax,'Particle Wmax')
         call lptfile%add_column(lp%dmin,'Particle dmin')
         call lptfile%add_column(lp%dmax,'Particle dmax')
         call lptfile%write()
         ! Create conservation monitor
         consfile = monitor(amRoot=amr%amRoot, name='conservation')
         call consfile%add_column(time%n, 'Timestep')
         call consfile%add_column(time%t, 'Time')
         call consfile%add_column(fs%rhoUint, 'rhoUint')
         call consfile%add_column(fs%rhoVint, 'rhoVint')
         call consfile%add_column(fs%rhoWint, 'rhoWint')
         call consfile%add_column(fs%rhoKint, 'rhoKint')
         call consfile%write()
         ! Create grid monitor
         gridfile = monitor(amRoot=amr%amRoot, name='grid')
         call gridfile%add_column(time%n, 'Timestep')
         call gridfile%add_column(time%t, 'Time')
         call gridfile%add_column(amr%nlevels, 'Nlvl')
         call gridfile%add_column(amr%nboxes, 'Nbox')
         call gridfile%add_column(amr%ncells, 'Ncell')
         call gridfile%add_column(amr%compression, 'Compression')
         call gridfile%add_column(amr%maxRSS,'Maximum RSS')
         call gridfile%add_column(amr%minRSS,'Minimum RSS')
         call gridfile%add_column(amr%avgRSS,'Average RSS')
         call gridfile%write()
      end block create_monitor

      ! Regrid and fill in IB information at all levels (only needed when
      ! starting fresh: init_from_scratch only builds level 0, so this grows
      ! the finer IB-tagged levels. On restart, init_from_checkpoint already
      ! rebuilds every level recorded in the checkpoint, so skip this to
      ! avoid perturbing the restored solution with an extra regrid pass)
      initial_regrid: block
         use param, only: param_read
         if (.not.restarted) call amr%regrid(baselvl=0, time=time%t)
         regrid_evt=event(time=time,name='Regrid')
         call param_read('Regrid period',regrid_evt%tper,default=-1.0_WP)
      end block initial_regrid

      ! Regridding may have created new level data for fs%visc; refill it
      call fs%visc%setval(val=visc_molecular)

      ! Time integration loop
      time_loop: do while (.not.time%done())

         ! Increment time
         call fs%get_cfl(time%dt,time%cfl)
         call time%adjust_dt()
         call time%increment()

         ! Reset visc
         call fs%visc%setval(val=visc_molecular)

         ! Store density in resU temporarily (constant density)
         call resU%setval(val=fs%rho)

         ! SGS Model (moved ahead of particle advance: visc_sgs/tau_sgs below
         ! need fs%visc to already include this step's eddy-viscosity contribution)
         call fs%add_vreman(dt=time%dt)

         ! CRW support: isolate the SGS-only (dynamic) eddy viscosity
         ! (fs%visc currently holds visc_molecular + rho*nu_t after add_vreman
         ! above), then build the SGS Reynolds-stress-like tensor tau_sgs
         ! from it and the current resolved velocity field (see compute_tau_sgs)
         call visc_sgs%copy(src=fs%visc)
         call visc_sgs%plus(val=-visc_molecular+1.0e-12_WP)  ! avoid negative/zero visc_sgs
         call compute_tau_sgs()

         ! Advance particles (now includes the CRW stochastic velocity-seen
         ! sub-step, using this step's visc_sgs/tau_sgs)
         call lp%advance_to(time=time%t,do_collide=.true.,U=fs%U,V=fs%V,W=fs%W,cst_rho=fs%rho,cst_visc=visc_molecular,Gib=ibw%Gib,visc_sgs=visc_sgs)
         !,tau_sgs=tau_sgs)
         call lp%VF%fill(time%t)

         ! Well-mixed drift correction, computed from the PREVIOUS advance_to
         ! call's particle-ensemble moments (see amrlpt_class%get_meanDrift
         ! for the exact calling-convention rationale)
         call lp%get_meanDrift()

         ! Wall model: recompute wall-normal velocity derivatives once per
         ! timestep (expensive) from the velocity field at the start of the
         ! step; apply_IB() below reuses them on every sub-iteration (cheap)
         call ibw%update_wall_model(U=fs%U,V=fs%V,W=fs%W)

         ! Store old velocity
         call fs%Uold%copy(src=fs%U)
         call fs%Vold%copy(src=fs%V)
         call fs%Wold%copy(src=fs%W)

         ! Sub-iterations
         do while (time%it .le. time%itmax)

            ! Build mid-time velocity: U^{mid} = 0.5*(U + Uold)
            call fs%U%lincomb(a=0.5_WP, src1=fs%U, b=0.5_WP, src2=fs%Uold)
            call fs%V%lincomb(a=0.5_WP, src1=fs%V, b=0.5_WP, src2=fs%Vold)
            call fs%W%lincomb(a=0.5_WP, src1=fs%W, b=0.5_WP, src2=fs%Wold)

            ! Compute velocity RHS (convective + viscous, divided by rho internally)
            call fs%get_dUdt(dUdt=resU, dVdt=resV, dWdt=resW)

            ! Increment velocity
            call fs%U%lincomb(a=1.0_WP, src1=fs%Uold, b=time%dt, src2=resU)
            call fs%V%lincomb(a=1.0_WP, src1=fs%Vold, b=time%dt, src2=resV)
            call fs%W%lincomb(a=1.0_WP, src1=fs%Wold, b=time%dt, src2=resW)

            ! Apply IB wall model (slip-velocity reconstruction near walls,
            ! blended by volume fraction; see amrib_class%apply_IB)
            call ibw%apply_IB(U=fs%U,V=fs%V,W=fs%W)

            ! Average down and fill ghosts
            call fs%average_down_velocity()
            call fs%fill_velocity(time%t)

            ! Correct outflow for mass cons. VF is passed explicitly here
            ! (unlike a simple single-outflow-face case): the z-lo drain face
            ! is almost entirely solid IB wall except for a small circular
            ! hole, so correct_outflow must VF-weight its open area rather
            ! than treating the whole (mostly solid) face as open.
            call fs%correct_outflow(VF=ibw%VF)

            ! Compute divergence
            call fs%get_div()

            ! Solve pressure Poisson (warm-start from previous fs%P)
            call fs%div%mult(val=fs%rho/time%dt)
            call fs%psolver%solve(rhs=fs%div, phi0=fs%P)
            ! psolver%solve does not write the solution back into phi0; sync it
            ! manually so fs%P stays meaningful for monitoring/visualization
            call fs%P%copy(src=fs%psolver%sol)

            ! Correct velocity with the pressure gradient (uses psolver's internal solution)
            call fs%add_pressure(scale=time%dt)

            ! Average down and fill ghosts
            call fs%average_down_velocity()
            call fs%fill_velocity(time%t)

            ! Increment sub-iteration counter
            time%it = time%it + 1

         end do

         ! Monitor output
         call fs%get_info()
         call lp%get_info()
         call mfile%write()
         call lptfile%write()
         call cflfile%write()
         call consfile%write()
         call gridfile%write()

         ! Slice output
         if (slice_evt%occurs()) call write_slice()

         ! Regrid
         if (regrid_evt%occurs()) call amr%regrid(baselvl=0, time=time%t)

         ! Visualization output
         if (viz_evt%occurs()) then
            call viz%write(time=time%t)
            call lptviz%write(time=time%t)
         end if

         ! Checkpoint save
         if (save_evt%occurs()) then
            save_checkpoint: block
               use string, only: rtoa
               call io%write(dirname='restart/louver_'//trim(adjustl(rtoa(time%t))),time=time%t,step=time%n)
            end block save_checkpoint
         end if
         
      end do time_loop

      ! Cleanup
      cleanup: block
         call viz%finalize()
         call fs%finalize()
         call amr%finalize()
         call ibw%finalize()
         call mfile%finalize()
         call cflfile%finalize()
         call consfile%finalize()
         call gridfile%finalize()
         call time%finalize()
         call viz_evt%finalize()
         call save_evt%finalize()
         call io%finalize()
         call resU%finalize()
         call resV%finalize()
         call resW%finalize()
         call visc_sgs%finalize()
         call tau_sgs%finalize()
         deallocate(viz, fs, ibw, amr, resU, resV, resW, visc_sgs, tau_sgs)
      end block cleanup

   end subroutine louver_simulation 

   !> Vertical mid-plane z=0 (mean of the two cell layers either side of it) of salinity, tracer,
   !> cell-centred U and V, particle volume fraction, IB fluid fraction and AMR level, composited at the finest
   !> resolution (finer levels overwrite coarser ones) and written by rank 0 to
   !> slices/slice_NNNNN.bin, NNNNN=nint(t/period). Layout (stream, little endian):
   !> 'NGA2SLC1', int32 nx,ny,nf, real64 t,xlo,dx,ylo,dy, int32 step, nf x char(16) names,
   !> float32 data(nx,ny,nf) with x fastest.
   subroutine write_slice()
      use mpi_f08,          only: MPI_Reduce,MPI_SUM,MPI_IN_PLACE
      use parallel,         only: MPI_REAL_WP
      use amrex_amr_module, only: amrex_mfiter,amrex_box
      use filesys,          only: makedir
      implicit none
      integer, parameter :: nf=6
      character(len=16), dimension(nf), parameter :: names=[character(len=16) :: 'U','V','VFp','Gib','Qcrit','level']
      real(WP), dimension(:,:,:), allocatable :: loc
      real(WP), dimension(1) :: dummy
      real(4), dimension(:,:,:), allocatable :: img
      type(amrex_mfiter) :: mfi
      type(amrex_box) :: bx
      real(WP), dimension(:,:,:,:), contiguous, pointer :: pU,pV,pW,pVF,pG,pNu
      real(WP) :: dxi,dyi,dzi,gxx,gyy,gzz,gxy,gxz,gyx,gyz,gzx,gzy
      integer :: lvl,nxl,nyl,nzl,r,nxf,nyf,i,j,k,f,iunit,ierr,idx
      character(len=str_medium) :: fname
      nxf=amr%nx*2**amr%maxlvl; nyf=amr%ny*2**amr%maxlvl
      if (amr%amRoot) then
         allocate(img(nxf,nyf,nf)); img=0.0
      end if
      do lvl=0,amr%clvl()
         nxl=amr%nx*2**lvl; nyl=amr%ny*2**lvl; nzl=amr%nz*2**lvl
         dxi=1.0_WP/amr%dx(lvl); dyi=1.0_WP/amr%dy(lvl); dzi=1.0_WP/amr%dz(lvl)
         allocate(loc(0:nxl-1,0:nyl-1,nf)); loc=0.0_WP
         call amr%mfiter_build(lvl,mfi)
         do while (mfi%next())
            bx=mfi%tilebox()
            if (bx%hi(3).lt.nzl/2-1.or.bx%lo(3).gt.nzl/2) cycle
            pU=>fs%U%mf(lvl)%dataptr(mfi); pV=>fs%V%mf(lvl)%dataptr(mfi); pW=>fs%W%mf(lvl)%dataptr(mfi)
            pVF=>lp%VF%mf(lvl)%dataptr(mfi); pG=>ibw%Gib%mf(lvl)%dataptr(mfi)
            pNu=>visc_sgs%mf(lvl)%dataptr(mfi)
            do k=max(bx%lo(3),nzl/2-1),min(bx%hi(3),nzl/2)
               do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
                  ! Accumulate cell-centred U/V/W, particle VF, Gib, and Q-criterion into loc(i,j,:)
                  loc(i,j,1)=loc(i,j,1)+0.25_WP*(pU(i,j,k,1)+pU(i+1,j,k,1))
                  loc(i,j,2)=loc(i,j,2)+0.25_WP*(pV(i,j,k,1)+pV(i,j+1,k,1))
                  loc(i,j,3)=loc(i,j,3)+0.5_WP*pVF(i,j,k,1)
                  loc(i,j,4)=loc(i,j,4)+0.5_WP*pG(i,j,k,1)
                  ! Q-criterion, Q = -1/2 du_i/dx_j du_j/dx_i, from the staggered velocities: normal derivatives
                  ! across the cell's two faces, cross derivatives by central differences of cell-centred values
                  gxx=(pU(i+1,j,k,1)-pU(i,j,k,1))*dxi
                  gyy=(pV(i,j+1,k,1)-pV(i,j,k,1))*dyi
                  gzz=(pW(i,j,k+1,1)-pW(i,j,k,1))*dzi
                  gxy=0.25_WP*dyi*((pU(i,j+1,k,1)+pU(i+1,j+1,k,1))-(pU(i,j-1,k,1)+pU(i+1,j-1,k,1)))
                  gxz=0.25_WP*dzi*((pU(i,j,k+1,1)+pU(i+1,j,k+1,1))-(pU(i,j,k-1,1)+pU(i+1,j,k-1,1)))
                  gyx=0.25_WP*dxi*((pV(i+1,j,k,1)+pV(i+1,j+1,k,1))-(pV(i-1,j,k,1)+pV(i-1,j+1,k,1)))
                  gyz=0.25_WP*dzi*((pV(i,j,k+1,1)+pV(i,j+1,k+1,1))-(pV(i,j,k-1,1)+pV(i,j+1,k-1,1)))
                  gzx=0.25_WP*dxi*((pW(i+1,j,k,1)+pW(i+1,j,k+1,1))-(pW(i-1,j,k,1)+pW(i-1,j,k+1,1)))
                  gzy=0.25_WP*dyi*((pW(i,j+1,k,1)+pW(i,j+1,k+1,1))-(pW(i,j-1,k,1)+pW(i,j-1,k+1,1)))
                  loc(i,j,5)=loc(i,j,5)+0.5_WP*(-0.5_WP*(gxx**2+gyy**2+gzz**2)-(gxy*gyx+gxz*gzx+gyz*gzy))
                  loc(i,j,6)=loc(i,j,6)+0.5_WP
               end do; end do
            end do
         end do
         call amr%mfiter_destroy(mfi)
         if (amr%amRoot) then
            ! First element, not the whole array: Cray MPICH's mpi_f08 corrupts gfortran 11 array descriptors
            call MPI_Reduce(MPI_IN_PLACE,loc(0,0,1),size(loc),MPI_REAL_WP,MPI_SUM,0,amr%comm,ierr)
            r=2**(amr%maxlvl-lvl)
            do j=0,nyl-1; do i=0,nxl-1
               if (loc(i,j,nf).le.0.0_WP) cycle
               do f=1,nf-1
                  img(i*r+1:(i+1)*r,j*r+1:(j+1)*r,f)=real(loc(i,j,f)/loc(i,j,nf),4)
               end do
               img(i*r+1:(i+1)*r,j*r+1:(j+1)*r,nf)=real(lvl,4)
            end do; end do
         else
            call MPI_Reduce(loc(0,0,1),dummy(1),size(loc),MPI_REAL_WP,MPI_SUM,0,amr%comm,ierr)
         end if
         deallocate(loc)
      end do
      if (amr%amRoot) then
         call makedir('slices')
         idx=nint(time%t/slice_evt%tper)
         write(fname,'(a,i5.5,a)') 'slices/slice_',idx,'.bin'
         open(newunit=iunit,file=trim(fname),form='unformatted',access='stream',status='replace')
         write(iunit) 'NGA2SLC1',int(nxf,4),int(nyf,4),int(nf,4)
         write(iunit) time%t,amr%xlo,amr%dx(amr%maxlvl),amr%ylo,amr%dy(amr%maxlvl),int(time%n,4)
         write(iunit) names
         write(iunit) img
         close(iunit)
         deallocate(img)
      end if
   end subroutine write_slice



end module mod_louver
