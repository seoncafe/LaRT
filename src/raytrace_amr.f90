module raytrace_amr_mod
  !-----------------------------------------------------------------------
  ! AMR raytrace routines: octree-traversal equivalents of the Cartesian
  ! routines in raytrace_car.f90.
  !
  ! The physical data of the leaves are read from the module variable amr_grid
  ! of octree_mod.  The grid argument is there for the interface of the
  ! procedure pointers shared with the Cartesian grid.
  !
  ! Coordinate convention (same as Cartesian):
  !   All positions and path lengths are in CODE UNITS (kpc, pc, etc.).
  !   rhokap is per code unit  →  tau = rhokap * ds   is dimensionless.
  !
  ! Path of a photon:
  !   A ray goes from leaf to leaf with ray_walk_start, ray_walk_segment and
  !   ray_walk_cross of octree_mod.  ray%il is the leaf, seg the path length in
  !   it, ray%x0 + ray%t*ray%k the present point and ray%k the direction.
  !
  ! Frequency-shift convention (same as Cartesian):
  !   xfreq in the comoving frame of the current cell.
  !   At each cell crossing:
  !     xfreq_new = (xfreq_old + u_old) * Dfreq_old / Dfreq_new - u_new
  !   where u = dot(v_cell, k_hat)  [velocity in units of v_thermal].
  !
  ! Boundaries (ray_walk_box_face of octree_mod):
  !   par%xy_periodic  (e.g. plane_atmosphere): a ray that meets an x or y face
  !                    enters again at the opposite face; it escapes through z.
  !   par%xy_symmetry  : mirrors at x = xmin and y = ymin.
  !   par%xyz_symmetry : mirrors at x = xmin, y = ymin and z = zmin.
  !   At any other face the photon escapes.
  !
  ! Reflection assumption: no AMR leaf straddles the reflective plane (i.e.
  ! leaves are aligned so the symmetry plane coincides exactly with leaf
  ! faces at xmin / ymin / zmin).  The leaf stays the same at a reflection and
  ! ray%k changes, so the shift above preserves the lab-frame frequency.
  !-----------------------------------------------------------------------
  use octree_mod
  use voigt_mod
  use h2_mod,     only: h2_on, h2_kappa_D
  use define,     only: wp
  implicit none
  private

  public :: raytrace_to_tau_amr
  public :: raytrace_to_edge_amr
  public :: raytrace_to_edge_amr_dust_Ha
  public :: raytrace_to_edge_tau_gas_amr
  public :: raytrace_to_edge_column_amr
  public :: raytrace_to_dist_amr
  public :: raytrace_to_dist_tau_gas_amr
  public :: raytrace_to_dist_column_amr

  ! tau_huge (photon-transport early exit) is defined in define.f90.

contains

  !=========================================================================
  ! Fluid velocity along the ray in the leaf it is in (units of v_thermal).
  !=========================================================================
  real(wp) function velocity_along_ray(ray) result(u)
    type(ray_walk_type), intent(in) :: ray

    u = amr_grid%vfx(ray%il)*ray%k(1) + amr_grid%vfy(ray%il)*ray%k(2) + amr_grid%vfz(ray%il)*ray%k(3)
  end function velocity_along_ray

  !=========================================================================
  ! Go to the next leaf and carry the frequency to its comoving frame.  Where
  ! the ray leaves the grid (ray%il = 0), u and xfreq remain those of the last
  ! leaf.
  !=========================================================================
  subroutine cross_to_next_leaf(ray, u, xfreq)
    type(ray_walk_type), intent(inout) :: ray
    real(wp),            intent(inout) :: u        ! fluid velocity along the ray
    real(wp),            intent(inout) :: xfreq    ! frequency in the comoving frame

    integer  :: il_old
    real(wp) :: u_old

    il_old = ray%il
    u_old  = u
    call ray_walk_cross(ray)
    if (ray%il <= 0) return

    u     = velocity_along_ray(ray)
    xfreq = (xfreq + u_old) * amr_grid%Dfreq(il_old) / amr_grid%Dfreq(ray%il) - u
  end subroutine cross_to_next_leaf

  !=========================================================================
  ! Walk photon through AMR grid to optical depth tau_in.
  ! Updates photon position, cell index, frequency, and inside flag.
  !=========================================================================
  subroutine raytrace_to_tau_amr(photon, grid, tau_in)
    use define
    implicit none
    type(photon_type),   intent(inout) :: photon
    type(grid_type),     intent(inout) :: grid   ! unused for AMR physics; kept for interface
    real(wp),            intent(in)    :: tau_in

    type(ray_walk_type) :: ray
    integer  :: il, ix
    logical  :: stops              ! the path ends in this leaf
    real(wp) :: tau, seg
    real(wp) :: rhokap, rhokapH
    real(wp) :: u1, xfreq_ref
#if defined (CALCJ) || defined (CALCPnew)
    real(wp) :: middle(3)          ! middle of the path in a leaf
#endif

    il = photon%icell_amr
    if (il <= 0) then
      il = amr_find_leaf(photon%x, photon%y, photon%z)
      if (il <= 0) then
        photon%inside = .false.
        return
      end if
    end if

    call ray_walk_start(ray, il, photon%x, photon%y, photon%z, &
                        photon%kx, photon%ky, photon%kz)
    tau = 0.0_wp
    u1  = velocity_along_ray(ray)

    do while (photon%inside)
      il = ray%il
      call ray_walk_segment(ray, seg)

      if (photon%iband == 1) then
        rhokapH = amr_grid%rhokap(il) * amr_line_profile(il, photon%xfreq)
        rhokap  = rhokapH
        !--- H2 line opacity (destroying/scattering); kept out of rhokapH so the
        !--- H I mean-intensity / scattering-rate accumulation stays H I only.
        if (h2_on) rhokap = rhokap + amr_grid%rhokap(il) * &
                                     h2_kappa_D(photon%xfreq, amr_grid%Dfreq(il))
        if (par%DGR > 0.0_wp .and. associated(amr_grid%rhokapD)) rhokap = rhokap + amr_grid%rhokapD(il)
      else
        !--- band 2 (H-alpha, ly_beta line_type = 8): dust-only opacity, scaled
        !--- from the band-1 wavelength to 6563 A by par%R_Ha (0 when DGR==0).
        rhokapH = 0.0_wp
        if (par%DGR > 0.0_wp .and. associated(amr_grid%rhokapD)) then
          rhokap = amr_grid%rhokapD(il) * par%R_Ha
        else
          rhokap = 0.0_wp
        end if
      end if

      !--- the interaction point lies in this leaf: the path ends there
      stops = tau + seg*rhokap >= tau_in
      if (stops) then
        if (rhokap > 0.0_wp) seg = (tau_in - tau) / rhokap
      else
        tau = tau + seg*rhokap
      end if

#if defined (CALCJ) || defined (CALCPnew)
      middle = ray%x0 + (ray%t + 0.5_wp*seg)*ray%k
#endif
#ifdef CALCJ
      if (photon%iband == 1) &
      call add_to_J_amr(photon, il, middle(1), middle(2), middle(3), seg)
#endif
#ifdef CALCPnew
      if (photon%iband == 1) &
      call add_to_Pnew_amr(photon, il, middle(1), middle(2), middle(3), seg*rhokapH)
#endif

      if (stops) then
        ray%t = ray%t + seg
        exit
      end if

      !--- band 2 (ly_beta H-alpha) carries a LAB-frame frequency: no comoving shifts.
      if (photon%iband == 1) then
        call cross_to_next_leaf(ray, u1, photon%xfreq)
      else
        call ray_walk_cross(ray)
      end if
      if (ray%il <= 0) photon%inside = .false.
    end do

    !--- the point where the path ended or left the box, and the leaf there; the
    !--- direction differs from the initial one after a reflection
    photon%x  = ray%x0(1) + ray%t*ray%k(1)
    photon%y  = ray%x0(2) + ray%t*ray%k(2)
    photon%z  = ray%x0(3) + ray%t*ray%k(3)
    photon%kx = ray%k(1)
    photon%ky = ray%k(2)
    photon%kz = ray%k(3)
    photon%icell_amr = il

    if (.not. photon%inside) then
      if (photon%iband == 1) then
        ! Photon escaped: convert frequency to lab frame and record
        photon%xfreq     = photon%xfreq + u1
        xfreq_ref        = photon%xfreq * (amr_grid%Dfreq(il) / amr_grid%Dfreq_ref)
        photon%xfreq_ref = xfreq_ref
        ix = floor((xfreq_ref - amr_grid%xfreq_min) / amr_grid%dxfreq) + 1
        if (ix >= 1 .and. ix <= amr_grid%nxfreq) then
          !$OMP ATOMIC UPDATE
          amr_grid%Jout(ix) = amr_grid%Jout(ix) + photon%wgt
          if (par%save_Jmu) call add_to_Jmu_amr(photon, ix)
        end if
        if (line%line_type == 8) par%W_esc1 = par%W_esc1 + photon%wgt
      else
        !--- band 2 (H-alpha) escape: photon%xfreq is already the lab-frame
        !--- frequency in REFERENCE Doppler units (set at conversion), so no
        !--- fluid shift and no Dfreq rescaling are applied here.
        photon%xfreq_ref = photon%xfreq
        ix = floor((photon%xfreq - amr_grid%xfreq_min_Ha) / amr_grid%dxfreq_Ha) + 1
        if (ix >= 1 .and. ix <= amr_grid%nxfreq_Ha .and. associated(amr_grid%Jout_Ha)) then
          !$OMP ATOMIC UPDATE
          amr_grid%Jout_Ha(ix) = amr_grid%Jout_Ha(ix) + photon%wgt
        end if
        par%W_esc2 = par%W_esc2 + photon%wgt
      end if
    end if
  end subroutine raytrace_to_tau_amr

  !=========================================================================
  ! Integrate total (gas + dust) optical depth from photon to box edge.
  ! Photon state is NOT modified.
  !=========================================================================
  subroutine raytrace_to_edge_amr(photon0, grid, tau)
    use define
    implicit none
    type(photon_type),   intent(in)  :: photon0
    type(grid_type),     intent(in)  :: grid
    real(wp),            intent(out) :: tau

    type(ray_walk_type) :: ray
    integer  :: il
    real(wp) :: seg, rhokap, u1, xfreq_loc

    tau = 0.0_wp
    il  = photon0%icell_amr
    if (il <= 0) then
      il = amr_find_leaf(photon0%x, photon0%y, photon0%z)
      if (il <= 0) return
    end if

    call ray_walk_start(ray, il, photon0%x, photon0%y, photon0%z, &
                        photon0%kx, photon0%ky, photon0%kz)
    u1        = velocity_along_ray(ray)
    xfreq_loc = photon0%xfreq

    do while (ray%il > 0)
      il = ray%il
      call ray_walk_segment(ray, seg)
      rhokap = amr_grid%rhokap(il) * amr_line_profile(il, xfreq_loc)
      !--- H2 peel attenuation
      if (h2_on) rhokap = rhokap + amr_grid%rhokap(il) * &
                                   h2_kappa_D(xfreq_loc, amr_grid%Dfreq(il))
      if (par%DGR > 0.0_wp .and. associated(amr_grid%rhokapD)) &
          rhokap = rhokap + amr_grid%rhokapD(il)
      tau = tau + seg*rhokap
      if (tau >= tau_huge) return

      call cross_to_next_leaf(ray, u1, xfreq_loc)
    end do
  end subroutine raytrace_to_edge_amr

  !=========================================================================
  ! Band-2 (H-alpha, ly_beta line_type = 8) dust-only optical depth from
  ! photon to box edge: rhokapD * par%R_Ha along the ray.  Dust opacity is
  ! frequency-independent, so no comoving-frame frequency bookkeeping.  Used
  ! by the peel-off attenuation of band-2 photons (via the raytrace_to_edge_Ha
  ! procedure pointer).  Signature matches raytrace_to_edge_amr (photon,grid,tau).
  !=========================================================================
  subroutine raytrace_to_edge_amr_dust_Ha(photon0, grid, tau)
    use define
    implicit none
    type(photon_type),   intent(in)  :: photon0
    type(grid_type),     intent(in)  :: grid
    real(wp),            intent(out) :: tau

    type(ray_walk_type) :: ray
    integer  :: il
    real(wp) :: seg

    tau = 0.0_wp
    if (par%DGR <= 0.0_wp .or. .not. associated(amr_grid%rhokapD)) return

    il = photon0%icell_amr
    if (il <= 0) then
      il = amr_find_leaf(photon0%x, photon0%y, photon0%z)
      if (il <= 0) return
    end if

    call ray_walk_start(ray, il, photon0%x, photon0%y, photon0%z, &
                        photon0%kx, photon0%ky, photon0%kz)
    do while (ray%il > 0)
      call ray_walk_segment(ray, seg)
      tau = tau + seg * amr_grid%rhokapD(ray%il) * par%R_Ha
      if (tau >= tau_huge) return

      call ray_walk_cross(ray)
    end do
  end subroutine raytrace_to_edge_amr_dust_Ha

  !=========================================================================
  ! Gas-only optical depth from photon to box edge.
  !=========================================================================
  subroutine raytrace_to_edge_tau_gas_amr(photon0, grid, tau_gas)
    use define
    implicit none
    type(photon_type),   intent(in)  :: photon0
    type(grid_type),     intent(in)  :: grid
    real(wp),            intent(out) :: tau_gas

    type(ray_walk_type) :: ray
    integer  :: il
    real(wp) :: seg, u1, xfreq_loc

    tau_gas = 0.0_wp
    il      = photon0%icell_amr
    if (il <= 0) then
      il = amr_find_leaf(photon0%x, photon0%y, photon0%z)
      if (il <= 0) return
    end if

    call ray_walk_start(ray, il, photon0%x, photon0%y, photon0%z, &
                        photon0%kx, photon0%ky, photon0%kz)
    u1        = velocity_along_ray(ray)
    xfreq_loc = photon0%xfreq

    do while (ray%il > 0)
      il = ray%il
      call ray_walk_segment(ray, seg)
      tau_gas = tau_gas + seg * amr_grid%rhokap(il) * amr_line_profile(il, xfreq_loc)
      ! Note: no tau_huge early-out here — sightline tau output must be the
      ! full integrated value, not capped at exp(-tau)≈0 (Cartesian
      ! raytrace_to_edge_tau_gas in raytrace_car.f90 also runs uncapped).

      call cross_to_next_leaf(ray, u1, xfreq_loc)
    end do
  end subroutine raytrace_to_edge_tau_gas_amr

  !=========================================================================
  ! HI column density and dust optical depth from photon to box edge.
  !=========================================================================
  subroutine raytrace_to_edge_column_amr(photon0, grid, N_gas, tau_dust)
    use define
    implicit none
    type(photon_type),   intent(in)  :: photon0
    type(grid_type),     intent(in)  :: grid
    real(wp),            intent(out) :: N_gas, tau_dust

    type(ray_walk_type) :: ray
    integer  :: il
    real(wp) :: seg

    N_gas    = 0.0_wp
    tau_dust = 0.0_wp
    il       = photon0%icell_amr
    if (il <= 0) then
      il = amr_find_leaf(photon0%x, photon0%y, photon0%z)
      if (il <= 0) return
    end if

    call ray_walk_start(ray, il, photon0%x, photon0%y, photon0%z, &
                        photon0%kx, photon0%ky, photon0%kz)
    do while (ray%il > 0)
      il = ray%il
      call ray_walk_segment(ray, seg)
      N_gas = N_gas + seg * amr_grid%rhokap(il) * amr_grid%Dfreq(il) / line%cross0
      if (par%DGR > 0.0_wp .and. associated(amr_grid%rhokapD)) &
          tau_dust = tau_dust + seg * amr_grid%rhokapD(il)

      call ray_walk_cross(ray)
    end do
  end subroutine raytrace_to_edge_column_amr

  !=========================================================================
  ! Total (gas + dust) optical depth from photon to distance dist_in.
  !=========================================================================
  subroutine raytrace_to_dist_amr(photon0, grid, dist_in, tau)
    use define
    implicit none
    type(photon_type),   intent(in)  :: photon0
    type(grid_type),     intent(in)  :: grid
    real(wp),            intent(in)  :: dist_in
    real(wp),            intent(out) :: tau

    type(ray_walk_type) :: ray
    integer  :: il
    real(wp) :: d              ! path length from the photon to the present point
    real(wp) :: seg, rhokap, u1, xfreq_loc

    tau = 0.0_wp
    il  = photon0%icell_amr
    if (il <= 0) then
      il = amr_find_leaf(photon0%x, photon0%y, photon0%z)
      if (il <= 0) return
    end if

    call ray_walk_start(ray, il, photon0%x, photon0%y, photon0%z, &
                        photon0%kx, photon0%ky, photon0%kz)
    d         = 0.0_wp
    u1        = velocity_along_ray(ray)
    xfreq_loc = photon0%xfreq

    do while (ray%il > 0)
      il = ray%il
      call ray_walk_segment(ray, seg)
      rhokap = amr_grid%rhokap(il) * amr_line_profile(il, xfreq_loc)
      if (par%DGR > 0.0_wp .and. associated(amr_grid%rhokapD)) &
          rhokap = rhokap + amr_grid%rhokapD(il)

      if (d + seg >= dist_in) then
        tau = tau + (dist_in - d) * rhokap
        return
      end if
      tau = tau + seg*rhokap
      if (tau >= tau_huge) return

      d = d + seg
      call cross_to_next_leaf(ray, u1, xfreq_loc)
    end do
  end subroutine raytrace_to_dist_amr

  !=========================================================================
  ! Gas-only optical depth from photon to distance dist_in.
  !=========================================================================
  subroutine raytrace_to_dist_tau_gas_amr(photon0, grid, dist_in, tau_gas)
    use define
    implicit none
    type(photon_type),   intent(in)  :: photon0
    type(grid_type),     intent(in)  :: grid
    real(wp),            intent(in)  :: dist_in
    real(wp),            intent(out) :: tau_gas

    type(ray_walk_type) :: ray
    integer  :: il
    real(wp) :: d              ! path length from the photon to the present point
    real(wp) :: seg, rhokap, u1, xfreq_loc

    tau_gas = 0.0_wp
    il      = photon0%icell_amr
    if (il <= 0) then
      il = amr_find_leaf(photon0%x, photon0%y, photon0%z)
      if (il <= 0) return
    end if

    call ray_walk_start(ray, il, photon0%x, photon0%y, photon0%z, &
                        photon0%kx, photon0%ky, photon0%kz)
    d         = 0.0_wp
    u1        = velocity_along_ray(ray)
    xfreq_loc = photon0%xfreq

    do while (ray%il > 0)
      il = ray%il
      call ray_walk_segment(ray, seg)
      rhokap = amr_grid%rhokap(il) * amr_line_profile(il, xfreq_loc)

      if (d + seg >= dist_in) then
        tau_gas = tau_gas + (dist_in - d) * rhokap
        return
      end if
      tau_gas = tau_gas + seg*rhokap

      d = d + seg
      call cross_to_next_leaf(ray, u1, xfreq_loc)
    end do
  end subroutine raytrace_to_dist_tau_gas_amr

  !=========================================================================
  ! HI column density and dust optical depth to distance dist_in.
  !=========================================================================
  subroutine raytrace_to_dist_column_amr(photon0, grid, dist_in, N_gas, tau_dust)
    use define
    implicit none
    type(photon_type),   intent(in)  :: photon0
    type(grid_type),     intent(in)  :: grid
    real(wp),            intent(in)  :: dist_in
    real(wp),            intent(out) :: N_gas, tau_dust

    type(ray_walk_type) :: ray
    integer  :: il
    logical  :: last           ! dist_in lies in this leaf
    real(wp) :: d              ! path length from the photon to the present point
    real(wp) :: seg

    N_gas    = 0.0_wp
    tau_dust = 0.0_wp
    il       = photon0%icell_amr
    if (il <= 0) then
      il = amr_find_leaf(photon0%x, photon0%y, photon0%z)
      if (il <= 0) return
    end if

    call ray_walk_start(ray, il, photon0%x, photon0%y, photon0%z, &
                        photon0%kx, photon0%ky, photon0%kz)
    d = 0.0_wp

    do while (ray%il > 0)
      il = ray%il
      call ray_walk_segment(ray, seg)
      last = d + seg >= dist_in
      if (last) seg = dist_in - d

      N_gas = N_gas + seg * amr_grid%rhokap(il) * amr_grid%Dfreq(il) / line%cross0
      if (par%DGR > 0.0_wp .and. associated(amr_grid%rhokapD)) &
          tau_dust = tau_dust + seg * amr_grid%rhokapD(il)
      if (last) return

      d = d + seg
      call ray_walk_cross(ray)
    end do
  end subroutine raytrace_to_dist_column_amr

!--- accumulate amr_grid%Jmu(xfreq, mu) at escape (mu = cos(theta_z)).
  subroutine add_to_Jmu_amr(photon, ix)
  use define
  use octree_mod, only: amr_grid
  type(photon_type), intent(in) :: photon
  integer,           intent(in) :: ix
  integer       :: imu
  real(kind=wp) :: mu_val
  if (.not. allocated(amr_grid%Jmu)) return
  mu_val = photon%kz
  if (par%xyz_symmetry) mu_val = abs(mu_val)
  imu = floor((mu_val - par%mu_min)/par%dmu) + 1
  if (imu < 1)       imu = 1
  if (imu > par%nmu) imu = par%nmu
  !$OMP ATOMIC UPDATE
  amr_grid%Jmu(ix, imu) = amr_grid%Jmu(ix, imu) + photon%wgt
  end subroutine add_to_Jmu_amr

#ifdef CALCJ
!--- accumulate mean intensity J for a path segment of length `del` whose
!    MIDPOINT is (x0, y0, z0), inside leaf `il`.  Binning is position-based
!    (bins narrower than the leaf are resolved); geometry_JPa = 3 stores
!    per leaf.  Mirrors add_to_J in raytrace_car.f90.
  subroutine add_to_J_amr(photon, il, x0, y0, z0, del)
  use define
  use octree_mod, only: amr_grid, amr_JPa_bin
  type(photon_type), intent(inout) :: photon
  integer,           intent(in)    :: il
  real(wp),          intent(in)    :: x0, y0, z0, del
  integer  :: ix, ib1, ib2
  logical  :: ok
  real(wp) :: xfreq_ref
  if (il < 1 .or. il > amr_grid%nleaf) return
  if (amr_grid%rhokap(il) <= 0.0_wp) return
  xfreq_ref        = photon%xfreq * (amr_grid%Dfreq(il) / amr_grid%Dfreq_ref)
  photon%xfreq_ref = xfreq_ref
  ix = floor((xfreq_ref - amr_grid%xfreq_min)/amr_grid%dxfreq) + 1
  if (ix < 1 .or. ix > amr_grid%nxfreq) return
  if (amr_grid%geometry_JPa == 3) then
     !$OMP ATOMIC UPDATE
     amr_grid%J(ix, il) = amr_grid%J(ix, il) + del * photon%wgt
     return
  end if
  call amr_JPa_bin(amr_grid, x0, y0, z0, ib1, ib2, ok)
  if (.not. ok) return
  select case (amr_grid%geometry_JPa)
  case (2)
     !$OMP ATOMIC UPDATE
     amr_grid%J2(ix, ib1, ib2) = amr_grid%J2(ix, ib1, ib2) + del * photon%wgt
  case default   ! 1 and -1
     !$OMP ATOMIC UPDATE
     amr_grid%J1(ix, ib1) = amr_grid%J1(ix, ib1) + del * photon%wgt
  end select
  end subroutine add_to_J_amr
#endif

#ifdef CALCPnew
!--- accumulate scattering rate P_alpha (Seon & Kim 2020) for a path segment
!    with midpoint (x0, y0, z0) inside leaf `il`.
!    dtauH = in-cell HI-only optical depth (without dust).  Mirrors add_to_Pnew.
  subroutine add_to_Pnew_amr(photon, il, x0, y0, z0, dtauH)
  use define
  use octree_mod, only: amr_grid, amr_JPa_bin
  type(photon_type), intent(in) :: photon
  integer,           intent(in) :: il
  real(wp),          intent(in) :: x0, y0, z0, dtauH
  integer  :: ib1, ib2
  logical  :: ok
  real(wp) :: rhokap
  if (il < 1 .or. il > amr_grid%nleaf) return
  if (amr_grid%rhokap(il) <= 0.0_wp) return
  rhokap = amr_grid%rhokap(il) * amr_grid%Dfreq(il) / line%cross0
  if (amr_grid%geometry_JPa == 3) then
     !$OMP ATOMIC UPDATE
     amr_grid%Pa_new(il) = amr_grid%Pa_new(il) + dtauH * photon%wgt / rhokap
     return
  end if
  call amr_JPa_bin(amr_grid, x0, y0, z0, ib1, ib2, ok)
  if (.not. ok) return
  select case (amr_grid%geometry_JPa)
  case (2)
     !$OMP ATOMIC UPDATE
     amr_grid%P2_new(ib1, ib2) = amr_grid%P2_new(ib1, ib2) + dtauH * photon%wgt / rhokap
  case default   ! 1 and -1
     !$OMP ATOMIC UPDATE
     amr_grid%P1_new(ib1) = amr_grid%P1_new(ib1) + dtauH * photon%wgt / rhokap
  end select
  end subroutine add_to_Pnew_amr
#endif

end module raytrace_amr_mod
