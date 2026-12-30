module octree_mod
  use define
  use memory_mod
  use voigt_mod
  implicit none
  public

  !-----------------------------------------------------------------------
  ! AMR grid type: octree data structure for Adaptive Mesh Refinement.
  !
  ! Tree storage is a flat array of cells (internal + leaf), 1-indexed.
  ! Root = cell 1.  Octant ordering: child index = 1 + ix + 2*iy + 4*iz
  ! where ix=1 if x >= cell_center_x, else 0 (similarly for iy, iz).
  !
  ! Tree structure arrays and physical data arrays are allocated as
  ! MPI-3 shared memory (one copy per node), via create_shared_mem.
  ! Output arrays (Jout, Jin, Jabs) are rank-local (regular allocate).
  !
  ! The ray walk and the numbering of the leaves follow MoCHII_v1.20 and
  ! MoCafe_v2.00 (octree_mod.f90, 2026-12-30).  The cells are numbered depth
  ! first, so the leaves are in Morton order whatever the order of the leaf
  ! file.  Where the leaf file leaves a part of the box out, empty leaves (no
  ! opacity) are added, so the leaves always fill the box.  A ray goes from
  ! leaf to leaf with ray_walk_start, ray_walk_segment and ray_walk_cross.
  !-----------------------------------------------------------------------
  type amr_grid_type

    ! ------ domain geometry ------
    real(wp) :: xmin = 0.0_wp, xmax = 1.0_wp, xrange = 1.0_wp
    real(wp) :: ymin = 0.0_wp, ymax = 1.0_wp, yrange = 1.0_wp
    real(wp) :: zmin = 0.0_wp, zmax = 1.0_wp, zrange = 1.0_wp
    real(wp) :: L_box = 1.0_wp    ! box length (= xrange; kept for internal octree use)
    !--- center of the medium, and the distance from there to the upper x, y and z faces
    !--- of the box: the center of the box and L_box/2, but the lower face and L_box on an
    !--- axis with a mirror there (all with par%xyz_symmetry, x and y with par%xy_symmetry).
    real(wp) :: center(3)     = 0.0_wp
    real(wp) :: half_width(3) = 0.5_wp

    ! ------ octree structure ------
    integer  :: ncells   = 0      ! total cells (internal + leaf)
    integer  :: nleaf    = 0      ! number of leaf cells, the added empty ones included
    integer  :: levelmax = 0      ! maximum AMR level present

    ! Arrays of size ncells (tree topology) -- shared memory (pointer)
    integer,  pointer :: children(:,:)  => null()  ! (8, ncells): child cell indices; 0 = no child
    real(wp), pointer :: cx(:)          => null()  ! cell center x
    real(wp), pointer :: cy(:)          => null()  ! cell center y
    real(wp), pointer :: cz(:)          => null()  ! cell center z
    real(wp), pointer :: ch(:)          => null()  ! cell half-width

    ! Leaf-index mapping -- shared memory (pointer)
    integer,  pointer :: ileaf(:)           => null()  ! ncells: >0 is leaf index; 0 = internal
    integer,  pointer :: icell_of_leaf(:)   => null()  ! nleaf -> cell index

    ! ------ table of the leaves (8 x nleaf) -- shared memory ------
    !   rows 1-6: what lies behind the face +x, -x, +y, -y, +z, -z:
    !      > 0  the leaf there, as large as this leaf or larger;
    !      < 0  minus the tree cell of the size of this leaf there, which is
    !           divided further;
    !        0  the outside of the box;
    !   ROW_LEVEL: level of the leaf (0 = root);
    !   ROW_CUBE: exponent m of the largest cell of the tree that holds this
    !      leaf and consists of 8**m leaves of its size (0: the leaf alone).
    integer, pointer :: leaf_table(:,:) => null()

    ! ------ leaves of the leaf file: their number, and the leaf in each row of the
    !        file, for the output (rank 0 only).  leaf_of_file_row is not allocated
    !        if the leaves here are those of the file in the same order.
    integer :: nleaf_file = 0
    integer, allocatable :: leaf_of_file_row(:)

    ! ------ physical data at leaf cells (size nleaf) -- shared memory ------
    real(wp), pointer :: rhokap(:)   => null()  ! HI opacity per unit length at line center
    real(wp), pointer :: rhokapD(:)  => null()  ! dust opacity per unit length
    real(wp), pointer :: Dfreq(:)    => null()  ! local Doppler frequency
    real(wp), pointer :: voigt_a(:)  => null()  ! Voigt damping parameter
    real(wp), pointer :: vfx(:)      => null()  ! x-velocity / v_thermal(local)
    real(wp), pointer :: vfy(:)      => null()  ! y-velocity / v_thermal(local)
    real(wp), pointer :: vfz(:)      => null()  ! z-velocity / v_thermal(local)
    real(wp), pointer :: Pem(:)      => null()  ! diffuse emissivity helper array
    real(wp), pointer :: Pwgt(:)     => null()  ! composite-bias emission weights
    integer,  pointer :: alias(:)    => null()  ! alias table for Pem

    ! ------ frequency / spectral grid -- shared memory ------
    integer  :: nxfreq    = 0
    real(wp) :: xfreq_min = 0.0_wp
    real(wp) :: xfreq_max = 0.0_wp
    real(wp) :: dxfreq    = 0.0_wp
    real(wp) :: dwave     = 0.0_wp
    real(wp) :: Dfreq_ref  = 0.0_wp  ! reference Doppler frequency
    real(wp) :: voigt_amean = 0.0_wp
    real(wp) :: Dfreq_mean  = 0.0_wp
    real(wp) :: xcrit  = 0.0_wp      ! core-skip threshold
    real(wp) :: xcrit2 = 0.0_wp

    real(wp), pointer :: xfreq(:)     => null()
    real(wp), pointer :: velocity(:)  => null()
    real(wp), pointer :: wavelength(:)=> null()

    ! ------ spectral output arrays (per frequency bin) -- rank-local (NOT shared) ------
    real(wp), allocatable :: Jout(:)  ! escaped spectrum
    real(wp), allocatable :: Jin(:)   ! input (injected) spectrum
    real(wp), allocatable :: Jabs(:)  ! absorbed by dust spectrum
    real(wp), allocatable :: Jmu(:,:) ! escaped spectrum binned by mu = cos(theta_z)

    ! ------ Ly-beta (line_type = 8): band-2 (H-alpha) spectral grid + spectra ------
    ! Band-2 axis is in H-alpha Doppler units (v_th identical to band 1, so the
    ! velocity range maps 1:1).  Mirrors the Cartesian grid_type Ha members.
    integer  :: nxfreq_Ha    = 0
    real(wp) :: xfreq_min_Ha = 0.0_wp, xfreq_max_Ha = 0.0_wp
    real(wp) :: dxfreq_Ha    = 0.0_wp, dwave_Ha     = 0.0_wp
    real(wp), pointer :: Jout_Ha(:) => null()  ! escaped H-alpha spectrum (band 2)
    real(wp), pointer :: Jabs_Ha(:) => null()  ! dust-absorbed H-alpha spectrum (band 2)

    ! ------ CALCJ / CALCP / CALCPnew : mean-intensity & scattering-rate maps ------
    ! Leaf storage (the natural AMR counterpart of the Cartesian (i,j,k) arrays).
    ! geometry_JPa: 3 = leaf 3D, 2 = cylinder (r,z), 1 = sphere (radial),
    !              -1 = plane-parallel (z bins).  Set from par%geometry_JPa.
    ! Binning is POSITION-based: each path segment (J, Pnew) or scattering event
    ! (Pa) deposits into the bin containing its position, independent of the
    ! leaf size, so bins narrower than the local leaf are resolved correctly.
    ! Normalization is volume-weighted: vol_* holds the gas (rhokap > 0) volume
    ! overlapping each bin, computed by sub-sampling the leaves at setup.
    ! Octant multiplicity for xyz_symmetry / xy_symmetry is folded into vol_*
    ! via the factor nadd (8/4), mirroring grid_mod_car.
#if defined (CALCJ) || defined (CALCP) || defined (CALCPnew)
    integer  :: geometry_JPa = huge(1)
    integer  :: nr_JPa = 0        ! number of radial bins (geom 1, 2)
    integer  :: nz_JPa = 0        ! number of z bins      (geom -1, 2)
    real(wp) :: rmax_JPa = 0.0_wp ! outer radius for radial binning
    real(wp) :: dr_JPa = 0.0_wp   ! radial bin width
    real(wp) :: dz_JPa = 0.0_wp   ! z bin width
    real(wp), pointer :: vol_leaf(:)  => null()  ! (nleaf) leaf volume * nadd (geom 3)
    real(wp), pointer :: vol_sph(:)   => null()  ! (nr)    gas volume per radial bin
    real(wp), pointer :: vol_cyl(:,:) => null()  ! (nr,nz) gas volume per (r,z) bin
    real(wp), pointer :: vol_plane(:) => null()  ! (nz)    gas volume per z bin
#endif
#ifdef CALCJ
    real(dp), pointer :: J(:,:)    => null()  ! (nxfreq, nleaf)  geom 3
    real(wp), pointer :: J1(:,:)   => null()  ! (nxfreq, nr) geom 1 / (nxfreq, nz) geom -1
    real(wp), pointer :: J2(:,:,:) => null()  ! (nxfreq, nr, nz) geom 2
#endif
#ifdef CALCP
    real(dp), pointer :: Pa(:)   => null()    ! (nleaf) geom 3
    real(wp), pointer :: P1(:)   => null()    ! (nr) geom 1 / (nz) geom -1
    real(wp), pointer :: P2(:,:) => null()    ! (nr,nz) geom 2
    !--- Ly-beta (line_type = 8) conversion-rate maps: same shapes/binning/
    !--- normalization as Pa/P1/P2, accumulated at 3p->2s conversion events only.
    real(dp), pointer :: Pc(:)   => null()    ! (nleaf) geom 3
    real(wp), pointer :: Pc1(:)  => null()    ! (nr) geom 1 / (nz) geom -1
    real(wp), pointer :: Pc2(:,:) => null()   ! (nr,nz) geom 2
#endif
#ifdef CALCPnew
    real(dp), pointer :: Pa_new(:)   => null()
    real(wp), pointer :: P1_new(:)   => null()
    real(wp), pointer :: P2_new(:,:) => null()
#endif

  end type amr_grid_type

  ! Global AMR grid instance (accessible from any module that uses octree_mod)
  type(amr_grid_type) :: amr_grid

  integer, parameter :: ROW_LEVEL = 7, ROW_CUBE = 8    ! rows of leaf_table
  integer, parameter :: MORTON_LEVELS = 21             ! deepest level of a 64-bit Morton number

  !--- the bits of a Morton number that belong to x, y and z, and the lowest of them
  integer(int64), parameter :: AXIS_BITS(3) = [int(z'1249249249249249', int64), &
                                               int(z'2492492492492492', int64), &
                                               int(z'4924924924924924', int64)]
  integer(int64), parameter :: AXIS_UNIT(3) = [1_int64, 2_int64, 4_int64]

  !--- State of the walk of a straight ray (ray_walk_start).
  type ray_walk_type
    integer        :: il             ! leaf the ray is in; 0 after it left the grid
    logical        :: crossed        ! a face was crossed: the variables marked * are set
    integer        :: axis           ! axis normal to the face crossed next (1-3)
    integer        :: face(3)        ! * face of a cell met on each axis (row of leaf_table)
    integer        :: near_octant    ! * child of a cell (0-7) at the corner the ray comes from
    integer(int64) :: morton         ! * Morton number of the leaf among the cells of its level
    integer(int64) :: cube_leaves    ! * leaves in the cube around it (8**ROW_CUBE)
    integer(int64) :: bit_step(3)    ! * +/- the lowest bit of an axis: one cell further
    integer(int64) :: bit_carry(3)   ! * bits set so that a carry passes the other axes
    real(wp)       :: t              ! path length from x0 to the present point
    real(wp)       :: t_face(3)      ! path length from x0 to the next face on each axis
    real(wp)       :: dt_cell(3)     ! * path length across a cell on each axis
    real(wp)       :: x0(3), k(3)    ! origin and direction cosines
  end type ray_walk_type

  interface leaves_in_file_order
    module procedure leaves_in_file_order_1D, leaves_in_file_order_2D
  end interface leaves_in_file_order

contains

  !=========================================================================
  ! Leaf that holds the point (x,y,z); 0 outside the box.
  !=========================================================================
  integer function amr_find_leaf(x, y, z) result(ileaf)
    real(wp), intent(in) :: x, y, z
    integer :: icell, ioct

    ileaf = 0
    if (x < amr_grid%xmin .or. x > amr_grid%xmax .or. &
        y < amr_grid%ymin .or. y > amr_grid%ymax .or. &
        z < amr_grid%zmin .or. z > amr_grid%zmax) return
    icell = 1
    do
       if (amr_grid%ileaf(icell) > 0) then
          ileaf = amr_grid%ileaf(icell)
          return
       end if
       ioct = 1
       if (x >= amr_grid%cx(icell)) ioct = ioct + 1
       if (y >= amr_grid%cy(icell)) ioct = ioct + 2
       if (z >= amr_grid%cz(icell)) ioct = ioct + 4
       icell = amr_grid%children(ioct, icell)
    end do
  end function amr_find_leaf

  !=========================================================================
  ! An array over the leaves in the order of the rows of the leaf file, without
  ! the empty leaves that were added, for the output.  On rank 0 only.
  !=========================================================================
  function leaves_in_file_order_1D(values) result(rows)
    real(dp), intent(in)  :: values(:)
    real(dp), allocatable :: rows(:)
    integer :: row

    allocate(rows(amr_grid%nleaf_file))
    do row = 1, amr_grid%nleaf_file
       rows(row) = values(leaf_of_row(row))
    end do
  end function leaves_in_file_order_1D

  !-------------------------------------------------------------------------
  ! The same for an array whose second index is the leaf.
  !-------------------------------------------------------------------------
  function leaves_in_file_order_2D(values) result(rows)
    real(dp), intent(in)  :: values(:,:)
    real(dp), allocatable :: rows(:,:)
    integer :: row

    allocate(rows(size(values, 1), amr_grid%nleaf_file))
    do row = 1, amr_grid%nleaf_file
       rows(:,row) = values(:,leaf_of_row(row))
    end do
  end function leaves_in_file_order_2D

  !-------------------------------------------------------------------------
  ! Leaf of a row of the leaf file.  On rank 0 only.
  !-------------------------------------------------------------------------
  pure integer function leaf_of_row(row) result(il)
    integer, intent(in) :: row

    if (allocated(amr_grid%leaf_of_file_row)) then
       il = amr_grid%leaf_of_file_row(row)
    else
       il = row
    end if
  end function leaf_of_row

  !=========================================================================
  ! Walk of a straight ray through the leaves.
  !
  !   call ray_walk_start(ray, il, x, y, z, kx, ky, kz)   ! ray in leaf il
  !   do
  !      call ray_walk_segment(ray, seg)      ! path length in leaf ray%il
  !      ...
  !      call ray_walk_cross(ray)             ! to the next leaf
  !      if (ray%il <= 0) exit                ! the ray left the grid
  !   end do
  !
  ! The present point is ray%x0 + ray%t*ray%k.  At a periodic face or a mirror
  ! plane of the box the walk starts anew there (ray_walk_box_face): x0 is then
  ! the point on that face, t is 0 again and a mirror changes the sign of a
  ! component of k.  A caller takes the direction from ray%k and sums seg for the
  ! length of the path.
  !
  ! The path lengths t_face, at which the ray meets the next cell face normal
  ! to x, y and z, advance by dt_cell, the path length across a cell on that
  ! axis, at a crossing (Amanatides & Woo 1987).
  !
  ! The next leaf follows from the Morton number of the cell, whose bits are
  ! those of the three cell coordinates in turn (x lowest).  A step along one
  ! axis adds 1 to every third bit.  The leaves are numbered in Morton order:
  ! inside a cube of leaves of one size (ROW_CUBE of leaf_table) the leaf
  ! number changes by the same amount as the Morton number, and no table is
  ! read.  Elsewhere the next leaf is read from leaf_table; where the cell size
  ! changes, t_face, dt_cell and the Morton number go to the parent cell or to
  ! a child cell, level by level.
  !
  ! Most flights of a resonance-line photon end in the leaf they start in.
  ! ray_walk_start therefore finds the faces of that leaf only; what a crossing
  ! needs is set at the first one (ray_walk_first_crossing).
  !=========================================================================
  subroutine ray_walk_start(ray, il, x, y, z, kx, ky, kz)
    type(ray_walk_type), intent(out) :: ray
    integer,             intent(in)  :: il
    real(wp),            intent(in)  :: x, y, z       ! a point of leaf il
    real(wp),            intent(in)  :: kx, ky, kz    ! direction cosines

    !--- a direction cosine below K_MIN counts as 0.  Along such an axis the ray
    !--- does not move and meets no face (t_face = T_NEVER, dt_cell = 0).
    real(wp), parameter :: K_MIN = 1.0e-200_wp, T_NEVER = 1.0e300_wp
    real(wp) :: center(3), h
    integer  :: axis, ic

    ray%il      = il
    ray%crossed = .false.
    ray%t       = 0.0_wp
    ray%x0(1)   = x
    ray%x0(2)   = y
    ray%x0(3)   = z
    ray%k(1)    = kx
    ray%k(2)    = ky
    ray%k(3)    = kz

    ic        = amr_grid%icell_of_leaf(il)
    center(1) = amr_grid%cx(ic)
    center(2) = amr_grid%cy(ic)
    center(3) = amr_grid%cz(ic)
    h         = amr_grid%ch(ic)

    !--- a path length below 0 is a rounding error, for a point on the face itself
    do axis = 1, 3
       if (abs(ray%k(axis)) < K_MIN) then
          ray%k(axis)      = 0.0_wp
          ray%t_face(axis) = T_NEVER
       else
          ray%t_face(axis) = max((center(axis) + sign(h, ray%k(axis)) - ray%x0(axis)) &
                                 /ray%k(axis), 0.0_wp)
       end if
    end do
  end subroutine ray_walk_start

  !-------------------------------------------------------------------------
  ! What the crossings of a ray need, from the leaf it starts in.
  !-------------------------------------------------------------------------
  subroutine ray_walk_first_crossing(ray)
    type(ray_walk_type), intent(inout) :: ray
    real(wp) :: box_center(3), box_cells         ! center of the box; its width in cells
    real(wp) :: width
    integer  :: axis, ic, ixyz(3)

    !--- the cell of the leaf: its width and its coordinates, counted from 0
    ic         = amr_grid%icell_of_leaf(ray%il)
    box_center = [amr_grid%cx(1), amr_grid%cy(1), amr_grid%cz(1)]
    box_cells  = amr_grid%ch(1)/amr_grid%ch(ic)
    width      = 2.0_wp*amr_grid%ch(ic)
    ixyz       = int(([amr_grid%cx(ic), amr_grid%cy(ic), amr_grid%cz(ic)] - box_center)/width &
                     + 0.5_wp*box_cells)
    ray%morton      = morton_number(ixyz)
    ray%cube_leaves = shiftl(1_int64, 3*amr_grid%leaf_table(ROW_CUBE,ray%il))

    ray%near_octant = 0
    do axis = 1, 3
       if (ray%k(axis) >= 0.0_wp) then
          ray%face(axis)      = 2*axis - 1
          ray%bit_step(axis)  = AXIS_UNIT(axis)
          ray%bit_carry(axis) = not(AXIS_BITS(axis))
       else
          ray%face(axis)      = 2*axis
          ray%bit_step(axis)  = -AXIS_UNIT(axis)
          ray%bit_carry(axis) = 0_int64
          ray%near_octant     = ray%near_octant + int(AXIS_UNIT(axis))
       end if

       if (ray%k(axis) == 0.0_wp) then
          ray%dt_cell(axis) = 0.0_wp
       else
          ray%dt_cell(axis) = width/abs(ray%k(axis))
       end if
    end do
    ray%crossed = .true.
  end subroutine ray_walk_first_crossing

  !-------------------------------------------------------------------------
  ! Path length from the present point to the face of leaf ray%il where the
  ! ray leaves it.
  !-------------------------------------------------------------------------
  pure subroutine ray_walk_segment(ray, seg)
    type(ray_walk_type), intent(inout) :: ray
    real(wp),            intent(out)   :: seg
    integer :: axis

    axis = 1
    if (ray%t_face(2) < ray%t_face(1)) axis = 2
    if (ray%t_face(3) < ray%t_face(axis)) axis = 3
    ray%axis = axis
    seg      = ray%t_face(axis) - ray%t
  end subroutine ray_walk_segment

  !-------------------------------------------------------------------------
  ! Cross the face found by ray_walk_segment into the next leaf.  ray%il = 0
  ! when the ray left the grid; ray%axis is then the axis normal to the face
  ! it left through.
  !-------------------------------------------------------------------------
  subroutine ray_walk_cross(ray)
    type(ray_walk_type), intent(inout) :: ray
    integer(int64) :: morton_next
    integer        :: axis

    if (.not. ray%crossed) call ray_walk_first_crossing(ray)

    axis             = ray%axis
    ray%t            = ray%t_face(axis)
    ray%t_face(axis) = ray%t_face(axis) + ray%dt_cell(axis)
    morton_next = iand(ior(iand(ray%morton, AXIS_BITS(axis)), ray%bit_carry(axis)) &
                       + ray%bit_step(axis), AXIS_BITS(axis))
    morton_next = ior(morton_next, iand(ray%morton, not(AXIS_BITS(axis))))
    if (ieor(morton_next, ray%morton) < ray%cube_leaves) then
       ray%il     = ray%il + int(morton_next - ray%morton)
       ray%morton = morton_next
    else
       ray%morton = morton_next
       call ray_walk_leave_cube(ray)
    end if
  end subroutine ray_walk_cross

  !-------------------------------------------------------------------------
  ! ray_walk_cross where the ray leaves a cube of leaves of one size.
  ! ray%morton holds the cell of the present size behind the crossed face.
  !-------------------------------------------------------------------------
  subroutine ray_walk_leave_cube(ray)
    type(ray_walk_type), intent(inout) :: ray
    integer :: next, ic, octant, level

    next = amr_grid%leaf_table(ray%face(ray%axis),ray%il)
    if (next > 0) then
       !--- a leaf of the present size or a larger one
       do level = amr_grid%leaf_table(ROW_LEVEL,ray%il), &
                  amr_grid%leaf_table(ROW_LEVEL,next) + 1, -1
          call ray_walk_to_parent(ray)
       end do
       ray%il = next
    else if (next < 0) then
       !--- a cell that is divided further
       ic = -next
       do while (amr_grid%ileaf(ic) == 0)
          call ray_walk_to_child(ray, ic, octant)
          ic = amr_grid%children(octant+1,ic)
       end do
       ray%il = amr_grid%ileaf(ic)
    else
       call ray_walk_box_face(ray)
       return
    end if
    ray%cube_leaves = shiftl(1_int64, 3*amr_grid%leaf_table(ROW_CUBE,ray%il))
  end subroutine ray_walk_leave_cube

  !-------------------------------------------------------------------------
  ! The ray meets a face of the box.
  !   par%xy_periodic  : at an x or y face it enters again at the opposite face.
  !   par%xyz_symmetry : the lower x, y and z faces are mirrors.
  !   par%xy_symmetry  : the lower x and y faces are mirrors.
  ! At any other face the ray leaves the grid (ray%il = 0).
  !
  ! The coordinate normal to the face is set to the value of the face itself, and
  ! the others are kept within the box: a rounding error can put them outside
  ! where the ray meets an edge of the box.  A ray through an edge or a corner
  ! meets the faces there one after the other.
  !-------------------------------------------------------------------------
  subroutine ray_walk_box_face(ray)
    type(ray_walk_type), intent(inout) :: ray
    real(wp) :: box_min(3), box_max(3), x(3), k(3)
    logical  :: lower_face, mirror
    integer  :: axis, il

    axis       = ray%axis
    lower_face = mod(ray%face(axis), 2) == 0
    mirror     = lower_face .and. (par%xyz_symmetry .or. (par%xy_symmetry .and. axis <= 2))

    box_min = [amr_grid%xmin, amr_grid%ymin, amr_grid%zmin]
    box_max = [amr_grid%xmax, amr_grid%ymax, amr_grid%zmax]
    k       = ray%k
    x       = min(max(ray%x0 + ray%t*k, box_min), box_max)

    if (par%xy_periodic) then
       il = 0
       if (axis <= 2) then
          x(axis) = merge(box_max(axis), box_min(axis), lower_face)
          il      = amr_find_leaf(x(1), x(2), x(3))
       end if
    else if (mirror) then
       il      = ray%il
       x(axis) = box_min(axis)
       k(axis) = -k(axis)
    else
       il = 0
    end if

    if (il > 0) then
       call ray_walk_start(ray, il, x(1), x(2), x(3), k(1), k(2), k(3))
    else
       ray%il = 0
    end if
  end subroutine ray_walk_box_face

  !-------------------------------------------------------------------------
  ! From a cell to its parent.  On an axis where the cell is the half of the
  ! parent that the ray meets first, the face of the parent is one cell further.
  !-------------------------------------------------------------------------
  pure subroutine ray_walk_to_parent(ray)
    type(ray_walk_type), intent(inout) :: ray
    integer :: axis, far

    far = ieor(int(iand(ray%morton, 7_int64)), ray%near_octant)
    do axis = 1, 3
       if (.not. btest(far, axis - 1)) &
          ray%t_face(axis) = ray%t_face(axis) + ray%dt_cell(axis)
       ray%dt_cell(axis) = 2.0_wp*ray%dt_cell(axis)
    end do
    ray%morton = shiftr(ray%morton, 3)
  end subroutine ray_walk_to_parent

  !-------------------------------------------------------------------------
  ! From cell ic to the child the ray is in (octant, 0-7).  The ray is in the
  ! half of the cell that it meets first until it meets the middle plane; on an
  ! axis along which it does not move its position decides, as in amr_find_leaf.
  !-------------------------------------------------------------------------
  pure subroutine ray_walk_to_child(ray, ic, octant)
    type(ray_walk_type), intent(inout) :: ray
    integer,             intent(in)    :: ic
    integer,             intent(out)   :: octant
    real(wp) :: t_middle, center(3)
    integer  :: axis

    octant = ray%near_octant
    do axis = 1, 3
       if (ray%dt_cell(axis) > 0.0_wp) then
          ray%dt_cell(axis) = 0.5_wp*ray%dt_cell(axis)
          t_middle = ray%t_face(axis) - ray%dt_cell(axis)
          if (ray%t < t_middle) then
             ray%t_face(axis) = t_middle
          else
             octant = ieor(octant, int(AXIS_UNIT(axis)))
          end if
       else
          center = [amr_grid%cx(ic), amr_grid%cy(ic), amr_grid%cz(ic)]
          if (ray%x0(axis) >= center(axis)) octant = octant + int(AXIS_UNIT(axis))
       end if
    end do
    ray%morton = 8_int64*ray%morton + octant
  end subroutine ray_walk_to_child

  !-------------------------------------------------------------------------
  ! Morton number of a cell with 0-based coordinates ixyz (up to 21 bits each):
  ! bit n of ix, iy and iz becomes bit 3n, 3n+1 and 3n+2.
  !-------------------------------------------------------------------------
  pure integer(int64) function morton_number(ixyz) result(number)
    integer, intent(in) :: ixyz(3)
    integer(int64) :: b(3)

    b = ixyz
    b = iand(ior(b, shiftl(b, 32)), int(z'001F00000000FFFF', int64))
    b = iand(ior(b, shiftl(b, 16)), int(z'001F0000FF0000FF', int64))
    b = iand(ior(b, shiftl(b,  8)), int(z'100F00F00F00F00F', int64))
    b = iand(ior(b, shiftl(b,  4)), int(z'10C30C30C30C30C3', int64))
    b = iand(ior(b, shiftl(b,  2)), int(z'1249249249249249', int64))
    number = b(1) + 2_int64*b(2) + 4_int64*b(3)
  end function morton_number

  !=========================================================================
  ! RASCAS-style cell-by-cell core-skip threshold (Smith+15 Eq.35).
  !   atau_cell = voigt_a(il) * rhokap(il) * dl_face
  !   xcrit     = (atau_cell)^(1/3) / 5   if atau_cell > 1, else 0
  ! dl_face is the minimum distance from (x,y,z) to any face of leaf cell il,
  ! i.e. the radius of the largest sphere centered at the photon position that
  ! is still contained in the cell.  When par%core_skip_global = .true. the
  ! routine returns the volume-averaged amr_grid%xcrit / xcrit2 instead.
  ! Reads from module-level amr_grid.
  !=========================================================================
  subroutine amr_xcrit_local(il, x, y, z, xcrit_out, xcrit2_out)
    integer,  intent(in)  :: il
    real(wp), intent(in)  :: x, y, z
    real(wp), intent(out) :: xcrit_out, xcrit2_out
    integer  :: icell
    real(wp) :: h, dl_face, atau_cell
    real(wp), parameter :: third = 1.0_wp/3.0_wp

    if (par%core_skip_global) then
      xcrit_out  = amr_grid%xcrit
      xcrit2_out = amr_grid%xcrit2
      return
    end if

    xcrit_out  = 0.0_wp
    xcrit2_out = 0.0_wp
    if (il <= 0) return

    icell = amr_grid%icell_of_leaf(il)
    h     = amr_grid%ch(icell)
    dl_face = min( h - abs(x - amr_grid%cx(icell)), &
                   h - abs(y - amr_grid%cy(icell)), &
                   h - abs(z - amr_grid%cz(icell)) )
    if (dl_face <= 0.0_wp) return

    atau_cell = amr_grid%voigt_a(il) * amr_grid%rhokap(il) * dl_face
    if (atau_cell > 1.0_wp) then
      xcrit_out  = atau_cell**third / 5.0_wp
      xcrit2_out = xcrit_out * xcrit_out
    end if
  end subroutine amr_xcrit_local

#if defined (CALCJ) || defined (CALCP) || defined (CALCPnew)
  !-----------------------------------------------------------------------
  ! Position -> bin index for the CALC* profile shapes (geometry_JPa 1/2/-1).
  ! Returns ibin1 (radial or z bin) and ibin2 (z bin, geom 2 only);
  ! ok = .false. when the position falls outside the binned range.
  !-----------------------------------------------------------------------
  subroutine amr_JPa_bin(amr, x0, y0, z0, ibin1, ibin2, ok)
    type(amr_grid_type), intent(in)  :: amr
    real(wp),            intent(in)  :: x0, y0, z0
    integer,             intent(out) :: ibin1, ibin2
    logical,             intent(out) :: ok
    real(wp) :: rr
    ibin1 = 0;  ibin2 = 0;  ok = .false.
    select case (amr%geometry_JPa)
    case (2)
       rr    = sqrt(x0*x0 + y0*y0)
       ibin1 = floor(rr/amr%dr_JPa) + 1
       ibin2 = floor((z0 - amr%zmin)/amr%dz_JPa) + 1
       if (ibin2 < 1)          ibin2 = 1
       if (ibin2 > amr%nz_JPa) ibin2 = amr%nz_JPa
       ok = (ibin1 >= 1 .and. ibin1 <= amr%nr_JPa)
    case (1)
       rr    = sqrt(x0*x0 + y0*y0 + z0*z0)
       ibin1 = floor(rr/amr%dr_JPa) + 1
       ok = (ibin1 >= 1 .and. ibin1 <= amr%nr_JPa)
    case (-1)
       ibin1 = floor((z0 - amr%zmin)/amr%dz_JPa) + 1
       if (ibin1 < 1)          ibin1 = 1
       if (ibin1 > amr%nz_JPa) ibin1 = amr%nz_JPa
       ok = .true.
    end select
  end subroutine amr_JPa_bin
#endif

  !=========================================================================
  ! Line profile for an AMR leaf, dispatched by line%line_type to mirror the
  ! Cartesian calc_voigt1/2/3/HD EXACTLY (same select case as setup.f90):
  !   type 2      -> calc_voigt2  (DnuHK doublet, 1/3 + 2/3)
  !   type 5, 6   -> calc_voigt3  (general multiplet, sum over line%nup)
  !   type 7      -> calc_voigt_HD (combined H + D Lyman-alpha)
  !   default 1,4 -> calc_voigt1  (single Voigt)
  ! Uses the leaf amr_grid arrays; xfreq is carried in this leaf's Doppler
  ! units by the AMR raytrace.
  !=========================================================================
  function amr_line_profile(il, xfreq) result(v)
    integer,  intent(in) :: il
    real(wp), intent(in) :: xfreq
    real(wp) :: v, Dnu, a_ratio, f_ratio, xD
    integer  :: i
    select case (line%line_type)
    case (2)
      Dnu = line%DnuHK_Hz / amr_grid%Dfreq(il)
      v = voigt(xfreq + Dnu, amr_grid%voigt_a(il)) * (1.0_wp/3.0_wp) &
        + voigt(xfreq,       amr_grid%voigt_a(il)) * (2.0_wp/3.0_wp)
    case (5, 6)
      v = voigt(xfreq, amr_grid%voigt_a(il))
      do i = 2, line%nup
        Dnu     = line%delE_Hz(i)   / amr_grid%Dfreq(il)
        a_ratio = line%b(i)%damping / line%b(1)%damping
        f_ratio = line%f12(i)       / line%f12(1)
        v = v + voigt(xfreq + Dnu, amr_grid%voigt_a(il)*a_ratio) * f_ratio
      end do
    case (7)
      Dnu = line%delta_nu_HD_Hz / amr_grid%Dfreq(il)
      xD  = (xfreq - Dnu) * line%ratio_Dfreq_HD
      v = voigt(xfreq, amr_grid%voigt_a(il)) &
        + line%nD_over_nH * line%ratio_Dfreq_HD &
          * voigt(xD, amr_grid%voigt_a(il) * line%ratio_voigta_HD)
    case default
      v = voigt(xfreq, amr_grid%voigt_a(il))
    end select
  end function amr_line_profile

  !=========================================================================
  ! Build an octree from flat arrays of leaf positions and AMR levels.
  ! Built locally on every rank (identical broadcast data), then transferred
  ! to MPI-3 shared memory (one physical copy per node; h_rank==0 writes).
  !
  ! The leaf list need not fill the box: each child that is missing in a divided
  ! cell becomes an empty leaf.  amr_grid%nleaf counts these leaves too, and
  ! amr_grid%nleaf_file is the number of leaves in the list.
  !=========================================================================
  subroutine amr_build_tree(xleaf, yleaf, zleaf, leaf_level, nleaf, &
                            box_xmin, box_xmax, box_ymin, box_ymax, box_zmin, box_zmax, &
                            row_of_leaf)
    use mpi
    integer,  intent(in) :: nleaf
    real(wp), intent(in) :: xleaf(nleaf), yleaf(nleaf), zleaf(nleaf)
    integer,  intent(in) :: leaf_level(nleaf)
    real(wp), intent(in) :: box_xmin, box_xmax, box_ymin, box_ymax, box_zmin, box_zmax
    !--- row of the leaf list each leaf comes from, 0 for an empty leaf that was
    !--- added; the caller puts its arrays over the leaves in this order.  Not
    !--- allocated if the list fills the box and is in Morton order, the order of
    !--- the leaves in the tree.
    integer,  allocatable, intent(out) :: row_of_leaf(:)
    integer,  parameter   :: EMPTY_LEAF = -1    ! in t_ileaf: a leaf that is not in the list

    integer,  allocatable :: t_children(:,:), t_ileaf(:)
    real(wp), allocatable :: t_cx(:), t_cy(:), t_cz(:), t_ch(:)
    integer,  allocatable :: t_cell(:)          ! place in the t_ arrays of a cell of the grid
    integer,  allocatable :: t_number(:)        ! the inverse
    integer,  allocatable :: level_of_leaf(:)
    integer  :: nstack, stack(8*MORTON_LEVELS)
    logical  :: in_order
    integer  :: ncells, ncells_list    ! cells; those needed for the leaves of the list
    integer  :: nleaf_all              ! leaves of the list and empty leaves
    ! A doubled capacity can exceed the largest cell index.
    integer(int64) :: ncells_max
    integer  :: nfaulty            ! leaves that share a part of the box with another leaf
    character(len=256) :: message
    integer  :: il, icell, lev, ioct, nc, ierr

    if (minval(leaf_level) < 0 .or. maxval(leaf_level) > MORTON_LEVELS) then
       write(message,'(a,i0,a,i0,a,i0,a)') &
          'The levels of the leaves of an octree must lie between 0 and ', MORTON_LEVELS, &
          '; the leaf list has levels ', minval(leaf_level), ' to ', maxval(leaf_level), '.'
       call abort_octree(trim(message))
    end if

    ncells_max = max(2_int64*nleaf, 16_int64)
    allocate(t_children(8,ncells_max), source=0)
    allocate(t_ileaf(ncells_max),      source=0)
    allocate(t_cx(ncells_max), source=0.0_wp)
    allocate(t_cy(ncells_max), source=0.0_wp)
    allocate(t_cz(ncells_max), source=0.0_wp)
    allocate(t_ch(ncells_max), source=0.0_wp)

    amr_grid%xmin   = box_xmin
    amr_grid%xmax   = box_xmax
    amr_grid%xrange = box_xmax - box_xmin
    amr_grid%ymin   = box_ymin
    amr_grid%ymax   = box_ymax
    amr_grid%yrange = box_ymax - box_ymin
    amr_grid%zmin   = box_zmin
    amr_grid%zmax   = box_zmax
    amr_grid%zrange = box_zmax - box_zmin
    amr_grid%L_box  = box_xmax - box_xmin

    ncells          = 1
    t_children(:,1) = 0
    t_ileaf(1)      = 0
    t_cx(1)         = (box_xmin + box_xmax)*0.5_wp
    t_cy(1)         = (box_ymin + box_ymax)*0.5_wp
    t_cz(1)         = (box_zmin + box_zmax)*0.5_wp
    t_ch(1)         = amr_grid%L_box*0.5_wp

    !--- insert the leaves, creating the cells on the way down
    do il = 1, nleaf
       icell = 1
       do lev = 0, leaf_level(il) - 1
          ioct = 1
          if (xleaf(il) >= t_cx(icell)) ioct = ioct + 1
          if (yleaf(il) >= t_cy(icell)) ioct = ioct + 2
          if (zleaf(il) >= t_cz(icell)) ioct = ioct + 4
          if (t_children(ioct, icell) == 0) call add_child(icell, ioct)
          icell = t_children(ioct, icell)
       end do
       t_ileaf(icell) = il
    end do

    !--- the leaves must not overlap: a cell holds one leaf at most, and a leaf is
    !--- not divided
    nfaulty = nleaf - count(t_ileaf(1:ncells) > 0)
    do icell = 1, ncells
       if (t_ileaf(icell) > 0 .and. any(t_children(:,icell) /= 0)) nfaulty = nfaulty + 1
    end do
    if (nfaulty > 0) then
       write(message,'(a,i0,a)') 'The leaves of the octree must not overlap: ', nfaulty, &
          ' leaves share a part of the box with another leaf.'
       call abort_octree(trim(message))
    end if

    !--- an empty leaf for every child missing in a divided cell
    ncells_list = ncells
    do icell = 1, ncells_list
       if (t_ileaf(icell) > 0) cycle
       do ioct = 1, 8
          if (t_children(ioct, icell) == 0) then
             call add_child(icell, ioct)
             t_ileaf(ncells) = EMPTY_LEAF
          end if
       end do
    end do
    nleaf_all = nleaf + (ncells - ncells_list)

    !--- number the cells from the root down, the children of a cell in the order
    !--- of their octants, each one followed by all cells within it.  The leaves
    !--- are then in Morton order.
    allocate(t_cell(ncells), t_number(ncells))
    allocate(row_of_leaf(nleaf_all), level_of_leaf(nleaf_all))
    nstack   = 1
    stack(1) = 1
    nc       = 0
    il       = 0
    do while (nstack > 0)
       icell           = stack(nstack)
       nstack          = nstack - 1
       nc              = nc + 1
       t_cell(nc)      = icell
       t_number(icell) = nc
       if (t_ileaf(icell) /= 0) then
          !--- the width of a cell is that of the box divided by 2**level
          il                = il + 1
          row_of_leaf(il)   = max(t_ileaf(icell), 0)
          level_of_leaf(il) = exponent(t_ch(1)) - exponent(t_ch(icell))
       else
          do ioct = 8, 1, -1
             nstack        = nstack + 1
             stack(nstack) = t_children(ioct,icell)
          end do
       end if
    end do

    amr_grid%ncells     = ncells
    amr_grid%nleaf      = nleaf_all
    amr_grid%nleaf_file = nleaf
    amr_grid%levelmax   = maxval(leaf_level)

    call create_shared_mem(amr_grid%children,      [8, ncells])
    call create_shared_mem(amr_grid%ileaf,         [ncells])
    call create_shared_mem(amr_grid%cx,            [ncells])
    call create_shared_mem(amr_grid%cy,            [ncells])
    call create_shared_mem(amr_grid%cz,            [ncells])
    call create_shared_mem(amr_grid%ch,            [ncells])
    call create_shared_mem(amr_grid%icell_of_leaf, [nleaf_all])
    call create_shared_mem(amr_grid%leaf_table,    [8, nleaf_all])

    if (mpar%h_rank == 0) then
       il = 0
       do nc = 1, ncells
          icell = t_cell(nc)
          amr_grid%cx(nc) = t_cx(icell)
          amr_grid%cy(nc) = t_cy(icell)
          amr_grid%cz(nc) = t_cz(icell)
          amr_grid%ch(nc) = t_ch(icell)
          if (t_ileaf(icell) /= 0) then
             il = il + 1
             amr_grid%icell_of_leaf(il) = nc
             amr_grid%ileaf(nc)         = il
             amr_grid%children(:,nc)    = 0
          else
             amr_grid%ileaf(nc)         = 0
             amr_grid%children(:,nc)    = t_number(t_children(:,icell))
          end if
       end do
       call amr_build_leaf_table(level_of_leaf)
    end if
    call MPI_BARRIER(mpar%hostcomm, ierr)

    deallocate(t_children, t_ileaf, t_cx, t_cy, t_cz, t_ch, t_cell, t_number, level_of_leaf)

    !--- a leaf list in Morton order that fills the box needs no exchange of rows
    in_order = .true.
    do il = 1, nleaf_all
       if (row_of_leaf(il) /= il) in_order = .false.
    end do
    if (in_order) then
       deallocate(row_of_leaf)
    else if (mpar%p_rank == 0) then
       allocate(amr_grid%leaf_of_file_row(nleaf))
       do il = 1, nleaf_all
          if (row_of_leaf(il) > 0) amr_grid%leaf_of_file_row(row_of_leaf(il)) = il
       end do
    end if

  contains

    !--- add the child in octant ioct of a cell; it is cell number ncells
    subroutine add_child(iparent, ioct)
      integer, intent(in) :: iparent, ioct
      integer :: ix, iy, iz

      ncells = ncells + 1
      if (ncells > ncells_max) then
         call grow_local_arrays(2_int64*ncells_max, ncells_max, &
                                t_children, t_ileaf, t_cx, t_cy, t_cz, t_ch)
         ncells_max = size(t_ileaf, kind=int64)
      end if

      ix = mod(ioct - 1, 2)
      iy = mod((ioct - 1)/2, 2)
      iz = (ioct - 1)/4
      t_children(:, ncells) = 0
      t_ileaf(ncells)       = 0
      t_ch(ncells)          = t_ch(iparent)*0.5_wp
      t_cx(ncells)          = t_cx(iparent) + real(2*ix - 1, wp)*t_ch(ncells)
      t_cy(ncells)          = t_cy(iparent) + real(2*iy - 1, wp)*t_ch(ncells)
      t_cz(ncells)          = t_cz(iparent) + real(2*iz - 1, wp)*t_ch(ncells)

      t_children(ioct, iparent) = ncells
    end subroutine add_child
  end subroutine amr_build_tree

  !=========================================================================
  ! Put an array over the rows of the leaf list in the order of the leaves
  ! (row_of_leaf of amr_build_tree).  The empty leaves get empty_value.
  !=========================================================================
  subroutine amr_put_in_leaf_order(values, row_of_leaf, empty_value)
    real(wp), allocatable, intent(inout) :: values(:)
    integer,               intent(in)    :: row_of_leaf(:)
    real(wp),              intent(in)    :: empty_value
    real(wp), allocatable :: ordered(:)
    integer :: il

    if (.not. allocated(values)) return
    allocate(ordered(size(row_of_leaf)), source=empty_value)
    do il = 1, size(row_of_leaf)
       if (row_of_leaf(il) > 0) ordered(il) = values(row_of_leaf(il))
    end do
    call move_alloc(ordered, values)
  end subroutine amr_put_in_leaf_order

  !=========================================================================
  ! Fill leaf_table (see amr_grid_type) from the tree.  leaf_level holds the
  ! level of each leaf.
  !=========================================================================
  subroutine amr_build_leaf_table(leaf_level)
    integer, intent(in) :: leaf_level(:)

    integer, allocatable :: cube(:)     ! levels below a cell if all its leaves have one size; else -1
    real(wp) :: center(3), other(3), width
    integer  :: il, ic, jc, axis, iface

    !--- the neighbors, in the order +x, -x, +y, -y, +z, -z
    do il = 1, amr_grid%nleaf
       ic     = amr_grid%icell_of_leaf(il)
       center = [amr_grid%cx(ic), amr_grid%cy(ic), amr_grid%cz(ic)]
       width  = 2.0_wp*amr_grid%ch(ic)
       do iface = 1, 6
          axis        = (iface + 1)/2
          other       = center
          other(axis) = center(axis) + merge(width, -width, mod(iface, 2) == 1)
          jc = amr_find_cell_at_level(other(1), other(2), other(3), leaf_level(il))
          if (jc == 0) then
             amr_grid%leaf_table(iface,il) = 0
          else if (amr_grid%ileaf(jc) > 0) then
             amr_grid%leaf_table(iface,il) = amr_grid%ileaf(jc)
          else
             amr_grid%leaf_table(iface,il) = -jc
          end if
       end do
       amr_grid%leaf_table(ROW_LEVEL,il) = leaf_level(il)
    end do

    !--- the cells whose leaves all have one size.  A child has a larger number
    !--- than its parent.
    allocate(cube(amr_grid%ncells))
    do ic = amr_grid%ncells, 1, -1
       if (amr_grid%ileaf(ic) > 0) then
          cube(ic) = 0
       else if (all(cube(amr_grid%children(:,ic)) == cube(amr_grid%children(1,ic))) .and. &
                cube(amr_grid%children(1,ic)) >= 0) then
          cube(ic) = cube(amr_grid%children(1,ic)) + 1
       else
          cube(ic) = -1
       end if
    end do

    !--- a leaf takes the value of the largest such cell it lies in
    do ic = 1, amr_grid%ncells
       if (amr_grid%ileaf(ic) > 0) then
          amr_grid%leaf_table(ROW_CUBE,amr_grid%ileaf(ic)) = cube(ic)
       else if (cube(ic) > 0) then
          cube(amr_grid%children(:,ic)) = cube(ic)
       end if
    end do
    deallocate(cube)
  end subroutine amr_build_leaf_table

  !=========================================================================
  ! Allocate physical property arrays as shared memory.
  ! h_rank==0 must fill the arrays and call MPI_BARRIER(mpar%hostcomm)
  ! after this subroutine returns.
  !=========================================================================
  subroutine amr_alloc_phys(use_dust)
    logical, intent(in) :: use_dust
    integer :: n
    n = amr_grid%nleaf
    call create_shared_mem(amr_grid%rhokap,  [n])
    call create_shared_mem(amr_grid%Dfreq,   [n])
    call create_shared_mem(amr_grid%voigt_a, [n])
    call create_shared_mem(amr_grid%vfx,     [n])
    call create_shared_mem(amr_grid%vfy,     [n])
    call create_shared_mem(amr_grid%vfz,     [n])
    if (use_dust) call create_shared_mem(amr_grid%rhokapD, [n])
  end subroutine amr_alloc_phys

  !=========================================================================
  ! Allocate spectral-output arrays (rank-local, NOT shared).
  !=========================================================================
  subroutine amr_alloc_output(save_jin, save_jabs, use_dust, save_jmu, nmu)
    logical, intent(in) :: save_jin, save_jabs, use_dust
    logical, intent(in), optional :: save_jmu
    integer, intent(in), optional :: nmu
    integer :: n
    n = amr_grid%nxfreq
    allocate(amr_grid%Jout(n), source=0.0_wp)
    if (save_jin)                 allocate(amr_grid%Jin(n),  source=0.0_wp)
    if (save_jabs .and. use_dust) allocate(amr_grid%Jabs(n), source=0.0_wp)
    if (present(save_jmu)) then
       if (save_jmu .and. present(nmu)) then
          allocate(amr_grid%Jmu(n, nmu), source=0.0_wp)
       endif
    endif
    !--- Ly-beta (line_type = 8): band-2 (H-alpha) escaped/absorbed spectra.
    !--- nxfreq_Ha is finalized in amr_setup_freq_grid (called before this).
    if (line%line_type == 8) then
       allocate(amr_grid%Jout_Ha(amr_grid%nxfreq_Ha), source=0.0_wp)
       if (save_jabs .and. use_dust) &
          allocate(amr_grid%Jabs_Ha(amr_grid%nxfreq_Ha), source=0.0_wp)
    endif
  end subroutine amr_alloc_output

  ! ---- private helpers ----

  !-------------------------------------------------------------------------
  ! Cell of level target_level that holds the point, or the larger leaf
  ! there; 0 outside the box.
  !-------------------------------------------------------------------------
  integer function amr_find_cell_at_level(x, y, z, target_level) result(icell)
    real(wp), intent(in) :: x, y, z
    integer,  intent(in) :: target_level
    integer :: ioct, level

    icell = 0
    if (x < amr_grid%xmin .or. x > amr_grid%xmax .or. &
        y < amr_grid%ymin .or. y > amr_grid%ymax .or. &
        z < amr_grid%zmin .or. z > amr_grid%zmax) return
    icell = 1
    do level = 1, target_level
       if (amr_grid%ileaf(icell) > 0) return
       ioct = 1
       if (x >= amr_grid%cx(icell)) ioct = ioct + 1
       if (y >= amr_grid%cy(icell)) ioct = ioct + 2
       if (z >= amr_grid%cz(icell)) ioct = ioct + 4
       icell = amr_grid%children(ioct, icell)
    end do
  end function amr_find_cell_at_level

  !-------------------------------------------------------------------------
  subroutine grow_local_arrays(new_max, old_max, t_chi, t_ile, t_cx, t_cy, t_cz, t_ch)
    integer(int64),        intent(in)    :: new_max, old_max
    integer,  allocatable, intent(inout) :: t_chi(:,:), t_ile(:)
    real(wp), allocatable, intent(inout) :: t_cx(:), t_cy(:), t_cz(:), t_ch(:)

    integer,  allocatable :: tmp_i1(:), tmp_i2(:,:)
    real(wp), allocatable :: tmp_r(:)

    allocate(tmp_i2(8, new_max))
    tmp_i2(:, 1:old_max)  = t_chi
    tmp_i2(:, old_max+1:) = 0
    call move_alloc(tmp_i2, t_chi)

    allocate(tmp_i1(new_max))
    tmp_i1(1:old_max)  = t_ile
    tmp_i1(old_max+1:) = 0
    call move_alloc(tmp_i1, t_ile)

    allocate(tmp_r(new_max))
    tmp_r(1:old_max)  = t_cx
    tmp_r(old_max+1:) = 0.0_wp
    call move_alloc(tmp_r, t_cx)

    allocate(tmp_r(new_max))
    tmp_r(1:old_max)  = t_cy
    tmp_r(old_max+1:) = 0.0_wp
    call move_alloc(tmp_r, t_cy)

    allocate(tmp_r(new_max))
    tmp_r(1:old_max)  = t_cz
    tmp_r(old_max+1:) = 0.0_wp
    call move_alloc(tmp_r, t_cz)

    allocate(tmp_r(new_max))
    tmp_r(1:old_max)  = t_ch
    tmp_r(old_max+1:) = 0.0_wp
    call move_alloc(tmp_r, t_ch)
  end subroutine grow_local_arrays

  !-------------------------------------------------------------------------
  ! Stop the run with a message from rank 0 (the tree is built on every rank).
  !-------------------------------------------------------------------------
  subroutine abort_octree(message)
    use mpi
    character(len=*), intent(in) :: message
    integer :: ierr

    if (mpar%p_rank == 0) then
       write(6,'(2a)') 'ERROR: ', message
       flush(6)
       call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
    end if

    !--- the other ranks wait here: an abort of theirs could come before the message
    call MPI_BARRIER(MPI_COMM_WORLD, ierr)
  end subroutine abort_octree

end module octree_mod
