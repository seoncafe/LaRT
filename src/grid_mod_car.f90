module grid_mod
  use memory_mod
  use read_grid_data
  use read_text_data
  use read_cartesian_grid_mod
  use iofile_mod
  use utility
  implicit none
contains
  !----------------------------------------
  subroutine grid_create(grid)
  use define
  use voigt_mod
  use mpi
  use random
  implicit none
  type(grid_type), intent(inout) :: grid

  !--- local variables
  integer :: i,j,k,ncount
  integer :: nxcen,nycen
  real(kind=wp) :: x,y,z,opac,taupole,taupole_dust, tauhomo,tauhomo_dust, N_gaspole,N_gashomo
  real(kind=wp) :: dens, Vscale
  real(kind=wp) :: opac_norm, opac_avg, opac_length
  real(kind=wp) :: radial_cell_width, density_rmin, density_rmax
  real(kind=wp) :: atau0, atau0_cell, atau1, xi, chi, xscale
  real(kind=wp) :: k_ionize, k_recomb, T4

  !---
  real(kind=wp) :: nopac, nadd
  real(kind=wp) :: vtherm, rr, opacity1, opacity_sum, rpeak_dens, cos_cone
  real(kind=wp), allocatable :: Temp(:,:,:), tmp_arr(:,:,:)
  real(kind=wp), allocatable :: xx(:), yy(:), zz(:)

  logical :: diffuse_emissivity_3D = .false.
  integer :: ierr
  type(io_file_type) :: iofh
  integer :: status

  ! Cart file (all-in-one Cartesian grid file) variables
  logical :: use_cart_file, cart_has_emiss
  real(kind=wp), allocatable :: cart_nH(:,:,:), cart_T(:,:,:)
  real(kind=wp), allocatable :: cart_vx_arr(:,:,:), cart_vy_arr(:,:,:), cart_vz_arr(:,:,:)
  real(kind=wp), allocatable :: cart_xHI(:,:,:), cart_ne(:,:,:)
  real(kind=wp), allocatable :: cart_emiss(:,:,:), cart_ndust(:,:,:), cart_Z(:,:,:)
  integer :: cart_nx, cart_ny, cart_nz
  real(kind=wp) :: cart_boxlen, cart_ulcgs

  ! --- Cart file: read header and override par values ---
  use_cart_file = (len_trim(par%cart_file) > 0)
  if (use_cart_file) then
     call cartesian_grid_read_header(trim(par%cart_file), &
          cart_nx, cart_ny, cart_nz, cart_boxlen, cart_ulcgs)
     par%nx   = cart_nx
     par%ny   = cart_ny
     par%nz   = cart_nz
     par%xmax = cart_boxlen / 2.0_wp
     par%ymax = cart_boxlen / 2.0_wp
     par%zmax = cart_boxlen / 2.0_wp
     par%rmax = cart_boxlen / 2.0_wp
     if (cart_ulcgs > 0.0_wp .and. par%distance2cm <= 1.0_wp) then
        par%distance2cm = cart_ulcgs
     endif
     if (mpar%p_rank == 0) then
        write(6,'(a)')       '============================================'
        write(6,'(a,a)')     '  Cartesian grid file: ', trim(par%cart_file)
        write(6,'(a,3i6)')   '  Grid dimensions:    ', par%nx, par%ny, par%nz
        write(6,'(a,es12.4)') '  BOXLEN:             ', cart_boxlen
        write(6,'(a)')       '============================================'
     endif
  endif

  !--- grid's cell faces.
  grid%nx   = par%nx
  grid%ny   = par%ny
  grid%nz   = par%nz
  grid%xmax = par%xmax
  grid%ymax = par%ymax
  grid%zmax = par%zmax
  grid%rmin = par%rmin
  grid%rmax = par%rmax

  ! grid%i0, grid%j0, grid%k0 = cell indices when the photon met a boundary and refelected into the grid system.
  ! center of grid system is always located at (x,y,z) = (0,0,0).
  if (par%xyz_symmetry) then
     if ((par%nx/2)*2 == par%nx) then
        grid%dx   = grid%xmax/grid%nx
        grid%xmin = 0.0_wp
        grid%i0   = 1
     else
        grid%dx   = grid%xmax/(grid%nx-0.5_wp)
        grid%xmin = -grid%dx/2.0_wp
        grid%i0   = 2
     endif
     if ((par%ny/2)*2 == par%ny) then
        grid%dy   = grid%ymax/grid%ny
        grid%ymin = 0.0_wp
        grid%j0   = 1
     else
        grid%dy   = grid%ymax/(grid%ny-0.5_wp)
        grid%ymin = -grid%dy/2.0_wp
        grid%j0   = 2
     endif
     if ((par%nz/2)*2 == par%nz) then
        grid%dz   = grid%zmax/grid%nz
        grid%zmin = 0.0_wp
        grid%k0   = 1
     else
        grid%dz   = grid%zmax/(grid%nz-0.5_wp)
        grid%zmin = -grid%dz/2.0_wp
        grid%k0   = 2
     endif
  else if (par%xy_symmetry) then
     if ((par%nx/2)*2 == par%nx) then
        grid%dx   = grid%xmax/grid%nx
        grid%xmin = 0.0_wp
        grid%i0   = 1
     else
        grid%dx   = grid%xmax/(grid%nx-0.5_wp)
        grid%xmin = -grid%dx/2.0_wp
        grid%i0   = 2
     endif
     if ((par%ny/2)*2 == par%ny) then
        grid%dy   = grid%ymax/grid%ny
        grid%ymin = 0.0_wp
        grid%j0   = 1
     else
        grid%dy   = grid%ymax/(grid%ny-0.5_wp)
        grid%ymin = -grid%dy/2.0_wp
        grid%j0   = 2
     endif
     grid%dz   = 2.0_wp*par%zmax/grid%nz
     grid%zmin = -grid%zmax
     grid%k0   = 0
  else if (trim(par%geometry) == 'plane_atmosphere') then
     !--- 1D plane-parallel, exoplanet atmosphere (2021.04.21)
     grid%dx   = 2.0_wp*par%xmax/par%nx
     grid%dy   = 2.0_wp*par%ymax/par%ny
     grid%xmin = -grid%xmax
     grid%ymin = -grid%ymax
     grid%i0   = 0
     grid%j0   = 0
     !---
     if (is_finite(par%zmin)) then
        grid%zmin = par%zmin
     else
        grid%zmin = 0.0_wp
     endif
     grid%dz   = (grid%zmax-grid%zmin)/par%nz
     grid%k0   = 0
  else
     grid%dx   = 2.0_wp*par%xmax/par%nx
     grid%dy   = 2.0_wp*par%ymax/par%ny
     grid%dz   = 2.0_wp*par%zmax/par%nz
     grid%xmin = -grid%xmax
     grid%ymin = -grid%ymax
     grid%zmin = -grid%zmax
     grid%i0   = 0
     grid%j0   = 0
     grid%k0   = 0
  endif

  grid%xrange = grid%xmax - grid%xmin
  grid%yrange = grid%ymax - grid%ymin
  grid%zrange = grid%zmax - grid%zmin

  !--- allocate shared memories for xface, yface, zface
  call create_shared_mem(grid%xface, [grid%nx+1])
  call create_shared_mem(grid%yface, [grid%ny+1])
  call create_shared_mem(grid%zface, [grid%nz+1])
  if (mpar%h_rank == 0) then
     grid%xface(:) = [ ((i-1)*grid%dx + grid%xmin, i=1,grid%nx+1) ]
     grid%yface(:) = [ ((j-1)*grid%dy + grid%ymin, j=1,grid%ny+1) ]
     grid%zface(:) = [ ((k-1)*grid%dz + grid%zmin, k=1,grid%nz+1) ]
  endif

  !--- velocity field
  call create_shared_mem(grid%vfx, [grid%nx,grid%ny,grid%nz])
  call create_shared_mem(grid%vfy, [grid%nx,grid%ny,grid%nz])
  call create_shared_mem(grid%vfz, [grid%nx,grid%ny,grid%nz])

  !--- Dfreq       = local Doppler frequency.
  !--- voigt_a     = A21/4pi/Dfreq (Width of Voigt profile)
  !--- rhokap      = neutral hydrogen density (rho) x kappa (absorption coefficient, per length)
  call create_shared_mem(grid%Dfreq,       [grid%nx,grid%ny,grid%nz])
  call create_shared_mem(grid%voigt_a,     [grid%nx,grid%ny,grid%nz])
  call create_shared_mem(grid%rhokap,      [grid%nx,grid%ny,grid%nz])

  !--- rhokapD = dust density x dust kappa (dust extinction coefficient, per length)
  !    Also allocate when cart_file may provide ndust.
  if (par%DGR > 0.0_wp .or. use_cart_file) then
     call create_shared_mem(grid%rhokapD, [grid%nx,grid%ny,grid%nz])
  endif

  if (mpar%h_rank == 0) then

     ! --- Cart file: read all data arrays upfront ---
     if (use_cart_file) then
        call cartesian_grid_read(trim(par%cart_file), &
             cart_nx, cart_ny, cart_nz, cart_boxlen, cart_ulcgs, &
             cart_nH, cart_T, cart_vx_arr, cart_vy_arr, cart_vz_arr, &
             cart_xHI, cart_ne, cart_emiss, cart_ndust, cart_Z)
        if (allocated(cart_xHI)) &
           write(6,'(a,2es12.4)') '  xHI range:          ', minval(cart_xHI), maxval(cart_xHI)
        if (allocated(cart_emiss)) &
           write(6,'(a,es12.4)')  '  emissivity max:     ', maxval(cart_emiss)
     endif

     if (.not. allocated(Temp)) allocate(Temp(grid%nx,grid%ny,grid%nz))
     !Temp(:,:,:) = 0.0_wp

     if (.not. allocated(xx)) allocate(xx(grid%nx))
     if (.not. allocated(yy)) allocate(yy(grid%ny))
     if (.not. allocated(zz)) allocate(zz(grid%nz))
     do i=1,grid%nx
        xx(i) = (grid%xface(i)+grid%xface(i+1))/2.0_wp
     enddo
     do j=1,grid%ny
        yy(j) = (grid%yface(j)+grid%yface(j+1))/2.0_wp
     enddo
     do k=1,grid%nz
        zz(k) = (grid%zface(k)+grid%zface(k+1))/2.0_wp
     enddo
  endif

  call MPI_BARRIER(MPI_COMM_WORLD, ierr)

  !--- reference temperature and Doppler frequencey.
  grid%Dfreq_ref      = vtherm_total(par%temperature)/(line%wavelength0*um2km)

  !--- To mask locations where Lya photons will be completely destroyed.
  if (trim(par%geometry) == 'spherical_atmosphere') then
     call create_shared_mem(grid%mask, [grid%nx,grid%ny,grid%nz])
  endif
 
  !---
  !--- (1) setup temperature, Doppler-frequency, Voigt-a parameter.
  !---
  if (mpar%h_rank == 0) then
     if (use_cart_file) then
        Temp(:,:,:) = cart_T(:,:,:)
        deallocate(cart_T)
     else if (len_trim(par%temp_file) > 0) then
        if (get_extension(par%temp_file) == 'fits' .or. get_extension(par%temp_file) == 'h5' .or. get_extension(par%temp_file) == 'hdf5') then
           call read_3D(trim(par%temp_file),Temp,reduce_factor=par%reduce_factor)
        else if (get_extension(par%temp_file) == 'txt' .or. get_extension(par%temp_file) == 'dat') then
           if (trim(par%geometry) == 'plane_atmosphere') then
              call read_plane_data(trim(par%temp_file),Temp,grid)
           else
              call read_spherical_data(trim(par%temp_file),Temp,grid)
           endif
        else
           error stop 'Unsupported extension of par%temp_file (fits, fits.gz, h5, hdf5, txt, dat): '//trim(par%temp_file)
        endif
     else
        Temp(:,:,:) = par%temperature
     endif

     do k=1,grid%nz
     do j=1,grid%ny
     do i=1,grid%nx
        !--- Temp should have positive values everywhere in the cells. (Do not remove this.)
        !--- Dfreq should have non-zero values even in zero-density cells.
        if (Temp(i,j,k) <= 0.0_wp) Temp(i,j,k) = par%temperature
        vtherm                  = vtherm_total(Temp(i,j,k))
        grid%Dfreq(i,j,k)       = vtherm/(line%wavelength0*um2km)
        grid%voigt_a(i,j,k)     = (line%damping/fourpi)/grid%Dfreq(i,j,k)
     enddo
     enddo
     enddo
  endif

  !---
  !--- (2) setup density
  !---
  if (mpar%h_rank == 0) then
     if (use_cart_file) then
        ! nH from file; apply xHI (neutral fraction) if present
        do k=1,grid%nz
        do j=1,grid%ny
        do i=1,grid%nx
           if (allocated(cart_xHI)) then
              grid%rhokap(i,j,k) = cart_nH(i,j,k) * cart_xHI(i,j,k) * par%distance2cm
           else
              grid%rhokap(i,j,k) = cart_nH(i,j,k) * par%distance2cm
           endif
           if (allocated(cart_ndust)) then
              grid%rhokapD(i,j,k) = cart_ndust(i,j,k) * par%cext_dust * par%distance2cm
           else if (par%DGR > 0.0_wp) then
              grid%rhokapD(i,j,k) = grid%rhokap(i,j,k) * par%cext_dust * par%DGR
           endif
        enddo
        enddo
        enddo
        deallocate(cart_nH)
        if (allocated(cart_xHI))   deallocate(cart_xHI)
        if (allocated(cart_ndust)) deallocate(cart_ndust)
        if (allocated(cart_ne))    deallocate(cart_ne)
        if (allocated(cart_Z))     deallocate(cart_Z)
     else if (len_trim(par%dens_file) > 0) then
        if (get_extension(par%dens_file) == 'fits' .or. get_extension(par%dens_file) == 'h5' .or. get_extension(par%dens_file) == 'hdf5') then
           call read_3D(trim(par%dens_file),grid%rhokap,reduce_factor=par%reduce_factor,centering=par%centering)
        else if (get_extension(par%dens_file) == 'txt' .or. get_extension(par%dens_file) == 'dat') then
           if (trim(par%geometry) == 'plane_atmosphere') then
              call read_plane_data(trim(par%dens_file),grid%rhokap,grid)
           else
              call read_spherical_data(trim(par%dens_file),grid%rhokap,grid)
              if (trim(par%geometry) == 'spherical_atmosphere') then
              do k=1,grid%nz
              do j=1,grid%ny
              do i=1,grid%nx
                 rr = sqrt(xx(i)**2 + yy(j)**2 + zz(k)**2)
                 if (rr <= grid%rmin) grid%mask(i,j,k) = -1_int8
              enddo
              enddo
              enddo
              endif
           endif
        else
           error stop 'Unsupported extension of par%dens_file (fits, fits.gz, h5, hdf5, txt, dat): '//trim(par%dens_file)
        endif
        !grid%rhokap(:,:,:) = grid%rhokap(:,:,:) * par%distance2cm
        !if (par%DGR > 0.0_wp) grid%rhokapD(:,:,:) = grid%rhokap(:,:,:)*par%cext_dust * par%DGR
        !--- in polaris machine, the above statement causes segmentaiton error. (2020-10-02).
        do k=1,grid%nz
        do j=1,grid%ny
        do i=1,grid%nx
           grid%rhokap(i,j,k) = grid%rhokap(i,j,k) * par%distance2cm
           if (par%DGR > 0.0_wp) grid%rhokapD(i,j,k) = grid%rhokap(i,j,k)*par%cext_dust * par%DGR
        enddo
        enddo
        enddo

        !--- Shear Effect for TIGRESS data.
        !--- The shear effect should be considered in raytrace module. (2017-07-14). bug-fixed (2017-07-15).
        if (par%Omega /= 0.0_wp) then
           if (par%distance_unit /= 'kpc') par%Omega = par%Omega * (par%distance2cm/kpc2cm)
           par%Omega = par%q * par%Omega * grid%xrange
        endif
     else
        !--- No dens_file: synthetic Cartesian test, reset distance unit to
        !    "dimensionless" so downstream output reports raw code units.
        !    EXCEPTION: in clump-medium mode this routine sets up the *box*
        !    only; the opacity and the physical length unit are carried by
        !    the clump population (cl_rhokap), so we must preserve any
        !    par%distance_unit/par%distance2cm the user supplied (or the
        !    values adopted from clump_input_file's DISTUNIT/DIST_CM).
        if (.not. par%use_clump_medium) then
           par%distance_unit  = ''
           par%distance2cm    = 1.0_wp
        endif
        grid%rhokap(:,:,:) = 1.0_wp
        if (par%DGR > 0.0_wp) grid%rhokapD(:,:,:) = par%cext_dust * par%DGR
     endif

     if (par%rmax > 0.0_wp) then
        ! This setting was to simulate Dijkstra shell model. But now, this seems weird (2022.04.15).
        !radial_cell_width = minval([grid%dx,grid%dy,grid%dz])
        !if (par%rmin > 0.0_wp) then
        !   density_rmin   = par%rmin + radial_cell_width/2.1_wp
        !else
        !   density_rmin   = par%rmin
        !endif
        !density_rmax      = par%rmax - radial_cell_width/2.1_wp
        density_rmin = par%rmin
        density_rmax = par%rmax

        do k=1,grid%nz
        do j=1,grid%ny
        do i=1,grid%nx
           if (trim(par%geometry) == 'cylinder') then
              rr = sqrt(xx(i)**2 + yy(j)**2)
           else
              rr = sqrt(xx(i)**2 + yy(j)**2 + zz(k)**2)
           endif
           if (rr < density_rmin .or. rr > density_rmax) then
              grid%rhokap(i,j,k) = 0.0_wp
              if (par%DGR > 0.0_wp) grid%rhokapD(i,j,k) = 0.0_wp
           endif
        enddo
        enddo
        enddo
     endif

     !--- Biconical mask: zero density outside the cone (z-axis)
     if (par%cone_opening > 0.0_wp .and. par%cone_opening < 90.0_wp) then
        cos_cone = cos(par%cone_opening * deg2rad)
        do k=1,grid%nz
        do j=1,grid%ny
        do i=1,grid%nx
           rr = sqrt(xx(i)**2 + yy(j)**2 + zz(k)**2)
           if (rr > 0.0_wp) then
              if (abs(zz(k)) / rr < cos_cone) then
                 grid%rhokap(i,j,k) = 0.0_wp
                 if (par%DGR > 0.0_wp) grid%rhokapD(i,j,k) = 0.0_wp
              endif
           endif
        enddo
        enddo
        enddo
     endif

     if (par%density_rscale > 0.0_wp) then
        do k=1,grid%nz
        do j=1,grid%ny
        do i=1,grid%nx
           if (trim(par%geometry) == 'cylinder') then
              rr = sqrt(xx(i)**2 + yy(j)**2)
           else
              rr = sqrt(xx(i)**2 + yy(j)**2 + zz(k)**2)
           endif
           grid%rhokap(i,j,k) = grid%rhokap(i,j,k)*exp(-rr/par%density_rscale)
           if (par%DGR > 0.0_wp) grid%rhokapD(i,j,k) = grid%rhokapD(i,j,k)*exp(-rr/par%density_rscale)
        enddo
        enddo
        enddo
     endif

     if (par%density_zscale > 0.0_wp) then
        do k=1,grid%nz
        do j=1,grid%ny
        do i=1,grid%nx
           grid%rhokap(i,j,k) = grid%rhokap(i,j,k)*exp(-abs(zz(k))/par%density_zscale)
           if (par%DGR > 0.0_wp) grid%rhokapD(i,j,k) = grid%rhokapD(i,j,k)*exp(-abs(zz(k))/par%density_zscale)
        enddo
        enddo
        enddo
     endif

     !--- Power-law density profile: n(r) = n0 * (rmax/r)^density_alpha
     !--- Carr et al. (2018, 2023): n(r) = n0 * (R_SF/r)^delta
     !--- density_alpha = 0 gives uniform density; density_alpha = 2 gives isothermal (n ~ r^-2).
     !--- Applied as a multiplicative factor on top of existing density (from taumax/N_HImax normalization).
     if (par%density_alpha /= 0.0_wp) then
        if (par%rmax <= 0.0_wp) then
           rpeak_dens = maxval([grid%xmax,grid%ymax,grid%zmax])
        else
           rpeak_dens = par%rmax
        endif
        do k=1,grid%nz
        do j=1,grid%ny
        do i=1,grid%nx
           if (trim(par%geometry) == 'cylinder') then
              rr = sqrt(xx(i)**2 + yy(j)**2)
           else
              rr = sqrt(xx(i)**2 + yy(j)**2 + zz(k)**2)
           endif
           if (rr > 0.0_wp) then
              grid%rhokap(i,j,k) = grid%rhokap(i,j,k) * (rpeak_dens/rr)**par%density_alpha
              if (par%DGR > 0.0_wp) grid%rhokapD(i,j,k) = grid%rhokapD(i,j,k) * (rpeak_dens/rr)**par%density_alpha
           endif
        enddo
        enddo
        enddo
     endif

     !--- Calculate Neutral Fraction of Hydrogen in Collisional Ionization Equilibtrium (2017-07-14)
     !--- Note: Dust amount is assumed to be proportional to total (ionized + neutral) Hydrogen.
     if (par%use_cie_condition) then
        do k=1,grid%nz
        do j=1,grid%ny
        do i=1,grid%nx
           ! Collisional Ionization rate and case A Recombination rate from Draine (p. 134 and p. 139)
           T4       = Temp(i,j,k)/1.0d4
           k_ionize = 5.84862e-9_wp * sqrt(t4)  * exp(-15.78215d0/t4)
           k_recomb = 4.13e-13_wp   * (T4)**(-0.7131_wp-0.0115_wp*log(T4))
           grid%rhokap(i,j,k) = grid%rhokap(i,j,k)*(k_recomb/(k_ionize + k_recomb))
           !if (par%DGR > 0.0_wp) grid%rhokapD(i,j,k) = grid%rhokapD(i,j,k)*(k_recomb/(k_ionize + k_recomb))
        enddo
        enddo
        enddo
     endif

     !--- opacity = optical depth  per unit distance at x = 0.
     do k=1,grid%nz
     do j=1,grid%ny
     do i=1,grid%nx
        grid%rhokap(i,j,k) = grid%rhokap(i,j,k)/grid%Dfreq(i,j,k)*line%cross0
     enddo
     enddo
     enddo

     if (par%rmax > 0.0_wp .and. par%rmin > 0.0_wp) then
        opac_length = par%rmax - par%rmin
     else if (par%rmax > 0.0_wp) then
        opac_length = par%rmax
     else if (grid%zmax == -grid%zmin) then
        opac_length = grid%zrange/2.0_wp
     else
        opac_length = grid%zrange
     endif

     !--- center indices.
     if (par%xyz_symmetry) then
        nxcen = 1
        nycen = 1
     else if (par%xy_symmetry) then
        nxcen = 1
        nycen = 1
     else
        nxcen = (grid%nx+1)/2
        nycen = (grid%ny+1)/2
     endif

     !--- We need to set tauhomoe = -999.0, taumax = -999.0 and N_gashomo = -999.0 in define.f90 (2020.08.27)
     if (par%taumax > 0.0_wp) then
        !--- the case when taumax is given.
        !--- taumax is the radial or z-direction optical depth.
        opacity_sum = 0.0_wp
        do k=1, grid%nz
           opacity_sum = opacity_sum + grid%rhokap(nxcen,nycen,k)*voigt(0.0_wp,grid%voigt_a(nxcen,nycen,k))
        enddo
        if (.not. (opacity_sum > 0.0_wp)) error stop 'par%taumax: the central column of the grid has no opacity to normalize'
        if (par%xyz_symmetry) then
           if ((grid%nz/2)*2 == grid%nz) then
              opac_norm = par%taumax/(opacity_sum*grid%dz)
           else
              opacity1  = grid%rhokap(nxcen,nycen,1)*voigt(0.0_wp,grid%voigt_a(nxcen,nycen,1))
              opac_norm = par%taumax/((opacity_sum-opacity1/2.0_wp)*grid%dz)
           endif
        else if (grid%zmax == -grid%zmin) then
           opac_norm = (2.0_wp*par%taumax)/(opacity_sum*grid%dz)
        else
           opac_norm = par%taumax/(opacity_sum*grid%dz)
        endif
        grid%rhokap(:,:,:) = grid%rhokap(:,:,:) * opac_norm
        if (par%DGR > 0.0_wp) grid%rhokapD(:,:,:) = grid%rhokapD(:,:,:) * opac_norm
     else if (par%tauhomo > 0.0_wp) then
        !--- the case when tauhomo is given.
        !--- tauhomo is the optical depth obtained for an homogenous medium that contains the same mass.
        opacity_sum = 0.0_wp
        nopac       = 0.0_wp
        do k=1, grid%nz
        do j=1, grid%ny
        do i=1, grid%nx
           nadd = 1.0_wp
           if (par%xyz_symmetry) then
              if (i == 1 .and. (grid%nx/2)*2 /= grid%nx) nadd = nadd/2.0_wp
              if (j == 1 .and. (grid%ny/2)*2 /= grid%ny) nadd = nadd/2.0_wp
              if (k == 1 .and. (grid%nz/2)*2 /= grid%nz) nadd = nadd/2.0_wp
           else if (par%xy_symmetry) then
              if (i == 1 .and. (grid%nx/2)*2 /= grid%nx) nadd = nadd/2.0_wp
              if (j == 1 .and. (grid%ny/2)*2 /= grid%ny) nadd = nadd/2.0_wp
           endif
           if (grid%rhokap(i,j,k) > 0.0_wp) then
              opacity_sum = opacity_sum + grid%rhokap(i,j,k)*voigt(0.0_wp,grid%voigt_a(i,j,k)) * nadd
              nopac       = nopac + nadd
           endif
        enddo
        enddo
        enddo
        if (.not. (nopac > 0.0_wp)) error stop 'par%tauhomo: the grid has no cell with positive opacity'
        opac_avg           = opacity_sum/nopac * opac_length
        opac_norm          = par%tauhomo/opac_avg
        grid%rhokap(:,:,:) = grid%rhokap(:,:,:) * opac_norm
        if (par%DGR > 0.0_wp) grid%rhokapD(:,:,:) = grid%rhokapD(:,:,:) * opac_norm
     else if (par%N_gasmax > 0.0_wp) then
        !--- the case when N(gas)_max is given.
        !--- N_gasmax is the radial or z-direction column density.
        opacity_sum = 0.0_wp
        do k=1, grid%nz
           opacity_sum = opacity_sum + grid%rhokap(nxcen,nycen,k)*grid%Dfreq(nxcen,nycen,k)
        enddo
        if (.not. (opacity_sum > 0.0_wp)) error stop 'par%N_gasmax: the central column of the grid has no gas to normalize'
        if (par%xyz_symmetry) then
           if ((grid%nz/2)*2 == grid%nz) then
              opac_norm = par%N_gasmax/(opacity_sum*grid%dz/line%cross0)
           else
              opacity1  = grid%rhokap(nxcen,nycen,1)*grid%Dfreq(nxcen,nycen,1)
              opac_norm = par%N_gasmax/((opacity_sum - opacity1/2.0_wp)*grid%dz/line%cross0)
           endif
        else if (grid%zmax == -grid%zmin) then
           opac_norm = (2.0_wp*par%N_gasmax)/(opacity_sum*grid%dz/line%cross0)
        else
           opac_norm = par%N_gasmax/(opacity_sum*grid%dz/line%cross0)
        endif
        grid%rhokap(:,:,:) = grid%rhokap(:,:,:) * opac_norm
        if (par%DGR > 0.0_wp) grid%rhokapD(:,:,:) = grid%rhokapD(:,:,:) * opac_norm
     else if (par%N_gashomo > 0.0_wp) then
        !--- the case when N(coldens)_homo is given.
        !--- N_gashomo is the column density obtained for an homogenous medium that contains the same mass.
        opacity_sum = 0.0_wp
        nopac       = 0.0_wp
        do k=1, grid%nz
        do j=1, grid%ny
        do i=1, grid%nx
           nadd = 1.0_wp
           if (par%xyz_symmetry) then
              if (i == 1 .and. (grid%nx/2)*2 /= grid%nx) nadd = nadd/2.0_wp
              if (j == 1 .and. (grid%ny/2)*2 /= grid%ny) nadd = nadd/2.0_wp
              if (k == 1 .and. (grid%nz/2)*2 /= grid%nz) nadd = nadd/2.0_wp
           else if (par%xy_symmetry) then
              if (i == 1 .and. (grid%nx/2)*2 /= grid%nx) nadd = nadd/2.0_wp
              if (j == 1 .and. (grid%ny/2)*2 /= grid%ny) nadd = nadd/2.0_wp
           endif
           if (grid%rhokap(i,j,k) > 0.0_wp) then
              opacity_sum = opacity_sum + grid%rhokap(i,j,k)*grid%Dfreq(i,j,k) * nadd
              nopac       = nopac + nadd
           endif
        enddo
        enddo
        enddo
        if (.not. (nopac > 0.0_wp)) error stop 'par%N_gashomo: the grid has no cell with positive density'
        dens               = opacity_sum/nopac/line%cross0
        opac_norm          = par%N_gashomo/(dens * opac_length)
        grid%rhokap(:,:,:) = grid%rhokap(:,:,:) * opac_norm
        if (par%DGR > 0.0_wp) grid%rhokapD(:,:,:) = grid%rhokapD(:,:,:) * opac_norm
     endif

     !--- calculate homogeneous optical depth
     opacity_sum = 0.0_wp
     nopac       = 0.0_wp
     do k=1, grid%nz
     do j=1, grid%ny
     do i=1, grid%nx
        nadd = 1.0_wp
        if (par%xyz_symmetry) then
           if (i == 1 .and. (grid%nx/2)*2 /= grid%nx) nadd = nadd/2.0_wp
           if (j == 1 .and. (grid%ny/2)*2 /= grid%ny) nadd = nadd/2.0_wp
           if (k == 1 .and. (grid%nz/2)*2 /= grid%nz) nadd = nadd/2.0_wp
        else if (par%xy_symmetry) then
           if (i == 1 .and. (grid%nx/2)*2 /= grid%nx) nadd = nadd/2.0_wp
           if (j == 1 .and. (grid%ny/2)*2 /= grid%ny) nadd = nadd/2.0_wp
        endif
        if (grid%rhokap(i,j,k) > 0.0_wp) then
           opacity_sum = opacity_sum + grid%rhokap(i,j,k)*voigt(0.0_wp,grid%voigt_a(i,j,k)) * nadd
           nopac       = nopac + nadd
        endif
     enddo
     enddo
     enddo
     tauhomo = opacity_sum/nopac * opac_length

     !--- calculate optical depth along the pole direciton
     opacity_sum = 0.0_wp
     do k=1, grid%nz
        opacity_sum = opacity_sum + grid%rhokap(nxcen,nycen,k)*voigt(0.0_wp,grid%voigt_a(nxcen,nycen,k))
     enddo
     if (par%xyz_symmetry) then
        taupole  = opacity_sum*grid%dz
        opacity1 = grid%rhokap(nxcen,nycen,1)*voigt(0.0_wp,grid%voigt_a(nxcen,nycen,1))
        if ((grid%nz/2)*2 /= grid%nz) taupole = taupole - opacity1*grid%dz/2.0_wp
     else if (grid%zmax == -grid%zmin) then
        taupole = opacity_sum*grid%dz/2.0_wp
     else
        taupole = opacity_sum*grid%dz
     endif

     !--- calculate homogeneous N(coldens)
     opacity_sum = 0.0_wp
     nopac       = 0.0_wp
     do k=1, grid%nz
     do j=1, grid%ny
     do i=1, grid%nx
        nadd = 1.0_wp
        if (par%xyz_symmetry) then
           if (i == 1 .and. (grid%nx/2)*2 /= grid%nx) nadd = nadd/2.0_wp
           if (j == 1 .and. (grid%ny/2)*2 /= grid%ny) nadd = nadd/2.0_wp
           if (k == 1 .and. (grid%nz/2)*2 /= grid%nz) nadd = nadd/2.0_wp
        else if (par%xy_symmetry) then
           if (i == 1 .and. (grid%nx/2)*2 /= grid%nx) nadd = nadd/2.0_wp
           if (j == 1 .and. (grid%ny/2)*2 /= grid%ny) nadd = nadd/2.0_wp
        endif
        if (grid%rhokap(i,j,k) > 0.0_wp) then
           opacity_sum = opacity_sum + grid%rhokap(i,j,k)*grid%Dfreq(i,j,k) * nadd
           nopac       = nopac + nadd
        endif
     enddo
     enddo
     enddo
     N_gashomo  = opacity_sum/nopac/line%cross0 * opac_length

     !--- calculate N(coldens) along the pole direction
     opacity_sum = 0.0_wp
     do k=1, grid%nz
        opacity_sum = opacity_sum + grid%rhokap(nxcen,nycen,k)*grid%Dfreq(nxcen,nycen,k)
     enddo
     if (par%xyz_symmetry) then
        N_gaspole = opacity_sum*grid%dz/line%cross0
        opacity1 = grid%rhokap(nxcen,nycen,1)*grid%Dfreq(nxcen,nycen,1)
        if ((grid%nz/2)*2 /= grid%nz) N_gaspole = N_gaspole - opacity1*grid%dz/2.0_wp/line%cross0
     else if (grid%zmax == -grid%zmin) then
        N_gaspole = opacity_sum*grid%dz/2.0_wp/line%cross0
     else
        N_gaspole = opacity_sum*grid%dz/line%cross0
     endif

     if (par%DGR  > 0.0_wp) then
        !--- calculate homogeneous dust optical depth
        opacity_sum = 0.0_wp
        nopac       = 0.0_wp
        do k=1, grid%nz
        do j=1, grid%ny
        do i=1, grid%nx
           nadd = 1.0_wp
           if (par%xyz_symmetry) then
              if (i == 1 .and. (grid%nx/2)*2 /= grid%nx) nadd = nadd/2.0_wp
              if (j == 1 .and. (grid%ny/2)*2 /= grid%ny) nadd = nadd/2.0_wp
              if (k == 1 .and. (grid%nz/2)*2 /= grid%nz) nadd = nadd/2.0_wp
           else if (par%xy_symmetry) then
              if (i == 1 .and. (grid%nx/2)*2 /= grid%nx) nadd = nadd/2.0_wp
              if (j == 1 .and. (grid%ny/2)*2 /= grid%ny) nadd = nadd/2.0_wp
           endif
           if (grid%rhokap(i,j,k) > 0.0_wp) then
              opacity_sum = opacity_sum + grid%rhokapD(i,j,k) * nadd
              nopac       = nopac + nadd
           endif
        enddo
        enddo
        enddo
        tauhomo_dust = opacity_sum/nopac * opac_length

        !--- calculate dust optical depth along the pole direction
        opacity_sum = 0.0_wp
        do k=1, grid%nz
           opacity_sum = opacity_sum + grid%rhokapD(nxcen,nycen,k)
        enddo
        if (par%xyz_symmetry) then
           taupole_dust = opacity_sum*grid%dz
           opacity1     = grid%rhokapD(nxcen,nycen,1)
           if ((grid%nz/2)*2 /= grid%nz) taupole_dust = taupole_dust - opacity1*grid%dz/2.0_wp
        else if (grid%zmax == -grid%zmin) then
           taupole_dust = opacity_sum*grid%dz/2.0_wp
        else
           taupole_dust = opacity_sum*grid%dz
        endif
     else
        tauhomo_dust = 0.0_wp
        taupole_dust = 0.0_wp
     endif

     if (par%taumax   <= 0.0_wp) par%taumax   = taupole
     if (par%tauhomo  <= 0.0_wp) par%tauhomo  = tauhomo
     if (par%N_gasmax  <= 0.0_wp) par%N_gasmax  = N_gaspole
     if (par%N_gashomo <= 0.0_wp) par%N_gashomo = N_gashomo
  endif
  call MPI_BCAST(par%N_gasmax,  1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
  call MPI_BCAST(par%N_gashomo, 1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
  call MPI_BCAST(par%taumax,   1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
  call MPI_BCAST(par%tauhomo,  1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)

  !---
  !--- (3) setup velocity field
  !---
  if (mpar%h_rank == 0) then
     if (use_cart_file) then
        do k=1,grid%nz
        do j=1,grid%ny
        do i=1,grid%nx
           vtherm          = vtherm_total(Temp(i,j,k))
           grid%vfx(i,j,k) = cart_vx_arr(i,j,k)/vtherm
           grid%vfy(i,j,k) = cart_vy_arr(i,j,k)/vtherm
           grid%vfz(i,j,k) = cart_vz_arr(i,j,k)/vtherm
        enddo
        enddo
        enddo
        deallocate(cart_vx_arr, cart_vy_arr, cart_vz_arr)
     else if (len_trim(par%velo_file) > 0) then
        if (get_extension(par%velo_file) == 'fits' .or. get_extension(par%velo_file) == 'h5' .or. get_extension(par%velo_file) == 'hdf5') then
           call read_velocity(trim(par%velo_file),grid%vfx,grid%vfy,grid%vfz,reduce_factor=par%reduce_factor)
        else if (get_extension(par%velo_file) == 'txt' .or. get_extension(par%velo_file) == 'dat') then
           if (trim(par%geometry) == 'plane_atmosphere') then
              call read_plane_data(trim(par%velo_file),grid%vfz,grid)
           else
              call read_spherical_velocity(trim(par%velo_file),grid%vfx,grid%vfy,grid%vfz,grid)
           endif
        else
           error stop 'Unsupported extension of par%velo_file (fits, fits.gz, h5, hdf5, txt, dat): '//trim(par%velo_file)
        endif
        do k=1,grid%nz
        do j=1,grid%ny
        do i=1,grid%nx
           vtherm          = vtherm_total(Temp(i,j,k))
           grid%vfx(i,j,k) = grid%vfx(i,j,k)/vtherm
           grid%vfy(i,j,k) = grid%vfy(i,j,k)/vtherm
           grid%vfz(i,j,k) = grid%vfz(i,j,k)/vtherm
        enddo
        enddo
        enddo
     else if (trim(par%velocity_type) == 'hubble') then
        if (par%rmax <= 0.0_wp) then
           par%rpeak = maxval([grid%xmax,grid%ymax,grid%zmax])
        else
           par%rpeak = par%rmax
        endif
        do k=1,grid%nz
        do j=1,grid%ny
        do i=1,grid%nx
           if (grid%rhokap(i,j,k) > 0.0_wp) then
              vtherm          = vtherm_total(Temp(i,j,k))
              grid%vfx(i,j,k) = (par%Vexp/vtherm) * xx(i) / par%rpeak
              grid%vfy(i,j,k) = (par%Vexp/vtherm) * yy(j) / par%rpeak
              grid%vfz(i,j,k) = (par%Vexp/vtherm) * zz(k) / par%rpeak
           endif
        enddo
        enddo
        enddo
     else if (trim(par%velocity_type) == 'parallel_velocity') then
        do k=1,grid%nz
        do j=1,grid%ny
        do i=1,grid%nx
           if (grid%rhokap(i,j,k) > 0.0_wp) then
              vtherm          = vtherm_total(Temp(i,j,k))
              grid%vfx(i,j,k) = par%Vx/vtherm
              grid%vfy(i,j,k) = par%Vy/vtherm
              grid%vfz(i,j,k) = par%Vz/vtherm
           endif
        enddo
        enddo
        enddo
     else if (trim(par%velocity_type) == 'ssh') then
        !--- galaxy model in Song, Seon, & Hwang (2020).
        do k=1,grid%nz
        do j=1,grid%ny
        do i=1,grid%nx
           if (grid%rhokap(i,j,k) > 0.0_wp) then
              rr     = sqrt(xx(i)**2 + yy(j)**2 + zz(k)**2)
              vtherm = vtherm_total(Temp(i,j,k))
              if (rr < par%rpeak) then
                 Vscale          = par%Vpeak / par%rpeak
                 grid%vfx(i,j,k) = Vscale/vtherm * xx(i)
                 grid%vfy(i,j,k) = Vscale/vtherm * yy(j)
                 grid%vfz(i,j,k) = Vscale/vtherm * zz(k)
              else
                 Vscale          = par%Vpeak + par%DeltaV * (rr - par%rpeak) / (par%rmax - par%rpeak)
                 grid%vfx(i,j,k) = Vscale/vtherm * xx(i)/rr
                 grid%vfy(i,j,k) = Vscale/vtherm * yy(j)/rr
                 grid%vfz(i,j,k) = Vscale/vtherm * zz(k)/rr
              endif
           endif
        enddo
        enddo
        enddo
     else if (trim(par%velocity_type) == 'constant_radial') then
        do k=1,grid%nz
        do j=1,grid%ny
        do i=1,grid%nx
           !--- 2020.08.30.
           !--- Here, it is safe to apply "rho > 0" condition for thin shell model with a constant velocity (Dijkstra & Loeb 2008)
           !--- For an odd number of cells, "rr" at (x,y,z)=(0,0,0) can be non-zero due to numerical instability.
           !--- Then, the constant-velocity model will give a constant velocity at (0,0,0) if rho > 0 condition is not applied.
           !---       the velocity direction will be randomly drawn due to numerical instability.
           !--- In this case, if comoving_source = .true. (default) is assumed, this will yield a weird result
           !---       (asymmetric peeled-off image).
           !--- To avoid this issue, we need to assign velocity only in non-zero-density cells, or set comoving_source = .false.
           !---       it would be even much safer to assume v = 0 for rr < dz.
           !if (rr > 0.0_wp) then
           !if (rr > 0.0_wp .and. grid%rhokap(i,j,k) > 0.0_wp) then
           !---
           rr = sqrt(xx(i)**2 + yy(j)**2 + zz(k)**2)
           if (rr > grid%dz/10.0_wp .and. grid%rhokap(i,j,k) > 0.0_wp) then
              vtherm          = vtherm_total(Temp(i,j,k))
              grid%vfx(i,j,k) = par%Vexp/vtherm * xx(i) / rr
              grid%vfy(i,j,k) = par%Vexp/vtherm * yy(j) / rr
              grid%vfz(i,j,k) = par%Vexp/vtherm * zz(k) / rr
           endif
        enddo
        enddo
        enddo
     else if (trim(par%velocity_type) == 'power_law') then
        !--- power-law radial velocity: v(r) = Vexp * (r/rmax)^velocity_alpha
        !--- Carr et al. (2018, 2023): v = v0 * (r/R_SF)^gamma
        !--- velocity_alpha = 1 reproduces 'hubble'; velocity_alpha = 0 reproduces 'constant_radial'.
        if (par%rmax <= 0.0_wp) then
           par%rpeak = maxval([grid%xmax,grid%ymax,grid%zmax])
        else
           par%rpeak = par%rmax
        endif
        do k=1,grid%nz
        do j=1,grid%ny
        do i=1,grid%nx
           rr = sqrt(xx(i)**2 + yy(j)**2 + zz(k)**2)
           if (rr > grid%dz/10.0_wp .and. grid%rhokap(i,j,k) > 0.0_wp) then
              vtherm = vtherm_total(Temp(i,j,k))
              Vscale = par%Vexp * (rr / par%rpeak)**par%velocity_alpha
              grid%vfx(i,j,k) = Vscale/vtherm * xx(i)/rr
              grid%vfy(i,j,k) = Vscale/vtherm * yy(j)/rr
              grid%vfz(i,j,k) = Vscale/vtherm * zz(k)/rr
           endif
        enddo
        enddo
        enddo
     else if (trim(par%velocity_type) == 'linear_decelerate') then
        !--- linearly decelerating outflow: v(r) = Vexp * (rmax - r) / (rmax - rmin)
        !--- Garel et al. (2024, A&A, 691, A213): alpha_V = -1 model.
        !--- v = Vexp at r = rmin,  v = 0 at r = rmax.
        if (par%rmax <= 0.0_wp) then
           par%rpeak = maxval([grid%xmax,grid%ymax,grid%zmax])
        else
           par%rpeak = par%rmax
        endif
        do k=1,grid%nz
        do j=1,grid%ny
        do i=1,grid%nx
           rr = sqrt(xx(i)**2 + yy(j)**2 + zz(k)**2)
           if (rr > grid%dz/10.0_wp .and. grid%rhokap(i,j,k) > 0.0_wp) then
              vtherm = vtherm_total(Temp(i,j,k))
              Vscale = par%Vexp * max(0.0_wp, (par%rpeak - rr) / (par%rpeak - max(par%rmin, 0.0_wp)))
              grid%vfx(i,j,k) = Vscale/vtherm * xx(i)/rr
              grid%vfy(i,j,k) = Vscale/vtherm * yy(j)/rr
              grid%vfz(i,j,k) = Vscale/vtherm * zz(k)/rr
           endif
        enddo
        enddo
        enddo
     else if (trim(par%velocity_type) == 'rotating_solid_body') then
        !--- rotating solid body model in Garavito-Camargo et al. (2014, ApJ, 795, 120)
        !--- Vrot is the maximum rotation velocity at r = rmax in units of km/s.
        do k=1,grid%nz
        do j=1,grid%ny
        do i=1,grid%nx
           if (grid%rhokap(i,j,k) > 0.0_wp) then
              vtherm = vtherm_total(Temp(i,j,k))
              grid%vfx(i,j,k) = -par%Vrot/vtherm * yy(j)/par%rmax
              grid%vfy(i,j,k) =  par%Vrot/vtherm * xx(i)/par%rmax
           endif
        enddo
        enddo
        enddo
     else if (trim(par%velocity_type) == 'rotating_galaxy_halo') then
        !--- rotating galaxy halo model in Kym et al. (2026, arXiv:2609.08396), Eq. (1).
        !--- Vrot is the maximum rotation velocity at r = rinner in units of km/s.
        do k=1,grid%nz
        do j=1,grid%ny
        do i=1,grid%nx
           if (grid%rhokap(i,j,k) > 0.0_wp) then
              rr     = sqrt(xx(i)**2 + yy(j)**2)
              vtherm = vtherm_total(Temp(i,j,k))
              if (rr < par%rinner) then
                 grid%vfx(i,j,k) = -par%Vrot/vtherm * yy(j)/par%rinner
                 grid%vfy(i,j,k) =  par%Vrot/vtherm * xx(i)/par%rinner
              else
                 grid%vfx(i,j,k) = -par%Vrot/vtherm * yy(j)/rr
                 grid%vfy(i,j,k) =  par%Vrot/vtherm * xx(i)/rr
              endif
           endif
        enddo
        enddo
        enddo
     endif
  endif

  !---
  !--- (4) Emissivity
  !---
  ! cart_emiss is only allocated on h_rank 0; broadcast the flag before
  ! the collective create_shared_mem call.
  cart_has_emiss = .false.
  if (use_cart_file) then
     if (mpar%h_rank == 0) cart_has_emiss = allocated(cart_emiss)
     call MPI_BCAST(cart_has_emiss, 1, MPI_LOGICAL, 0, mpar%hostcomm, ierr)
  endif

  if (use_cart_file .and. cart_has_emiss) then
     diffuse_emissivity_3D = .true.
     call create_shared_mem(grid%Pem, [grid%nx,grid%ny,grid%nz])
     if (mpar%h_rank == 0) then
        grid%Pem(:,:,:) = cart_emiss(:,:,:)
        deallocate(cart_emiss)
     endif
     call MPI_BARRIER(mpar%hostcomm, ierr)
  else if (len_trim(par%emiss_file) > 0) then
     select case(trim(get_extension(par%emiss_file)))
     case ('txt', 'dat')
        diffuse_emissivity_3D = .false.
        if (trim(par%geometry) == 'plane_atmosphere') then
           call setup_plane_emissivity(trim(par%emiss_file),emiss_prof,grid,par%sampling_method,par%f_composite)
        else
           call setup_spherical_emissivity(trim(par%emiss_file),emiss_prof,grid,par%sampling_method,par%f_composite)
        endif
     case ('fits', 'h5', 'hdf5')
        diffuse_emissivity_3D = .true.
        !--- when the emissivity is given by a fits file.
        !--- grid%Pem : emissivity and probability distribution function for rejection method.
        call create_shared_mem(grid%Pem, [grid%nx,grid%ny,grid%nz])
        if (mpar%h_rank == 0) then
           call read_3D(trim(par%emiss_file),grid%Pem,reduce_factor=par%reduce_factor,centering=par%centering)
        endif
        call MPI_BARRIER(mpar%hostcomm, ierr)
     case ('density1')
        diffuse_emissivity_3D = .true.
        !--- when the emissivity is proportional to density.
        !--- grid%Pem : emissivity and probability distribution function for rejection method.
        call create_shared_mem(grid%Pem, [grid%nx,grid%ny,grid%nz])
        if (mpar%h_rank == 0) then
           do k=1,grid%nz
           do j=1,grid%ny
              grid%Pem(:,j,k) = grid%rhokap(:,j,k)
           enddo
           enddo
        endif
        call MPI_BARRIER(mpar%hostcomm, ierr)
     case ('density2')
        diffuse_emissivity_3D = .true.
        !--- when the emissivity is proportional to the square of density..
        !--- grid%Pem : emissivity and probability distribution function for rejection method.
        call create_shared_mem(grid%Pem, [grid%nx,grid%ny,grid%nz])
        if (mpar%h_rank == 0) then
           do k=1,grid%nz
           do j=1,grid%ny
              grid%Pem(:,j,k) = grid%rhokap(:,j,k)**2
           enddo
           enddo
        endif
        call MPI_BARRIER(mpar%hostcomm, ierr)
     endselect
  endif
  !--- Calculate Probability and alias etc, if the diffuse emissivity is given on 3D grid system.
  if (diffuse_emissivity_3D) then
     !-- par%sampling_method = 0 : native alias method
     !--                     = 1 : composite + alias method
     !--                     = 2 : native rejection method
     !--                     = 3 : composite + rejection method
     select case(par%sampling_method)
     case (0)
        grid%Pem1D(1:size(grid%Pem)) => grid%Pem

        call create_shared_mem(grid%alias, [size(grid%Pem1D)])
        if (mpar%h_rank == 0) then
           grid%Pem1D = grid%Pem1D/sum(grid%Pem1D)
           call random_alias_setup(grid%Pem1D, grid%alias)
        endif
     case (1)
        call create_shared_mem(grid%Pwgt,  [grid%nx, grid%ny, grid%nz])
        !--- bug-fixed (2023.10.20), originally, was size(grid%Pem1D), which is not yet defined.
        call create_shared_mem(grid%alias, [size(grid%Pwgt)])
        grid%Pem1D(1:size(grid%Pem))  => grid%Pem
        grid%Pwgt1D(1:size(grid%Pem)) => grid%Pwgt

        if (mpar%h_rank == 0) then
           ncount     = count(grid%Pem1D > 0.0_wp)
           grid%Pem1D = grid%Pem1D/sum(grid%Pem1D)
           do k=1,grid%nx*grid%ny*grid%nz
              if (grid%Pem1D(k) > 0.0_wp) then
                 grid%Pwgt1D(k) = 1.0_wp / ( 1.0_wp - par%f_composite +  par%f_composite/(ncount * grid%Pem1D(k)) )
                 grid%Pem1D(k)  = grid%Pem1D(k) * (1.0_wp - par%f_composite) + par%f_composite/ncount
              endif
           enddo
           call random_alias_setup(grid%Pem1D, grid%alias)
        endif
     case default
        if (mpar%h_rank == 0) grid%Pem = grid%Pem/maxval(grid%Pem)
     endselect
     call MPI_BARRIER(mpar%hostcomm, ierr)
  endif

  !--- star particle
  if (trim(par%source_geometry) == 'star_file')  then
     if (len_trim(par%star_file) > 0) then
        call read_stars(trim(par%star_file), star, par%sampling_method, par%f_composite)
     else
        par%source_geometry = 'point'
     endif
  endif

  !--- save input grid, if you want to check the inputs were correctly given.
  !    Extension follows par%file_format (HDF5 by default since 2026-05).
  if (par%save_input_grid .and. mpar%p_rank == 0) then
     block
       character(len=8) :: ext
       ext = io_file_extension(par%file_format)

       !-- temperature in K.
       status = 0
       call io_open_new(iofh,trim(par%base_name)//'_temp'//trim(ext),status)
       if (status /= 0) error stop 'Cannot create output file '//trim(par%base_name)//'_temp'//trim(ext)
       call io_append_image(iofh,Temp,status,bitpix=-32)
       call io_close(iofh,status)

       !-- density * cross-section / unit length at x = 0.
       status = 0
       call io_open_new(iofh,trim(par%base_name)//'_opac'//trim(ext),status)
       if (status /= 0) error stop 'Cannot create output file '//trim(par%base_name)//'_opac'//trim(ext)
       call io_append_image(iofh,grid%rhokap,status, bitpix=-32)
       call io_close(iofh,status)

       if (.not. allocated(tmp_arr)) allocate(tmp_arr(grid%nx,grid%ny,grid%nz))

       !-- density or density per unit length
       tmp_arr(:,:,:) = grid%rhokap(:,:,:)*grid%Dfreq(:,:,:)/line%cross0 / par%distance2cm
       status = 0
       call io_open_new(iofh,trim(par%base_name)//'_dens'//trim(ext),status)
       if (status /= 0) error stop 'Cannot create output file '//trim(par%base_name)//'_dens'//trim(ext)
       call io_append_image(iofh,tmp_arr,status,bitpix=-32)
       call io_close(iofh,status)

       !-- velocity
       tmp_arr = vtherm_total(Temp) * grid%vfx
       status = 0
       call io_open_new(iofh,trim(par%base_name)//'_vfx'//trim(ext),status)
       if (status /= 0) error stop 'Cannot create output file '//trim(par%base_name)//'_vfx'//trim(ext)
       call io_append_image(iofh,tmp_arr,status,bitpix=-32)
       call io_close(iofh,status)

       tmp_arr = vtherm_total(Temp) * grid%vfy
       status = 0
       call io_open_new(iofh,trim(par%base_name)//'_vfy'//trim(ext),status)
       if (status /= 0) error stop 'Cannot create output file '//trim(par%base_name)//'_vfy'//trim(ext)
       call io_append_image(iofh,tmp_arr,status,bitpix=-32)
       call io_close(iofh,status)

       tmp_arr = vtherm_total(Temp) * grid%vfz
       status = 0
       call io_open_new(iofh,trim(par%base_name)//'_vfz'//trim(ext),status)
       if (status /= 0) error stop 'Cannot create output file '//trim(par%base_name)//'_vfz'//trim(ext)
       call io_append_image(iofh,tmp_arr,status,bitpix=-32)
       call io_close(iofh,status)

       !-- emissivity
       if (associated(grid%Pem)) then
          status = 0
          call io_open_new(iofh,trim(par%base_name)//'_emiss'//trim(ext),status)
          if (status /= 0) error stop 'Cannot create output file '//trim(par%base_name)//'_emiss'//trim(ext)
          call io_append_image(iofh,grid%Pem,status,bitpix=-32)
          call io_close(iofh,status)
       endif

       !-- mask
       if (associated(grid%mask)) then
          tmp_arr = grid%mask
          status = 0
          call io_open_new(iofh,trim(par%base_name)//'_mask'//trim(ext),status)
          if (status /= 0) error stop 'Cannot create output file '//trim(par%base_name)//'_mask'//trim(ext)
          call io_append_image(iofh,tmp_arr,status,bitpix=-32)
          call io_close(iofh,status)
       endif
     end block
  endif

  !--- The following arrays are no longer needed. The arrays are deallocated.
  if (mpar%h_rank == 0) then
     if (allocated(tmp_arr)) deallocate(tmp_arr)
     if (allocated(Temp))    deallocate(Temp)
     if (allocated(xx))      deallocate(xx)
     if (allocated(yy))      deallocate(yy)
     if (allocated(zz))      deallocate(zz)
  endif

  if (par%save_all_photons) then
     !-- Note that allph arrays are all declared to be shared memory (2020-11-02).
     call create_shared_mem(allph%rp,          [int(par%nphotons)])
     call create_shared_mem(allph%xfreq1,      [int(par%nphotons)])
     call create_shared_mem(allph%xfreq2,      [int(par%nphotons)])
     call create_shared_mem(allph%nscatt_gas,  [int(par%nphotons)])
     call create_shared_mem(allph%nscatt_dust, [int(par%nphotons)])
     if (trim(par%source_geometry) /= 'point') then
        call create_shared_mem(allph%rp0, [int(par%nphotons)])
     endif
     if (par%use_stokes) then
        call create_shared_mem(allph%I,   [int(par%nphotons)])
        call create_shared_mem(allph%Q,   [int(par%nphotons)])
        call create_shared_mem(allph%U,   [int(par%nphotons)])
        call create_shared_mem(allph%V,   [int(par%nphotons)])
     endif
  endif
  call MPI_BARRIER(MPI_COMM_WORLD, ierr)

  ! mean values
  ! updated 2017-06-20.
  !grid%voigt_amean = sum(grid%voigt_a, grid%voigt_a > 0.0_wp)/count(grid%voigt_a > 0.0_wp)
  !grid%Dfreq_mean  = sum(grid%Dfreq,   grid%Dfreq   > 0.0_wp)/count(grid%Dfreq   > 0.0_wp)
  grid%voigt_amean = (line%damping/fourpi)/grid%Dfreq_ref
  grid%Dfreq_mean  = grid%Dfreq_ref
  atau0            = grid%voigt_amean * par%tauhomo
  call car_setup_freq_grid(grid)

  !--- J(freq,x,y,z)  = mean intensity
  !--- Pa(x,y,z)      = number of scattering (P_alpha) per atom.
  !--- Jin(xfreq)     = input spectrum (intensity unit)
  !--- Jout(xfreq)    = escaped spectrum (intensity unit)
  call create_mem(grid%Jout, [grid%nxfreq])
  !--- Ly-beta (line_type = 8): band-2 (H-alpha) escaped/absorbed spectra.
  if (line%line_type == 8) then
     call create_mem(grid%Jout_Ha, [grid%nxfreq_Ha])
     if (par%DGR > 0.0_wp .and. par%save_Jabs) then
        call create_mem(grid%Jabs_Ha, [grid%nxfreq_Ha])
     endif
  endif
  if (par%save_Jin) then
     call create_mem(grid%Jin,  [grid%nxfreq])
  endif
  if (par%save_Jmu) then
     call create_mem(grid%Jmu,  [grid%nxfreq, par%nmu])
  endif
  !--- Jabs(xfreq)    = spectrum absorbed by dust (intensity unit)
  if (par%DGR > 0.0_wp .and. par%save_Jabs) then
     call create_mem(grid%Jabs, [grid%nxfreq])
  endif
  !--- Jabs2(xfreq)   = spectrum absorbed by molecular zone of the exoplanet atmosphere (intensity unit)
  !    2021.04.22
  if (trim(par%geometry) == 'plane_atmosphere' .or. trim(par%geometry) == 'spherical_atmosphere') then
     call create_mem(grid%Jabs2, [grid%nxfreq])
  endif

  ! parameters for core skipping.
  if (par%core_skip_global) then
     ! let's use global cell value for atau0.
     if (atau0 <= 1.0_wp) then
        grid%xcrit  = 0.0_wp
        grid%xcrit2 = 0.0_wp
     else
        if (atau0 <= 60.0_wp) then
           xi  = 0.6_wp
           chi = 1.2_wp
        else
           xi  = 1.4_wp
           chi = 0.6_wp
        endif
        grid%xcrit  = 0.02_wp * exp(xi*(log(atau0))**chi)
        grid%xcrit2 = grid%xcrit ** 2
     endif
  else
     ! let's use local cell value for atau0. (2017-06-12)
     atau0_cell = atau0/(grid%xmax/grid%dx)
     if (atau0_cell <= 1.0_wp) then
        grid%xcrit  = 0.0_wp
        grid%xcrit2 = 0.0_wp
     else
        if (atau0_cell <= 60.0_wp) then
           xi  = 0.6_wp
           chi = 1.2_wp
        else
           xi  = 1.4_wp
           chi = 0.6_wp
        endif
        grid%xcrit  = 0.02_wp * exp(xi*(log(atau0_cell))**chi)
        grid%xcrit2 = grid%xcrit ** 2
     endif
  endif

#if defined (CALCJ) || defined (CALCP) || defined (CALCPnew)
  !--- Jx and Pa arrays should be created after grid%nxfreq, grid%nx,ny,nz parameters are all defined.
  call create_JPa_mem(grid)
  call MPI_BARRIER(MPI_COMM_WORLD, ierr)
#endif

  !--- print out important parameters.
  if (mpar%p_rank == 0) then
     write(6,'(a,es16.3)') 'voigt_a          : ',grid%voigt_amean
     write(6,'(a,es16.3)') 'temperature (K)  : ',par%temperature
     write(6,'(a,es16.3)') 'N('//trim(line%ion_id)//')_pole     : ',N_gaspole
     write(6,'(a,es16.3)') 'N('//trim(line%ion_id)//')_homo     : ',N_gashomo
     write(6,'(a,es16.3)') 'tau_pole  ('//trim(line%ion_id)//') : ',taupole
     write(6,'(a,es16.3)') 'tau_homo  ('//trim(line%ion_id)//') : ',tauhomo
     write(6,'(a,es16.3)') 'tau_pole  (dust) : ',taupole_dust
     write(6,'(a,es16.3)') 'tau_homo  (dust) : ',tauhomo_dust
  endif
  end subroutine grid_create

!++++++++++++++++++++++++++++++++++++++++++
#if defined (CALCJ) || defined (CALCP) || defined (CALCPnew)
  subroutine create_JPa_mem(grid)
  use define
  type(grid_type), intent(inout) :: grid
  ! local variables
  real(kind=wp), allocatable :: xx(:),yy(:),zz(:)
  real(kind=wp) :: rr_sph, rr_cyl, dr, roff
  integer       :: i,j,k,nadd

  grid%geometry_JPa = par%geometry_JPa
  if (grid%geometry_JPa == 3 .and. par%xyz_symmetry) then
     call create_shared_mem(grid%ncount3D, [grid%nx,grid%ny,grid%nz])
  else if (grid%geometry_JPa == 2) then
     grid%nr   = maxval([grid%nx,   grid%ny])
     if (.not. par%xy_symmetry) then
        if ((grid%nr/2)*2 == grid%nr) then
           grid%nr = grid%nr/2
        else
           grid%nr = (grid%nr-1)/2 + 1
        endif
     endif
     grid%rmax = minval([grid%xmax, grid%ymax])
     call create_shared_mem(grid%ind_cyl,    [grid%nx,grid%ny])
     call create_shared_mem(grid%ncount_cyl, [grid%nr,grid%nz])
  else if (grid%geometry_JPa == 1) then
     grid%nr   = maxval([grid%nx, grid%ny, grid%nz])
     if (.not. par%xyz_symmetry) then
        if ((grid%nr/2)*2 == grid%nr) then
           grid%nr = grid%nr/2
        else
           grid%nr = (grid%nr-1)/2 + 1
        endif
     endif
     grid%rmax = minval([grid%xmax, grid%ymax, grid%zmax])
     call create_shared_mem(grid%ind_sph,    [grid%nx,grid%ny,grid%nz])
     call create_shared_mem(grid%ncount_sph, [grid%nr])
  else if (grid%geometry_JPa == -1) then
     call create_shared_mem(grid%ncount_plane, [grid%nz])
  endif

  !-- minor-bug fixed (2021.05.26)
  if (grid%geometry_JPa == 1 .or. grid%geometry_JPa == 2) then
     if ((grid%nr/2)*2 == grid%nr) then
        dr   = grid%rmax/grid%nr
        roff = 0.0_wp
     else
        dr   = grid%rmax/(grid%nr-0.5_wp)
        roff = -dr/2.0_wp
     endif
  endif

  if (mpar%h_rank == 0) then
     if (grid%geometry_JPa == 1 .or. grid%geometry_JPa == 2) then
        if (.not. allocated(xx)) allocate(xx(grid%nx))
        if (.not. allocated(yy)) allocate(yy(grid%ny))
        do i=1,grid%nx
           xx(i) = (grid%xface(i)+grid%xface(i+1))/2.0_wp
        enddo
        do j=1,grid%ny
           yy(j) = (grid%yface(j)+grid%yface(j+1))/2.0_wp
        enddo
        if (grid%geometry_JPa == 1) then
           if (.not. allocated(zz)) allocate(zz(grid%nz))
           do k=1,grid%nz
              zz(k) = (grid%zface(k)+grid%zface(k+1))/2.0_wp
           enddo
        endif
     endif
     if (par%geometry_JPa == 1) then
        do k=1,grid%nz
        do j=1,grid%ny
        do i=1,grid%nx
           rr_sph              = sqrt(xx(i)**2 + yy(j)**2 + zz(k)**2)
           grid%ind_sph(i,j,k) = floor((rr_sph-roff)/dr) + 1
           !--- Internal radiation field and scattering rate are defined only in cells with positive density. (2021.05.10)
           !--- Counting only the cells with density > 0 gives the result that is consistent with old code. (at r = rmax cell).
           !if (grid%ind_sph(i,j,k) >= 1 .and. grid%ind_sph(i,j,k) <= grid%nr) then
           if (grid%rhokap(i,j,k) > 0.0_wp .and. grid%ind_sph(i,j,k) >= 1 .and. grid%ind_sph(i,j,k) <= grid%nr) then
              if (par%xyz_symmetry) then
                 nadd = 8
                 if (i == 1 .and. (grid%nx/2)*2 /= grid%nx) nadd = nadd/2
                 if (j == 1 .and. (grid%ny/2)*2 /= grid%ny) nadd = nadd/2
                 if (k == 1 .and. (grid%nz/2)*2 /= grid%nz) nadd = nadd/2
              else
                 nadd = 1
              endif
              grid%ncount_sph(grid%ind_sph(i,j,k)) = grid%ncount_sph(grid%ind_sph(i,j,k)) + nadd
           endif
        enddo
        enddo
        enddo
     else if (par%geometry_JPa == 2) then
        do k=1,grid%nz
        do j=1,grid%ny
        do i=1,grid%nx
           rr_cyl            = sqrt(xx(i)**2 + yy(j)**2)
           grid%ind_cyl(i,j) = floor((rr_cyl-roff)/dr) + 1
           !--- Internal radiation field and scattering rate are defined only in cells with positive density. (2021.05.10)
           !--- Counting only the cells with density > 0 gives the result that is consistent with old code. (at r = rmax cell).
           !if (grid%ind_cyl(i,j) >= 1 .and. grid%ind_cyl(i,j) <= grid%nr) then
           if (grid%rhokap(i,j,k) > 0.0_wp .and. grid%ind_cyl(i,j) >= 1 .and. grid%ind_cyl(i,j) <= grid%nr) then
              if (par%xy_symmetry) then
                 nadd = 4
                 if (i == 1 .and. (grid%nx/2)*2 /= grid%nx) nadd = nadd/2
                 if (j == 1 .and. (grid%ny/2)*2 /= grid%ny) nadd = nadd/2
              else
                 nadd = 1
              endif
              grid%ncount_cyl(grid%ind_cyl(i,j),k) = grid%ncount_cyl(grid%ind_cyl(i,j),k) + nadd
           endif
        enddo
        enddo
        enddo
     else if (par%geometry_JPa == -1) then
        do k=1,grid%nz
        do j=1,grid%ny
        do i=1,grid%nx
           !--- Internal radiation field and scattering rate are defined only in cells with positive density. (2021.05.10)
           if (grid%rhokap(i,j,k) > 0.0_wp) then
              grid%ncount_plane(k) = grid%ncount_plane(k) + 1
           endif
        enddo
        enddo
        enddo
     else if (par%geometry_JPa == 3 .and. par%xyz_symmetry) then
        do k=1,grid%nz
        do j=1,grid%ny
        do i=1,grid%nx
           nadd = 8
           if (i == 1 .and. (grid%nx/2)*2 /= grid%nx) nadd = nadd/2
           if (j == 1 .and. (grid%ny/2)*2 /= grid%ny) nadd = nadd/2
           if (k == 1 .and. (grid%nz/2)*2 /= grid%nz) nadd = nadd/2
           !grid%ncount3D(i,j,k) = grid%ncount3D(i,j,k) + nadd
           grid%ncount3D(i,j,k) = nadd
        enddo
        enddo
        enddo
     endif
  endif
  if (mpar%h_rank == 0) then
     if (allocated(xx))      deallocate(xx)
     if (allocated(yy))      deallocate(yy)
     if (allocated(zz))      deallocate(zz)
  endif
#ifdef CALCP
  select case (grid%geometry_JPa)
     case (3)
        call create_mem(grid%Pa, [grid%nx,grid%ny,grid%nz])
     case (2)
        call create_mem(grid%P2, [grid%nr,grid%nz])
     case (-1)
        call create_mem(grid%P1, [grid%nz])
     case default
        call create_mem(grid%P1, [grid%nr])
  end select
  !--- Ly-beta (line_type = 8): conversion-rate maps mirror Pa/P1/P2.
  if (line%line_type == 8) then
     select case (grid%geometry_JPa)
        case (3)
           call create_mem(grid%Pc, [grid%nx,grid%ny,grid%nz])
        case (2)
           call create_mem(grid%Pc2, [grid%nr,grid%nz])
        case (-1)
           call create_mem(grid%Pc1, [grid%nz])
        case default
           call create_mem(grid%Pc1, [grid%nr])
     end select
  endif
#endif
#ifdef CALCPnew
  select case (grid%geometry_JPa)
     case (3)
        call create_mem(grid%Pa_new, [grid%nx,grid%ny,grid%nz])
     case (2)
        call create_mem(grid%P2_new, [grid%nr,grid%nz])
     case (-1)
        call create_mem(grid%P1_new, [grid%nz])
     case default
        call create_mem(grid%P1_new, [grid%nr])
  end select
#endif
#ifdef CALCJ
  select case (grid%geometry_JPa)
     case (3)
        call create_mem(grid%J,  [grid%nxfreq, grid%nx,grid%ny,grid%nz])
     case (2)
        call create_mem(grid%J2, [grid%nxfreq, grid%nr,grid%nz])
     case (-1)
        call create_mem(grid%J1, [grid%nxfreq, grid%nz])
     case default
        call create_mem(grid%J1, [grid%nxfreq, grid%nr])
  end select
#endif
  end subroutine create_JPa_mem
#endif
!++++++++++++++++++++++++++++++++++++++++++

  !-----------------------------------------
  ! Set up Cartesian frequency grid.
  ! Mirrors amr_setup_freq_grid in grid_mod_amr.
  !-----------------------------------------
  subroutine car_setup_freq_grid(grid)
  use define
  use mpi
  implicit none
  type(grid_type), intent(inout) :: grid

  real(kind=wp) :: vtherm, xscale, atau3
  integer :: i, ierr

  atau3     = (grid%voigt_amean * par%tauhomo)**(1.0_wp/3.0_wp)
  par%atau3 = atau3

  vtherm = vtherm_total(par%temperature)

  ! Translate wavelength/velocity range inputs to x-frequency range
  if (is_finite(par%wavelength_min) .and. is_finite(par%wavelength_max)) then
     if (par%nwavelength == 0 .and. par%nxfreq > 0) par%nwavelength = par%nxfreq
     if (par%nwavelength > 0) par%nxfreq = par%nwavelength
     par%xfreq_min = -(par%wavelength_max - line%wavelength0*1e4)/(line%wavelength0*1e4)*(speedc/vtherm)
     par%xfreq_max = -(par%wavelength_min - line%wavelength0*1e4)/(line%wavelength0*1e4)*(speedc/vtherm)
  else if (is_finite(par%velocity_min) .and. is_finite(par%velocity_max)) then
     if (par%nvelocity == 0 .and. par%nxfreq > 0) par%nvelocity = par%nxfreq
     if (par%nvelocity > 0) par%nxfreq = par%nvelocity
     par%xfreq_min = -par%velocity_max/vtherm
     par%xfreq_max = -par%velocity_min/vtherm
  endif

  grid%nxfreq = par%nxfreq
  if (.not.(is_finite(par%xfreq_max) .and. is_finite(par%xfreq_min))) then
     if (par%taumax <= 5e1_wp) then
        xscale = 25.0_wp
     else if (par%taumax <= 5e2_wp) then
        xscale = 14.0_wp
     else if (par%taumax <= 5e3_wp) then
        xscale = 10.0_wp
     else
        xscale = 5.0_wp
     endif
     if (par%Vexp == 0.0_wp) then
        par%xfreq_max = floor(xscale * atau3)+1
        par%xfreq_min = -(floor(xscale * atau3 + line%DnuHK_Hz/grid%Dfreq_ref)+1)
     else if (par%Vexp > 0.0_wp) then    ! expanding
        par%xfreq_max = floor(xscale * atau3)+1
        par%xfreq_min = -(floor(xscale * atau3 + abs(par%Vexp)/vtherm + line%DnuHK_Hz/grid%Dfreq_ref)+1)
     else if (par%Vexp < 0.0_wp) then    ! infalling
        par%xfreq_max = floor(xscale * atau3 + abs(par%Vexp)/vtherm)+1
        par%xfreq_min = -(floor(xscale * atau3 + line%DnuHK_Hz/grid%Dfreq_ref)+1)
     endif
     if (trim(par%spectral_type) == 'continuum') then
        xscale        = 4.0_wp * xscale
        par%xfreq_max = floor(xscale * atau3 + abs(par%Vexp)/vtherm)+1
        par%xfreq_min = -(floor(xscale * atau3 + abs(par%Vexp)/vtherm + line%DnuHK_Hz/grid%Dfreq_ref)+1)
     endif
  endif

  !--- allocate frequency, velocity, and wavelength arrays for spectral outputs.
  call create_shared_mem(grid%xfreq,      [grid%nxfreq])
  call create_shared_mem(grid%velocity,   [grid%nxfreq])
  call create_shared_mem(grid%wavelength, [grid%nxfreq])

  grid%dxfreq    = (par%xfreq_max - par%xfreq_min)/par%nxfreq
  grid%xfreq_max = par%xfreq_max
  grid%xfreq_min = par%xfreq_min
  if (mpar%h_rank == 0) then
     grid%xfreq(:)      = [ ((i-0.5_wp)*grid%dxfreq + grid%xfreq_min, i=1, grid%nxfreq) ]
     grid%velocity(:)   = -vtherm_total(par%temperature) * grid%xfreq(:)
     grid%dwave         =  vtherm_total(par%temperature) / speedc * (line%wavelength0 * 1e4_wp) * grid%dxfreq
     grid%wavelength(:) = (grid%velocity(:)/speedc + 1.0_wp) * (line%wavelength0 * 1e4_wp)
  endif
  call MPI_BARRIER(mpar%hostcomm, ierr)

  !--- Ly-beta fluorescence (line_type = 8): band-2 (H-alpha) frequency grid.
  !--- Defaults inherit the band-1 grid: same number of bins and the same
  !--- Doppler-unit range (v_th is identical for both bands, so the velocity
  !--- range maps 1:1).
  if (line%line_type == 8) then
     grid%nxfreq_Ha = par%nxfreq_Ha
     if (grid%nxfreq_Ha <= 0) grid%nxfreq_Ha = grid%nxfreq
     par%nxfreq_Ha  = grid%nxfreq_Ha
     if (par%xfreq_max_Ha > 0.0_wp) then
        grid%xfreq_max_Ha =  par%xfreq_max_Ha
        grid%xfreq_min_Ha = -par%xfreq_max_Ha
     else
        grid%xfreq_min_Ha = grid%xfreq_min
        grid%xfreq_max_Ha = grid%xfreq_max
     endif
     grid%dxfreq_Ha = (grid%xfreq_max_Ha - grid%xfreq_min_Ha)/grid%nxfreq_Ha
     grid%dwave_Ha  = vtherm_total(par%temperature)/speedc * (line%wavelength0_Ha * 1e4_wp) * grid%dxfreq_Ha
  endif

  !--- Compute line photon fraction for 'continuum+gaussian' spectral type.
  if (trim(par%spectral_type) == 'continuum+gaussian' .and. par%EW_line > 0.0_wp) then
     block
        real(kind=wp) :: EW_vel, dv_range
        real(kind=wp), parameter :: speedc_kms = 2.99792458e5_wp
        EW_vel   = par%EW_line / (line%wavelength0 * 1.0e4_wp) * speedc_kms
        dv_range = (grid%xfreq_max - grid%xfreq_min) * vtherm_total(par%temperature)
        par%f_line = EW_vel / (EW_vel + dv_range)
        if (mpar%p_rank == 0) then
           write(*,'(a,f8.4)') ' continuum+gaussian: f_line = ', par%f_line
           write(*,'(a,f8.2,a)') '   EW_line = ', par%EW_line, ' A'
           write(*,'(a,f8.2,a)') '   dv_range = ', dv_range, ' km/s'
        endif
     end block
  endif

  end subroutine car_setup_freq_grid

  !-----------------
  subroutine grid_destroy(grid)
  use define
  use mpi
  implicit none
  type(grid_type), intent(inout) :: grid
  integer :: ierr

  call destroy_shared_mem_all()

  if (associated(grid%Jout))  deallocate(grid%Jout)
  if (associated(grid%Jin))   deallocate(grid%Jin)
  if (associated(grid%Jabs))  deallocate(grid%Jabs)
  if (associated(grid%Jabs2)) deallocate(grid%Jabs2)
  if (associated(grid%Jmu))   deallocate(grid%Jmu)
  if (associated(grid%Jout_Ha)) deallocate(grid%Jout_Ha)
  if (associated(grid%Jabs_Ha)) deallocate(grid%Jabs_Ha)

#ifdef CALCJ
  if (associated(grid%J))    deallocate(grid%J)
  if (associated(grid%J1))   deallocate(grid%J1)
  if (associated(grid%J2))   deallocate(grid%J2)
#endif

#ifdef CALCP
  if (associated(grid%Pa))   deallocate(grid%Pa)
  if (associated(grid%P1))   deallocate(grid%P1)
  if (associated(grid%P2))   deallocate(grid%P2)
  if (associated(grid%Pc))   deallocate(grid%Pc)
  if (associated(grid%Pc1))  deallocate(grid%Pc1)
  if (associated(grid%Pc2))  deallocate(grid%Pc2)
#endif

#ifdef CALCPnew
  if (associated(grid%Pa_new)) deallocate(grid%Pa_new)
  if (associated(grid%P1_new)) deallocate(grid%P1_new)
  if (associated(grid%P2_new)) deallocate(grid%P2_new)
#endif
  end subroutine grid_destroy

  !=========================================================================
  ! RASCAS-style cell-by-cell core-skip threshold (Smith+15 Eq.35) for the
  ! Cartesian grid.
  !   atau_cell = voigt_a(i,j,k) * rhokap(i,j,k) * dl_face
  !   xcrit     = (atau_cell)^(1/3) / 5   if atau_cell > 1, else 0
  ! dl_face = min distance from (x,y,z) to any of the six cell faces.
  ! Returns the volume-averaged grid%xcrit when par%core_skip_global=.true.
  !=========================================================================
  subroutine car_xcrit_local(grid, i, j, k, x, y, z, xcrit_out, xcrit2_out)
  use define
  implicit none
  type(grid_type), intent(in)  :: grid
  integer,         intent(in)  :: i, j, k
  real(wp),        intent(in)  :: x, y, z
  real(wp),        intent(out) :: xcrit_out, xcrit2_out
  real(wp) :: dlx, dly, dlz, dl_face, atau_cell
  real(wp), parameter :: third = 1.0_wp/3.0_wp

  if (par%core_skip_global) then
     xcrit_out  = grid%xcrit
     xcrit2_out = grid%xcrit2
     return
  endif

  xcrit_out  = 0.0_wp
  xcrit2_out = 0.0_wp
  if (i < 1 .or. j < 1 .or. k < 1) return

  dlx = min(x - grid%xface(i), grid%xface(i+1) - x)
  dly = min(y - grid%yface(j), grid%yface(j+1) - y)
  dlz = min(z - grid%zface(k), grid%zface(k+1) - z)
  dl_face = min(dlx, dly, dlz)
  if (dl_face <= 0.0_wp) return

  atau_cell = grid%voigt_a(i,j,k) * grid%rhokap(i,j,k) * dl_face
  if (atau_cell > 1.0_wp) then
     xcrit_out  = atau_cell**third / 5.0_wp
     xcrit2_out = xcrit_out * xcrit_out
  endif
  end subroutine car_xcrit_local

end module grid_mod
