module setup_mod
contains
  !+++++++++++++++++++++++++++++++++++++++++++
  subroutine read_input
  use define
  use read_grid_data
  use iofile_mod, only: io_file_extension
  use utility
  use line_mod
  use h2_mod, only: h2_init
  use qmc_mod, only: qmc_setup
  use parameter_input_mod, only: parameter_group, check_character_keys
  use, intrinsic :: iso_fortran_env, only: int64
  use mpi
  implicit none

! local variables
  character(len=:), allocatable :: model_infile, arg
  character(len=256) :: msg
  logical :: output_directory_exists
  integer :: unit
  integer :: ierr
  integer(int64), parameter :: nround_master_slave = 50
  integer :: i
  !real(kind=wp) :: dx,dy,dz
  integer       :: nx,ny,nz
  real(kind=wp) :: xmax,ymax,zmax
  real(kind=wp) :: vtherm0
  real(kind=wp) :: r0
  integer :: status

  !--- The input file holds one namelist group, &parameters.
  namelist /parameters/ par

  if (command_argument_count() < 1) then
     arg = command_argument(0)
     error stop 'Usage: '//arg//' input_file'
  endif
  model_infile = command_argument(1)

  open(newunit=unit,file=model_infile,status='old',action='read',iostat=status,iomsg=msg)
  if (status /= 0) error stop 'Cannot open input file '//model_infile//': '//trim(msg)
  call parameter_group(unit, model_infile)
  read(unit,parameters,iostat=status,iomsg=msg)
  if (status /= 0) error stop 'Input file '//model_infile//', group &parameters: '//trim(msg)
  call check_character_keys(model_infile)
  close(unit)

  if (par%no_photons >= 1) par%nphotons = par%no_photons
  if (par%no_print   > 1) par%nprint   = par%no_print
  if (par%nprint >= par%nphotons) par%nprint = par%nphotons/10
  if (par%no_photons <= 10) par%nprint = 1

  !--- change the input strings into lower cases (2020.08.30).
  par%geometry        = strlowcase(par%geometry)
  par%source_geometry = strlowcase(par%source_geometry)
  par%velocity_type   = strlowcase(par%velocity_type)
  par%distance_unit   = strlowcase(par%distance_unit)
  par%spectral_type   = strlowcase(par%spectral_type)
  par%grid_type       = strlowcase(par%grid_type)
  par%amr_type        = strlowcase(par%amr_type)
  par%launch_sequence = strlowcase(par%launch_sequence)

  !--- par%grid_type and the switches par%use_amr_grid / par%use_clump_medium
  !    select the same thing; either form may be given in the input.
  if (par%use_amr_grid     .and. trim(par%grid_type) == 'car') par%grid_type = 'amr'
  if (trim(par%grid_type) == 'amr')   par%use_amr_grid     = .true.
  if (par%use_clump_medium .and. trim(par%grid_type) == 'car') par%grid_type = 'clump'
  if (trim(par%grid_type) == 'clump') par%use_clump_medium = .true.

  !--- The clump medium fills the whole sphere with open faces: the boundary
  !--- options are rejected before any of them is reset below.
  if (par%use_clump_medium .and. (par%xyz_symmetry .or. par%xy_symmetry .or. par%xy_periodic)) &
     error stop 'xyz_symmetry, xy_symmetry and xy_periodic are not available with the clump medium'
  !--- The stellar illumination model is defined for a Cartesian or AMR medium
  !--- around the planet; it is not available with the clump medium.
  if (par%use_clump_medium .and. trim(par%source_geometry) == 'stellar_illumination') &
     error stop 'source_geometry = ''stellar_illumination'' is not available with the clump medium'

  !--- deprecation: amr_type='ramses' is no longer supported in LaRT.x.
  !    Users must first convert RAMSES data to generic format via
  !    convert_ramses_to_generic.x or convert_ramses_to_generic.py.
  if (par%use_amr_grid .and. trim(par%amr_type) == 'ramses') then
     write(6,'(a)') 'ERROR: par%amr_type = ''ramses'' is no longer supported.'
     write(6,'(a)') '  Direct RAMSES binary reading has been removed from LaRT.x.'
     write(6,'(a)') '  Please convert RAMSES data first using:'
     write(6,'(a)') '    convert_ramses_to_generic.x  <repository> <snapnum> <output.h5>'
     write(6,'(a)') '  or the Python converter:'
     write(6,'(a)') '    python convert_ramses_to_generic.py  <repository> <snapnum> -o <output.h5>'
     write(6,'(a)') '  Then set par%amr_type = ''generic'' and par%amr_file = ''<output.h5>'''
     error stop 'amr_type = ''ramses'' is deprecated. Use the converter.'
  end if

  !--- Normalize geometry string to a canonical value.
  select case(trim(par%geometry))
  case ('')
     par%geometry = 'sphere'
  case ('box')
     par%geometry = 'rectangle'
  end select

  !-- setup line data --------
  call setup_resonance_line()
  !---------------------------

  par%nscatt_dust = 0.0_wp
  par%nscatt_gas  = 0.0_wp
  par%nscatt_tot  = 0.0_wp

  !--- geometry-specific dimension pre-processing
  if (trim(par%geometry) == 'plane_atmosphere') then
     !--- for exoplanet atmosphere (2021.04.22)
     par%xy_periodic  = .true.
     par%xyz_symmetry = .false.
     par%xmax         = par%zmax
     par%ymax         = par%zmax
     par%nx           = 1
     par%ny           = 1
     par%rmax         = -1.0_wp
  else if (trim(par%geometry) == 'spherical_atmosphere') then
     !--- for now, xyz_symmetry is not allowed. (2021.05.10)
     par%xy_periodic  = .false.
     par%xyz_symmetry = .false.
     if (par%xy_symmetry) then
        par%nx           = maxval([par%nx, par%ny])
        par%ny           = par%nx
        par%xmax         = maxval([par%xmax, par%ymax])
        par%ymax         = par%xmax
     else
        par%nx           = maxval([par%nx, par%ny, par%nz])
        par%ny           = par%nx
        par%nz           = par%nx
        par%xmax         = maxval([par%xmax, par%ymax, par%zmax])
        par%ymax         = par%xmax
        par%zmax         = par%xmax
     endif
  endif

  !--- If the continuum is generated in the comoving frame, the input spectral shape won't be constant (2022.04.26).
  if (trim(par%spectral_type) == 'continuum')          par%comoving_source = .false.
  if (trim(par%spectral_type) == 'continuum+gaussian') par%comoving_source = .false.

  !--- temperature0 is a temperature of the photon source, which is independent of the cell temperature.
  !--- comment added, 2020.09.02.
  !--- bturb is the turbulent b parameter in km/s (added, 2023.06.08).
  !--- It is now the TRUE turbulent velocity and is combined in quadrature with
  !--- the cell-by-cell thermal width via vtherm_total(T); par%temperature is left
  !--- as the real gas temperature.  (Previously bturb overwrote par%temperature
  !--- with (bturb/vtherm1)^2, which forced a uniform width and was silently
  !--- ignored wherever a cell-by-cell temperature existed — AMR grids, cart/temp
  !--- files — making those paths disagree with the native Cartesian grid.)
  if (par%temperature0 <= 0.0_wp) par%temperature0 = par%temperature
  !--- T=0 is permitted when par%bturb > 0: the total Doppler width is then
  !--- vtherm_total(0) = bturb > 0, so every width/Voigt/recoil site stays finite
  !--- (all of them route through vtherm_total or divide by Dfreq, never by T).
  !--- Reject only when BOTH the thermal and turbulent widths vanish.
  if (par%temperature <= 0.0_wp .and. par%bturb <= 0.0_wp) then
     write(*,'(a)') 'ERROR: par%temperature must be > 0 K (or set par%bturb > 0)'
     call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
  end if
  if (par%temperature0 <= 0.0_wp .and. par%bturb <= 0.0_wp) then
     write(*,'(a)') 'ERROR: par%temperature0 must be > 0 K (or set par%bturb > 0)'
     call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
  end if
  vtherm0       = vtherm_total(par%temperature0)
  par%Dfreq0    = vtherm0/(line%wavelength0*um2km)
  par%voigt_a0  = (line%damping/fourpi)/par%Dfreq0

  !--- bug-fixed, 2020.11.28 (MPI-related variables should be defined before they are used.)
  !--- MPI-related parameters (added SAME_HRANK_COMM, 2020-11-01).
  call MPI_COMM_SIZE(MPI_COMM_WORLD, mpar%nproc,  ierr)
  call MPI_COMM_RANK(MPI_COMM_WORLD, mpar%p_rank, ierr)
  !The third argument, key, determines the ordering (rank) within each new communicator.
  !call MPI_COMM_SPLIT_TYPE(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, mpar%hostcomm, ierr)
  call MPI_COMM_SPLIT_TYPE(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, mpar%p_rank, MPI_INFO_NULL, mpar%hostcomm, ierr)
  call MPI_COMM_RANK(mpar%hostcomm, mpar%h_rank, ierr)
  call MPI_COMM_SIZE(mpar%hostcomm, mpar%h_nproc, ierr)
  call MPI_COMM_SPLIT(MPI_COMM_WORLD, mpar%h_rank, mpar%p_rank, mpar%SAME_HRANK_COMM, ierr)
  call MPI_COMM_SIZE(mpar%SAME_HRANK_COMM, mpar%SAME_HRANK_NPROC, ierr)

  !--- checks that need mpar%p_rank (set just above)
  select case (trim(par%grid_type))
  case ('car', 'amr', 'clump')
  case default
     if (mpar%p_rank == 0) write(6,'(3a)') 'ERROR: par%grid_type = ''', trim(par%grid_type), &
                                           ''' (allowed: ''car'', ''amr'', ''clump'')'
     call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
  end select

  !--- quasi-random launch (qmc_mod).  The scramble seed must be the same on
  !--- every rank: par%qmc_seed = 0 takes a seed from /dev/urandom on rank 0.
  select case (trim(par%launch_sequence))
  case ('random')
  case ('sobol')
     if (par%qmc_seed == 0) then
        if (mpar%p_rank == 0) then
           open(newunit=i, file='/dev/urandom', access='stream', form='unformatted', &
                action='read', status='old', iostat=status)
           if (status == 0) then
              read(i) par%qmc_seed
              close(i)
           else
              call system_clock(par%qmc_seed)
           endif
           if (par%qmc_seed == 0) par%qmc_seed = 1
        endif
        call MPI_BCAST(par%qmc_seed, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
     endif
     call qmc_setup(par%qmc_seed)
     if (mpar%p_rank == 0) write(6,'(a,i0)') 'launch_sequence = sobol, qmc_seed = ', par%qmc_seed
  case default
     if (mpar%p_rank == 0) write(6,'(3a)') 'ERROR: par%launch_sequence = ''', trim(par%launch_sequence), &
                                           ''' (allowed: ''random'', ''sobol'')'
     call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
  end select

  !!--- 2022.04.30
  !if (par%no_photons < 5.0 * mpar%nproc * par%num_send_at_once) then
  !   par%num_send_at_once = floor(par%no_photons/(5.0*mpar%nproc))
  !   !if (mpar%p_rank == 0) write(*,*) ' num_send_at_once = ', par%num_send_at_once
  !endif
  !--- Master-slave batch size.  num_send_at_once <= 0 (default): every worker
  !--- (nproc - 1 of them; rank 0 only dispatches) receives about
  !--- nround_master_slave batches, num_send_at_once = nphotons/(nworkers*nrounds).
  !--- The workers idle while the last, partly filled round finishes, about
  !--- 1/(2*nrounds) of the run (1% for 50 rounds) whatever a photon costs,
  !--- and the master exchanges about nworkers*nrounds messages in all.
  !--- A fixed batch (e.g. the former default 100) leaves 1e5 photons on 287
  !--- workers 3.5 rounds, and half of the workers idle in the last one.
  if (mpar%nproc < 2) par%use_master_slave = .false.
  if (par%num_send_at_once <= 0) then
     if (par%use_master_slave) then
        par%num_send_at_once = max(1_int64, par%nphotons/(int(mpar%nproc - 1, int64)*nround_master_slave))
     else
        par%num_send_at_once = 1
     endif
  endif
  if (par%num_send_at_once * mpar%nproc > par%nphotons) then
     par%use_master_slave = .false.
  endif
  if (mpar%p_rank == 0 .and. par%use_master_slave) &
     write(6,'(a,i0)') 'master-slave: photons sent to a worker at a time = ', par%num_send_at_once

  !--- a Cartesian grid with a single cell along an axis has no octant to fold.  An AMR
  !--- grid does not use par%nx, ny, nz: its box is that of the AMR file.
  if (.not. par%use_amr_grid) then
     if (par%nx == 1 .or. par%ny == 1 .or. par%nz == 1) par%xyz_symmetry = .false.
  endif

  !--- Check if the observer is located inside the medium or not (2023.01.16).
  if (par%nside > 0) then
     par%observer_located_inside = .true.
  endif
  if (par%observer_located_inside) then
     !--- HEALPIX/inside-observer is not supported for clump mode (clump
     !    output is based on the rectangular path).  AMR mode is supported
     !    via the inside_amr peel-off / output / sightline routines.
     if (par%use_clump_medium) then
        if (mpar%p_rank == 0) write(*,*) &
           'ERROR: nside>0 (HEALPIX inside observer) is not supported with clump mode'
        call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
     endif
     if (par%nside < 1) par%nside = 64
     !--- At the moment, Stokes parameters are not used for HEALPIX.
     par%use_stokes   = .false.
     par%save_peeloff = .true.
     par%xyz_symmetry = .false.
     par%nxim = 0
     par%nyim = 0
  endif

  !--- peeling-off related parameters
  if (.not.(par%save_peeloff_2D .or. par%save_peeloff_3D)) par%save_peeloff = .false.
  if (par%nxim > 0 .and. par%nyim > 0)                     par%save_peeloff = .true.

  !--- let's do not consider xyz_symmetry condition. (2017-08-19) (2021-05-10).
  !--- later, the xyz_symmetry condition will be implemented.
  !--- for a goemetry with xyz_symmetry, the peeling-off technique can be used only for special cases.
  if (par%save_peeloff .and. par%xyz_symmetry) then
     par%save_peeloff = .false.
     if (mpar%p_rank == 0) then
        write(*,'(a)') '--->'
        write(*,'(a)') '---> peelingoff is not allowed for a geometry with the xyz_symmetry.'
        write(*,'(a)') '---> setting par%save_peeloff = .false.'
        write(*,'(a)') '--->'
     endif
  endif

  if (.not. par%save_peeloff) then
     par%save_peeloff_2D = .false.
     par%save_peeloff_3D = .false.
  endif

  !--- external density, temperature, and velocity field files for TIGRESS model.
  if (len_trim(par%input_field) > 0) then
     call check_name_capacity('par%dens_file', trim(par%input_field)//'.dens.fits.gz', len(par%dens_file))
     call check_name_capacity('par%temp_file', trim(par%input_field)//'.temp.fits.gz', len(par%temp_file))
     call check_name_capacity('par%velo_file', trim(par%input_field)//'.velo.fits.gz', len(par%velo_file))
     par%dens_file = trim(par%input_field)//'.dens.fits.gz'
     par%temp_file = trim(par%input_field)//'.temp.fits.gz'
     par%velo_file = trim(par%input_field)//'.velo.fits.gz'
  endif
  !--- the cell counts (and the half sizes, when the file has them) of a 3D
  !--- density image, when that image supplies the grid: Cartesian grid,
  !--- no all-in-one par%cart_file (which grid_create reads first), and the
  !--- extensions that grid_create reads as an image.
  if (trim(par%grid_type) == 'car' .and. len_trim(par%cart_file) == 0 .and. len_trim(par%dens_file) > 0) then
     select case (get_extension(par%dens_file))
     case ('fits', 'h5', 'hdf5')
        call get_dimension(trim(par%dens_file),par%nx,par%ny,par%nz,par%xmax,par%ymax,par%zmax, &
                           reduce_factor=par%reduce_factor)
     end select
  endif

  !--- par%tau0 and par%N_HI are reagared to be par%taumax and par%N_HImax, respectively.
  if (par%tau0 > 0.0_wp .and. par%taumax  < 0.0_wp) par%taumax  = par%tau0
  if (par%N_HI > 0.0_wp .and. par%N_HImax < 0.0_wp) par%N_HImax = par%N_HI
  if (par%N_HImax  > 0.0_wp .and. par%N_gasmax  < 0.0_wp) par%N_gasmax  = par%N_HImax
  if (par%N_HIhomo > 0.0_wp .and. par%N_gashomo < 0.0_wp) par%N_gashomo = par%N_HIhomo

  if (par%cext_dust <= 0.0_wp) par%DGR       = 0.0_wp
  if (par%DGR == 0.0_wp)       par%save_Jabs = .false.
  if (par%core_skip_global)    par%core_skip = .true.

  !--- Ly-beta fluorescence (line_id = 'ly_beta', line_type = 8): grid/mode
  !--- restrictions, core-skip veto, dust re-defaults, and derived parameters.
  if (line%line_type == 8) then
     !--- Cartesian and AMR grids are supported. Clump / HEALPix / Stokes / fine
     !--- structure / 2-gamma transport / symmetry / atmosphere remain vetoed.
     if (par%use_clump_medium) then
        if (mpar%p_rank == 0) write(*,'(a)') 'ly_beta: clump medium not yet supported'
        flush(6)
        call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
     endif
     if (par%nside > 0 .or. par%observer_located_inside) then
        if (mpar%p_rank == 0) write(*,'(a)') 'ly_beta: inside-observer (HEALPix) not yet supported'
        flush(6)
        call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
     endif
     if (par%use_stokes) then
        if (mpar%p_rank == 0) write(*,'(a)') 'ly_beta: Stokes polarization not yet supported'
        flush(6)
        call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
     endif
     if (par%fine_structure) then
        if (mpar%p_rank == 0) write(*,'(a)') 'ly_beta: fine structure not yet supported'
        flush(6)
        call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
     endif
     if (par%transport_2gamma) then
        if (mpar%p_rank == 0) write(*,'(a)') 'ly_beta: transport_2gamma not implemented'
        flush(6)
        call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
     endif
     !--- Only the plain Cartesian raytrace variant is supported.
     if (par%xyz_symmetry .or. par%xy_symmetry .or. par%xy_periodic .or. par%Omega /= 0.0_wp) then
        if (mpar%p_rank == 0) write(*,'(a)') &
           'ly_beta: xyz/xy symmetry, xy_periodic and shear not yet supported'
        flush(6)
        call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
     endif
     if (trim(par%geometry) == 'plane_atmosphere' .or. trim(par%geometry) == 'spherical_atmosphere') then
        if (mpar%p_rank == 0) write(*,'(a)') 'ly_beta: atmosphere geometries not yet supported'
        flush(6)
        call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
     endif
     !--- Core-skip must be DISABLED: every skipped core scattering would carry
     !--- the 11.8% conversion chance, so core-skip systematically underproduces
     !--- H-alpha and overestimates Ly-beta escape. The destruction probability
     !--- caps the scattering count at ~8 anyway, so no acceleration is needed.
     if (par%core_skip .or. par%core_skip_global) then
        if (mpar%p_rank == 0) write(*,'(a)') &
           'NOTE: ly_beta forces core_skip = .false. (core-skip would bias the conversion rate).'
     endif
     par%core_skip        = .false.
     par%core_skip_global = .false.
     !--- Re-default the BAND-1 dust constants to the Draine (2003, R_V=3.1)
     !--- Ly-beta values, unless the user set them in the namelist (detected by
     !--- comparison against the compiled-in ly_alpha defaults).
     if (par%albedo == 0.3253_wp .and. par%hgg == 0.6761_wp .and. &
         par%cext_dust == 1.6059e-21_wp) then
        par%albedo    = 0.2804_wp
        par%hgg       = 0.6483_wp
        par%cext_dust = 2.047e-21_wp
        if (mpar%p_rank == 0) write(*,'(a)') &
           'NOTE: ly_beta re-defaults band-1 dust constants to Draine 1026A values'// &
           ' (cext=2.047e-21, albedo=0.2804, hgg=0.6483).'
     endif
     if (par%cext_dust_Ha <= 0.0_wp .or. par%cext_dust <= 0.0_wp) then
        par%R_Ha = 0.0_wp
     else
        par%R_Ha = par%cext_dust_Ha / par%cext_dust
     endif
     if (par%ny_2gam < 0) par%ny_2gam = 0
  endif

  !--- Molecular hydrogen (H2) effect on Ly-alpha (Phase-1 Neufeld two-line).
  par%h2_model = strlowcase(par%h2_model)
  if (trim(par%h2_model) /= 'none') then
     !--- Phase 1 scope: only the plain ly_alpha (line_type = 1) Cartesian path.
     if (line%line_type /= 1) then
        if (mpar%p_rank == 0) write(*,'(a)') 'H2: only supported for line_id = ''ly_alpha'' (line_type 1)'
        flush(6); call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
     endif
     if (trim(par%h2_model) /= 'neufeld') then
        if (mpar%p_rank == 0) write(*,'(2a)') 'H2: Phase 1 supports only h2_model=''neufeld''; got ', trim(par%h2_model)
        flush(6); call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
     endif
     if (par%use_clump_medium) then
        if (mpar%p_rank == 0) write(*,'(a)') 'H2: clump medium not yet supported'
        flush(6); call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
     endif
     if (par%nside > 0 .or. par%observer_located_inside) then
        if (mpar%p_rank == 0) write(*,'(a)') 'H2: inside-observer (HEALPix) not yet supported'
        flush(6); call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
     endif
     if (par%use_stokes) then
        if (mpar%p_rank == 0) write(*,'(a)') 'H2: Stokes polarization not yet supported'
        flush(6); call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
     endif
     if (par%xyz_symmetry .or. par%xy_symmetry .or. par%Omega /= 0.0_wp) then
        if (mpar%p_rank == 0) write(*,'(a)') 'H2: xyz/xy symmetry and shear not yet supported'
        flush(6); call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
     endif
     !--- The xy_periodic slab is supported only in the nx=ny=1 (zonly) variant,
     !--- which is the one carrying the H2 opacity term (Neufeld-slab validation).
     if (par%xy_periodic .and. (par%nx > 1 .or. par%ny > 1)) then
        if (mpar%p_rank == 0) write(*,'(a)') 'H2: xy_periodic supported only for the nx=ny=1 slab'
        flush(6); call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
     endif
     !--- Peel-off sight-line tau now includes H2 absorption (raytrace_to_edge_car
     !--- / _zonly / _amr), so peeled spectra are attenuated by H2 along the ray.
     if (trim(par%geometry) == 'plane_atmosphere' .or. trim(par%geometry) == 'spherical_atmosphere') then
        if (mpar%p_rank == 0) write(*,'(a)') 'H2: atmosphere geometries not yet supported'
        flush(6); call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
     endif
     if (par%f_H2 <= 0.0_wp) then
        if (mpar%p_rank == 0) write(*,'(a)') 'H2: par%f_H2 must be > 0 when h2_model /= ''none'''
        flush(6); call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
     endif
     !--- default data directory: <executable dir>/data/h2
     if (len_trim(par%h2_data_dir) == 0) then
        arg = command_argument(0)
        i = index(arg, '/', back=.true.)
        call check_name_capacity('par%h2_data_dir', arg(1:i)//'data/h2', len(par%h2_data_dir))
        par%h2_data_dir = arg(1:i)//'data/h2'
     endif
     call h2_init(trim(par%h2_data_dir))
  endif

  !--- Jmu setup (escaped spectrum binned by mu = cos(theta_z))
  if (par%save_Jmu) then
     if (par%nmu < 1) then
        if (mpar%p_rank == 0) write(*,'(a)') 'ERROR: par%nmu must be >= 1 when par%save_Jmu = .true.'
        call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
     endif
     !--- xyz_symmetry folds escapes onto the +z hemisphere -> mu in [0,+1]
     !--- otherwise full mu in [-1,+1]
     if (par%xyz_symmetry) then
        par%mu_min = 0.0_wp
        par%dmu    = 1.0_wp/par%nmu
     else
        par%mu_min = -1.0_wp
        par%dmu    = 2.0_wp/par%nmu
     endif
  endif

  ! Propagate par%nr to grid resolution
  if (par%nr > 1) then
     par%nx = par%nr
     par%ny = par%nr
     if (trim(par%geometry) /= 'cylinder') par%nz = par%nr
  endif

  !--- Geometry dimension normalization (Cartesian only; AMR overrides these in grid_create_amr).
  !    sphere   : rmax = xmax = ymax = zmax = max of all positive size parameters.
  !    cylinder : rmax = xmax = ymax = max of positive radial params; zmax unchanged.
  !    rectangle: rmax = -1 (undefined).
  !    xy_periodic (slab) is excluded from the sphere case: the '' -> 'sphere'
  !    default mapping above would otherwise silently inflate a 1 x 1 x nz slab
  !    to an nz^3 sphere (rmax = xmax) and zero the density outside r > rmax.
  !--- AMR: an explicit par%rmax is the source radius (the mesh sets the medium);
  !--- taken before the rectangle branch below clears par%rmax.
  if (par%use_amr_grid .and. par%source_rmax < 0.0_wp .and. par%rmax > 0.0_wp) par%source_rmax = par%rmax
  select case(trim(par%geometry))
  case ('sphere')
     if (.not. par%use_amr_grid .and. .not. par%xy_periodic) then
        r0 = maxval([par%rmax, par%xmax, par%ymax, par%zmax], &
                    mask=[par%rmax, par%xmax, par%ymax, par%zmax] > 0.0_wp)
        if (r0 > 0.0_wp) then
           par%rmax = r0;  par%xmax = r0;  par%ymax = r0;  par%zmax = r0
        end if
        if (.not. par%xy_symmetry) then
           par%nx = maxval([par%nx, par%ny, par%nz])
           par%ny = par%nx;  par%nz = par%nx
        end if
     end if
  case ('cylinder')
     if (.not. par%use_amr_grid) then
        r0 = maxval([par%rmax, par%xmax, par%ymax], &
                    mask=[par%rmax, par%xmax, par%ymax] > 0.0_wp)
        if (r0 > 0.0_wp) then
           par%rmax = r0;  par%xmax = r0;  par%ymax = r0
        end if
        if (.not. par%xy_symmetry) then
           par%nx = maxval([par%nx, par%ny])
           par%ny = par%nx
        end if
     end if
  case ('rectangle')
     par%rmax = -1.0_wp
  end select
  !--- source radius: AMR grids set it from the mesh in grid_create_amr.
  if (.not. par%use_amr_grid) call set_source_radius()

#if defined (CALCJ) || defined (CALCP) || defined (CALCPnew)
  !--- for Jx(x,y,z) and Pa(x,y,z)
  !--- if rmax > 0, then the system is regarded as a sphere or cylinder.
  if (par%rmax <= 0.0_wp) par%geometry_JPa = 3
  if (par%geometry_JPa < -1 .or. par%geometry_JPa > 3) then
     par%geometry_JPa  = 1
     if (par%save_all) par%geometry_JPa = 3
     if (par%geometry_JPa /= 3) then
        if (par%xy_periodic) then
           par%geometry_JPa  = -1
        else if (par%xyz_symmetry) then
           par%geometry_JPa  = 1
        else if (par%xy_symmetry) then
           par%geometry_JPa  = 2
        else if (trim(par%geometry) == 'cylinder') then
           par%geometry_JPa  = 2
        else if (trim(par%geometry) == 'spherical_atmosphere') then
           par%geometry_JPa  = 2
        endif
     endif
  endif
#endif

  !--- galaxy model in Song, Seon, & Hwang (2020).
  if (trim(par%source_geometry) == 'ssh') then
     !--- bug-fixed (2022.04.13) velocity_type should not be changed.
     !par%velocity_type = 'ssh'
     par%sersic_m      = 1.0_wp
     par%Reff          = 1.67834607093866_wp * par%source_rscale
  endif
  call check_source_scales()

  if (par%distance2cm < 0.0_wp) then
     select case(trim(par%distance_unit))
        case ('kpc')
           par%distance2cm = kpc2cm
        case ('pc')
           par%distance2cm = pc2cm
        case ('au')
           par%distance2cm = au2cm
        ! 2017-06-27
        case ('')
           par%distance2cm = 1.0_wp
        case default
           par%distance2cm = kpc2cm
     end select
  else
     par%distance_unit = 'user'
  endif

  !--- output intensity will have a unit of cm^-2 sr^-1 angstrom^-1 if par%intensity_unit = 1 (2021.09.01).
  if (par%intensity_unit < 0) then
     if (par%distance2cm /= 1.0_wp) then
        par%intensity_unit = 1
     else
        par%intensity_unit = 0
     endif
  endif

  if (len_trim(par%scatt_mat_file) > 0 .and. par%DGR > 0.0_wp) then
     call setup_scattering_matrix(trim(par%scatt_mat_file))
  else
     if (par%use_stokes) par%DGR = 0.0_wp
  endif

  if (trim(par%spectral_type) == 'line_prof_file') then
     if (len_trim(par%line_prof_file) > 0) then
        call setup_line_profile(trim(par%line_prof_file))
     else
        par%spectral_type = 'monochromatic'
     endif
  endif

  !--- Output names. Without par%out_file the outputs are named after the input
  !--- file and written in the launch directory. A given par%out_file keeps its
  !--- directory: par%base_name is par%out_file without its extension, and every
  !--- derived output is named from it.
  if (len_trim(par%out_file) == 0) then
     call check_name_capacity('par%base_name', get_base_input_name(model_infile), len(par%base_name))
     par%base_name = get_base_input_name(model_infile)
     call check_name_capacity('par%out_file', trim(par%base_name)//trim(io_file_extension(par%file_format)), &
                              len(par%out_file))
     par%out_file  = trim(par%base_name)//trim(io_file_extension(par%file_format))
  else
     par%base_name = trim(get_output_stem(trim(par%out_file)))
     if (len_trim(par%base_name) == 0) error stop 'par%out_file must name a file'
     !--- the directory of the outputs must exist before the transport starts
     !--- (the writers also stop when a file cannot be created).
     i = index(par%base_name, '/', back=.true.)
     if (i > 0) then
        arg = par%base_name(:i)
        inquire(file=arg//'.', exist=output_directory_exists)
        if (.not. output_directory_exists) error stop 'Output directory does not exist: '//arg
     endif
     !--- par%file_format is authoritative.  If par%out_file carries a
     !    different extension than par%file_format implies, rewrite the
     !    extension (preserving the directory prefix) and warn the user.
     !    This avoids the silent mismatch where the main file would land
     !    in one format and derived files (peeloff, sightline, ...) in
     !    another, since the derived names always use par%file_format.
     block
       character(len=8) :: expected_ext, current_ext
       character(len=:), allocatable :: new_out_file
       expected_ext = io_file_extension(par%file_format)
       !-- Determine the current extension by name (incl. compound '.fits.gz').
       if (len_trim(par%out_file) >= 8) then
          if (par%out_file(len_trim(par%out_file)-7:len_trim(par%out_file)) == '.fits.gz') then
             current_ext = '.fits.gz'
          else
             current_ext = ''
          endif
       else
          current_ext = ''
       endif
       if (trim(current_ext) == '' .and. len_trim(par%out_file) >= 5) then
          if (par%out_file(len_trim(par%out_file)-4:len_trim(par%out_file)) == '.hdf5') current_ext = '.hdf5'
          if (par%out_file(len_trim(par%out_file)-4:len_trim(par%out_file)) == '.fits') current_ext = '.fits'
       endif
       if (trim(current_ext) == '' .and. len_trim(par%out_file) >= 3) then
          if (par%out_file(len_trim(par%out_file)-2:len_trim(par%out_file)) == '.h5') current_ext = '.h5'
       endif
       if (trim(current_ext) /= trim(expected_ext)) then
          !-- par%base_name keeps the directory of par%out_file
          new_out_file = trim(par%base_name)//trim(expected_ext)
          call check_name_capacity('par%out_file', new_out_file, len(par%out_file))
          if (mpar%p_rank == 0) then
             write(*,'(a)')  '---'
             write(*,'(4a)') 'WARNING: par%out_file (', trim(par%out_file), &
                  ') does not match par%file_format = ', trim(par%file_format)
             write(*,'(2a)') '         Overriding par%out_file to: ', new_out_file
             write(*,'(a)')  '         (set par%file_format explicitly to suppress this warning.)'
             write(*,'(a)')  '---'
          endif
          par%out_file = new_out_file
       endif
     end block
  endif

  if (mpar%p_rank == 0) then
     write(*,'(a)')        ''
     write(*,'(3a)')       '+++++ ',trim(model_infile),' +++++'
     write(*,'(2a)')       ' >>> START @ ', get_date_time()
     write(*,'(a,L1)')     'Use_Master_Slave          : ', par%use_master_slave
     write(*,'(2a)')       'Line ID                   : ', trim(par%line_id)
     write(*,'(a,2f7.4)')  'Dust Parameters(a, g)     : ', par%albedo, par%hgg
     write(*,'(a,es12.3)') 'Dust-to-Gas Ratio         : ', par%DGR
     if (par%DGR > 0.0) then
        write(*,'(a,es12.3)') 'Dust Extinction per H     : ', par%cext_dust
     endif
     write(*,'(a,es12.3)') 'Total number of photons   : ', par%no_photons
  endif

  return
  contains
  subroutine check_name_capacity(key, name, capacity)
  !--- Stops when a composed name does not fit its key.
  character(len=*), intent(in) :: key, name
  integer,          intent(in) :: capacity
  if (len_trim(name) <= capacity) return
  write(msg,'(a,i0,a,i0,a)') ' has ',len_trim(name),' characters; the capacity of the key is ',capacity, &
     ' (set a shorter par%out_file or rename the input file)'
  error stop 'Name too long for '//key//': '//trim(name)//trim(msg)
  end subroutine check_name_capacity
  function command_argument(i) result(argument)
  !--- Command argument i at its full length.
  integer, intent(in) :: i
  character(len=:), allocatable :: argument
  integer :: n, status
  call get_command_argument(i, length=n, status=status)
  if (status /= 0) then
     write(msg,'(a,i0,a,i0)') 'Cannot retrieve command argument ',i,': status ',status
     error stop trim(msg)
  endif
  allocate(character(len=n) :: argument)
  if (n > 0) call get_command_argument(i, argument, status=status)
  if (status /= 0) then
     write(msg,'(a,i0,a,i0)') 'Cannot retrieve command argument ',i,': status ',status
     error stop trim(msg)
  endif
  end function command_argument
  end subroutine read_input
  !---------------------------------------
  subroutine setup_scattering_matrix(scatt_mat_file)
  use define
  use mathlib
  use memory_mod
  use random
  use mpi
  implicit none
  character(len=*), intent(in) :: scatt_mat_file

  character(len=128) :: string_tmp
  real(kind=wp) :: wavelength,cext,albedo,hgg
  real(kind=wp) :: S11_norm
  integer       :: i, unit, ierr

  !--- setup Mueller Matrix
  !--- In this code, we will assume spherical dust grains.
  !--- For non-spherical grains, we also need to consider componets (i.e., S22, S21, S13, etc)
  if (len_trim(scatt_mat_file) > 0) then
     if (mpar%h_rank == 0) then
        open(newunit=unit,file=trim(scatt_mat_file),status='old')
        read(unit,*) string_tmp
        read(unit,*) wavelength,cext,albedo,hgg,scatt_mat%nPDF
        !read(unit,*) wavelength,albedo,hgg,scatt_mat%nPDF
        par%albedo    = albedo
        par%hgg       = hgg
        par%cext_dust = cext
        ! line%wavelength0 and wavelength is in units of micron.
        !line%wavelength0 = wavelength
        read(unit,*) string_tmp
     endif
     call MPI_BCAST(par%albedo,     1, MPI_DOUBLE_PRECISION, 0, mpar%hostcomm, ierr)
     call MPI_BCAST(par%hgg,        1, MPI_DOUBLE_PRECISION, 0, mpar%hostcomm, ierr)
     !call MPI_BCAST(line%wavelength0,   1, MPI_DOUBLE_PRECISION, 0, mpar%hostcomm, ierr)
     call MPI_BCAST(scatt_mat%nPDF, 1, MPI_INTEGER,          0, mpar%hostcomm, ierr)

     call create_shared_mem(scatt_mat%coss,      [scatt_mat%nPDF])
     call create_shared_mem(scatt_mat%S11,       [scatt_mat%nPDF])
     call create_shared_mem(scatt_mat%S12,       [scatt_mat%nPDF])
     call create_shared_mem(scatt_mat%S33,       [scatt_mat%nPDF])
     call create_shared_mem(scatt_mat%S34,       [scatt_mat%nPDF])
     call create_shared_mem(scatt_mat%alias,     [scatt_mat%nPDF-1])
     call create_shared_mem(scatt_mat%phase_PDF, [scatt_mat%nPDF-1])

     if (mpar%h_rank == 0) then
        do i=1,scatt_mat%nPDF
           read(unit,*) scatt_mat%coss(i),scatt_mat%S11(i),scatt_mat%S12(i),scatt_mat%S33(i),scatt_mat%S34(i)
        enddo
        close(unit)

        ! Normalize the Mueller matrixes
        S11_norm      = calc_Integral(scatt_mat%coss,scatt_mat%S11)
        scatt_mat%S11 = scatt_mat%S11/S11_norm
        scatt_mat%S12 = scatt_mat%S12/S11_norm
        scatt_mat%S33 = scatt_mat%S33/S11_norm
        scatt_mat%S34 = scatt_mat%S34/S11_norm

        ! setup alias (2021.08.30)
        do i=1,scatt_mat%nPDF-1
           !--- bug-fixed, 2025.03.18
           !scatt_mat%phase_PDF(i) = (scatt_mat%S11(i) + scatt_mat%S12(i))/2.0_wp
           scatt_mat%phase_PDF(i) = (scatt_mat%S11(i) + scatt_mat%S11(i+1))/2.0_wp
        enddo
        scatt_mat%phase_PDF = scatt_mat%phase_PDF / sum(scatt_mat%phase_PDF)
        call random_alias_setup(scatt_mat%phase_PDF, scatt_mat%alias)
     endif
  else
     scatt_mat%nPDF = 0
  endif
  end subroutine setup_scattering_matrix
  !---------------------------------------
  subroutine setup_line_profile(line_prof_file)
  use define
  use mathlib
  use memory_mod
  use mpi
  use random
  implicit none
  character(len=*), intent(in) :: line_prof_file

  real(kind=wp), allocatable :: xfreq(:), PDF(:)
  real(kind=wp) :: freq,prof,PDF_norm,Dfreq_ref,vtherm_ref, tmp
  integer       :: nfreq, unit, ierr, i, head, tail
  logical       :: reverse_order

  if (len_trim(line_prof_file) > 0) then
     if (mpar%h_rank == 0) then
        if (.not.allocated(xfreq)) allocate(xfreq(0))
        if (.not.allocated(PDF))   allocate(PDF(0))

        open(newunit=unit,file=trim(line_prof_file),status='old')
        nfreq = 0
        do while(.true.)
           read(unit,*,iostat=ierr) freq, prof
           if (ierr /= 0) exit
           !--- an observationally-derived line profile may have negative values (2021.08.28).
           if (prof < 0.0_wp) prof = 0.0_wp
           xfreq = [xfreq, freq]
           PDF   = [PDF,   prof]
           nfreq = nfreq + 1
        enddo
        close(unit)

        !--- reference temperature and Doppler frequencey.
        vtherm_ref = vtherm_total(par%temperature)
        Dfreq_ref  = vtherm_ref/(line%wavelength0*um2km)

        !--- assuming that the line profile is given in frequency  (Hz)       if line_prof_file_type == 0.
        !---                                         in wavelength (angstrom) if line_prof_file_type == 1.
        !--- please update this part, depending on the data file format.
        !--- speedc is given in km and wavelength is given in units of micron.
        if (par%line_prof_file_type == 0) then
           xfreq(:) = (xfreq(:) - speedc/(line%wavelength0*um2km))/Dfreq_ref
        else if (par%line_prof_file_type == 1) then
           xfreq(:) = -(xfreq(:) - line%wavelength0*1e4)/(line%wavelength0*1e4)*(speedc/vtherm_ref)
        endif
        line_prof%nPDF = nfreq
     endif

     call MPI_BCAST(line_prof%nPDF, 1, MPI_INTEGER, 0, mpar%hostcomm, ierr)
     call create_shared_mem(line_prof%xfreq, [line_prof%nPDF+1])
     call create_shared_mem(line_prof%PDF,   [line_prof%nPDF])
     call create_shared_mem(line_prof%alias, [line_prof%nPDF])

     if (mpar%h_rank == 0) then
        !--- xfreq should be in acending order.
        reverse_order = xfreq(nfreq) < xfreq(1)
        if (reverse_order) then
           head = 1
           tail = nfreq
           do while(.true.)
              if (head >= tail)  exit
              tmp         = xfreq(head)
              xfreq(head) = xfreq(tail)
              xfreq(tail) = tmp
              tmp         = PDF(head)
              PDF(head)   = PDF(tail)
              PDF(tail)   = tmp
              head        = head + 1
              tail        = tail - 1
           enddo
        endif
        !--- xfreq(:) is introduced to deal with unevenly-binned line profiles.
        line_prof%xfreq(1)       = xfreq(1)     - (xfreq(2)     - xfreq(1)      )/2.0_wp
        line_prof%xfreq(nfreq+1) = xfreq(nfreq) + (xfreq(nfreq) - xfreq(nfreq-1))/2.0_wp
        do i = 2, nfreq
           line_prof%xfreq(i)    = (xfreq(i-1) + xfreq(i))/2.0_wp
        enddo
        !--- total probability should be one.
        !--- assume that line profile is a probability density given in per unit frequency.
        tmp = 0.0_wp
        do i = 1, nfreq
           line_prof%PDF(i) = PDF(i)*(line_prof%xfreq(i+1) - line_prof%xfreq(i))
           tmp              = tmp + line_prof%PDF(i)
        enddo
        line_prof%PDF(:)    = line_prof%PDF(:)/tmp

        !--- frequency sampling will be performed using the Vose's alias method (2021.08.28).
        call random_alias_setup(line_prof%PDF, line_prof%alias)

        if (allocated(xfreq))  deallocate(xfreq)
        if (allocated(PDF))    deallocate(PDF)
     endif
  else
     line_prof%nPDF = 0
  endif
  end subroutine setup_line_profile
  !+++++++++++++++++++++++++++++++++++++++++++
  subroutine setup_procedure
  use define
  use line_mod
  use raytrace
  use scatter_mod
  use raytrace_clump_mod
  use raytrace_amr_mod
  use scattering_amr_mod
  use peelingoff_amr_mod
  use run_simulation_mod
  use peelingoff_rect
  use peelingoff_heal
  use observer_rect
  use observer_heal
  use output_sum_rect
  use output_sum_heal
  use write_output_rect
  use write_output_heal
  use sightline_tau_rect
  use sightline_tau_heal
  use sightline_tau_clump_mod
  use stellar_illumination_mod
  use point_illumination_mod
  use line_clump_mod
  implicit none

  !--- Initialize Random Number Generator
  call init_random_seed(par%iseed)

  !--- procedure pointer to calculate line profile
  !--- two voigt functions for line_type = 2
  select case(line%line_type)
  case (1)
     calc_voigt      => calc_voigt1
     do_resonance    => do_resonance1
  case (2)
     calc_voigt      => calc_voigt2
     do_resonance    => do_resonance2
  case (4)
     calc_voigt      => calc_voigt1
     do_resonance    => do_resonance4
  case (5)
     calc_voigt      => calc_voigt3
     do_resonance    => do_resonance5
  case (6)
     calc_voigt      => calc_voigt3
     do_resonance    => do_resonance6
  case (7)
     calc_voigt      => calc_voigt_HD
     do_resonance    => do_resonance_HD
  case (8)
     calc_voigt      => calc_voigt1
     do_resonance    => do_resonance8
  case default
     calc_voigt      => calc_voigt1
     do_resonance    => do_resonance1
  end select

  !--- Clump medium mode: override raytrace pointers; reuse Cartesian scatter routines
  !    (the clump grid has uniform voigt_a = cl_voigt_a, Dfreq = cl_Dfreq,
  !    vfx/vfy/vfz = 0, rhokap = 0; do_resonance reads these correctly)
  if (par%use_clump_medium) then
     raytrace_to_tau          => raytrace_to_tau_clump
     raytrace_to_edge         => raytrace_to_edge_clump
     raytrace_to_edge_tau_gas => raytrace_to_edge_tau_gas_clump
     raytrace_to_edge_column  => raytrace_to_edge_column_clump
     raytrace_to_dist         => raytrace_to_dist_clump
     raytrace_to_dist_tau_gas => raytrace_to_dist_tau_gas_clump
     raytrace_to_dist_column  => raytrace_to_dist_column_clump
     !--- do_resonance: clump variant matching line_type.  Reads clump
     !    cl_voigt_a, cl_Dfreq (in place of the uniform grid arrays); xfreq is
     !    rescaled to local Doppler-width units internally and converted back
     !    to REF units on return.
     select case(line%line_type)
     case (1);   do_resonance => do_resonance1_clump
     case (2);   do_resonance => do_resonance2_clump
     case (4);   do_resonance => do_resonance4_clump
     case (5);   do_resonance => do_resonance5_clump
     case (6);   do_resonance => do_resonance6_clump
     case (7);   do_resonance => do_resonance_HD_clump
     case default; do_resonance => do_resonance1_clump
     end select
     !--- Scatter routines: reuse Cartesian nostokes/stokes variants;
     !    do_resonance_*_clump above handles clump cl_voigt_a, cl_Dfreq.
     if (par%use_stokes) then
        scatter_dust      => scatter_dust_stokes
        scatter_resonance => scatter_resonance_stokes
     else
        scatter_dust      => scatter_dust_nostokes
        scatter_resonance => scatter_resonance_nostokes
     end if
     !--- Photon loop (same as Cartesian)
     if (par%use_master_slave) then
        run_simulation => run_master_slave
     else
        run_simulation => run_equal_number
     end if
     !--- Output (same as Cartesian)
     output_reduce    => output_reduce_outside
     output_normalize => output_normalize_outside
     write_output     => write_output_outside
     !--- Peel-off and observer (same as Cartesian; the peeling_*_outside routines
     !    detect clump mode via par%use_clump_medium .and. photon%icell_clump > 0
     !    and use cl_v* / cl_vtherm instead of grid%vfx = 0 for the frame conversion.)
     !    The direct light of a point illumination is peeled from the source point
     !    through the clumps (stellar_illumination stops with the clump medium).
     if (trim(par%source_geometry) == 'point_illumination') then
        peeling_direct          => peeling_direct_point_illumination
     else
        peeling_direct          => peeling_direct_outside
     endif
     peeling_dust_nostokes      => peeling_dust_nostokes_outside
     peeling_dust_stokes        => peeling_dust_stokes_outside
     peeling_resonance_nostokes => peeling_resonance_nostokes_outside
     peeling_resonance_stokes   => peeling_resonance_stokes_outside
     observer_create            => observer_create_outside
     observer_destroy           => observer_destroy_outside
     !--- The default sightline_tau path in sightline_tau_rect uses box-face
     !    geometry and would step through the empty Cartesian grid for clump
     !    mode (rhokap = 0).  Use the clump-aware variant that intersects
     !    the bounding sphere and traverses the CSR clump grid.
     make_sightline_tau         => make_sightline_tau_clump
     ! Overlap-aware pointer upgrade is done by setup_clump_overlap() in
     ! main.f90, called after grid_create_clump() sets has_overlap.
     return
  end if

  !--- AMR mode: override raytrace, scattering, and do_resonance pointers
  if (par%use_amr_grid) then
     raytrace_to_tau          => raytrace_to_tau_amr
     raytrace_to_edge         => raytrace_to_edge_amr
     raytrace_to_edge_tau_gas => raytrace_to_edge_tau_gas_amr
     raytrace_to_edge_column  => raytrace_to_edge_column_amr
     raytrace_to_dist         => raytrace_to_dist_amr
     raytrace_to_dist_tau_gas => raytrace_to_dist_tau_gas_amr
     raytrace_to_dist_column  => raytrace_to_dist_column_amr
     !--- Ly-beta (line_type = 8): band-2 (H-alpha) dust-only tau-to-edge raytrace.
     raytrace_to_edge_Ha      => raytrace_to_edge_amr_dust_Ha
     ! Scattering routines use amr_grid data (Stokes or nostokes)
     if (par%use_stokes) then
        scatter_dust      => scatter_dust_stokes_amr
        scatter_resonance => scatter_resonance_stokes_amr
     else
        scatter_dust      => scatter_dust_nostokes_amr
        scatter_resonance => scatter_resonance_nostokes_amr
     end if
     ! do_resonance: AMR version matching line type
     select case(line%line_type)
     case (1);   do_resonance => do_resonance1_amr
     case (2);   do_resonance => do_resonance2_amr
     case (4);   do_resonance => do_resonance4_amr
     case (5);   do_resonance => do_resonance5_amr
     case (6);   do_resonance => do_resonance6_amr
     case (7);   do_resonance => do_resonance_HD_amr
     case (8);   do_resonance => do_resonance8_amr
     case default; do_resonance => do_resonance1_amr
     end select
     ! Photon loop
     if (par%use_master_slave) then
        run_simulation => run_master_slave
     else
        run_simulation => run_equal_number
     end if
     ! Output / observer / peel-off split by observer location.
     if (par%observer_located_inside) then
        ! HEALPix all-sky, observer inside the AMR medium.
        output_reduce              => output_reduce_inside_amr
        output_normalize           => output_normalize_inside_amr
        write_output               => write_output_inside
        peeling_direct             => peeling_direct_inside_amr
        peeling_dust_nostokes      => peeling_dust_nostokes_inside_amr
        peeling_resonance_nostokes => peeling_resonance_nostokes_inside_amr
        ! Stokes is not supported for the HEALPix _inside path (mirroring Cartesian).
        observer_create            => observer_create_inside
        observer_destroy           => observer_destroy_inside
        make_sightline_tau         => make_sightline_tau_inside_amr
     else
        output_reduce    => output_reduce_amr
        output_normalize => output_normalize_amr
        write_output     => write_output_outside
        if (trim(par%source_geometry) == 'point_illumination') then
           peeling_direct          => peeling_direct_point_illumination_amr
        else if (trim(par%source_geometry) == 'stellar_illumination') then
           peeling_direct          => peeling_direct_stellar_illumination_amr
        else
           peeling_direct          => peeling_direct_amr
        endif
        peeling_dust_nostokes      => peeling_dust_nostokes_amr
        peeling_dust_stokes        => peeling_dust_stokes_amr
        peeling_resonance_nostokes => peeling_resonance_nostokes_amr
        peeling_resonance_stokes   => peeling_resonance_stokes_amr
        !--- Ly-beta (line_type = 8): band-2 (H-alpha) dust + conversion peel.
        peeling_dust_Ha            => peeling_dust_Ha_amr
        peeling_conversion_Ha      => peeling_conversion_Ha_amr
        observer_create            => observer_create_outside
        observer_destroy           => observer_destroy_outside
        make_sightline_tau         => make_sightline_tau_outside_amr
     endif
     !--- Ly-beta (line_type = 8): band-2 (H-alpha) dust-only scattering (AMR).
     scatter_dust_Ha => scatter_dust_Ha_amr
     return
  end if

  !--- procedure pointer for raytrace routine
  !--- default routines
  raytrace_to_tau   => raytrace_to_tau_car
  raytrace_to_edge  => raytrace_to_edge_car
  raytrace_to_edge_tau_gas => raytrace_to_edge_car_tau_gas
  raytrace_to_edge_column  => raytrace_to_edge_car_column

  if (par%xyz_symmetry) then
     raytrace_to_tau  => raytrace_to_tau_car_xyzsym
     raytrace_to_edge => raytrace_to_edge_car_xyzsym
  else if (par%xy_symmetry) then
     raytrace_to_tau  => raytrace_to_tau_car_xysym
     raytrace_to_edge => raytrace_to_edge_car_xysym
  else if (par%xy_periodic) then
     if (par%nx == 1 .and. par%ny == 1) then
        if (trim(par%geometry) == 'plane_atmosphere') then
           raytrace_to_tau => raytrace_to_tau_car_zonly_atmosphere
        else
           raytrace_to_tau  => raytrace_to_tau_car_zonly
           raytrace_to_edge => raytrace_to_edge_car_zonly
        endif
     else
        if (par%Omega /= 0.0_wp) then
           ! 2017-07-14, raytracing routine for the case of shearing boundary.
           raytrace_to_tau => raytrace_to_tau_car_xyper_shear
        else
           raytrace_to_tau  => raytrace_to_tau_car_xyper
           raytrace_to_edge => raytrace_to_edge_car_xyper
        endif
     endif
  endif

  if (trim(par%geometry) == 'spherical_atmosphere') then
     if (par%xy_symmetry) then
        raytrace_to_tau => raytrace_to_tau_car_xysym_atmosphere
     else
        raytrace_to_tau => raytrace_to_tau_car_atmosphere
     endif

     raytrace_to_edge         => raytrace_to_edge_car_atmosphere
     raytrace_to_edge_tau_gas => raytrace_to_edge_car_tau_gas_atmosphere
     raytrace_to_edge_column  => raytrace_to_edge_car_column_atmosphere
  endif

  !--- procedure pointer for scattering routine
  if (par%use_stokes) then
     scatter_dust      => scatter_dust_stokes
     scatter_resonance => scatter_resonance_stokes
  else
     scatter_dust      => scatter_dust_nostokes
     scatter_resonance => scatter_resonance_nostokes
  endif
  !--- Ly-beta (line_type = 8): band-2 (H-alpha) dust-only scattering (Cartesian).
  scatter_dust_Ha => scatter_dust_Ha_nostokes

  !--- procedure pointer for simulation run
  if (par%use_master_slave) then
     run_simulation => run_master_slave
  else
     run_simulation => run_equal_number
  endif

  !--- procedure pointer to write output
  raytrace_to_dist         => raytrace_to_dist_car
  raytrace_to_dist_tau_gas => raytrace_to_dist_tau_gas_car
  raytrace_to_dist_column  => raytrace_to_dist_column_car
  !--- Ly-beta (line_type = 8): band-2 (H-alpha) dust-only tau-to-edge raytrace.
  raytrace_to_edge_Ha      => raytrace_to_edge_car_dust_Ha

  if (par%observer_located_inside) then
     peeling_direct             => peeling_direct_inside
     !peeling_dust_stokes        => peeling_dust_stokes_inside
     peeling_dust_nostokes      => peeling_dust_nostokes_inside
     !peeling_resonance_stokes   => peeling_resonance_stokes_inside
     peeling_resonance_nostokes => peeling_resonance_nostokes_inside
     observer_create            => observer_create_inside
     observer_destroy           => observer_destroy_inside
     output_reduce              => output_reduce_inside
     output_normalize           => output_normalize_inside
     write_output               => write_output_inside
     make_sightline_tau         => make_sightline_tau_inside
  else
     if (trim(par%source_geometry) == 'stellar_illumination') then
        peeling_direct          => peeling_direct_stellar_illumination
     else if (trim(par%source_geometry) == 'point_illumination') then
        peeling_direct          => peeling_direct_point_illumination
     else
        peeling_direct          => peeling_direct_outside
     endif
     peeling_dust_stokes        => peeling_dust_stokes_outside
     peeling_dust_nostokes      => peeling_dust_nostokes_outside
     peeling_resonance_stokes   => peeling_resonance_stokes_outside
     peeling_resonance_nostokes => peeling_resonance_nostokes_outside
     !--- Ly-beta (line_type = 8): band-2 (H-alpha) dust + conversion peel.
     peeling_dust_Ha            => peeling_dust_Ha_outside
     peeling_conversion_Ha      => peeling_conversion_Ha_outside
     observer_create            => observer_create_outside
     observer_destroy           => observer_destroy_outside
     output_reduce              => output_reduce_outside
     output_normalize           => output_normalize_outside
     write_output               => write_output_outside
     make_sightline_tau         => make_sightline_tau_outside
  endif

  end subroutine setup_procedure
  !+++++++++++++++++++++++++++++++++++++++++++
  subroutine setup_clump_overlap()
  !---------------------------------------------------------------------------
  ! Re-assign raytrace and scatter procedure pointers for the overlap case.
  !
  ! setup_procedure() runs BEFORE grid_create_clump(), so has_overlap is
  ! always .false. when setup_procedure executes.  This subroutine must be
  ! called from main.f90 AFTER grid_create_clump() — at that point
  ! check_has_overlap() has already set has_overlap = .true. if any clump
  ! pair overlaps, and this routine upgrades the pointers accordingly.
  !---------------------------------------------------------------------------
  use define
  use clump_mod,       only: has_overlap
  use raytrace_clump_mod
  use scatter_mod
  implicit none
  if (.not. has_overlap) return
  raytrace_to_tau          => raytrace_to_tau_clump_overlap
  raytrace_to_edge         => raytrace_to_edge_clump_overlap
  raytrace_to_edge_tau_gas => raytrace_to_edge_tau_gas_clump_overlap
  raytrace_to_edge_column  => raytrace_to_edge_column_clump_overlap
  raytrace_to_dist         => raytrace_to_dist_clump_overlap
  raytrace_to_dist_tau_gas => raytrace_to_dist_tau_gas_clump_overlap
  raytrace_to_dist_column  => raytrace_to_dist_column_clump_overlap
  if (par%use_stokes) then
     scatter_resonance => scatter_resonance_clump_stokes
  else
     scatter_resonance => scatter_resonance_clump_nostokes
  end if
  if (mpar%p_rank == 0) write(*,'(A)') &
     '  [overlap] procedure pointers upgraded to overlap-aware variants'
  end subroutine setup_clump_overlap
  !+++++++++++++++++++++++++++++++++++++++++++
end module setup_mod
