module define
  use, intrinsic :: iso_fortran_env, only: real32, real64, real128, int8, int16, int32, int64
public

!! kind parameter for single and double precision (6 and 15 significant decimal digits)
!! precision of 32-, 64-, and 128-bit reals
!  integer, parameter :: sp = selected_real_kind(6, 37)
!  integer, parameter :: dp = selected_real_kind(15, 307)
!  integer, parameter :: qp = selected_real_kind(33, 4931)
!! precision of 32-, 64- bit integers
!  integer, parameter :: i4b = selected_int_kind(r=9)
!  integer, parameter :: i8b = selected_int_kind(r=18)
  integer, parameter :: sp  = real32
  integer, parameter :: dp  = real64
  integer, parameter :: qp  = real128
  integer, parameter :: i4b = int32
  integer, parameter :: i8b = int64

! working precision
! Note that (1) iwp (integer working precision) applies only to seed of KISS random number generator.
!           (2) nphotons is always 64-bit integer.
!           (3) other integer variables are always 32-bit integers.
!  integer, parameter :: wp  = sp
!  integer, parameter :: iwp = i4b
  integer, parameter :: wp  = dp
  integer, parameter :: iwp = i8b

! tinest = the smallest positive number
! eps    = the least positive number
!          that added to 1 returns a number that is greater than 1
! hugest = the hugest positive number
  real(kind=wp), parameter :: tinest = tiny(0.0_wp)
  real(kind=wp), parameter :: eps    = epsilon(0.0_wp)
  real(kind=sp), parameter :: eps_sp = epsilon(0.0_sp)
  real(kind=dp), parameter :: eps_dp = epsilon(0.0_dp)
  real(kind=wp), parameter :: hugest = huge(1.0_wp)

! Early-exit optical depth of the photon-transport tau integrals used by the
! peel-off (raytrace_to_edge*/raytrace_to_dist* in raytrace_car, raytrace_amr
! and raytrace_clump).  A peel-off weight carries exp(-tau); beyond tau = 300,
! exp(-tau) < 5e-131, so further accumulation cannot change any result and
! only burns CPU.  Until 2026-10-20 the threshold was 745.2, where exp(-tau)
! underflows in double precision.  Lowering it to 300 (the value RT-scat uses)
! cut a static clumpy sphere (f_c = 10, N_HI = 1e18, 1e6 photons, 144 ranks)
! from 76.3 to 42.2 min with the spectra unchanged, since peel-off rays from
! inside optically thick clumps no longer cross extra clumps between tau = 300
! and 745.  Sight-line tau outputs are integrated without this cap.
  real(kind=wp), parameter :: tau_huge = 300.0_wp

! define NaN
  real(real64),  parameter :: nan64 = transfer(-2251799813685248_int64, 1._real64)
  real(real32),  parameter :: nan32 = transfer(-4194304_int32, 1._real32)

! numerical values
  real(kind=wp), parameter :: pi      = 3.141592653589793238462643383279502884197_wp
  real(kind=wp), parameter :: twopi   = 6.283185307179586476925286766559005768394_wp
  real(kind=wp), parameter :: fourpi  = 12.56637061435917295385057353311801153679_wp
  real(kind=wp), parameter :: halfpi  = pi/2.0_wp
  real(kind=wp), parameter :: sqrttwo = sqrt(2.0_wp)
  real(kind=wp), parameter :: three_over_four = 3.0_wp/4.0_wp, &
                              three_over_two  = 3.0_wp/2.0_wp, &
                              one_over_three  = 1.0_wp/3.0_wp, &
                              two_over_three  = 2.0_wp/3.0_wp, &
                              one_over_sqrt2  = 1.0_wp/sqrt(2.0_wp)

! conversion factor (radian to degree, degree to radian)
  real(kind=wp), parameter :: rad2deg = 180.0_wp/pi
  real(kind=wp), parameter :: deg2rad = pi/180.0_wp

! distances
  real(kind=wp), parameter :: pc2cm  = 3.0856776e18_wp
  real(kind=wp), parameter :: kpc2cm = pc2cm * 1e3_wp
  real(kind=wp), parameter :: au2cm  = 1.4960e13_wp
  real(kind=wp), parameter :: ang2m  = 1.0e-10_wp
  real(kind=wp), parameter :: ang2km = 1.0e-13_wp
  real(kind=wp), parameter :: um2m   = 1.0e-6_wp
  real(kind=wp), parameter :: um2km  = 1.0e-9_wp

! speedc      = speed of light in km/s
! h_planck    = Planck's constant in m^2 kg/s
! massH       = Hydrogen mass in kg
! wavelength_LyaH = Lya H line (2S1/2-2P1/2) wavelength in um.
  real(kind=wp), parameter :: speedc      = 2.99792458e5_wp
  real(kind=wp), parameter :: h_planck    = 6.62607004e-34_wp
  real(kind=wp), parameter :: massH       = 1.6737236e-27_wp
  real(kind=wp), parameter :: wavelength_LyaH = 0.1215673123130_wp

! maximum number of observers
  integer, parameter :: MAX_OBSERVERS = 181

! photon type
  type photon_type
     integer(int64):: id
     real(kind=wp) :: nscatt_gas
     real(kind=wp) :: nscatt_dust
     real(kind=wp) :: x,y,z
     real(kind=wp) :: kx,ky,kz
     real(kind=wp) :: mx,my,mz
     real(kind=wp) :: nx,ny,nz
     integer       :: icell,jcell,kcell
     integer       :: icell_amr   = 0       ! AMR leaf cell index (AMR mode only)
     integer       :: icell_clump = 0       ! current/owner clump index (0 = vacuum; clump mode only;
                                            !  overlap path: set to opacity-sampled owner at scatter time)
     !--- photon band index (ly_beta fluorescence, line_type = 8):
     !--- 1 = resonance band (Ly-beta; existing machinery; default for all lines)
     !--- 2 = H-alpha band (dust-only opacity; xfreq is the LAB-frame frequency
     !---     in REFERENCE Doppler units from birth and is never updated again)
     integer       :: iband       = 1
     real(kind=wp) :: xfreq
     real(kind=wp) :: xfreq_ref
     real(kind=wp) :: wgt
     real(kind=wp) :: vfy_shear
     logical       :: inside
     ! Stokes parameters
     real(kind=wp) :: I,Q,U,V
     !--- for par%source_geometry = 'stellar_illumination'
     real(kind=wp) :: nrejected   = 0.0_wp
     real(kind=wp) :: flux_factor = 1.0_wp
     !--- to pass scattering parameters to peeling-off routine.
     real(kind=wp) :: E1 = 0.0_wp
     real(kind=wp) :: E2 = 1.0_wp
     real(kind=wp) :: E3 = 2.0_wp/3.0_wp
  end type photon_type

! cylindrical grid type
! nr, np, nz          - number of cells
! rface, pface, zface - locations of cell faces
! opacity             - opacity per unit length
  type grid_type
     integer :: nx,ny,nz,nr
     integer :: nxfreq
     integer :: i0 = 0, j0 = 0, k0 = 0
     real(kind=wp) :: rmin = -999.0
     real(kind=wp) :: rmax
     real(kind=wp) :: xmin,xmax,xrange
     real(kind=wp) :: ymin,ymax,yrange
     real(kind=wp) :: zmin,zmax,zrange
     real(kind=wp) :: dx,dy,dz,dr
     real(kind=wp) :: xfreq_min, xfreq_max, dxfreq, dwave
     real(kind=wp) :: Dfreq_ref
     real(kind=wp) :: voigt_amean, Dfreq_mean
     real(kind=wp) :: xcrit, xcrit2
     real(kind=wp), pointer :: xfreq(:)       => null()
     real(kind=wp), pointer :: velocity(:)    => null()
     real(kind=wp), pointer :: wavelength(:)  => null()
     real(kind=wp), pointer :: xface(:)       => null()
     real(kind=wp), pointer :: yface(:)       => null()
     real(kind=wp), pointer :: zface(:)       => null()
     real(kind=wp), pointer :: vfx(:,:,:)     => null()
     real(kind=wp), pointer :: vfy(:,:,:)     => null()
     real(kind=wp), pointer :: vfz(:,:,:)     => null()
     real(kind=wp), pointer :: Dfreq(:,:,:)   => null()
     real(kind=wp), pointer :: voigt_a(:,:,:) => null()
     real(kind=wp), pointer :: rhokap(:,:,:)  => null()
     real(kind=wp), pointer :: Jin(:)         => null()
     real(kind=wp), pointer :: Jout(:)        => null()
     !--- Jmu(xfreq, mu) = escaped spectrum binned by mu = cos(theta_z)
     real(kind=wp), pointer :: Jmu(:,:)       => null()
     real(kind=wp), pointer :: rhokapD(:,:,:) => null()
     real(kind=wp), pointer :: Jabs(:)        => null()
     !--- Ly-beta fluorescence (line_type = 8): band-2 (H-alpha) spectral grid
     !--- and escaped/absorbed spectra. The band-2 axis is in H-alpha Doppler
     !--- units (v_th identical to band 1, so the velocity range maps 1:1).
     integer                :: nxfreq_Ha = 0
     real(kind=wp)          :: xfreq_min_Ha = 0.0_wp, xfreq_max_Ha = 0.0_wp
     real(kind=wp)          :: dxfreq_Ha = 0.0_wp, dwave_Ha = 0.0_wp
     real(kind=wp), pointer :: Jout_Ha(:)     => null()
     real(kind=wp), pointer :: Jabs_Ha(:)     => null()
     !--- for exoplanet atmosphere model.
     integer(int8), pointer :: mask(:,:,:)    => null()
     real(kind=wp), pointer :: Jabs2(:)       => null()
     !--- emissivity
     real(kind=wp), pointer, contiguous :: Pem(:,:,:)  => null()
     real(kind=wp), pointer, contiguous :: Pem1D(:)    => null()
     real(kind=wp), pointer, contiguous :: Pwgt(:,:,:) => null()
     real(kind=wp), pointer, contiguous :: Pwgt1D(:)   => null()
     integer,       pointer             :: alias(:)    => null()
#if defined (CALCJ) || defined (CALCP) || defined (CALCPnew)
     !--- 3 for 3D, 2 for cylinder, 1 for sphere, -1 for plane-parallel
     integer               :: geometry_JPa      = huge(1)
     ! cell indices for radial coordinate (spherical or cylindrical).
     integer(int32), pointer :: ind_sph(:,:,:)  => null()
     integer(int32), pointer :: ind_cyl(:,:)    => null()
     integer(int32), pointer :: ncount_plane(:) => null()
     integer(int32), pointer :: ncount_sph(:)   => null()
     integer(int32), pointer :: ncount_cyl(:,:) => null()
     integer(int32), pointer :: ncount3D(:,:,:) => null()
#endif
#ifdef CALCJ
     real(kind=dp), pointer :: J(:,:,:,:)     => null()
     ! 1D profiles (z or radial profiles)
     real(kind=wp), pointer :: J1(:,:)        => null()
     ! 2D profiles (z and radial profiles for a cylindrically symmetric case)
     real(kind=wp), pointer :: J2(:,:,:)      => null()
#endif
#ifdef CALCP
     real(kind=dp), pointer :: Pa(:,:,:)      => null()
     ! 1D profiles (z or radial profiles)
     real(kind=wp), pointer :: P1(:)          => null()
     ! 2D profiles (z and radial profiles for a cylindrically symmetric case)
     real(kind=wp), pointer :: P2(:,:)        => null()
     !--- Ly-beta (line_type = 8) conversion-rate maps: same shapes, binning,
     !--- and normalization as Pa/P1/P2, accumulated at conversion events only.
     real(kind=dp), pointer :: Pc(:,:,:)      => null()
     real(kind=wp), pointer :: Pc1(:)         => null()
     real(kind=wp), pointer :: Pc2(:,:)       => null()
#endif
#ifdef CALCPnew
     real(kind=dp), pointer :: Pa_new(:,:,:)  => null()
     ! 1D profiles (z or radial profiles)
     real(kind=wp), pointer :: P1_new(:)      => null()
     ! 2D profiles (z and radial profiles for a cylindrically symmetric case)
     real(kind=wp), pointer :: P2_new(:,:)    => null()
#endif
     ! Pa and J should be always defined as double precision (2017-04-25, 05-24).
     ! Pa: single precision results in saturation.
     ! J : scattering distance is too short so that the disatnce is virtually zero with single precision.
  end type grid_type

! input parameters
  type params_type
     integer(kind=int64) :: nphotons = 1e5
     integer       :: nprint       = 1e7
     real(kind=wp) :: no_photons   = 1e5
     real(kind=wp) :: no_print     = 0
     integer       :: iseed        = 0
     !--- launch_sequence = 'sobol': the launch variables (frequency, multiplet
     !--- component, direction, source position) and the first-flight optical
     !--- depth come from an Owen-scrambled Sobol point addressed by the global
     !--- photon number (qmc_mod); later draws stay on the Mersenne Twister.
     !--- 'random' (default) uses the Mersenne Twister throughout.
     !--- qmc_seed keys the scramble; 0 = drawn from /dev/urandom by rank 0, so
     !--- successive out_merge runs are independent replicates.
     character(len=8) :: launch_sequence = 'random'
     integer          :: qmc_seed        = 0
     real(kind=wp) :: luminosity   = 1.0
     real(kind=wp) :: temperature  = 1d4
     real(kind=wp) :: temperature0 = -999.0
     real(kind=wp) :: bturb        = -999.0
     real(kind=wp) :: Dfreq0       = -999.0  ! Doppler frequency for the photon source
     real(kind=wp) :: voigt_a0     = -999.0  ! voigt_a parameter for the photon source
     !--- Now, the code can deal with lines that have the same structure with Ly_alpha (2021.06.29).
     !--- tau0 and N_gas are reagared to be taumax and N_gasmax, respectively.
     character(len=20) :: line_id  = 'ly_alpha'
     logical       :: fine_structure = .false.
     !-- He I 10833 coherent (frequency-dependent) E1/E3 via Real-Phi
     !-- polynomial form (Seon, scatter_matrix_HeI memo, eqs 29 & 30 bottom line).
     !-- When .false. the legacy component-by-component incoherent (E1,E2,E3) values are used.
     logical       :: HeI_coherent   = .false.
     !-- Hydrogen + Deuterium combined Ly-α (line_id = 'ly_alpha_HD').
     !-- include_deuterium=.true. with line_id='ly_alpha' is promoted to 'ly_alpha_HD'.
     logical       :: include_deuterium = .false.
     real(kind=wp) :: D_to_H_ratio      = 1.5e-5_wp   ! cosmic primordial number ratio n_D/n_H
     real(kind=wp) :: taumax       = -999.0
     real(kind=wp) :: tauhomo      = -999.0
     real(kind=wp) :: tau0         = -999.0
     real(kind=wp) :: N_HImax      = -999.0
     real(kind=wp) :: N_HIhomo     = -999.0
     real(kind=wp) :: N_HI         = -999.0
     real(kind=wp) :: N_gasmax     = -999.0
     real(kind=wp) :: N_gashomo    = -999.0
     real(kind=wp) :: atau3
     !--- parameter for Hubble-like expansion
     real(kind=wp) :: Vexp          = 0.0_wp
     !--- parameter for parallel velocity
     real(kind=wp) :: Vx            = 0.0_wp
     real(kind=wp) :: Vy            = 0.0_wp
     real(kind=wp) :: Vz            = 0.0_wp
     !--- parameters for Song, Seon, & Hwang (2020) model
     real(kind=wp) :: Vpeak         = 0.0_wp
     real(kind=wp) :: rpeak         = 0.0_wp
     real(kind=wp) :: DeltaV        = 0.0_wp
     real(kind=wp) :: source_rscale = 0.0_wp
     real(kind=wp) :: sersic_m      = 1.0_wp
     real(kind=wp) :: Reff          = 0.0_wp
     !--- parameters for the rotating galaxy halo model in Kym et al. (2026, arXiv:2609.08396), Eq. (1).
     real(kind=wp) :: Vrot          = 0.0_wp
     real(kind=wp) :: rinner        = 0.0_wp
     !---
     logical       :: comoving_source  = .true.
     logical       :: recoil           = .false.
     logical       :: core_skip        = .false.
     logical       :: core_skip_global = .false.
     !--- grid geometry parameters (default geometry is a rectagle, 2020.08.28)
     logical       :: xyz_symmetry    = .false.
     logical       :: xy_symmetry     = .false.
     logical       :: xy_periodic     = .false.
     !--- 3 for 3D, 2 for cylinder, 1 for sphere, -1 for plane-parallel
     integer            :: geometry_JPa  = huge(1)
     character(len=128) :: geometry      = ''
     character(len=128) :: velocity_type = ''
     !--- grid parameters
     integer       :: nx   = 1
     integer       :: ny   = 1
     integer       :: nz   = 11
     integer       :: nr   = -999
     real(kind=wp) :: xmax = 1.0_wp
     real(kind=wp) :: ymax = 1.0_wp
     real(kind=wp) :: zmax = 1.0_wp
     real(kind=wp) :: xmin = nan64
     real(kind=wp) :: ymin = nan64
     real(kind=wp) :: zmin = nan64
     real(kind=wp) :: rmin = -999.0
     real(kind=wp) :: rmax = -999.0
     real(kind=wp) :: source_rmax = -999.0_wp
     !--- density scale / profile
     real(kind=wp) :: density_rscale = -999.9_wp
     real(kind=wp) :: density_zscale = -999.9_wp
     real(kind=wp) :: density_alpha  = 0.0_wp   ! power-law index: n(r) = n0*(rmax/r)^density_alpha
     real(kind=wp) :: velocity_alpha = 1.0_wp   ! power-law index: v(r) = Vexp*(r/rmax)^velocity_alpha
     real(kind=wp) :: cone_opening   = 0.0_wp   ! bicone half-opening angle [deg]; 0 = full sphere
     !--- location of a point source
     real(kind=wp) :: xs_point = 0.0_wp
     real(kind=wp) :: ys_point = 0.0_wp
     real(kind=wp) :: zs_point = 0.0_wp
     !--- frequency, wavelength, and velocity range parameters
     real(kind=wp) :: xfreq0       = 0.0_wp
     real(kind=wp) :: xfreq_min    = nan64
     real(kind=wp) :: xfreq_max    = nan64
     integer       :: nxfreq       = 121
     real(kind=wp) :: velocity_min = nan64
     real(kind=wp) :: velocity_max = nan64
     integer       :: nvelocity    = 0
     real(kind=wp) :: wavelength_min = nan64
     real(kind=wp) :: wavelength_max = nan64
     integer       :: nwavelength    = 0
     !--- TIGRESS model
     !--- background y-velocity due to shearing box
     !--- vy0 = -q * Omega * x (Omega in km/s/kpc and x in kpc)
     !--- q   = 1 (flat rotation).
     real(kind=wp) :: q         = 1.0_wp
     real(kind=wp) :: Omega     = 0.0_wp
     !--- continuum parameters
     logical       :: continuum_normalize = .true.
     real(kind=wp) :: source_zscale       = 0.0_wp
     real(kind=wp) :: distance2cm          = -999.9_wp
     real(kind=wp) :: gaussian_sigma_vel   = 12.843374_wp  ! Gaussian sigma [km/s] for spectral_type='gaussian'
     real(kind=wp) :: gaussian_FWHM_vel   = -999.0_wp     ! Gaussian FWHM [km/s]; used by 'gaussian' and 'continuum+gaussian' (default 150 for continuum+gaussian)
     real(kind=wp) :: EW_line             = 0.0_wp         ! equivalent width [Angstrom] for 'continuum+gaussian'
     real(kind=wp) :: f_line              = 0.0_wp         ! (internal) line photon fraction for 'continuum+gaussian'
     character(len=128) :: distance_unit   = ''
     character(len=128) :: source_geometry = 'point'
     !character(len=128) :: spectral_type   = 'monochromatic'
     character(len=128) :: spectral_type   = 'voigt'
     !--- clump medium parameters
     logical       :: use_clump_medium  = .false.
     real(kind=wp) :: clump_radius      = -1.0_wp  ! clump radius [code units]
     real(kind=wp) :: clump_N_clumps    = -1.0_wp  ! number of clumps (specify one of three)
     real(kind=wp) :: clump_f_vol       = -1.0_wp  ! volume filling factor
     real(kind=wp) :: clump_f_cov       = -1.0_wp  ! covering factor
     real(kind=wp) :: clump_tau0        = -1.0_wp  ! line-center tau: clump center to surface
     real(kind=wp) :: clump_NHI         = -1.0_wp  ! clump HI column density [cm^-2], individual clump center to its surface
     real(kind=wp) :: clump_nH          = -1.0_wp  ! clump HI density [cm^-3]
     real(kind=wp) :: clump_temperature = -1.0_wp  ! clump temperature [K] (default: par%temperature)
     real(kind=wp) :: clump_sigma_v     =  0.0_wp  ! Gaussian sigma of clump bulk velocity [km/s]
     logical       :: save_clump_info   = .false.  ! save clump positions/velocities to FITS
     !--- clump-placement constraint:
     !       .true.  (default) -> reject any clump that would protrude outside
     !                            the outer sphere (r_center + R_clump > rmax)
     !                            or, when par%rmin > 0, inside the inner
     !                            sphere (r_center - R_clump < par%rmin).
     !       .false.           -> only the clump center is required to lie
     !                            inside [par%rmin, rmax]; clumps can spill
     !                            past either boundary.
     !    The inner radius is the system-level par%rmin (default -999, treated
     !    as 0 in clump placement) so a hollow-shell medium can be configured
     !    via the same parameter used by the Cartesian grid mode.
     logical       :: clump_fully_inside   = .true.
     !--- When .true., skip RSA overlap rejection so internally generated clumps
     !    may overlap. check_has_overlap() is called after placement and, if
     !    overlaps are detected, the overlap-aware raytrace is used automatically.
     logical       :: clump_allow_overlap  = .false.
     !--- radial-profile inputs. When all three profiles are 'constant'
     !    (default), the uniform clump behavior is used.
     !    Each axis selects its own shape independently:
     !       'constant'    : value uniform in r (default)
     !       'powerlaw'    : f(r) = (r/r0)**(-alpha) for r >= r0; = 1 for r < r0
     !       'gaussian'    : f(r) = exp(-(r/r0)**2)
     !       'exponential' : f(r) = exp(-r/r0)
     !       'file'        : interpolated from clump_profile_file
     character(len=32) :: clump_radius_profile  = 'constant'
     character(len=32) :: clump_density_profile = 'constant'   ! n_H(r) inside clump
     character(len=32) :: clump_number_profile  = 'constant'   ! n_cl(r) (spatial number density)
     real(kind=wp)     :: clump_radius_alpha    = 0.0_wp
     real(kind=wp)     :: clump_radius_r0       = 0.0_wp
     real(kind=wp)     :: clump_density_alpha   = 0.0_wp
     real(kind=wp)     :: clump_density_r0      = 0.0_wp
     real(kind=wp)     :: clump_number_alpha    = 0.0_wp
     real(kind=wp)     :: clump_number_r0       = 0.0_wp
     real(kind=wp)     :: clump_radius_min      = -1.0_wp  ! optional clamp on r_cl(r); <0 = unset
     real(kind=wp)     :: clump_radius_max_in   = -1.0_wp  ! optional clamp on r_cl(r); <0 = unset
     character(len=1024):: clump_profile_file    = ''       ! tabulated profile (when any axis = 'file')
     !--- if non-empty, init_clumps reads the clump population from this FITS
     !    file (typically produced by the standalone make_clumps.x driver) and
     !    skips internal RSA generation. The file must have the same column
     !    layout as `_clumps.fits.gz`: X/Y/Z [code units], VX/VY/VZ [km/s],
     !    R_CLUMP, RHOKAP, TEMP. Header keyword SPHERE_R must match par%rmax.
     character(len=1024):: clump_input_file      = ''
     !--- grid type: 'car' = Cartesian (default), 'amr' = AMR octree, 'clump' = clump
     !    medium; equivalent to use_amr_grid / use_clump_medium (as in LaRT_v2.10)
     character(len=8)   :: grid_type       = 'car'
     !--- AMR grid parameters
     logical            :: use_amr_grid    = .false.
     character(len=128) :: amr_type        = 'generic'  ! 'generic' (RAMSES direct read removed; use converter)
     character(len=1024) :: amr_file        = ''        ! generic AMR file path
     integer            :: amr_snapnum     = 0         ! (deprecated) RAMSES snapshot number
     !--- Extended AMR physics parameters
     !    These control how LaRT computes physical quantities when optional
     !    columns (metallicity, xHI, n_e, n_ion, emissivity, ndust) are
     !    absent from the generic AMR input file.  When the file provides
     !    a column, LaRT uses it directly regardless of these settings.
     character(len=32)  :: ionization_model  = 'cie_formula'
       ! 'cie_formula'  : single-formula CIE (existing default)
       ! 'cie_table'    : CIE from Gnat & Sternberg 2007 table
       ! 'full_neutral' : xHI = 1 everywhere
       ! 'from_file'    : require xHI column (error if absent)
     character(len=32)  :: dust_model        = 'global_dgr'
       ! 'global_dgr'   : use par%DGR globally (existing default)
       ! 'laursen09'    : Laursen+09 metallicity-based dust
       ! 'from_file'    : require ndust column (error if absent)
     character(len=32)  :: emissivity_model  = 'none'
       ! 'none'         : no physics-based emissivity (existing default)
       ! 'caseB'        : Case B recombination + collisional excitation
       ! 'from_file'    : require emissivity column (error if absent)
     character(len=32)  :: ion_model         = 'none'
       ! 'none'         : not applicable (Lya uses nHI from ionization_model)
       ! 'solar_cie'    : solar abundances (Asplund+09) * CIE ion fractions
       ! 'from_file'    : require n_ion column (error if absent)
     real(kind=wp)      :: metallicity_global = -1.0_wp
       ! Global metallicity (Z, mass fraction).  Negative = unset.
       ! Used by 'laursen09' dust and 'solar_cie' ion models when no
       ! metallicity column is present in the file.
     real(kind=wp)      :: Z_ref              = 0.0134_wp
       ! Reference solar metallicity for DGR scaling (Asplund+09)
     real(kind=wp)      :: f_ion_dust         = 0.01_wp
       ! Fraction of ionized-gas dust (Laursen+09)
     !--- input/output filename related
     !--- par%out_file without its extension (directory kept); the stem of
     !--- every derived output file
     character(len=1024) :: base_name       = ''
     character(len=1024) :: out_file        = ''
     logical            :: out_merge       = .false.
     integer            :: out_bitpix      = 0    ! 0=auto, -32=float32, -64=float64
     !--- output file format: 'fits' (default; .fits.gz) or 'hdf5' (.h5).
     !    Used by all write_output_* routines to pick the right extension
     !    when constructing derived filenames (peeloff, sightline, ...).
     character(len=8)   :: file_format     = 'hdf5'
     !--- master-slave mode, dust weighting method, stokes
     !--- photons handed to a worker at a time in master-slave mode;
     !--- <= 0 (default): chosen in setup from nphotons and the number of workers
     integer(int64):: num_send_at_once     = 0
     logical       :: use_master_slave     = .true.
     logical       :: use_reduced_wgt      = .false.
     logical       :: use_stokes           = .false.
     !--- Composit bias sampling (=1) for par%source_geometry = 'diffuse_emissivity'
     integer       :: sampling_method      = 1
     real(kind=wp) :: f_composite          = 0.5_wp
     !--- output-related parameters
     logical       :: save_all         = .false.
     logical       :: save_Jin         = .true.
     logical       :: save_Jabs        = .true.
     !--- save Jmu(xfreq, mu) where mu = cos(theta_z) of escape direction
     logical       :: save_Jmu         = .false.
     integer       :: nmu              = 11
     real(kind=wp) :: mu_min           = -1.0_wp     ! derived in setup
     real(kind=wp) :: dmu              = 0.0_wp      ! derived in setup
     logical       :: save_backup      = .false.
     logical       :: save_direc0      = .false.
     logical       :: save_all_photons = .false.
     logical       :: save_input_grid  = .false.
     logical       :: save_peeloff     = .false.
     logical       :: save_peeloff_2D  = .false.
     logical       :: save_peeloff_3D  = .true.
     logical       :: save_sightline_tau  = .false.
     logical       :: save_dust_scattered = .false.
     integer       :: intensity_unit     = -999
     !--- Collisional Ionization Equilibrium
     logical       :: use_cie_condition = .false.
     !--- Dust-related parameters
     real(kind=wp) :: hgg           = 0.6761
     real(kind=wp) :: albedo        = 0.3253
     real(kind=wp) :: cext_dust     = 1.6059e-21
     real(kind=wp) :: DGR           = 0.0
     !--- Ly-beta fluorescence (line_id = 'ly_beta', line_type = 8).
     !--- Band 2 = H-alpha (dust-only transport); band 3 = two-photon continuum
     !--- (analytic tally only, no transport).
     integer       :: nxfreq_Ha    = 0            ! band-2 freq bins (0 -> inherit nxfreq)
     real(kind=wp) :: xfreq_max_Ha = 0.0_wp       ! band-2 |xfreq| range (0 -> inherit band 1)
     integer       :: ny_2gam      = 101          ! two-photon y bins over (0,1); 0 disables
     real(kind=wp) :: cext_dust_Ha = 3.801e-22_wp ! Draine 2003 R_V=3.1 at 6562 A [cm^2/H]
     real(kind=wp) :: albedo_Ha    = 0.6741_wp    ! Draine 2003 R_V=3.1 at 6562 A
     real(kind=wp) :: hgg_Ha       = 0.4967_wp    ! Draine 2003 R_V=3.1 at 6562 A
     logical       :: transport_2gamma = .false.  ! reserved (fatal if .true.)
     real(kind=wp) :: R_Ha         = 0.0_wp       ! derived: cext_dust_Ha/cext_dust
     !--- Ly-beta weight bookkeeping for each band (not input parameters; accumulated
     !--- per rank during the run and MPI-reduced like nscatt_gas).
     real(kind=wp) :: W_conv = 0.0_wp   ! total 3p->2s conversion weight
     real(kind=wp) :: W_esc1 = 0.0_wp   ! band-1 (Ly-beta) escaped weight
     real(kind=wp) :: W_abs1 = 0.0_wp   ! band-1 (Ly-beta) dust-absorbed weight
     real(kind=wp) :: W_esc2 = 0.0_wp   ! band-2 (H-alpha) escaped weight
     real(kind=wp) :: W_abs2 = 0.0_wp   ! band-2 (H-alpha) dust-absorbed weight
     !--- Molecular hydrogen (H2) effect on Lyman-alpha (line_id = 'ly_alpha').
     !--- Phase 1: Neufeld two-line pumping (R(6), P(5)) by uniform H2 with a single
     !--- H2 temperature and a constant molecular fraction. h2_model = 'none' (default)
     !--- skips the whole H2 path => bit-identical to runs without H2.
     character(len=8) :: h2_model    = 'none'      ! 'none' | 'neufeld' | 'lte'
     real(kind=wp) :: f_H2           = 0.0_wp      ! constant molecular fraction n_H2/n_HI
     real(kind=wp) :: h2_temperature = 1000.0_wp   ! H2 molecular temperature [K]
                                                   ! (LTE level populations + H2 Doppler width)
     logical       :: h2_pure_absorption = .false. ! .true. => p_scat = 0 (Neufeld destruction limit)
     logical       :: h2_hi_width = .false.        ! benchmark: force H2 line to the H I Doppler
                                                   ! width (Neufeld point-in-sigma approx); default
                                                   ! .false. uses the physical (narrower) H2 width
     character(len=1024) :: h2_data_dir = ''        ! dir holding energy_X.dat (default: <exe>/data/h2)
     !--- H2 weight bookkeeping (not inputs; accumulated per rank, MPI-reduced).
     real(kind=wp) :: W_H2abs  = 0.0_wp            ! Lya weight destroyed by H2 (fluorescence)
     real(kind=wp) :: W_H2scat = 0.0_wp            ! H2 resonance-scatter events (photon kept)
     !--- (pumping weights for each line live in h2_mod%W_H2pump; an allocatable field
     !--- here would break the params namelist read.)
     character(len=1024) :: scatt_mat_file = ''
     character(len=1024) :: line_prof_file = ''
     integer            :: line_prof_file_type = 0
     !--- external density file
     character(len=1024) :: input_field = ''
     character(len=1024) :: dens_file  = ''
     character(len=1024) :: temp_file  = ''
     character(len=1024) :: velo_file  = ''
     character(len=1024) :: emiss_file = ''
     character(len=1024) :: cart_file  = ''  ! all-in-one Cartesian grid file (HDF5/FITS)
     character(len=1024) :: star_file  = ''
     integer            :: reduce_factor = 1
     integer            :: centering     = 0
     !--- number of scatterings, excutiona time, these are not input parameters.
     real(kind=wp) :: nscatt_gas  = 0.0_wp
     real(kind=wp) :: nscatt_dust = 0.0_wp
     real(kind=wp) :: nscatt_tot  = 0.0_wp
     real(kind=wp) :: exetime     = 0.0_wp
     real(kind=wp) :: nrejected       = 0.0_wp
     real(kind=wp) :: acceptance_rate = 1.0_wp
     !--- for source_geometry = 'stellar_illumination'
     !--- Eddington Limb Darkening Function is the default.
     integer       :: stellar_limb_darkening  = 2
     real(kind=wp) :: distance_star_to_planet = 0.0_wp
     real(kind=wp) :: stellar_radius          = 0.0_wp
     real(kind=wp) :: flux_factor             = 0.0_wp
     !--- parameters for PEELING-OFF
     integer :: nobs = 1
     integer :: nxim = 0
     integer :: nyim = 0
     logical :: save_radial_profile = .false.
     real(kind=wp) :: distance                         = nan64
     real(kind=wp) :: inclination_angle(MAX_OBSERVERS) = nan64
     real(kind=wp) :: position_angle(MAX_OBSERVERS)    = nan64
     real(kind=wp) :: phase_angle(MAX_OBSERVERS)       = nan64
     real(kind=wp) :: alpha(MAX_OBSERVERS) = nan64
     real(kind=wp) :: beta(MAX_OBSERVERS)  = nan64
     real(kind=wp) :: gamma(MAX_OBSERVERS) = nan64
     real(kind=wp) :: obsx(MAX_OBSERVERS)  = nan64
     real(kind=wp) :: obsy(MAX_OBSERVERS)  = nan64
     real(kind=wp) :: obsz(MAX_OBSERVERS)  = nan64
     real(kind=wp) :: dxim = nan64
     real(kind=wp) :: dyim = nan64
     real(kind=wp) :: rotation_center_x = nan64
     real(kind=wp) :: rotation_center_y = nan64
     real(kind=wp) :: rotation_center_z = nan64
     !--- parameter for PEELING-OFF onto HEALPIX
     logical :: observer_located_inside = .false.
     integer :: nside = 0
     integer :: npix  = 0
  end type params_type

  !--- observer type
  type observer_type
     real(kind=wp) :: x,y,z
     real(kind=wp) :: inclination_angle = 0.0_wp
     real(kind=wp) :: position_angle    = 0.0_wp
     real(kind=wp) :: phase_angle       = 0.0_wp
     real(kind=wp) :: alpha             = nan64
     real(kind=wp) :: beta              = nan64
     real(kind=wp) :: gamma             = nan64
     real(kind=wp) :: distance          = -999.9_wp
     real(kind=wp) :: rmatrix(3,3)
     integer       :: nxim, nyim
     integer       :: nxfreq
     real(kind=wp) :: dxim,dyim
     real(kind=wp) :: steradian_pix
     real(kind=wp), pointer :: tau_gas(:,:,:) => null()
     real(kind=wp), pointer :: N_gas(:,:)     => null()
     real(kind=wp), pointer :: tau_dust(:,:)  => null()
     real(kind=wp), pointer :: scatt_dust(:,:,:) => null()
     real(kind=wp), pointer :: scatt(:,:,:)      => null()
     !--- Ly-beta (line_type = 8): band-2 (H-alpha) peel-off cube
     !--- peel_Ha(nxfreq_Ha, nxim, nyim); direct fluorescent + dust-scattered peel.
     real(kind=wp), pointer :: peel_Ha(:,:,:)    => null()
     real(kind=wp), pointer :: direc(:,:,:)      => null()
     real(kind=wp), pointer :: direc0(:,:,:)     => null()
     real(kind=wp), pointer :: I(:,:,:)       => null()
     real(kind=wp), pointer :: Q(:,:,:)       => null()
     real(kind=wp), pointer :: U(:,:,:)       => null()
     real(kind=wp), pointer :: V(:,:,:)       => null()
     real(kind=wp), pointer :: scatt_2D(:,:)  => null()
     real(kind=wp), pointer :: direc_2D(:,:)  => null()
     real(kind=wp), pointer :: direc0_2D(:,:) => null()
     real(kind=wp), pointer :: I_2D(:,:)      => null()
     real(kind=wp), pointer :: Q_2D(:,:)      => null()
     real(kind=wp), pointer :: U_2D(:,:)      => null()
     real(kind=wp), pointer :: V_2D(:,:)      => null()
     real(kind=wp), pointer :: radial_pol(:)  => null()
     real(kind=wp), pointer :: radial_r(:)    => null()
     real(kind=wp), pointer :: radial_I(:)    => null()
     real(kind=wp), pointer :: radial_Q(:)    => null()
     real(kind=wp), pointer :: radial_U(:)    => null()
     real(kind=wp), pointer :: radial_V(:)    => null()
     !---The followings are needed To make HEAPIX images for observers inside the medium.
     !---We need to think about how to calculate the Stokes parameters for HEAPIX map.
     integer                :: nside, npix
     real(kind=wp), pointer :: tau_gas_heal(:,:) => null()
     real(kind=wp), pointer :: N_gas_heal(:)     => null()
     real(kind=wp), pointer :: tau_dust_heal(:)  => null()
     real(kind=wp), pointer :: scatt_heal(:,:)   => null()
     real(kind=wp), pointer :: direc_heal(:,:)   => null()
     real(kind=wp), pointer :: direc0_heal(:,:)  => null()
     real(kind=wp), pointer :: scatt_heal_2D(:)  => null()
     real(kind=wp), pointer :: direc_heal_2D(:)  => null()
     real(kind=wp), pointer :: direc0_heal_2D(:) => null()
  end type observer_type

  type all_photons_type
     real(kind=wp), pointer :: rp0(:)         => null()  !- radius (or z) of input   photon on a projected plane
     real(kind=wp), pointer :: rp(:)          => null()  !- radius (or z) of output  photon on a projected plane
     real(kind=wp), pointer :: xfreq1(:)      => null()  !- initial frequency
     real(kind=wp), pointer :: xfreq2(:)      => null()  !- final   frequency
     real(kind=wp), pointer :: nscatt_gas(:)  => null()  !- number of scatterings due to gas (HI)
     real(kind=wp), pointer :: nscatt_dust(:) => null()  !- number of scatterings due to dust
     real(kind=wp), pointer :: I(:)           => null()  !- Stokes I, weight just in case, when dust exists.
     real(kind=wp), pointer :: Q(:)           => null()  !- Stokes Q
     real(kind=wp), pointer :: U(:)           => null()  !- Stokes U
     real(kind=wp), pointer :: V(:)           => null()  !- Stokes V
  end type all_photons_type

! scattering related global variables
  type scattering_matrix_type
     integer :: nPDF
     real(kind=wp), pointer :: coss(:)      => null()
     real(kind=wp), pointer :: S11(:)       => null()
     real(kind=wp), pointer :: S12(:)       => null()
     real(kind=wp), pointer :: S33(:)       => null()
     real(kind=wp), pointer :: S34(:)       => null()
     real(kind=wp), pointer :: phase_PDF(:) => null()
     integer,       pointer :: alias(:)     => null()
  end type scattering_matrix_type

! line type, global variables
  type branch_type
     integer       :: ndown
     real(kind=wp) :: damping
     real(kind=wp), allocatable :: A21(:)
     real(kind=wp), allocatable :: Elow_Hz(:)
     real(kind=wp), allocatable :: E1(:)
     real(kind=wp), allocatable :: E2(:)
     real(kind=wp), allocatable :: E3(:)
     real(kind=wp), allocatable :: P_down(:)
     integer,       allocatable :: A_down(:)
  end type branch_type
  type line_type
     character(len=20) :: line_id   = 'ly_alpha'
     character(len=20) :: ion_id    = 'H I'
     integer           :: line_type = 1
     real(kind=wp) :: damping       = 6.265e8_wp
     real(kind=wp) :: cross0        = 0.02656_wp/sqrt(pi)*0.4126
     real(kind=wp) :: vtherm1       = 0.12843374_wp
     real(kind=wp) :: mass_amu      = 1.00797_wp
     !-- wavelength for Lyman-alpha H (1S1/2 - 2P1/2) line in um.
     !-- DnuHK_Hz = Frequency difference between 2P1/2 - 2P3/2 of Hydrogen atom in Hz.
     real(kind=wp) :: wavelength0  = wavelength_LyaH
     real(kind=wp) :: DnuHK_Hz     = 1.08e10_wp
     real(kind=wp) :: g_recoil0    = (h_planck/massH)/(wavelength_LyaH*um2m)**2
     real(kind=wp) :: E1, E2, E3
     !-- to define multiple upward transitions (maximum number of upward transitions is assumed to be 2)
     integer       :: nup          = 1
     real(kind=wp) :: f12(3)       = [0.4126_wp,  0.0_wp, 0.0_wp]
     real(kind=wp) :: delE_Hz(3)   = [0.0_wp,     0.0_wp, 0.0_wp]
     !-- to define multiple downward transitions followed by each upward transition.
     type(branch_type), allocatable :: b(:)
     !-- For line_type = 8 ('ly_beta'): vacuum wavelength [um] of the 3p->2s
     !-- H-alpha fluorescent transition (band 2).
     real(kind=wp) :: wavelength0_Ha  = 0.0_wp
     !-- For line_type = 7 ('ly_alpha_HD'): atomic data of the secondary species (deuterium).
     !-- These are populated only when line_id = 'ly_alpha_HD'; otherwise unused.
     real(kind=wp) :: wavelength0_D    = 0.0_wp     ! D Lyα rest wavelength [um]
     real(kind=wp) :: mass_amu_D       = 0.0_wp     ! D mass [amu]
     real(kind=wp) :: vtherm1_D        = 0.0_wp     ! D thermal velocity at 1 K [km/s]
     real(kind=wp) :: damping_D        = 0.0_wp     ! D damping constant [Hz]
     real(kind=wp) :: f12_D            = 0.0_wp     ! D oscillator strength (sum over fine structure)
     real(kind=wp) :: cross0_D         = 0.0_wp     ! D line-center cross section [cm^2 Hz]
     real(kind=wp) :: g_recoil0_D      = 0.0_wp     ! D recoil parameter
     !-- Cross-species precomputed constants:
     real(kind=wp) :: nD_over_nH       = 0.0_wp     ! n_D / n_H number ratio
     real(kind=wp) :: delta_nu_HD_Hz   = 0.0_wp     ! ν_D − ν_H [Hz], positive (D is bluer)
     real(kind=wp) :: ratio_Dfreq_HD   = 1.0_wp     ! Dfreq_H / Dfreq_D
     real(kind=wp) :: ratio_voigta_HD  = 1.0_wp     ! a_D / a_H
     !-- Selected species in the most recent do_resonance_HD call:
     !-- 1 = H (default), 2 = D. Read by recoil and perpendicular-velocity
     !-- corrections in scattering_*/peelingoff_* to apply species-correct factors.
     integer       :: selected_species_HD = 1
  end type line_type

! line-profile related global variables
  type line_profile_type
     integer :: nPDF
     real(kind=wp), pointer :: xfreq(:) => null()
     real(kind=wp), pointer :: PDF(:)   => null()
     integer,       pointer :: alias(:) => null()
  end type line_profile_type

! emissivity 1D profile related global variables
  type emiss_1D_profile_type
     integer :: nPDF
     real(kind=wp), pointer :: axis(:)       => null()
     real(kind=wp), pointer :: prob(:)       => null()
     real(kind=wp), pointer :: wgt(:)        => null()
     real(kind=wp), pointer :: prob_alias(:) => null()
     integer,       pointer :: alias(:)      => null()
  end type emiss_1D_profile_type

! star particles
  type star_type
     integer :: nstars
     real(kind=wp), pointer :: x(:)     => null()
     real(kind=wp), pointer :: y(:)     => null()
     real(kind=wp), pointer :: z(:)     => null()
     real(kind=wp), pointer :: lum(:)   => null()
     real(kind=wp), pointer :: prob(:)  => null()
     real(kind=wp), pointer :: wgt(:)   => null()
     integer,       pointer :: alias(:) => null()
  end type star_type

  type params_mpi
     !--- p_rank    = process (thread) rank
     !--- h_rank    = host rank (rank defined for each process of a node)
     !--- nproc     = number of total processes
     !--- hostcomm  = communicator for host
     !--- SAME_HRANK_COMM  = communicator for processes with the same h_rank
     !--- SAME_HRANK_NPROC = number of processes with the same h_rank
     integer :: p_rank
     integer :: h_rank
     integer :: nproc
     integer :: h_nproc
     integer :: hostcomm
     integer :: SAME_HRANK_COMM
     integer :: SAME_HRANK_NPROC
  end type params_mpi

  ! globar parameters
  type(params_type) :: par
  type(params_mpi)  :: mpar
  type(line_type)              :: line
  type(line_profile_type)      :: line_prof
  type(emiss_1D_profile_type)  :: emiss_prof
  type(star_type)              :: star
  type(scattering_matrix_type) :: scatt_mat
  type(all_photons_type)       :: allph
  type(observer_type), allocatable :: observer(:)

  !------------------------------------------------------------
  ! define procedure pointers
  procedure(calc_v), pointer :: calc_voigt => null()
  abstract interface
     function calc_v(grid,xfreq,icell,jcell,kcell) result(voigt_out)
     import
     type(grid_type),   intent(in) :: grid
     real(kind=wp),     intent(in) :: xfreq
     integer,           intent(in) :: icell,jcell,kcell
     real(kind=wp) :: voigt_out
     end function calc_v
  end interface

  procedure(do_reson), pointer :: do_resonance => null()
  abstract interface
     subroutine do_reson(photon,grid,uz,xfreq_atom,cost,sint,S11,S22,S12,S33,S44)
     import
     type(photon_type), intent(inout) :: photon
     type(grid_type),   intent(in)    :: grid
     real(kind=wp),     intent(out)   :: uz, xfreq_atom, cost,sint
     real(kind=wp), optional, intent(out) :: S11,S22,S12,S33,S44
     end subroutine do_reson
  end interface

  procedure(raytrace_tau), pointer :: raytrace_to_tau => null()
  abstract interface
     subroutine raytrace_tau(photon,grid,tau_in)
     import
     type(photon_type), intent(inout) :: photon
     type(grid_type),   intent(inout) :: grid
     real(kind=wp),     intent(in)    :: tau_in
     end subroutine raytrace_tau
  end interface

  procedure(raytrace_edge), pointer :: raytrace_to_edge         => null()
  procedure(raytrace_edge), pointer :: raytrace_to_edge_tau_gas => null()
  !--- Ly-beta (line_type = 8): band-2 (H-alpha) dust-only tau-to-edge raytrace.
  procedure(raytrace_edge), pointer :: raytrace_to_edge_Ha      => null()
  abstract interface
     subroutine raytrace_edge(photon,grid,tau_out)
     import
     type(photon_type), intent(in)  :: photon
     type(grid_type),   intent(in)  :: grid
     real(kind=wp),     intent(out) :: tau_out
     end subroutine raytrace_edge
  end interface

  procedure(raytrace_edge_column), pointer :: raytrace_to_edge_column => null()
  abstract interface
     subroutine raytrace_edge_column(photon,grid,N_gas,tau_dust)
     import
     type(photon_type), intent(in)  :: photon
     type(grid_type),   intent(in)  :: grid
     real(kind=wp),     intent(out) :: N_gas
     real(kind=wp),     intent(out) :: tau_dust
     end subroutine raytrace_edge_column
  end interface

  procedure(raytrace_dist), pointer :: raytrace_to_dist         => null()
  procedure(raytrace_dist), pointer :: raytrace_to_dist_tau_gas => null()
  abstract interface
     subroutine raytrace_dist(photon,grid,dist_in,tau_out)
     import
     type(photon_type), intent(in) :: photon
     type(grid_type),   intent(in) :: grid
     real(kind=wp),     intent(in) :: dist_in
     real(kind=wp),    intent(out) :: tau_out
     end subroutine raytrace_dist
  end interface

  procedure(raytrace_dist_column), pointer :: raytrace_to_dist_column => null()
  abstract interface
     subroutine raytrace_dist_column(photon,grid,dist_in,N_gaus,tau_dust)
     import
     type(photon_type), intent(in) :: photon
     type(grid_type),   intent(in) :: grid
     real(kind=wp),     intent(in) :: dist_in
     real(kind=wp),    intent(out) :: N_gaus, tau_dust
     end subroutine raytrace_dist_column
  end interface

  procedure(scatter_routine), pointer :: scatter_dust      => null()
  procedure(scatter_routine), pointer :: scatter_resonance => null()
  !--- Ly-beta (line_type = 8): band-2 (H-alpha) dust-only scattering routine.
  procedure(scatter_routine), pointer :: scatter_dust_Ha   => null()
  abstract interface
     subroutine scatter_routine(photon,grid)
     import
     type(photon_type), intent(inout) :: photon
     type(grid_type),   intent(inout) :: grid
   end subroutine scatter_routine
  end interface

  procedure(run_sim), pointer :: run_simulation => null()
  abstract interface
     subroutine run_sim(grid)
     import
     type(grid_type),   intent(inout) :: grid
     end subroutine run_sim
  end interface

  !--- peelinoff related procedures
  procedure(peel_simple_routine), pointer :: peeling_direct        => null()
  procedure(peel_simple_routine), pointer :: peeling_dust_stokes   => null()
  procedure(peel_simple_routine), pointer :: peeling_dust_nostokes => null()
  !--- Ly-beta (line_type = 8): band-2 (H-alpha) dust-scattered peel (photon,grid).
  procedure(peel_simple_routine), pointer :: peeling_dust_Ha       => null()
  abstract interface
     subroutine peel_simple_routine(photon,grid)
     import
     type(photon_type), intent(in) :: photon
     type(grid_type),   intent(in) :: grid
     end subroutine peel_simple_routine
  end interface

  !--- Ly-beta (line_type = 8): band-2 (H-alpha) direct fluorescent peel of the
  !--- newborn H-alpha photon at a conversion event (photon,grid,vel_atom).
  procedure(peel_conversion_routine), pointer :: peeling_conversion_Ha => null()
  abstract interface
     subroutine peel_conversion_routine(photon,grid,vel_atom)
     import
     type(photon_type), intent(in) :: photon
     type(grid_type),   intent(in) :: grid
     real(kind=wp),     intent(in) :: vel_atom(3)
     end subroutine peel_conversion_routine
  end interface

  procedure(peel_resonance_routine), pointer :: peeling_resonance_stokes   => null()
  procedure(peel_resonance_routine), pointer :: peeling_resonance_nostokes => null()
  abstract interface
     subroutine peel_resonance_routine(photon,grid,xfreq_atom,vel_atom)
     import
     type(photon_type), intent(in) :: photon
     type(grid_type),   intent(in) :: grid
     real(kind=wp),     intent(in) :: xfreq_atom
     real(kind=wp),     intent(in) :: vel_atom(3)
     end subroutine peel_resonance_routine
  end interface

  !--- observer related procedures
  procedure(obs_routine), pointer :: observer_create  => null()
  procedure(obs_routine), pointer :: observer_destroy => null()
  abstract interface
     subroutine obs_routine()
     import
     end subroutine obs_routine
  end interface

  !--- make_sightline related procedures
  procedure(cal_sightline_tau), pointer :: make_sightline_tau  => null()
  abstract interface
     subroutine cal_sightline_tau(grid)
     import
     type(grid_type), intent(in) :: grid
     end subroutine cal_sightline_tau
  end interface

  !--- output reduction related procedures
  procedure(out_routine), pointer :: output_reduce    => null()
  procedure(out_routine), pointer :: output_normalize => null()
  abstract interface
     subroutine out_routine(grid)
     import
     type(grid_type), intent(inout) :: grid
     end subroutine out_routine
  end interface

  !--- output writing related procedures
  procedure(write_out), pointer :: write_output => null()
  abstract interface
     subroutine write_out(filename,grid)
     import
     character(len=*),    intent(in)    :: filename
     type(grid_type),     intent(inout) :: grid
     end subroutine write_out
  end interface

  !------------------------------------------------------------
contains
  !----------------------------------------------------------------------
  ! Total Doppler velocity [km/s] at gas temperature T: the thermal width
  ! combined in quadrature with the turbulent b-parameter par%bturb,
  !     b_tot = sqrt( (line%vtherm1*sqrt(T))^2 + par%bturb^2 ).
  ! par%bturb is the TRUE turbulent velocity (km/s); when it is unset (<= 0)
  ! the result is the pure thermal width.  Every Doppler width, Voigt
  ! parameter and velocity-in-thermal-units scaling must go through this so
  ! the Cartesian, AMR and clump grids treat turbulence identically (and so
  ! cell-by-cell temperature variations are preserved on top of the turbulence).
  !----------------------------------------------------------------------
  elemental function vtherm_total(T) result(vt)
    real(kind=wp), intent(in) :: T
    real(kind=wp)             :: vt
    vt = line%vtherm1 * sqrt(T)
    if (par%bturb > 0.0_wp) vt = sqrt(vt*vt + par%bturb*par%bturb)
  end function vtherm_total
  !----------------------------------------------------------------
  subroutine check_source_scales()
  !--- The scale lengths that the source draws of generate_photon_* divide by
  !--- must be finite and positive (their defaults are 0).
  character(len=:), allocatable :: geometry
  geometry = trim(par%source_geometry)
  select case (geometry)
  case ('gaussian', 'exponential')
     if (.not. (par%source_zscale > 0.0_wp .and. par%source_zscale < huge(1.0_wp))) &
        error stop 'par%source_zscale must be finite and positive for source_geometry = '''//geometry//''''
  case ('exponential_sphere', 'exponential_cylinder', 'ssh')
     if (.not. (par%source_rscale > 0.0_wp .and. par%source_rscale < huge(1.0_wp))) &
        error stop 'par%source_rscale must be finite and positive for source_geometry = '''//geometry//''''
  case ('sersic')
     if (.not. (par%Reff > 0.0_wp .and. par%Reff < huge(1.0_wp))) &
        error stop 'par%Reff must be finite and positive for source_geometry = ''sersic'''
  end select
  end subroutine check_source_scales
  !----------------------------------------------------------------
  subroutine set_source_radius()
  !--- The radius of a source drawn inside a sphere or a cylinder: a given
  !--- positive par%source_rmax, otherwise the radius par%rmax of the medium
  !--- (Sersic sources: the smallest half size of a box). The whole box is
  !--- source_geometry = 'uniform'. Called once the medium is known
  !--- (read_input for Cartesian and clump grids, grid_create_amr for AMR).
  character(len=:), allocatable :: geometry
  geometry = trim(par%source_geometry)
  if (par%source_rmax < 0.0_wp) par%source_rmax = par%rmax
  if (geometry == 'sersic' .or. geometry == 'ssh') then
     if (par%source_rmax <= 0.0_wp) then
        if (par%rmax <= 0.0_wp) then
           par%source_rmax = minval([par%xmax, par%ymax, par%zmax])
        else
           par%source_rmax = par%rmax
        endif
     endif
  endif
  select case (geometry)
  case ('uniform_sphere', 'sphere', 'uniform_cylinder', 'cylinder', 'exponential_sphere', &
        'exponential_cylinder', 'sersic', 'ssh')
     if (.not. (par%source_rmax > 0.0_wp .and. par%source_rmax < huge(1.0_wp))) &
        error stop 'source_geometry = '''//geometry//''' needs a positive par%source_rmax '// &
                   '(or a spherical or cylindrical medium); source_geometry = ''uniform'' fills the box'
  end select
  end subroutine set_source_radius
  !------------------------------------------------------------
end module define
