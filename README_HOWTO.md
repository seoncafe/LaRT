# LaRT User Guide

## How to Compile and Run

### Prerequisites

1. **Fortran/C compilers**: Fortran 2003 or later is required (e.g., Intel oneAPI Toolkit or GNU compilers).
   `gfortran` v4 does not support Fortran 2003. You may need to modify the Makefile for GNU `gfortran`.

2. **CFITSIO library**: <https://heasarc.gsfc.nasa.gov/fitsio/fitsio.html>

3. **HDF5 library** (optional): For HDF5 output support, install HDF5 with Fortran bindings compiled
   with the same compiler as LaRT (e.g., ifx-built HDF5 for Intel).
   Build with `make HDF5=1` (the default). To skip HDF5, use `make HDF5=0`.

4. **MPI library**: Either MPICH or OpenMPI.
   - Intel oneAPI HPC toolkit for Linux contains an MPI library.
   - MPICH: <https://www.mpich.org>
   - OpenMPI: <https://www.open-mpi.org>

### Build Options

Before compiling, edit the Makefile to set the preprocessor options. For usual purposes, set all to 0.

| Flag | Description |
|------|-------------|
| `CALCPnew=1` | Calculate "scattering rate" using the faster method (Seon & Kim 2020) |
| `CALCJ=1` | Calculate "mean intensity" within the medium (Seon & Kim 2020) |
| `CALCP=1` | Calculate "scattering rate" using the slower method (Seon & Kim 2020) |
| `FINE_STRUCTURE=1` | Consider fine-structure levels of the n=2 state (much slower) |

`CALCPnew=1`, `CALCJ=1`, and/or `CALCP=1` will require a large amount of RAM.
As of 2026-07-02 these accumulators work on **both** the Cartesian and the AMR
octree grids (position-binned, volume-weighted profiles; see the user manual,
section "Mean Intensity and Scattering Rate").  For AMR radial or cylindrical
binning, set `par%rmax > 0` explicitly in the input file.

### Compile and Run

```bash
make
cd examples/sphere
mpirun -np 8 ../../LaRT.x t1tau4.in
```

Use the number of CPU threads your system has in place of `8`.
See `run.sh` in each example directory.

### Reference

See `params_type` in `define.f90` for the default values of all input parameters.

---

## Input Parameters

> **Note:** All parameters require the `par%` prefix in the namelist input file.

The input file holds one namelist group, `&parameters`; comments may precede it, and any other text before it or after its closing slash stops the run. A character value longer than its key, or one that fills all characters of its key, stops the run with the key name and both lengths (file-name keys hold 1024 characters, so a path may have up to 1023). Every input or output error ends the run with a nonzero exit status, including an output file that cannot be created; a directory of `out_file` that does not exist stops the run before the transport.

### Grid Geometry

| Parameter | Default | Description |
|-----------|---------|-------------|
| `nx`, `ny`, `nz` | 1, 1, 11 | Number of cells in x, y, z |
| `nr` | -999 | Shorthand: sets `nx = ny = nz = nr` |
| `xmax`, `ymax`, `zmax` | 1.0 | Maximum positive extent in each direction |
| `rmax` | -999 | Sphere radius; density = 0 for r > rmax when rmax > 0 |
| `rmin` | -999 | Inner radius for shell geometry |
| `geometry` | `''` | `'sphere'`, `'rectangle'`/`'box'`, `'cylinder'`, `'plane_atmosphere'`, `'spherical_atmosphere'` |

**Symmetry options** (reduce RAM usage):

| Parameter | Default | Description |
|-----------|---------|-------------|
| `xyz_symmetry` | `.false.` | Use only 1/8 of box. Set to `.false.` when peel-off is performed. |
| `xy_symmetry` | `.false.` | Use only 1/4 of box |
| `xy_periodic` | `.false.` | Infinitely periodic slab in xy |

Box size:
- `(-xmax, xmax)` if `xyz_symmetry = .false.`
- `(0, xmax)` if `xyz_symmetry = .true.` and `nx` is even
- `(-dx/2, xmax)` if `xyz_symmetry = .true.` and `nx` is odd, where `dx = xmax/(nx-0.5)`

The system center is always at (0, 0, 0).
If `par%input_field` is given, `(nx,ny,nz)` and `(xmax,ymax,zmax)` are read from the density file header.

### Grid Type

| Parameter | Default | Description |
|-----------|---------|-------------|
| `grid_type` | `'car'` | `'car'` (Cartesian), `'amr'` (AMR octree; same as `use_amr_grid = .true.`) or `'clump'` (same as `use_clump_medium = .true.`; not available with `source_geometry = 'stellar_illumination'`); other values stop the run |
| `use_clump_medium` | `.false.` | Clumpy medium mode (see [Clumpy Medium](#clumpy-medium)) |

### Distance Unit

| Parameter | Default | Description |
|-----------|---------|-------------|
| `distance_unit` | `''` | `'kpc'`, `'pc'`, `'Mpc'`, `'au'`, or `''` (dimensionless code units) |
| `distance2cm` | 1.0 | Distance unit in cm (alternative to `distance_unit`) |

When `distance_unit = ''`, the model is dimensionless and the density is determined by
`par%taumax`, `par%tauhomo`, `par%N_HImax`, or `par%N_HIhomo`.

### Luminosity

LaRT gives outputs for a unit luminosity.
The output must be multiplied by the total luminosity of your system.

### Peel-Off Observers

If `nxim` and `nyim` are set to non-zero integers, the peel-off process is performed to
calculate spectral images. If `dxim` and `dyim` are not given, they are automatically
determined to cover the whole grid system.

| Parameter | Default | Description |
|-----------|---------|-------------|
| `save_peeloff` | `.false.` | Enable peel-off observer images |
| `save_peeloff_2D` | `.false.` | Save 2D spatial map (integrated over frequency) |
| `save_peeloff_3D` | `.true.` | Save 3D data cube (x, y, frequency) |
| `nxim`, `nyim` | 0 | Image pixel counts |
| `dxim`, `dyim` | nan | Pixel size in degrees (`CD1_1`, `CD2_2` in FITS) |
| `distance` | nan | Distance from system center to observer (same units as grid) |
| `save_radial_profile` | `.false.` | Save radial intensity profile from peel-off |

**Observer direction** (choose one set):

```fortran
par%obsx = ..., par%obsy = ..., par%obsz = ..., par%distance = ...
! or
par%alpha = ..., par%beta = ..., par%gamma = ..., par%distance = ...
```

If not given, the observer is at (0, 0, 1). If `par%distance` is not given,
it defaults to 100 times the maximum grid size.

**Multiple observers:**

```fortran
par%alpha =  0.0 10.0 20.0
par%beta  = 10.0 30.0 40.0
```

The maximum number of observers is `MAX_OBSERVERS = 99` (defined in `define.f90`).
A large number of observers will require a huge amount of RAM.
The peel-off raytrace is performed for every observer at each scattering event,
so computation time also increases linearly with the number of observers.

### HEALPix Inside Observer (All-Sky Maps)

Setting `par%nside > 0` enables HEALPix all-sky observer mode.
`par%observer_located_inside` is automatically set to `.true.`,
switching the entire output chain to HEALPix all-sky maps.

| Parameter | Default | Description |
|-----------|---------|-------------|
| `nside` | 0 | HEALPix resolution parameter (0 = disabled) |

Stokes polarization is not yet supported for the HEALPix path.

### Angular Spectrum (Jmu)

| Parameter | Default | Description |
|-----------|---------|-------------|
| `save_Jmu` | `.false.` | Save escaped spectrum binned by mu = cos(theta_z) |
| `nmu` | 11 | Number of mu bins (odd default places mu=0 at bin center) |

`Jmu(nxfreq, nmu)` is written as a 2D image extension with full WCS.
The mu range is [0, +1] if `xyz_symmetry = .true.` (folded to +z hemisphere)
and [-1, +1] otherwise. Normalization: `mean(Jmu, axis=mu) = Jout`.

### Simulation Control

| Parameter | Default | Description |
|-----------|---------|-------------|
| `no_photons` | 1e5 | Number of photon packets (double precision, converted to int64) |
| `use_master_slave` | `.true.` | Master-worker algorithm for load balancing. If `.false.`, equal photon counts per process. |
| `num_send_at_once` | 0 | Photons handed to a worker at a time. 0 (default) = `max(1, no_photons/(nworkers*50))`: about 50 batches for each worker, so the partly filled last round idles the workers for ~1% of the run (`nworkers` = MPI ranks - 1). |
| `iseed` | 0 | Mersenne Twister seed; 0 = each rank reads its seed from `/dev/urandom` (fallback: clock and process id) |
| `launch_sequence` | `'random'` | `'sobol'`: the launch variables and the first-flight optical depth come from an Owen-scrambled Sobol point addressed by the global photon number (`src/qmc_mod.f90`); later draws stay on the Mersenne Twister. See below. |
| `qmc_seed` | 0 | Sobol scramble seed (same on every rank); 0 = drawn from `/dev/urandom` by rank 0 and written to the output header (`QMCSEED`) |

With `launch_sequence = 'sobol'` the Sobol dimensions are: 1-3 frequency (continuum position; Gaussian by Box-Muller from 1-2; Voigt adds a Cauchy deviate from 3; for `'continuum+gaussian'` dimension 3 picks line or continuum), 4 the upward component of a multiplet, 5-6 the isotropic direction, 7-9 the position of `'uniform_sphere'`, `'uniform_cylinder'`, `'uniform'` and `'uniform_xy'` sources, 10 the first-flight optical depth of the forced first scattering. Alias-table and rejection draws (`line_prof_file`, the downward branch of line types 4 and 5, `star_file`, illumination and emissivity sources) stay on the Mersenne Twister. The launch set does not depend on the number of MPI ranks. Each run is one randomized replicate: estimate errors from runs with different `qmc_seed`, and give successive `out_merge` runs different seeds (the default `qmc_seed = 0` does). A power of 2 for `no_photons` keeps the Sobol net balanced. Measured (2^16 photons, 8 replicates; ratio of variances random/Sobol): Si II 1193 point source with a continuum spectrum, tau = 1: `Jout` 745, direct peel-off spectrum 1761, total scattered peel-off flux 8.4, scattered peel-off spectrum 1.4; tau = 10: 43, 1792, 1.4, 1.1; Ly-alpha, tau = 1e4: no measurable change.

### Output Control

| Parameter | Default | Description |
|-----------|---------|-------------|
| `save_Jin` | `.true.` | Save input spectrum |
| `save_Jabs` | `.true.` | Save spectrum absorbed by dust |
| `save_all` | `.false.` | Save 3D J(nu,x,y,z) and Pa(x,y,z). Equivalent to `geometry_JPa = 3`. |
| `geometry_JPa` | auto | 1 (spherical 1D), 2 (cylindrical 2D), or 3 (full 3D) |
| `save_backup` | `.false.` | Save backup copies before `out_merge`, as `<base>_NN` with the first free NN from 01 to 99; the run stops when all are taken |
| `save_direc0` | `.false.` | Save direct light component |
| `save_sightline_tau` | `.false.` | Save sightline optical depth map |
| `save_dust_scattered` | `.false.` | Save dust-scattered component separately |
| `save_input_grid` | `.false.` | Save input grid data to the output file |
| `out_file` | `''` | Output file name (defaults to input file base name). Derived files (peel-off `_obs`, `_stokes`, `_tau`, `_allph`, backups, grid dumps, `_clumps`) are written next to it, with its directory and stem. |
| `out_merge` | `.false.` | Merge new results into pre-existing output. Input parameters must match. |
| `out_bitpix` | 0 | Output precision: 0 = auto, -32 = float32, -64 = float64 |
| `file_format` | `'hdf5'` | Output format: `'hdf5'` or `'fits'`. Build with `make HDF5=0` to disable HDF5. |

| Parameter | Default | Description |
|-----------|---------|-------------|
| `use_reduced_wgt` | `.false.` | If `.true.`, photon weight is reduced by albedo instead of destroying absorbed photons |
| `use_cie_condition` | `.false.` | Use CIE for neutral fraction. In AMR mode, use `ionization_model` instead. |

### Scattering Options

| Parameter | Default | Description |
|-----------|---------|-------------|
| `recoil` | `.false.` | Include the recoil effect |
| `core_skip` | `.false.` | Core-skipping, evaluated in each cell: `xcrit = (voigt_a * rhokap * dl_face)^(1/3) / 5` (Smith+15 Eq.35). Required for inhomogeneous boxes. |
| `core_skip_global` | `.false.` | Fall back to old volume-averaged xcrit (benchmarking only) |

### Molecular Hydrogen (H2) Effect on Ly-alpha

For `line_id = 'ly_alpha'` only. H2 Lyman/Werner-band lines near Ly-alpha absorb and
mostly destroy (via fluorescence) Ly-alpha photons (Neufeld 1990). Two-channel:
resonance scatter off H2 (probability `p_scat`) or fluorescent destruction. Works on
the Cartesian and AMR grids; peel-off sight-lines are attenuated by H2.
`h2_model = 'none'` (default) skips the H2 path (bit-identical to no-H2).

| Parameter | Default | Description |
|-----------|---------|-------------|
| `h2_model` | `'none'` | `'none'` \| `'neufeld'` (2 lines R(6)+P(5)) \| `'lte'` (Phase 2, many lines) |
| `f_H2` | `0.0` | Constant molecular fraction n_H2/n_HI |
| `h2_temperature` | `1000.0` | H2 temperature [K]: sets LTE level populations AND the H2 Doppler width; independent of the gas temperature |
| `h2_pure_absorption` | `.false.` | `.true.` => p_scat = 0 (Neufeld destruction limit) |
| `h2_hi_width` | `.false.` | Benchmark: force the H2 line to the H I Doppler width (Neufeld point-in-sigma approximation) |
| `h2_data_dir` | `''` | Directory holding `energy_X.dat` (default `<exe>/data/h2`) |

The absorbed-fraction budget (`1-f_e`, pumping for each line) is printed at the end of the
run and written as Spectrum-header keywords; `read_lart('input.in').h2_budget` loads
it. Examples/validation: `examples/h2_test/`.

### Optical Depth

The following parameters scale the density field.
They can be used even when a realistic density is given.

| Parameter | Description |
|-----------|-------------|
| `taumax` | Optical depth at line center, from center to outer boundary along z-axis |
| `tauhomo` | Same, assuming constant (homogeneous) density |
| `N_HImax` | HI column density from center to outer boundary |
| `N_HIhomo` | Same, assuming constant density |
| `N_HI` | Alias for `N_HImax` (deprecated) |
| `N_gasmax` | Ion column density [cm^-2] (for metal lines with `ion_model='none'`) |

### Density

| Parameter | Default | Description |
|-----------|---------|-------------|
| `rmin` | -999 | Inner radius (density = 0 for r < rmin) |
| `rmax` | -999 | Outer radius (density = 0 for r > rmax) |
| `density_rscale` | -999 | Scale length for exponential density profile |
| `density_alpha` | 0.0 | Power-law index: n(r) = n0 * (rmax/r)^density_alpha. 0 = uniform, 2 = isothermal. |
| `cone_opening` | 0.0 | Biconical outflow half-opening angle [degrees] along z-axis. 0 = full sphere. When > 0, density is set to zero outside the cone (both hemispheres). Works with Cartesian, AMR, and clumpy-medium modes. |

### Velocity

| `velocity_type` | Formula |
|-----------------|---------|
| `'hubble'` | V(r) = Vexp * (r / r_max) |
| `'constant_radial'` | V(r) = Vexp * r / \|r\| |
| `'power_law'` | V(r) = Vexp * (r / rmax)^velocity_alpha |
| `'linear_decelerate'` | V(r) = Vexp * (rmax - r) / (rmax - rmin); V=Vexp at rmin, V=0 at rmax |
| `'ssh'` | Song, Seon, Hwang (2020); two-zone radial profile |
| `'rotating_solid_body'` | V = Vrot * r_cyl / rmax |
| `'rotating_galaxy_halo'` | V = Vrot * r_cyl / rinner for r_cyl < rinner, V = Vrot outside (Kym et al. 2026, Eq. 1) |
| `'parallel_velocity'` | V = (Vx, Vy, Vz) constant bulk velocity |

**Parameters:**

| Parameter | Default | Description |
|-----------|---------|-------------|
| `Vexp` | 0.0 | Maximum velocity [km/s]; >0 = outflow, <0 = infall |
| `velocity_alpha` | 1.0 | Power-law exponent for `'power_law'` velocity type |
| `Vpeak` | 0.0 | Peak velocity for `'ssh'` [km/s] |
| `rpeak` | 0.0 | Peak radius for `'ssh'` |
| `DeltaV` | 0.0 | Velocity difference for `'ssh'` [km/s] |
| `Vrot` | 0.0 | Rotation velocity [km/s] |
| `rinner` | 0.0 | Inner radius for `'rotating_galaxy_halo'` |
| `Vx`, `Vy`, `Vz` | 0.0 | Bulk velocity components for `'parallel_velocity'` [km/s] |

### Input Data Files

| Parameter | Description |
|-----------|-------------|
| `input_field` | Base name for density/temperature/velocity files (e.g., `'m1'` for `m1.dens.fits.gz`, `m1.temp.fits.gz`, `m1.velo.fits.gz`) |
| `dens_file` | Density file (H number density in cm^-3) |
| `temp_file` | Temperature file [K] |
| `velo_file` | Velocity file [km/s] |
| `emiss_file` | Emissivity file [photons/s/cm^3] |
| `star_file` | Text file with columns (x, y, z, luminosity); only relative luminosities are used |

Input files can be FITS (`.fits`, `.fits.gz`) or HDF5 (`.h5`, `.hdf5`) 3D images, or text (`.txt`, `.dat`) profiles; any other extension stops the run. The cell counts of a FITS or HDF5 density image (divided by `reduce_factor`) set `nx`, `ny`, `nz`, and every 3D image must have the cell counts of the grid.
The density will be rescaled if `par%taumax`, `par%N_HImax`, etc. are given.

### Source Geometry

| Parameter | Default | Description |
|-----------|---------|-------------|
| `source_geometry` | `'point'` | `'point'`, `'uniform'`, `'uniform_xy'`, `'gaussian'`, `'exponential'`, `'ssh'`/`'sersic'`, `'star_file'`, `'diffuse_emissivity'` |
| `source_zscale` | 0.0 | z-scale height for Gaussian or exponential source; must be positive for them. The Gaussian layer is drawn inside the box only. |
| `source_rscale` | 0.0 | Radial scale length of `'exponential_sphere'`, `'exponential_cylinder'` and `'ssh'` sources; must be positive for them |
| `source_rmax` | -999 | Radius inside which `'uniform_sphere'`, `'uniform_cylinder'`, `'exponential_sphere'`, `'exponential_cylinder'` and `'ssh'`/`'sersic'` sources are drawn; by default `rmax` of the medium (on AMR grids the sphere of the mesh). Without a positive radius these sources stop the run; `'uniform'` fills the box. |
| `xs_point`, `ys_point`, `zs_point` | 0.0 | Point source location |

### Line Profile

| Parameter | Default | Description |
|-----------|---------|-------------|
| `comoving_source` | `.true.` | Photon source is comoving with the medium |
| `spectral_type` | `'voigt'` | `'voigt'`, `'voigt0'`, `'monochromatic'`, `'continuum'`, `'gaussian'`, `'continuum+gaussian'` |
| `gaussian_sigma_vel` | 12.84 | Gaussian sigma [km/s] for `spectral_type = 'gaussian'` |
| `gaussian_FWHM_vel` | -999 | Gaussian FWHM [km/s]; overrides sigma if > 0. Used by `'gaussian'` and `'continuum+gaussian'`. |
| `EW_line` | 0.0 | Equivalent width [Angstrom] for `'continuum+gaussian'` |
| `continuum_normalize` | `.true.` | Normalize output spectrum so continuum level = 1 |
| `line_prof_file` | `''` | Custom line profile from file |
| `line_prof_file_type` | 0 | 0 = (frequency, strength), 1 = (wavelength, strength) |

### Frequency / Wavelength / Velocity Range

| Parameter | Default | Description |
|-----------|---------|-------------|
| `xfreq0` | 0.0 | Initial photon frequency offset (x parameter) |
| `nxfreq` | 121 | Number of frequency bins for output spectrum |
| `xfreq_min`, `xfreq_max` | auto | Frequency range (auto-determined from mean temperature if not given) |
| `nvelocity` | 0 | Number of velocity bins (overrides xfreq if > 0) |
| `velocity_min`, `velocity_max` | nan | Velocity range [km/s] |
| `nwavelength` | 0 | Number of wavelength bins (overrides xfreq if > 0) |
| `wavelength_min`, `wavelength_max` | nan | Wavelength range |

### Dust

| Parameter | Default | Description |
|-----------|---------|-------------|
| `DGR` | 0.0 | Dust-to-gas ratio relative to Milky Way (0 = no dust) |
| `hgg` | 0.6761 | Henyey-Greenstein asymmetry parameter |
| `albedo` | 0.3253 | Dust single-scattering albedo |
| `cext_dust` | 1.6059e-21 | Dust extinction cross-section per H atom [cm^2] |

If `use_stokes = .true.`, then `hgg` and `albedo` are obtained from the scattering matrix file.

### Polarization

| Parameter | Default | Description |
|-----------|---------|-------------|
| `scatt_mat_file` | `''` | Mueller matrix file (e.g., Weingartner-Draine dust model) |
| `use_stokes` | `.false.` | Enable full Stokes polarization (I, Q, U, V) |

### Shearing Box (TIGRESS)

| Parameter | Default | Description |
|-----------|---------|-------------|
| `Omega` | 0.0 | Angular velocity [(km/s)/kpc] |
| `q` | 1.0 | Shear parameter |

### Line ID and Line-Specific Options

| `par%line_id` | Ion | Wavelength | Type |
|---------------|-----|------------|------|
| `'ly_alpha'` (default) | H I | 1216 | singlet / doublet |
| `'ly_alpha_HD'` | H I + D I | 1216 + 1215 | dual resonance |
| `'CII_1334'` | C II | 1334 (+1336 fluorescence) | resonance + fluorescence |
| `'CIV_1548'` | C IV | 1548, 1551 | doublet |
| `'NV_1239'` | N V | 1239, 1243 | doublet |
| `'OVI_1032'` | O VI | 1032, 1038 | doublet |
| `'NaI_D'` | Na I | 5892, 5898 | doublet |
| `'CaII_HK'` | Ca II | 3935, 3970 | doublet |
| `'MgII_2796'` | Mg II | 2796, 2804 | doublet |
| `'SiIV_1394'` | Si IV | 1394, 1403 | doublet |
| `'AlII_1671'` | Al II | 1671 | singlet |
| `'SiII_1260'` | Si II | 1260 | resonance + fluorescence |
| `'SiII_1193'` / `'SiII_1190'` | Si II | 1193, 1190 | 2 resonances + fluorescence |
| `'SiII_1304'` | Si II | 1304 | resonance + fluorescence |
| `'SiII_1527'` | Si II | 1527 | resonance + fluorescence |
| `'FeII_2250'` | Fe II | 2250 | resonance + fluorescence |
| `'FeII_2261'` | Fe II | 2261 | resonance + fluorescence |
| `'FeII_UV3'` / `'FeII_2344'` | Fe II | 2344 | resonance + 2 fluorescence |
| `'FeII_UV2'` / `'FeII_2383'` | Fe II | 2383 | 2 resonances + fluorescence |
| `'FeII_UV1'` / `'FeII_2600'` | Fe II | 2600 | 2 resonances + fluorescence |
| `'HeI_10833'` | He I | 10833 | triplet |
| `'ly_beta'` | H I | 1026 (→ H α 6563 + 2γ) | resonance + fluorescence (multiband) |

**Line-specific options:**

| Parameter | Default | Description |
|-----------|---------|-------------|
| `fine_structure` | `.false.` | For `'ly_alpha'`: include H I 2P1/2-2P3/2 splitting (doublet) |
| `include_deuterium` | `.false.` | With `'ly_alpha'`, promotes to `'ly_alpha_HD'` |
| `D_to_H_ratio` | 1.5e-5 | Deuterium-to-hydrogen number ratio (cosmic primordial) |
| `HeI_coherent` | `.false.` | For `'HeI_10833'`: use frequency-dependent (E1, E2, E3) from the Real-Phi polynomial form instead of incoherent values for each component. See `examples/HeI_coherent_test/`. |
| `nxfreq_Ha` | 0 | For `'ly_beta'`: number of H-alpha (band-2) frequency bins (0 → inherit `nxfreq`) |
| `xfreq_max_Ha` | 0.0 | For `'ly_beta'`: H-alpha `|xfreq|` range in Doppler units (0 → inherit the band-1 range) |
| `ny_2gam` | 101 | For `'ly_beta'`: two-photon continuum `y = ν/ν_Lyα` bins over (0,1); 0 disables the `J2gam` section |
| `cext_dust_Ha` | 3.801e-22 | For `'ly_beta'`: H-alpha dust extinction cross-section [cm²/H] (Draine 2003, R_V=3.1, 6563 Å) |
| `albedo_Ha` | 0.6741 | For `'ly_beta'`: H-alpha dust single-scattering albedo |
| `hgg_Ha` | 0.4967 | For `'ly_beta'`: H-alpha Henyey-Greenstein asymmetry g |
| `transport_2gamma` | `.false.` | For `'ly_beta'`: reserved (full two-photon dust transport); unimplemented, aborts if `.true.` |

**Ly-beta resonance + H-alpha / two-photon fluorescence (`'ly_beta'`):**

H I Ly-beta (1025.72 Å) scatters as a resonance line, but each scattering has an
**11.834 %** probability of the 3p→2s conversion, which destroys the Ly-beta
photon and emits an H-alpha photon (6564.55 Å) plus a 2s→1s two-photon continuum
(branching `A(3p→2s)/A_tot(3p)`). Because the three channels span up to ~6.4× in
wavelength, they cannot share one `xfreq` grid, so the transport is **multiband**
(`photon%iband`): band 1 = Ly-beta (resonant — all the usual outputs incl.
peel-off, `Jmu`, `CALCJ`/`CALCP`); band 2 = H-alpha (**dust-only**, since 2s is
metastable and H I is transparent there); band 3 = two-photon continuum (written
**analytically**, no Monte Carlo transport).

- **New output sections:** `Jout_Ha`, `Jabs_Ha` (H-alpha spectra), `J2gam`
  (two-photon spectrum), `peel_Ha` (H-alpha peel-off cube), and — with `CALCP` —
  `Pconv_*` (the map of the Ly-beta→H-alpha conversion rate per atom; `Pconv/Pa →
  0.11834`). A conservation printout reports the band-1/band-2 weight
  budget (`W_esc1 + W_abs1 + W_conv = 1`; `W_esc2 + W_abs2 = W_conv`).
- **Grids:** Cartesian and AMR are supported. The clumpy medium, HEALPix
  inside-observer, Stokes, `fine_structure`, symmetry folding, and slab
  (`xy_periodic`) geometries are guarded off (abort with a clear message).
- **`core_skip` is forced off** for `'ly_beta'` (it would bias the conversion
  rate); the ~0.118 destruction probability caps `<nscatt>` at ~8 anyway.
- For `'ly_beta'`, unset band-1 dust constants are re-defaulted to the Draine
  2003 1026 Å values. See `examples/ly_beta_sphere/`, `python/read_lart.py`
  (`plot_spectrum(band='lyb'|'ha'|'2gam')`, `plot_lyb_budget()`), and the user
  manual for details.

**Atomic data** (do not edit unless you know what you are doing):

| Parameter | Default | Description |
|-----------|---------|-------------|
| `f12` | 0.4126 | Oscillator strength |
| `A21` | 6.265e8 | Einstein A coefficient |

---

## AMR Mode

Activated by `par%grid_type = 'amr'` or `par%use_amr_grid = .true.`.

| Parameter | Default | Description |
|-----------|---------|-------------|
| `amr_type` | `'generic'` | Only `'generic'` is supported. Direct RAMSES reading was moved to a standalone converter. |
| `amr_file` | `''` | Path to generic AMR file (`.h5`, `.hdf5`, `.fits.gz`, or `.dat`) |
| `distance_unit` | `''` | Unit of position columns: `'kpc'`, `'pc'`, `'Mpc'`, `'au'`, or `''` (dimensionless code units; density determined by `taumax`, `tauhomo`, `N_HImax`, or `N_HIhomo`) |

## Cartesian Grid from File

| Parameter | Default | Description |
|-----------|---------|-------------|
| `cart_file` | `''` | Path to an all-in-one Cartesian grid file produced by `convert_illustris_to_generic.py --grid-type cartesian`. Stores `nH`, `T`, `vx/vy/vz` plus optional physics (`xHI`, `n_e`, `emissivity`, `ndust`, `metallicity`) as 3D image sections. Read by `read_cartesian_grid.f90` using order-independent `EXTNAME` scanning. When `xHI` is present it scales HI opacity; when `emissivity` is present it populates the diffuse source; when `ndust` is present it sets dust opacity. Use with `par%grid_type = 'car'` (standard Cartesian raytrace, no AMR overhead). |

### Generic AMR File Format

**Mandatory columns (9):**

| Column | Unit | Description |
|--------|------|-------------|
| x, y, z | distance_unit | Leaf-cell center positions |
| level | -- | AMR refinement level |
| nH | cm^-3 | Hydrogen number density |
| T | K | Temperature |
| vx, vy, vz | km/s | Velocity |

In a text file every leaf is one record of these nine values; blank records and records whose first character after spaces or tabs is `#` or `!` are skipped, and any other record stops the run.

**Optional columns** (detected by name in HDF5/FITS):

| Column | Unit | Description |
|--------|------|-------------|
| metallicity | mass fraction | Z from simulation |
| xHI | dimensionless | Neutral hydrogen fraction |
| n_e | cm^-3 | Electron density |
| n_ion | cm^-3 | Scattering ion density (for metal lines) |
| emissivity | cm^-3 s^-1 | Lya emissivity rate |
| ndust | cm^-3 | Dust pseudo-number density |

When a column is present, LaRT uses it directly.
When absent, LaRT computes the quantity using the model selected below.

### AMR Physics Models

| Parameter | Default | Values |
|-----------|---------|--------|
| `ionization_model` | `'cie_formula'` | `'cie_formula'`, `'cie_table'` (Voronov + Verner), `'full_neutral'`, `'from_file'` |
| `dust_model` | `'global_dgr'` | `'global_dgr'`, `'laursen09'` (computed in each cell: ndust = Z/Z_ref * (nHI + f_ion * nHII)), `'from_file'` |
| `emissivity_model` | `'none'` | `'none'`, `'caseB'` (Case B recomb + collisional), `'from_file'` |
| `ion_model` | `'none'` | `'none'`, `'solar_cie'` (Asplund+09 * Gnat-Sternberg CIE), `'from_file'` |
| `metallicity_global` | -1.0 | Global Z for `'laursen09'`/`'solar_cie'` when no metallicity column (negative = unset) |
| `Z_ref` | 0.0134 | Reference solar metallicity (Asplund+09) |
| `f_ion_dust` | 0.01 | Dust survival fraction in ionized gas (Laursen+09) |

### Coordinate Convention

The file is expected in centered convention `[-boxlen/2, +boxlen/2]`
(i.e., `ORIGINX = ORIGINY = ORIGINZ = -boxlen/2`).
Corner-based files (`ORIGINX = 0`) are still readable;
LaRT will warn if the data does not cover the box center.

The leaves may be in any order, but must not overlap, and their level must not exceed 21.
Where they leave out a part of the box, LaRT adds empty leaves (no opacity) and reports their number;
output over the leaves (`Pa_AMR`, `Jx_AMR`, `Pconv_AMR`) has the rows of the file only.

With `xyz_symmetry = .true.` the lower x, y and z faces of the box are mirrors, so the file must hold only
the octant on the positive side, with `ORIGINX = ORIGINY = ORIGINZ = 0`; any other file stops the run.
The center of the medium is then (0,0,0), from where `taumax` is measured, and `rmax` is `boxlen`.
With `xy_symmetry = .true.` the lower x and y faces are mirrors: the file must hold the quarter on the positive side,
with `ORIGINX = ORIGINY = 0` and the center of the medium in the middle of the z range (`ORIGINZ = -boxlen/2`).
`rmax` of a sphere is then `boxlen/2`, that of a cylinder `boxlen`.

On an AMR grid `rmax` of `geometry = 'spherical_atmosphere'` is that of the sphere of the mesh, as for `'sphere'`; it is the radius of
the disk of `'plane_illumination'` and of the sphere that the rays of `'stellar_illumination'` enter.

---

## Clumpy Medium

Activated by `par%use_clump_medium = .true.`.
The symmetry and periodic options (`xyz_symmetry`, `xy_symmetry`, `xy_periodic`) are not available with the clump medium and stop the run.

### Basic Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `rmax` | 1.0 | Outer sphere radius (code units) |
| `clump_radius` | -1.0 | Individual clump radius |
| `clump_f_cov` | -1.0 | Covering factor (specify one of: `f_cov`, `f_vol`, `clump_N_clumps`) |
| `clump_f_vol` | -1.0 | Volume filling factor |
| `clump_N_clumps` | -1.0 | Number of clumps |
| `clump_tau0` | -1.0 | Line-center tau from clump center to surface |
| `clump_NHI` | -1.0 | HI column density through clump center |
| `clump_nH` | -1.0 | Hydrogen number density inside clumps |
| `clump_temperature` | -1.0 | Clump temperature [K] (defaults to `par%temperature`) |
| `clump_sigma_v` | 0.0 | Gaussian sigma of random bulk velocity [km/s] |
| `clump_fully_inside` | `.true.` | All clumps fully inside the sphere (and outside a cavity `rmin > 0`); without a cavity a clump may cover the center. With `cone_opening`, a clump covering the apex is rejected, and a clump radius that leaves no room inside the cone stops the run. |
| `clump_allow_overlap` | `.false.` | Allow overlapping clumps (overlap-aware raytrace) |
| `save_clump_info` | `.false.` | Write clump positions/velocities to output |
| `clump_input_file` | `''` | Load clump positions from external file (`.h5`, `.fits.gz`, or `.dat`). Generate with the standalone CLI driver `make make_clumps && ./make_clumps.x --rmax 1.0 --clump_radius 1e-3 --clump_f_cov 5 --clump_tau0 1e3 --line_id ly_alpha -o file.h5` (Fortran, no MPI / no namelist) or the Python equivalent `python python/make_clumps.py ... -o file.h5`. Run `./make_clumps.x --help` for the full flag list. |

### Spatially-Varying Clump Profiles

| Parameter | Default | Description |
|-----------|---------|-------------|
| `clump_radius_profile` | `'constant'` | Clump radius profile r_cl(r) |
| `clump_density_profile` | `'constant'` | n_H(r) inside clumps |
| `clump_number_profile` | `'constant'` | n_cl(r) spatial number density |
| `clump_radius_alpha`, `clump_radius_r0` | 0.0 | Profile shape parameters |
| `clump_density_alpha`, `clump_density_r0` | 0.0 | Profile shape parameters |
| `clump_number_alpha`, `clump_number_r0` | 0.0 | Profile shape parameters |
| `clump_radius_min` | -1.0 | Minimum clump radius |
| `clump_radius_max_in` | -1.0 | Maximum clump radius (input) |
| `clump_profile_file` | `''` | Tabulated profile file |

**Supported velocity types in clump mode:**
`'hubble'`, `'constant_radial'`, `'power_law'`, `'linear_decelerate'`,
`'parallel_velocity'`, `'ssh'`, `'rotating_solid_body'`, `'rotating_galaxy_halo'`

**Supported density/number profiles in clump mode:**
`'constant'`, `'power_law'` (alias `'powerlaw'`), `'gaussian'`, `'exponential'`, `'file'`

---

## Converters and Tools

### RAMSES Converters (`python/AMR_grid/`)

| Tool | Description |
|------|-------------|
| `convert_ramses_to_generic.x` (Fortran) | RAMSES snapshot to generic AMR file. `--compute-physics` adds xHI, n_e, Case B emissivity, Laursen+09 dust columns. |
| `convert_ramses_to_generic.py` (Python) | Same as above, Python version. |
| `extract_amr_subset.py` | Cut a cubic sub-region from a generic AMR file (centered convention). |
| `extract_amr_region.py` | Like `extract_amr_subset`, but keeps original BOXLEN. Streams HDF5 for large files. |
| `recenter_amr.py` | Shift coordinates so box is centered on origin (`ORIGINX = -BOXLEN/2`). |

**Example workflow:**

```bash
# 1) RAMSES -> generic
python convert_ramses_to_generic.py <repo> <snapnum> \
       -o sim.h5 --output-unit kpc --compute-physics

# 2) Extract a centered cube
python extract_amr_subset.py sim.h5 \
       --center 15 15 15 --size 30 \
       -o sim_subset.h5

# 3) Run LaRT
mpirun -np N LaRT.x input.in   # par%amr_file = 'sim_subset.h5'
```

### Illustris/TNG Converter (`python/AMR_grid/`)

| Tool | Description |
|------|-------------|
| `convert_illustris_to_generic.py` | Illustris/IllustrisTNG Voronoi data to generic AMR octree or uniform Cartesian grid. Resamples the Voronoi mesh by KD-tree nearest-neighbor (default) or volume-weighted Gaussian kernel smoothing. |

The converter reads HDF5 snapshots or API cutouts from Illustris/TNG,
converts comoving+h code units to physical (kpc, cm^-3, K, km/s),
resamples the Voronoi mesh onto an adaptive octree, and writes the
standard generic AMR format.

**Key features:**

- Direct HDF5 reading with `h5py` (no `illustris_python` dependency)
- Adaptive octree refinement by density/velocity gradient + optional resolution matching
- Two resampling methods: nearest-neighbor (Voronoi-exact, default) or Gaussian kernel smoothing with an adaptive smoothing length that varies from cell to cell (`--resample-method gaussian`)
- ISM treatment for star-forming cells (`--sfr-treatment cap-temperature`)
- Optional physics: TNG-native or CIE ionization, Laursen+09 dust, multi-line emissivity (Lya/CIV/OVI)
- Optional TNG API cutout download (`--api-key`)

**Example workflow:**

```bash
# 1) Convert a local TNG cutout
python convert_illustris_to_generic.py cutout.hdf5 \
       -o galaxy.h5 --output-unit kpc \
       --level-max 8 --compute-physics \
       --ionization from_illustris --boxsize 200

# Or download + convert via API:
python convert_illustris_to_generic.py \
       --api-key YOUR_KEY --simulation TNG50-1 --snap 99 \
       --subhalo-id 0 -o galaxy.h5 --compute-physics

# 2) Run LaRT
mpirun -np N LaRT.x input.in   # par%amr_file = 'galaxy.h5'
```

**CLI options:**

| Flag | Default | Description |
|------|---------|-------------|
| `input_file` | (positional) | Input HDF5 file |
| `-o, --output` | (required) | Output file (.h5, .fits.gz, or .dat) |
| `--output-unit` | `kpc` | Unit of output coordinates |
| `--level-max` | 8 | Maximum AMR level |
| `--level-min` | 3 | Minimum uniform refinement level |
| `--dens-threshold` | 0.3 | Density gradient threshold |
| `--vel-threshold` | 0.3 | Velocity gradient threshold |
| `--match-resolution` | off | Refine to match local Voronoi cell size |
| `--resample-method` | `nearest` | `nearest` (Voronoi-exact) or `gaussian` (volume-weighted kernel smoothing) |
| `--kernel-size-factor` | 1.0 | Gaussian mode: adaptive smoothing length `h_i = factor * r_eff,i` |
| `--kernel-neighbors` | 32 | Gaussian mode: number of nearest cells gathered per grid point |
| `--kernel-size` | auto | Gaussian mode: fixed smoothing length [output units], overriding the adaptive factor |
| `--compute-physics` | off | Compute xHI, n_e, emissivity, ndust |
| `--ionization` | `from_illustris` | `from_illustris`, `cie`, `full_neutral`, `none` |
| `--emissivity-line` | `lya` | Emission line for emissivity: `lya` (Case B), `civ` (CIE C IV 1548+1550), `ovi` (CIE O VI 1032+1038) |
| `--sfr-treatment` | `cap-temperature` | `cap-temperature`, `exclude`, `as-is` |
| `--sfr-cap-temp` | 2e4 | Temperature cap [K] for SFR > 0 cells |
| `--center X Y Z` | auto | Galaxy center [physical kpc] |
| `--boxsize` | auto | Box side length [kpc] |
| `--api-key` | --- | TNG API key for cutout download |
| `--simulation` | `TNG50-1` | Simulation name |
| `--snap` | 99 | Snapshot number |
| `--subhalo-id` | 0 | Subhalo ID |
| `--grid-type` | `amr` | Output grid type: `amr` (generic AMR octree) or `cartesian` (uniform Cartesian grid) |
| `--ngrid` | 128 | Cells per side when `--grid-type cartesian` |
| `--plot` | off | Generate diagnostic slice plot (area-filled cross-sections by default) |
| `--plot-scatter` | off | With `--plot`, use the legacy cell-center scatter style (thin slab) instead of area-filled slices |

See `docs/Illustris_data_structure.pdf` for detailed documentation of
the Illustris data format, unit conversions, and the Voronoi-to-octree
conversion algorithm.

### Python Analysis Tools (`python/`)

| Tool | Description |
|------|-------------|
| `read_lart.py` | High-level reader for LaRT outputs (`.fits.gz` or `.h5`). `read_lart('input.in')` returns a `LaRTOutput` with `summary()`, `plot_spectrum()`, `plot_peeling_map()`, `plot_peeling_spectrum()`, `plot_peel_jmu_compare()`, `plot_velocity_moment_map()`, `plot_clump_slice()`, `plot_jmu()`, etc. |
| `lart_io.py` | Format-agnostic reader/converter. CLI: `python lart_io.py info <file>` or `python lart_io.py convert <src> <dst>`. |
| `AMR_grid/AMR_grid.py` | In-memory `AMRGrid` builder + `slice_plot()`. Quantities: `nH`, `T`, `vx/vy/vz`, `v_mag`, `emissivity`, `xHI`, `n_e`, `n_ion`, `metallicity`, `ndust`, or a callable. |
