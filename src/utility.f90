module utility
   use, intrinsic :: iso_fortran_env, only: real32, real64, real128, int32, int64
   implicit none
   private
   public :: strupcase, strlowcase
   public :: array_2D_indices, array_3D_indices
   public :: loop_divide
   public :: get_output_stem, get_base_input_name, get_extension
   public :: name_for_backup
   public :: read_record
   public :: is_finite, finite
   public :: copy_file
   public :: time_stamp
   public :: get_date_time
   character(*), private, parameter :: LOWER_CASE = 'abcdefghijklmnopqrstuvwxyz'
   character(*), private, parameter :: UPPER_CASE = 'ABCDEFGHIJKLMNOPQRSTUVWXYZ'

   interface finite
      module procedure is_finite32,is_finite64
   end interface finite
   interface is_finite
      module procedure is_finite32,is_finite64
   end interface is_finite
   interface loop_divide
      module procedure loop_divide_int32, loop_divide_int64, &
                       loop_divide4_int32, loop_divide4_int64
   end interface loop_divide
   interface arctan
      module procedure arctan32, arctan64
   end interface arctan
contains

   elemental function arctan32(y,x) result(angle)
      real(kind=real32), intent(in) :: x,y
      real(kind=real32) :: angle
      real(kind=real32), parameter :: twopi   = 6.283185307179586476925286766559005768394_real32
      angle = atan2(y,x)
      if (angle < 0.0_real32) angle = angle + twopi
   end function arctan32
   elemental function arctan64(y,x) result(angle)
      real(kind=real64), intent(in) :: x,y
      real(kind=real64) :: angle
      real(kind=real64), parameter :: twopi   = 6.283185307179586476925286766559005768394_real64
      angle = atan2(y,x)
      if (angle < 0.0_real64) angle = angle + twopi
   end function arctan64
   elemental logical function is_finite32(x)
      use, intrinsic :: ieee_arithmetic
      real(real32),intent(in) :: x
      !is_finite32 = .not. (isnan(x) .or. abs(x) > huge(x))
      !--- in polaris machine, it is not allowed to compare NaN with huge(x).
      !is_finite32 = .not. isnan(x)
      !--- in PGI fortran, isnan is not defined. (2020.11.05)
      !is_finite32 = (x == x)
      !if (is_finite32) is_finite32 = .not. (abs(x) > huge(x))
      !--- the following is the easiest way to do (2020.11.05).
      !--- But, this does not work when gfortran is used with -Ofast option (2022.08.20).
      !is_finite32 = ieee_is_finite(x)
      !--- All the above does not work when gfortran is used with -Ofast option (2022.08.20).
      is_finite32 = (ieee_class(x) /= ieee_quiet_nan) .and.&
                    (ieee_class(x) /= ieee_negative_inf) .and. (ieee_class(x) /= ieee_positive_inf)
   end function is_finite32
   elemental logical function is_finite64(x)
      use, intrinsic :: ieee_arithmetic
      real(real64),intent(in) :: x
      !is_finite64 = .not. (isnan(x) .or. abs(x) > huge(x))
      !--- in polaris machine, it is not allowed to compare NaN with huge(x).
      !is_finite64 = .not. isnan(x)
      !--- in PGI fortran, isnan is not defined. (2020.11.05)
      !is_finite64 = (x == x)
      !if (is_finite64) is_finite64 = .not. (abs(x) > huge(x))
      !--- the following is the easiest way to do (2020.11.05).
      !is_finite64 = ieee_is_finite(x)
      !--- All the above does not work when gfortran is used with -Ofast option (2022.08.20).
      is_finite64 = (ieee_class(x) /= ieee_quiet_nan) .and.&
                    (ieee_class(x) /= ieee_negative_inf) .and. (ieee_class(x) /= ieee_positive_inf)
   end function is_finite64
 
   function strupcase(input_string) result(output_string)
      !--- Argument and result
      character(*), intent(in)     :: input_string
      character(len(input_string)) :: output_string
      !--- Local variables
      integer :: i, n
      !--- Copy input string
      output_string = input_string
      !--- Loop over string elements
      do i = 1, len(output_string)
         !--- Find location of letter in lower case constant string
         n = INDEX(LOWER_CASE, output_string(i:i))
         !--- If current substring is a lower case letter, make it upper case
         if (n /= 0) output_string(i:i) = UPPER_CASE(n:n)
      enddo
   end function strupcase
   function strlowcase(input_string) result(output_string)
      !--- Argument and result
      character(*), intent(in)     :: input_string
      character(len(input_string)) :: output_string
      !--- Local variables
      integer :: i, n
      !--- Copy input string
      output_string = input_string
      !--- Loop over string elements
      do i = 1, len(output_string)
         !--- Find location of letter in upper case constant string
         n = index(UPPER_CASE, output_string(i:i))
         !--- If current substring is an upper case letter, make it lower case
         if (n /= 0) output_string(i:i) = LOWER_CASE(n:n)
      enddo
   end function strlowcase
   !------------------------------------------------
   function get_extension(str) result(res)
   !--- The extension of the file name (the directory is not searched); for a
   !--- compressed name ('x.fits.gz') the extension before '.gz' ('fits').
   character(len=*)  :: str
   character(len=:), allocatable :: name, res
   integer :: i0, ii
   name = trim(str)
   i0   = index(name,'/', back=.true.)
   name = name(i0+1:)
   ii   = index(name,'.', back=.true.)
   res  = name(ii+1:)
   if (res == 'gz' .and. ii > 1) then
      name = name(:ii-1)
      ii   = index(name,'.', back=.true.)
      res  = name(ii+1:)
   endif
   end function get_extension
   !------------------------------------------------
   subroutine array_3D_indices(nx,ny,nz,loc,i,j,k)
   !  This converts one-dimensional subscript (loc) of an array into corresponding 3D subscripts (i,j,k).
   implicit none
   integer, intent(in)  :: nx,ny,nz
   integer, intent(in)  :: loc
   integer, intent(out) :: i,j,k
   integer :: nxy
   nxy = nx*ny
   k   = (loc-1)/nxy+1
   j   = (loc-(k-1)*nxy-1)/nx+1
   i   = loc-(j-1)*nx-(k-1)*nxy
   return
   end subroutine array_3D_indices
   !------------------------------------------------
   subroutine array_2D_indices(nx,ny,loc,i,j)
   !  This converts one-dimensional subscript (loc) of an array into corresponding 2D subscripts (i,j).
   implicit none
   integer, intent(in)  :: nx,ny
   integer, intent(in)  :: loc
   integer, intent(out) :: i,j
   j   = (loc-1)/nx+1
   i   = loc-(j-1)*nx
   return
   end subroutine array_2D_indices
   !------------------------------------------------
   subroutine loop_divide4_int64(nloop,nnodes,myid,my_nloop)
   implicit none
   integer(kind=int64), intent(in)  :: nloop
   integer,             intent(in)  :: nnodes, myid
   integer(kind=int64), intent(out) :: my_nloop
   integer(int64) :: remainder

   remainder = mod(nloop, int(nnodes, int64))
   if (remainder > myid) then
      my_nloop = (nloop/nnodes) - myid + 1
   else
      my_nloop = (nloop/nnodes) - remainder
   endif
   end subroutine loop_divide4_int64
   !------------------------------------------------
   subroutine loop_divide4_int32(nloop,nnodes,myid,my_nloop)
   implicit none
   integer, intent(in)  :: nloop
   integer, intent(in)  :: nnodes, myid
   integer, intent(out) :: my_nloop
   integer :: remainder

   remainder = mod(nloop, nnodes)
   if (remainder > myid) then
      my_nloop = (nloop/nnodes) - myid + 1
   else
      my_nloop = (nloop/nnodes) - remainder
   endif
   end subroutine loop_divide4_int32
   !------------------------------------------------
   subroutine loop_divide_int64(nloop,nthreads,myid,mystart,myend)
   implicit none
   integer(kind=int64), intent(in)  :: nloop
   integer,             intent(in)  :: nthreads, myid
   integer(kind=int64), intent(out) :: mystart, myend
   integer :: remainder

   remainder = mod(nloop, int(nthreads, int64))
   mystart   = myid * (nloop/nthreads) + 1
   if (remainder > myid) then
      mystart = mystart + myid
      myend   = mystart + (nloop/nthreads)
   else
      mystart = mystart + remainder
      myend   = mystart + (nloop/nthreads) - 1
   endif
   end subroutine loop_divide_int64
   !------------------------------------------------
   subroutine loop_divide_int32(nloop,nthreads,myid,mystart,myend)
   implicit none
   integer, intent(in)  :: nloop
   integer, intent(in)  :: nthreads, myid
   integer, intent(out) :: mystart, myend
   integer :: remainder

   remainder = mod(nloop, nthreads)
   mystart   = myid * (nloop/nthreads) + 1
   if (remainder > myid) then
      mystart = mystart + myid
      myend   = mystart + (nloop/nthreads)
   else
      mystart = mystart + remainder
      myend   = mystart + (nloop/nthreads) - 1
   endif
   end subroutine loop_divide_int32
   !------------------------------------------------
   function get_output_stem(filename) result(base_name)
   !--- Strip the recognized output extension ('.fits.gz', '.fits', '.h5',
   !--- '.hdf5') and keep the directory, so that every file derived from an
   !--- output name (peel-off, sight-line, backup, grid dumps, clumps) is
   !--- written next to it.
   implicit none
   character(len=*), intent(in) :: filename
   character(len(filename))     :: base_name
   integer :: i1, i2, n
   i1 = 1
   n  = len_trim(filename)
   i2 = n   ! default: no recognized extension
   if (n >= 8) then
      if (filename(n-7:n) == '.fits.gz') then; i2 = n - 8; goto 100; endif
   endif
   if (n >= 5) then
      if (filename(n-4:n) == '.hdf5')    then; i2 = n - 5; goto 100; endif
   endif
   if (n >= 5) then
      if (filename(n-4:n) == '.fits')    then; i2 = n - 5; goto 100; endif
   endif
   if (n >= 3) then
      if (filename(n-2:n) == '.h5')      then; i2 = n - 3; goto 100; endif
   endif
100 continue
   if (i2 < i1) then
      base_name = ''
   else
      base_name = filename(i1:i2)
   endif
   end function get_output_stem
   !------------------------------------------------
   function get_base_input_name(filename) result(base_name)
   !--- The file name without its directory, up to the first '.in' of the file
   !--- name itself (a directory name is not searched); the whole file name
   !--- when it holds no '.in'.
   character(len=*), intent(in)  :: filename
   character(len=:), allocatable :: base_name
   integer :: i1,i2
   i1 = index(filename,'/', back=.true.)+1
   i2 = index(filename(i1:),'.in')
   if (i2 == 0) then
      i2 = len_trim(filename)
   else
      i2 = i1+i2-2
   endif
   base_name = trim(filename(i1:i2))
   end function get_base_input_name
   !------------------------------------------------
   subroutine read_record(unit, record, status, msg)
   !--- One formatted record of any length (status 0 at the end of the record).
   use, intrinsic :: iso_fortran_env, only : iostat_eor
   integer,                       intent(in)    :: unit
   character(len=:), allocatable, intent(out)   :: record
   integer,                       intent(out)   :: status
   character(len=*),              intent(inout) :: msg
   character(len=512) :: chunk
   integer :: n
   record = ''
   do
      read(unit,'(a)',advance='no',size=n,iostat=status,iomsg=msg) chunk
      record = record//chunk(:n)
      if (status == iostat_eor) then
         status = 0
         return
      endif
      if (status /= 0) return
   enddo
   end subroutine read_record
   !------------------------------------------------
   function name_for_backup(fname) result(fname_next)
   !--- this routine gives a name for backup file for a given base name of a fits
   !--- or hdf5 output file. For example, fname = 'DL19' for 'DL19.fits.gz' or
   !--- 'DL19.h5'.  Returns the first <fname>_NN (NN = 01 to 99) that doesn't
   !--- collide with an existing file of either extension; never fname itself,
   !--- so a backup cannot overwrite the file it saves.
   implicit none
   character(len=*), intent(in)  :: fname
   character(len=:), allocatable :: fname_next
   character(len=3) :: number
   logical :: exists_fits, exists_h5
   integer :: i

   do i = 1,99
      write(number,'(a,i2.2)') '_',i
      fname_next = trim(fname)//number
      inquire(file=fname_next//'.fits.gz', exist=exists_fits)
      inquire(file=fname_next//'.h5', exist=exists_h5)
      if (.not. (exists_fits .or. exists_h5)) return
   enddo
   error stop 'No free backup name: '//trim(fname)//'_01 to '//trim(fname)//'_99 are all taken'
   end function name_for_backup
   !------------------------------------------------
   subroutine copy_file(infile, outfile, ierr)
   implicit none
   character(len=*),  intent(in)  :: infile
   character(len=*),  intent(in)  :: outfile
   integer, optional, intent(out) :: ierr
   integer :: u_in, u_out, ios
   integer(1), allocatable :: buf(:)
   integer(8) :: fsize

   open(newunit=u_in,  file=trim(infile),  access='stream', form='unformatted', &
        status='old',     action='read',  iostat=ios)
   if (ios /= 0) then
      if (present(ierr)) ierr = ios
      return
   end if
   !--- the copy never replaces an existing file (backups are created anew)
   open(newunit=u_out, file=trim(outfile), access='stream', form='unformatted', &
        status='new', action='write', iostat=ios)
   if (ios /= 0) then
      close(u_in)
      if (present(ierr)) ierr = ios
      return
   end if
   inquire(unit=u_in, size=fsize)
   if (fsize > 0) then
      allocate(buf(fsize))
      read(u_in)  buf
      write(u_out) buf
   end if
   close(u_in)
   close(u_out)
   if (present(ierr)) ierr = 0
   end subroutine copy_file
   !------------------------------------------------
   subroutine time_stamp(dtime, reset)
#ifdef MPI
   use mpi
#elif _OPENMP
   use omp_lib
#endif
   implicit none
   real(kind=real64), intent(out) :: dtime
   logical, optional, intent(in)  :: reset
   !--- local variables
   real(kind=real64)  :: time2
   logical            :: time_stamp_reset
   real(real64), save :: time1
   logical,      save :: first_time_stamp__ = .true.

   if (present(reset)) then
      time_stamp_reset = reset
   else
      time_stamp_reset = .false.
   endif

   if (first_time_stamp__ .or. time_stamp_reset) then
#ifdef MPI
      time1 = MPI_WTIME()
#elif _OPENMP
      time1 = omp_get_wtime()
#else
      call cpu_time(time1)
#endif
      first_time_stamp__ = .false.
      dtime              = 0.0_real64
      return
   endif

#ifdef MPI
   time2 = MPI_WTIME()
#elif _OPENMP
   time2 = omp_get_wtime()
#else
   call cpu_time(time2)
#endif
   dtime = time2 - time1
   end subroutine time_stamp
   !------------------------------------------------
   function get_date_time() result(date_time)
   implicit none
   integer,dimension(8) :: values
   character(len=19)    :: date_time
   call date_and_time(VALUES=values)
   write(date_time,'(i4,a,i2.2,a,i2.2,1x,i2.2,a,i2.2,a,i2.2)') &
               values(1),'/',values(2),'/',values(3), values(5),':',values(6),':',values(7)
   return
   end function get_date_time
   !------------------------------------------------
end module utility
