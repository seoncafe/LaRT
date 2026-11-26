module parameter_input_mod
!--- The &parameters group of the input file, checked before and after the
!--- namelist READ (the method and messages of MoCafe v2.00 and v1.20, with the
!--- character keys of LaRT). Before the READ the whole file is scanned: the
!--- first group must be &parameters, it needs its closing slash and no text
!--- may follow it except comments, and every character value (quoted,
!--- continued over records, or unquoted) is measured against the key that
!--- receives it, including substrings, because the READ would cut a longer
!--- value without a status. After the READ a value that fills all characters
!--- of its key stops too (a cut value cannot be told from a filled one).
  use define, only: par
  use, intrinsic :: iso_fortran_env, only: iostat_end, iostat_eor
  implicit none
  private
  public :: parameter_group, check_character_keys
  character(*), parameter :: blanks=' '//achar(9), newline=achar(10)
  character(*), parameter :: identifier='abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_'
contains
  subroutine parameter_group(unit, filename)
    integer,      intent(in) :: unit
    character(*), intent(in) :: filename
    character(:), allocatable :: input, record, key, token
    character(512) :: chunk
    character(256) :: message
    character      :: delimiter
    integer :: n, status, i, j, start, length, capacity, p, first, last
    logical :: found, assignment
    input  = ''
    record = ''
    do
       read(unit,'(a)',advance='no',size=n,iostat=status,iomsg=message) chunk
       record = record//chunk(:n)
       if (status == iostat_eor) then
          input  = input//record//newline
          record = ''
       else if (status == iostat_end) then
          if (len(record) > 0) input = input//record//newline
          exit
       else if (status /= 0) then
          error stop 'Input file '//filename//': '//trim(message)
       endif
    enddo

    i = 1
    call skip_space(input,i)
    if (i > len(input)) error stop 'Input file '//filename//': no &parameters group'
    j = i + len('&parameters')
    if (j > len(input)) call first_group_error(filename)
    if (lower_case(input(i:j-1)) /= '&parameters') call first_group_error(filename)
    if (scan(input(j:j),blanks//newline//'/!') == 0) call first_group_error(filename)

    i        = j
    key      = ''
    capacity = 0
    found    = .false.
    do
       call skip_space(input,i)
       if (i > len(input)) exit
       select case(input(i:i))
       case('/')
          found = .true.
          i = i + 1
          call skip_space(input,i)
          if (i <= len(input)) error stop 'Input file '//filename//': text after the closing slash of &parameters'
          exit
       case('&','$')
          error stop 'Input file '//filename//': no closing slash for &parameters'
       case('''','"')
          delimiter = input(i:i)
          length    = 0
          i = i + 1
          do while (i <= len(input))
             if (input(i:i) == newline) then
                i = i + 1
                cycle
             endif
             if (input(i:i) == delimiter) then
                p = i + 1
                do while (p <= len(input))
                   if (input(p:p) /= newline) exit
                   p = p + 1
                enddo
                if (p > len(input)) exit
                if (input(p:p) /= delimiter) exit
                i = p
             endif
             length = length + 1
             i = i + 1
          enddo
          if (i > len(input)) error stop 'Input file '//filename//': unterminated character value in &parameters'
          i = i + 1
          call check_length(filename,key,length,capacity)
       case(',', ';')
          i = i + 1
       case default
          !--- The values themselves are read by the namelist READ. Here only the
          !--- receiving key is identified and character tokens are measured
          !--- before that READ can cut them, including unquoted values, which
          !--- gfortran accepts for character keys.
          call parameter_assignment(input,i,token,p,first,last,assignment)
          if (assignment) then
             key      = token
             capacity = character_capacity(key)
             if (capacity > 0 .and. last >= first .and. first > 0) capacity = max(1,min(capacity,last)-first+1)
             i = p
             cycle
          endif
          start = i
          do while (i <= len(input))
             if (scan(input(i:i),blanks//newline//',;/!&$'//achar(39)//achar(34)) > 0) exit
             if (input(i:i) == '*' .and. i > start) then
                if (verify(input(start:i-1),'0123456789') == 0) then
                   start = i + 1
                   i = i + 1
                   exit
                endif
             endif
             i = i + 1
          enddo
          call check_length(filename,key,i-start,capacity)
       end select
    enddo
    if (.not. found) error stop 'Input file '//filename//': no closing slash for &parameters'
    rewind(unit,iostat=status,iomsg=message)
    if (status /= 0) error stop 'Input file '//filename//': '//trim(message)
  end subroutine parameter_group

  subroutine skip_space(input,i)
    character(*), intent(in)    :: input
    integer,      intent(inout) :: i
    do while (i <= len(input))
       if (input(i:i) == '!') then
          i = i + index(input(i:),newline) - 1
       else if (scan(input(i:i),blanks//newline) == 0) then
          return
       endif
       i = i + 1
    enddo
  end subroutine skip_space

  subroutine parameter_assignment(input,i,key,next,first,last,found)
  !--- Recognizes 'par%key =' or 'par%key(selectors) =' at position i. A
  !--- selector with a colon is a substring of a character key; its bounds are
  !--- returned in first and last (first = 0 when they cannot be read).
    character(*), intent(in) :: input
    integer,      intent(in) :: i
    character(:), allocatable, intent(out) :: key
    integer, intent(out) :: next, first, last
    logical, intent(out) :: found
    integer :: p, j, start, colon, status
    character(:), allocatable :: selection
    found = .false.
    next  = i
    first = 0
    last  = -1
    if (i+3 > len(input)) return
    if (lower_case(input(i:i+2)) /= 'par') return
    p = i + 3
    call skip_space(input,p)
    if (p > len(input)) return
    if (input(p:p) /= '%') return
    p = p + 1
    call skip_space(input,p)
    start = p
    do while (p <= len(input))
       if (index(identifier,input(p:p)) == 0) exit
       p = p + 1
    enddo
    if (start == p) return
    key = lower_case(input(start:p-1))
    call skip_space(input,p)
    do while (p <= len(input))
       if (input(p:p) /= '(') exit
       j = index(input(p+1:),')')
       if (j == 0) return
       selection = input(p+1:p+j-1)
       colon = index(selection,':')
       if (colon > 0) then
          first = 1
          last  = character_capacity(key)
          if (len_trim(selection(:colon-1)) > 0) then
             read(selection(:colon-1),*,iostat=status) first
             if (status /= 0) first = 0
          endif
          if (len_trim(selection(colon+1:)) > 0) then
             read(selection(colon+1:),*,iostat=status) last
             if (status /= 0) first = 0
          endif
       endif
       p = p + j + 1
       call skip_space(input,p)
    enddo
    if (p > len(input)) return
    if (input(p:p) /= '=') return
    next  = p + 1
    found = .true.
  end subroutine parameter_assignment

  subroutine check_length(filename,key,length,capacity)
    character(*), intent(in) :: filename, key
    integer,      intent(in) :: length, capacity
    character(100) :: detail
    if (capacity == 0 .or. length < capacity) return
    if (length == capacity) then
       if (capacity == character_capacity(key)) error stop &
            'Input file '//filename//': par%'//key//' fills all characters of its key. Supply a shorter value.'
       return
    endif
    write(detail,'(a,i0,a,i0,a)') ' has ',length,' characters; the key holds ',capacity,' characters'
    error stop 'Input file '//filename//', group &parameters: par%'//key//trim(detail)
  end subroutine check_length

  subroutine first_group_error(filename)
    character(*), intent(in) :: filename
    error stop 'Input file '//filename//': the first group must be &parameters'
  end subroutine first_group_error

  pure function lower_case(text) result(lower)
    character(*), intent(in) :: text
    character(len(text)) :: lower
    integer :: i, k
    lower = text
    do i = 1, len(text)
       k = iachar(text(i:i))
       if (k >= iachar('A') .and. k <= iachar('Z')) lower(i:i) = achar(k+32)
    enddo
  end function lower_case

  subroutine check_character_keys(filename)
  !--- After the READ: a value that fills its key may have been cut.
    character(*), intent(in) :: filename
    call check_key('launch_sequence',       par%launch_sequence)
    call check_key('line_id',               par%line_id)
    call check_key('geometry',              par%geometry)
    call check_key('velocity_type',         par%velocity_type)
    call check_key('distance_unit',         par%distance_unit)
    call check_key('source_geometry',       par%source_geometry)
    call check_key('spectral_type',         par%spectral_type)
    call check_key('grid_type',             par%grid_type)
    call check_key('amr_type',              par%amr_type)
    call check_key('amr_file',              par%amr_file)
    call check_key('ionization_model',      par%ionization_model)
    call check_key('dust_model',            par%dust_model)
    call check_key('emissivity_model',      par%emissivity_model)
    call check_key('ion_model',             par%ion_model)
    call check_key('clump_radius_profile',  par%clump_radius_profile)
    call check_key('clump_density_profile', par%clump_density_profile)
    call check_key('clump_number_profile',  par%clump_number_profile)
    call check_key('clump_profile_file',    par%clump_profile_file)
    call check_key('clump_input_file',      par%clump_input_file)
    call check_key('base_name',             par%base_name)
    call check_key('out_file',              par%out_file)
    call check_key('file_format',           par%file_format)
    call check_key('h2_model',              par%h2_model)
    call check_key('h2_data_dir',           par%h2_data_dir)
    call check_key('scatt_mat_file',        par%scatt_mat_file)
    call check_key('line_prof_file',        par%line_prof_file)
    call check_key('input_field',           par%input_field)
    call check_key('dens_file',             par%dens_file)
    call check_key('temp_file',             par%temp_file)
    call check_key('velo_file',             par%velo_file)
    call check_key('emiss_file',            par%emiss_file)
    call check_key('cart_file',             par%cart_file)
    call check_key('star_file',             par%star_file)
  contains
    subroutine check_key(key,value)
      character(*), intent(in) :: key, value
      character(16) :: capacity
      if (len_trim(value) < len(value)) return
      write(capacity,'(i0)') len(value)
      error stop 'Input file '//filename//': par%'//key//' fills all '//trim(capacity)// &
         ' characters of its key. Supply a shorter value.'
    end subroutine check_key
  end subroutine check_character_keys

  integer function character_capacity(key) result(capacity)
    character(*), intent(in) :: key
    !--- The component lengths of params_type. Keep the list in step with the
    !--- character components of that type (and with check_character_keys).
    select case(key)
    case('launch_sequence');       capacity = len(par%launch_sequence)
    case('line_id');               capacity = len(par%line_id)
    case('geometry');              capacity = len(par%geometry)
    case('velocity_type');         capacity = len(par%velocity_type)
    case('distance_unit');         capacity = len(par%distance_unit)
    case('source_geometry');       capacity = len(par%source_geometry)
    case('spectral_type');         capacity = len(par%spectral_type)
    case('grid_type');             capacity = len(par%grid_type)
    case('amr_type');              capacity = len(par%amr_type)
    case('amr_file');              capacity = len(par%amr_file)
    case('ionization_model');      capacity = len(par%ionization_model)
    case('dust_model');            capacity = len(par%dust_model)
    case('emissivity_model');      capacity = len(par%emissivity_model)
    case('ion_model');             capacity = len(par%ion_model)
    case('clump_radius_profile');  capacity = len(par%clump_radius_profile)
    case('clump_density_profile'); capacity = len(par%clump_density_profile)
    case('clump_number_profile');  capacity = len(par%clump_number_profile)
    case('clump_profile_file');    capacity = len(par%clump_profile_file)
    case('clump_input_file');      capacity = len(par%clump_input_file)
    case('base_name');             capacity = len(par%base_name)
    case('out_file');              capacity = len(par%out_file)
    case('file_format');           capacity = len(par%file_format)
    case('h2_model');              capacity = len(par%h2_model)
    case('h2_data_dir');           capacity = len(par%h2_data_dir)
    case('scatt_mat_file');        capacity = len(par%scatt_mat_file)
    case('line_prof_file');        capacity = len(par%line_prof_file)
    case('input_field');           capacity = len(par%input_field)
    case('dens_file');             capacity = len(par%dens_file)
    case('temp_file');             capacity = len(par%temp_file)
    case('velo_file');             capacity = len(par%velo_file)
    case('emiss_file');            capacity = len(par%emiss_file)
    case('cart_file');             capacity = len(par%cart_file)
    case('star_file');             capacity = len(par%star_file)
    case default;                  capacity = 0
    end select
  end function character_capacity
end module parameter_input_mod
