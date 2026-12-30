! The ion species of the plasma state, and those which CQL3D evolves with the diffusion coefficients
! of the RF code. The programs which write the inputs of TORIC and CQL3D both take the list from here,
! so that they agree on the order of the species and the names of the coefficient files.
!
! Parameters in the config file of the IPS:
!   WAVE     IC, LH, EC (only with GENRAY), HHFW (not implemented)
!   SPECS    E       electrons, the only choice for LH and EC
!            MIN     minority, first cyclotron harmonic
!            MIN+    minority, and the thermal ion with half its charge/mass, second harmonic
!            MIN++   MIN+ and electrons
!            CUSTOM  the species in CUSTOM_SPECS, for example  He3 T e
module evolved_species

  use plasma_state_mod, only : ps, ps_mp, ps_xe
  use swim_global_data_mod, only : rspec
  use strings, only : to_upper

  implicit none
  private
  public :: species, src_electron, src_thermal, src_beam, src_minority, src_fusion, max_evolved
  public :: ion_species, main_ion, find_evolved, find_harmonics, coefficient_file, write_species, stop_run

  ! where the density of a species is in the plasma state
  integer, parameter :: src_electron = 0, src_thermal = 1, src_beam = 2, src_minority = 3, src_fusion = 4

  integer, parameter :: max_evolved = 4   ! ngena of CQL3D

  type species
     character(32) :: name = ' '          ! as in the plasma state, for example He3_rfmi
     integer :: alla = -1                 ! index in the abridged list, ps%alla_name
     integer :: source = -1               ! src_electron, src_thermal, ..
     integer :: number = 0                ! index in the list of the source, for example ps%nmini(:,number)
     integer :: a = 0, z = -1             ! mass number and charge
     integer :: toric = 0                 ! index as ion species of TORIC, 0: electrons
     integer :: harmonic = 0              ! cyclotron harmonic, 0: Landau damping
  end type species

contains

  !--------------------------------------------------------------------
  ! All ion species which have a density, in the order of TORIC
  !--------------------------------------------------------------------
  subroutine ion_species(ions)
    type(species), allocatable, intent(out) :: ions(:)
    integer :: i

    if (ps%nspec_tha < 1) call stop_run('no thermal ion in the plasma state')
    allocate(ions(0))
    do i = 1,ps%nspec_tha
       call add(i, src_thermal, i)
    enddo
    if (allocated(ps%nbeami)) then
       do i = 1,ps%nspec_beam
          call add(ps%snbi_to_alla(i), src_beam, i)
       enddo
    endif
    if (allocated(ps%nmini)) then
       do i = 1,ps%nspec_rfmin
          call add(ps%rfmin_to_alla(i), src_minority, i)
       enddo
    endif
    if (allocated(ps%nfusi)) then
       do i = 1,ps%nspec_fusion
          call add(ps%sfus_to_alla(i), src_fusion, i)
       enddo
    endif

  contains

    subroutine add(alla, source, number)
      integer, intent(in) :: alla, source, number
      type(species) :: new

      new%name = ps%alla_name(alla)
      new%alla = alla
      new%source = source
      new%number = number
      new%a = nint(ps%m_alla(alla)/ps_mp)
      new%z = nint(ps%q_alla(alla)/ps_xe)
      new%toric = size(ions) + 1
      ions = [ions, new]
    end subroutine add

  end subroutine ion_species

  !--------------------------------------------------------------------
  ! The species which CQL3D evolves: ions first, electrons last, as CQL3D needs it
  !--------------------------------------------------------------------
  subroutine find_evolved(wave, specs, custom_specs, list)
    character(*), intent(in) :: wave, specs, custom_specs
    type(species), allocatable, intent(out) :: list(:)
    type(species), allocatable :: ions(:)
    type(species) :: electrons
    integer :: i, imin

    select case (to_upper(trim(wave)))
    case ('IC', 'LH', 'EC')
    case ('HHFW')
       call stop_run('WAVE = HHFW is not implemented. TORIC has these waves (IFLR = 0), but neither '// &
            'coefficients nor numerical distribution functions for them')
    case default
       call stop_run('WAVE = '//trim(wave)//' is unknown. Choices: IC, LH, EC, HHFW')
    end select

    if (to_upper(trim(wave)) /= 'IC' .and. index(to_upper(specs), 'MIN') > 0) &
         call stop_run('WAVE = '//trim(wave)//' heats only electrons, use SPECS = E')

    call ion_species(ions)
    electrons%name = ps%alla_name(0)
    electrons%alla = 0
    electrons%source = src_electron

    allocate(list(0))
    select case (to_upper(trim(specs)))
    case ('E')
       list = [electrons]
    case ('MIN', 'MIN+', 'MIN++')
       imin = 0
       do i = size(ions),1,-1
          if (ions(i)%source == src_minority) imin = i
       enddo
       if (imin == 0) call stop_run('SPECS = '//trim(specs)//' needs an RF minority in the plasma state')
       ions(imin)%harmonic = 1
       list = [ions(imin)]
       if (to_upper(trim(specs)) /= 'MIN') then
          ! at the first harmonic of the minority, this ion has its second one
          i = main_ion(ions, like=ions(imin), ratio=2)
          if (i == 0) call stop_run('no thermal ion with half the charge/mass of '//trim(ions(imin)%name)// &
               ', use SPECS = MIN')
          ions(i)%harmonic = 2
          list = [list, ions(i)]
       endif
       if (to_upper(trim(specs)) == 'MIN++') list = [list, electrons]
    case ('CUSTOM')
       call find_custom(custom_specs, ions, electrons, list)
    case default
       call stop_run('SPECS = '//trim(specs)//' is unknown. Choices: E, MIN, MIN+, MIN++, CUSTOM')
    end select

    if (size(list) > max_evolved) call stop_run('CQL3D can not evolve so many species at once')
    if (to_upper(trim(wave)) /= 'IC' .and. any(list%source /= src_electron)) &
         call stop_run('WAVE = '//trim(wave)//' heats only electrons, use SPECS = E')
  end subroutine find_evolved

  !--------------------------------------------------------------------
  ! The thermal ion with the highest density on axis. With ratio, only ions with this ratio of
  ! charge/mass to that of ion like, and not impurities (charge above 5). 0: none
  !--------------------------------------------------------------------
  integer function main_ion(ions, like, ratio) result(found)
    type(species), intent(in) :: ions(:)
    type(species), intent(in), optional :: like
    integer, intent(in), optional :: ratio       ! charge/mass of ion like is this much larger
    real(rspec) :: dens, dens_max
    integer :: i

    found = 0
    dens_max = -1.0_rspec
    do i = 1,size(ions)
       if (ions(i)%source /= src_thermal) cycle
       if (present(like)) then
          if (ions(i)%z > 5 .or. ratio*ions(i)%z*like%a /= like%z*ions(i)%a) cycle
       endif
       dens = 0.0_rspec                          ! several impurities merged into one species
       if (ps%sa_index(ions(i)%alla) > 0) dens = ps%ns(1,ps%sa_index(ions(i)%alla))
       if (dens > dens_max) then
          found = i
          dens_max = dens
       endif
    enddo
  end function main_ion

  !--------------------------------------------------------------------
  ! Names from the config file, separated by blanks or commas: the full name in the plasma state, or
  ! the part before _, without regard to case
  !--------------------------------------------------------------------
  subroutine find_custom(custom_specs, ions, electrons, list)
    character(*), intent(in) :: custom_specs
    type(species), intent(in) :: ions(:), electrons
    type(species), allocatable, intent(inout) :: list(:)
    type(species), allocatable :: every(:)
    character(len(custom_specs)+1) :: rest
    character(32) :: name, full
    character(256) :: names
    integer :: i, n, found
    logical :: with_electrons

    every = [ions, electrons]
    names = ' '
    do i = 1,size(every)
       names = trim(names)//' '//every(i)%name
    enddo

    with_electrons = .false.
    rest = adjustl(custom_specs)
    do i = 1,len(rest)
       if (index(',;"''', rest(i:i)) > 0) rest(i:i) = ' '
    enddo
    rest = adjustl(rest)
    do while (rest /= ' ')
       name = to_upper(rest(1:index(rest,' ')-1))
       rest = adjustl(rest(index(rest,' '):))
       found = 0
       do i = 1,size(every)              ! the full name
          if (to_upper(every(i)%name) == name) found = i
       enddo
       if (found == 0) then
          n = 0
          do i = 1,size(every)           ! the part before _
             full = to_upper(every(i)%name)
             if (index(full,'_') == 0) cycle
             if (full(1:index(full,'_')-1) == name) then
                n = n + 1; found = i
             endif
          enddo
          if (n == 0) call stop_run('CUSTOM_SPECS: '//trim(name)//' is not in the plasma state, which has'//trim(names))
          if (n > 1) call stop_run('CUSTOM_SPECS: '//trim(name)//' is not unique, use a full name of'//trim(names))
       endif
       if (every(found)%source == src_electron) then
          with_electrons = .true.
       elseif (any(list%alla == every(found)%alla)) then
          call stop_run('CUSTOM_SPECS has '//trim(name)//' twice')
       else
          list = [list, every(found)]
       endif
    enddo
    if (with_electrons) list = [list, electrons]
    if (size(list) == 0) call stop_run('SPECS = CUSTOM needs CUSTOM_SPECS, with some of'//trim(names))
  end subroutine find_custom

  !--------------------------------------------------------------------
  ! Cyclotron harmonics of the ions which have none yet (CUSTOM), from the field on the magnetic axis
  !--------------------------------------------------------------------
  subroutine find_harmonics(list, frequency)
    type(species), intent(inout) :: list(:)
    real(rspec), intent(in) :: frequency      ! Hz
    real(rspec), parameter :: twopi = 6.283185307179586_rspec
    real(rspec) :: ratio
    integer :: i

    do i = 1,size(list)
       if (list(i)%source == src_electron .or. list(i)%harmonic > 0) cycle
       ratio = frequency*twopi*ps%m_alla(list(i)%alla)/(ps%q_alla(list(i)%alla)*abs(ps%b_axis))
       write(*,'(1x,a,f7.3)') trim(list(i)%name)//': frequency/cyclotron frequency on axis = ', ratio
       list(i)%harmonic = nint(ratio)
       if (list(i)%harmonic < 1 .or. list(i)%harmonic > 2) &
            call stop_run('TORIC has coefficients only for the harmonics 1 and 2, not for '//trim(list(i)%name))
    enddo
  end subroutine find_harmonics

  !--------------------------------------------------------------------
  character(16) function coefficient_file(i)
    integer, intent(in) :: i
    write(coefficient_file,'(a,i0)') 'du0u0_input_', i
  end function coefficient_file

  !--------------------------------------------------------------------
  ! Table for the log, and for the python components: name, index in TORIC, harmonic, file
  !--------------------------------------------------------------------
  subroutine write_species(list, filename)
    type(species), intent(in) :: list(:)
    character(*), intent(in) :: filename
    integer :: i, lun

    open(newunit=lun, file=filename, status='replace', action='write')
    do i = 1,size(list)
       write(lun,'(a,2(1x,i0),1x,a)') trim(list(i)%name), list(i)%toric, list(i)%harmonic, trim(coefficient_file(i))
       write(*,*) 'evolved species ', i, ': ', trim(list(i)%name), ' A, Z = ', list(i)%a, list(i)%z
    enddo
    close(lun)
  end subroutine write_species

  !--------------------------------------------------------------------
  ! stop with a text ends with status 0, which the IPS takes for success
  !--------------------------------------------------------------------
  subroutine stop_run(message)
    character(*), intent(in) :: message
    write(*,*) 'STOP: ', message
    flush(6)
    call exit(1)
  end subroutine stop_run

end module evolved_species
