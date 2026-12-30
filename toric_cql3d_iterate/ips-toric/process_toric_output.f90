!SF Cleanup 2023
!
! Writes the ICRF power that TORIC finds for each species to the plasma state,
! in W for each zone of rho_icrf:
!   picrf_srcs(:,1,j), picrf_totals(:,j)   direct power to species j of the ALLA list, 0 = electrons
!   picth                                  direct power to all thermal ions
!   picrf_abs(1)                           sum over all zones and species
!
program process_toric_output
  USE PLASMA_STATE_MOD
  USE SWIM_GLOBAL_DATA_MOD, ONLY :  &
    rspec, ispec

  IMPLICIT NONE

  INCLUDE 'netcdf.inc'

  !internal params
  integer, parameter :: swim_string_length = 256

  !internal vars
  INTEGER :: &
       ierr, i, isp, nedg, nzone, nions, nproeq
  INTEGER :: toric_to_alla(8)
  REAL(rspec):: &
       dpsi

  !cdf vars
  INTEGER :: &
       ncid, npsi, nspec

  REAL(rspec), allocatable, dimension(:) :: &
       psi_mesh, pow_prof_tot_elec, specif_volume, &
       atomic_masses, atomic_charges, &
       zone_volume, psi_zone, rho_zone, psi_eq

  REAL(rspec), allocatable, dimension(:,:) :: &
       pow_prof_ICfund_ions, pow_prof_ICharm_ions

  !namelist vars
  character (len =swim_string_length) :: cur_state_file = "ips-state.nc"
  CHARACTER(len=swim_string_length) :: toric_output_file = "toric_sol.cdf"

  !namelist
  namelist /toric_process_nml/ &
       cur_state_file, toric_output_file

  ! --- Begin Program Logic ---------

  ! read program input namelist
  !--------------------------------------------------------------------
  open (unit=21, file="toric_process.nml", status='old', &
       form='formatted', iostat=ierr)
  IF (ierr .ne. 0) call fail('cannot open toric_process.nml')
  READ(21,toric_process_nml)
  CLOSE (21)
  WRITE (*, toric_process_nml)

  ! Open the plasma state
  !--------------------------------------------------------------------
  CALL ps_get_plasma_state(ierr, trim(cur_state_file))
  if (ierr .ne. 0) call fail('cannot read the plasma state '//trim(cur_state_file))

  ! Open the toric output file and read it
  !--------------------------------------------------------------------
  call check(nf_open(trim(toric_output_file),nf_nowrite,ncid), trim(toric_output_file))
  npsi  = dim_size('n_of_rad_pts')
  nspec = dim_size('n_of_ionspec')
  write(*,*) 'radial points, ion species: ', npsi, nspec

  allocate(psi_mesh(npsi), pow_prof_tot_elec(npsi), specif_volume(npsi))
  allocate(pow_prof_ICfund_ions(nspec,npsi), pow_prof_ICharm_ions(nspec,npsi))
  allocate(atomic_masses(nspec), atomic_charges(nspec))

  call check(nf_get_var_double(ncid, var_id('psi_mesh'), psi_mesh), 'psi_mesh')
  call check(nf_get_var_double(ncid, var_id('specif_volume'), specif_volume), 'specif_volume')
  call check(nf_get_var_double(ncid, var_id('pow_prof_tot_elec'), pow_prof_tot_elec), 'pow_prof_tot_elec')
  call check(nf_get_var_double(ncid, var_id('pow_prof_ICfund_ions'), pow_prof_ICfund_ions), 'pow_prof_ICfund_ions')
  call check(nf_get_var_double(ncid, var_id('pow_prof_ICharm_ions'), pow_prof_ICharm_ions), 'pow_prof_ICharm_ions')
  call check(nf_get_var_double(ncid, var_id('atomic_masses'), atomic_masses), 'atomic_masses')
  call check(nf_get_var_double(ncid, var_id('atomic_charges'), atomic_charges), 'atomic_charges')
  ierr = nf_close(ncid)

  ! Ion species of toric, in the order of prepare_toric_input
  !--------------------------------------------------------------------
  toric_to_alla = 0
  nions = ps%nspec_tha
  do i = 1,nions
     toric_to_alla(i) = i
  enddo
  if (ps%nspec_rfmin .gt. 0) then
     nions = nions + 1
     toric_to_alla(nions) = ps%rfmin_to_alla(1)
  endif
  if (ps%nspec_fusion .gt. 0) then
     nions = nions + 1
     toric_to_alla(nions) = ps%sfus_to_alla(1)
  endif
  if (nions .ne. nspec) call fail('other number of ion species in toric than in the plasma state')
  do i = 1,nspec
     isp = toric_to_alla(i)
     write(*,*) 'toric species ', i, ' A, Z = ', atomic_masses(i), atomic_charges(i), ' is ', trim(ps%alla_name(isp))
     if (nint(atomic_masses(i)) .ne. nint(ps%m_ALLA(isp)/ps_mp) .or. &
         nint(atomic_charges(i)) .ne. nint(ps%q_ALLA(isp)/ps_xe)) &
         call fail('A or Z of this species is not the one in the plasma state')
  enddo

  ! Zones of toric: one around each mesh point up to the plasma edge
  !--------------------------------------------------------------------
  nedg = count(psi_mesh .le. 1.0_rspec + 1.0e-9_rspec)
  dpsi = psi_mesh(3) - psi_mesh(2)     ! the first point is not exactly at 0
  allocate(zone_volume(nedg), psi_zone(nedg+1), rho_zone(nedg+1))
  zone_volume = dpsi*specif_volume(1:nedg)     ! m^3; specif_volume is per unit of psi_mesh
  psi_zone(1) = 0.0_rspec
  psi_zone(2:nedg) = 0.5_rspec*(psi_mesh(1:nedg-1) + psi_mesh(2:nedg))
  psi_zone(nedg+1) = 1.0_rspec

  ! psi_mesh is sqrt(poloidal flux), rho in the plasma state sqrt(toroidal flux)
  nproeq = size(ps%rho_eq)
  allocate(psi_eq(nproeq))
  psi_eq = sqrt(ps%psipol/ps%psipol(nproeq))
  call ps_user_1dintrp_vec(psi_zone, psi_eq, ps%rho_eq, rho_zone, ierr)
  if (ierr .ne. 0) call fail('cannot interpolate rho')
  rho_zone(1) = 0.0_rspec
  rho_zone(nedg+1) = 1.0_rspec

  ! Power of each species in W. The profiles are in W/cm^3 for each MW absorbed,
  ! so profile*volume in m^3 is the fraction of the absorbed power, which
  ! toric takes as pwtot = power_ic(1)
  !--------------------------------------------------------------------
  if (ps%nicrf_src .gt. 1) write(*,*) 'WARNING: only the first of ', ps%nicrf_src, ' ICRF sources is in toric'
  nzone = size(ps%rho_icrf) - 1
  ps%picrf_srcs(:,1,:) = 0.0_rspec
  call to_state(pow_prof_tot_elec(1:nedg), 0)
  do i = 1,nspec
     call to_state(pow_prof_ICfund_ions(i,1:nedg) + pow_prof_ICharm_ions(i,1:nedg), toric_to_alla(i))
  enddo
  ps%picrf_totals = sum(ps%picrf_srcs, dim=2)
  ps%picth = 0.0_rspec
  do i = 1,ps%nspec_tha
     ps%picth = ps%picth + ps%picrf_totals(:,i)
  enddo
  ps%picrf_abs(1) = sum(ps%picrf_srcs(:,1,:))
  write(*,*) 'power_ic(1), picrf_abs(1), sum of picth (W): ', ps%power_ic(1), ps%picrf_abs(1), sum(ps%picth)

  CALL ps_store_plasma_state(ierr, trim(cur_state_file))
  if (ierr .ne. 0) call fail('cannot write the plasma state '//trim(cur_state_file))
  write(*,*) 'process_toric_output: stored the plasma state'

contains

  !power density of toric to W in the zones of rho_icrf, for species isp_alla
  subroutine to_state(profile, isp_alla)
    real(rspec), intent(in) :: profile(:)
    integer, intent(in) :: isp_alla
    real(rspec) :: power(nedg), power_ps(nzone)

    power = ps%power_ic(1)*zone_volume*profile
    if (.not. all(abs(power) .lt. 1.0e99_rspec)) call fail('power is not finite')
    call ps_user_rezone1(rho_zone, ps%rho_icrf, power, power_ps, ierr, nonorm = .TRUE.)
    if (ierr .ne. 0) call fail('cannot rezone the power')
    ps%picrf_srcs(:,1,isp_alla) = power_ps
    write(*,*) 'power (W) in toric, in the plasma state: ', sum(power), sum(power_ps), ' ', trim(ps%alla_name(isp_alla))
  end subroutine to_state

  integer function dim_size(name)
    character(*), intent(in) :: name
    integer :: id
    call check(nf_inq_dimid(ncid, name, id), name)
    call check(nf_inq_dimlen(ncid, id, dim_size), name)
  end function dim_size

  integer function var_id(name)
    character(*), intent(in) :: name
    call check(nf_inq_varid(ncid, name, var_id), name)
  end function var_id

  subroutine check(istatus, what)
    integer, intent(in) :: istatus
    character(*), intent(in) :: what
    if (istatus .ne. nf_noerr) call fail('netcdf, '//what//': '//trim(nf_strerror(istatus)))
  end subroutine check

  subroutine fail(message)
    character(*), intent(in) :: message
    write(*,*) 'process_toric_output: ', message
    call exit(1)
  end subroutine fail

end program process_toric_output
