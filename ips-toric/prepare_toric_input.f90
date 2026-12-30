! Writes the input files of TORIC Turbo, torica.inp and equidt.data, from the plasma state and
! machine.inp, for ion cyclotron waves and lower hybrid waves.
!
! machine.inp has the namelists /toricainp/, /qldinp/, /equidata/ and, if needed, /nonmaxinp/ with the
! antenna, the resolution and other choices of the user. This program sets everything which follows from
! the plasma state, from the config file of the IPS (toric_prepare.nml, written by rf_toric.py), and from
! the iteration with CQL3D. All variables are described in doc/UsersGuide/man_toric of TORIC.
!
! The program also writes the density of a minority which is given as a fraction of the electrons to the
! plasma state, and the species with diffusion coefficients to evolved_species.dat.
!
! JCW 2007, 2008; PTB 2012; JPL 2016 (lower hybrid); DBB 2017; SF 2023, 2026 (one program for all waves)

program prepare_toric_input

  use plasma_state_mod
  use swim_global_data_mod, only : rspec
  use strings, only : to_upper
  use evolved_species

  implicit none

  integer, parameter :: nspmx = 8               ! ion species in TORIC
  integer, parameter :: max_runs = 50           ! values of nphi in /qldinp/
  real(rspec), parameter :: cubic_cm = 1.0e-6_rspec

  type(species), allocatable :: ions(:), evolved(:)
  integer :: ierr, io, i, lun
  logical :: lh, state_changed = .false.

  ! /toric_prepare_nml/, from rf_toric.py
  !--------------------------------------------------------------------
  character(256) :: cur_state_file = 'ips-state.nc'
  character(256) :: cur_cql_file = 'cql3d.nc'
  character(16) :: arg_wave = 'IC'
  character(16) :: arg_specs = 'MIN'
  character(256) :: arg_custom_specs = ' '
  character(16) :: arg_inumin_mode = 'Maxwell'  ! 'nonMaxwell': distribution functions of CQL3D
  real(rspec) :: arg_enorm = 0.0_rspec          ! keV, 0: as in machine.inp
  integer :: arg_nsurf_fp = 0                   ! surfaces of CQL3D, 0: as in machine.inp
  real(rspec) :: arg_rho_fplo = 0.01_rspec, arg_rho_fphi = 0.95_rspec
  integer :: force_defaults = 0                 ! 1: safe settings, 2: also the resolution

  namelist /toric_prepare_nml/ &
       cur_state_file, cur_cql_file, arg_wave, arg_specs, arg_custom_specs, arg_inumin_mode, &
       arg_enorm, arg_nsurf_fp, arg_rho_fplo, arg_rho_fphi, force_defaults

  ! /toric_mode/
  !--------------------------------------------------------------------
  character(16) :: toricmode = 'toric'

  ! /toricainp/, with the defaults of TORIC, except IREGAX and TIMING_ON
  !--------------------------------------------------------------------
  character(2) :: wave = 'IC'
  integer :: kvrb = 0
  integer :: nmod = 0, ntt = 0, nelm = 0        ! resolution, has to be in machine.inp
  integer :: nptvac = -1, mxmvac = 15
  real(rspec) :: freqcy = 0.0_rspec             ! Hz, for LH from the plasma state
  integer :: nphi = 0
  integer :: nant = 1
  real(rspec) :: antlen = 0.0_rspec, antlc = 1.0_rspec, theant(4) = 0.0_rspec, antphipos(4) = 0.0_rspec
  logical :: use_zant = .false.
  real(rspec) :: zant(4) = 0.0_rspec
  character(2) :: antpol = 'SW'                 ! LH: slow wave
  real(rspec) :: anzedg = 0.0_rspec             ! LH: n_parallel at the launcher
  integer :: iflr = 1, ibpol = 1, iqtor = 1, icoll = 0, iezvac = 1, ibweld = 1, icosig = 0
  integer :: iregax = 1
  integer :: iclres = 0
  real(rspec) :: enhcol = 1.0_rspec, anufe_edge = 0.0_rspec, dnures = 1.0_rspec, tnures = 1.0_rspec
  integer :: isol = 1, mastch = 1, iout = 0, io_ncdf = 1, iqld = 1, iwdisk = 1, ipltht = 0
  integer :: inumin(nspmx) = 0, inumin_e = 0
  real(rspec) :: zeff = 1.0_rspec
  integer :: bscale = 12, pcblock = 4
  logical :: single_factors = .false.           ! matrix factors in single precision, half of the memory
  logical :: timing_on = .true., fftw_measure = .false.
  character(80) :: scratchpath = './'

  ! /qldinp/. Velocity step d_u for ions: TORIC sets negative coefficients to 0, which adds power,
  ! about 7% with 0.0025, 2% with 0.01 (ITER, He3)
  !--------------------------------------------------------------------
  integer :: num_runs = 1
  character(80) :: path = './', files_toric(max_runs) = ' '
  real(rspec) :: pw_nphi(max_runs) = 0.0_rspec, pwtot
  integer :: ispec_dql(nspmx) = -1, ih_dql(nspmx) = -1
  character(80) :: ascii_name(nspmx) = ' '
  integer :: npsi_qld = 60, subsmth = 0, cutoff_filter = 0, ibessel = 1, qld_form = 1
  real(rspec) :: d_u = 0.01_rspec, rho_min = 0.05_rspec, rho_max = 0.95_rspec
  real(rspec) :: enorm = 1000.0_rspec, wdelta = -1.0_rspec, deltapsi
  logical :: ascii_out = .true., ncdf_out = .false.

  ! /nonmaxinp/, optional in machine.inp
  !--------------------------------------------------------------------
  character(255) :: cql3d_file
  real(rspec) :: bmax_by_bmin = 2.0_rspec
  integer :: ntheta = 64
  real(rspec) :: velocity_normalization = 0.0_rspec     ! cm/s, 0: the whole mesh of CQL3D

  ! /equidata/. The analytic equilibrium and profiles are not used
  !--------------------------------------------------------------------
  integer :: igsmhd = 1, intchb = 0, idprof = 1, maxmod = 0, iudsym = 0
  real(rspec) :: rtor = 0, rplasm = 0, ashift = 0, aellip = 0, sellip = 0, strian = 0, azvert = 0, &
       strigz = 0, sp_xs1 = 0, bzero = 0, aicurr = 0, qaxis = 0, qedge = 0, ppjte = 0, ppjti = 0, &
       denec = 0, tempec = 0, ppnei = 0, ppnee = 0, pptei = 0, pptee = 0, dnsepr = 0, tesepr = 0, &
       so_thickness = 0, gldn = 0, glte = 0
  real(rspec), dimension(nspmx) :: aconc = 0, tempic = 0, pptii = 0, pptie = 0, tisepr = 0, glti = 0
  integer :: nspec, mainsp = 1
  real(rspec) :: atm(nspmx) = 0, azi(nspmx) = 0
  real(rspec) :: dist_plafars = 0.0_rspec, dist_plaant = 1.0_rspec, dist_plawall(4) = 2.5_rspec
  character(80) :: inputpath = './', equil_file = 'equigs.data', profnt_file = 'equidt.data'

  ! /ips/, for the programs which read the output
  !--------------------------------------------------------------------
  integer :: toric_to_alla(nspmx) = 0

  namelist /toric_mode/ toricmode

  namelist /toricainp/ &
       wave,   kvrb,   anzedg, antpol, inumin_e, &
       nmod,   ntt,    nelm,   nptvac, mxmvac, &
       freqcy, nphi,   nant,   antlen, antlc,  theant, antphipos, use_zant, zant, &
       iflr,   ibpol,  iqtor,  icoll,  enhcol, anufe_edge, &
       iezvac, ibweld, icosig, iregax, &
       isol,   mastch, iout,   io_ncdf, iqld, &
       iwdisk, ipltht, zeff,   iclres, dnures, tnures, &
       timing_on, scratchpath, bscale, single_factors, pcblock, fftw_measure, &
       inumin

  namelist /qldinp/ &
       num_runs, path, files_toric, npsi_qld, d_u, &
       rho_min, rho_max, enorm, wdelta, deltapsi, &
       ispec_dql, ih_dql, pwtot, pw_nphi, subsmth, cutoff_filter, ibessel, &
       ascii_out, ncdf_out, ascii_name, qld_form

  namelist /nonmaxinp/ cql3d_file, bmax_by_bmin, ntheta, velocity_normalization

  namelist /equidata/ &
       igsmhd, intchb, idprof, maxmod, &
       rtor,   rplasm, ashift, aellip, sellip, strian, &
       iudsym, azvert, strigz, sp_xs1, bzero,  aicurr, &
       qaxis,  qedge,  ppjte,  ppjti,  nspec,  mainsp, &
       atm,    azi,    aconc,  denec,  tempec, tempic, &
       ppnei,  ppnee,  pptei,  pptee,  pptii,  pptie, &
       dnsepr, tesepr, tisepr, so_thickness, &
       gldn,   glte,   glti, &
       dist_plafars,   dist_plaant,    dist_plawall, &
       inputpath,      equil_file,     profnt_file

  namelist /ips/ toric_to_alla

  ! Choices of the config file, plasma state, species
  !--------------------------------------------------------------------
  open(newunit=lun, file='toric_prepare.nml', status='old', iostat=io)
  if (io /= 0) call stop_run('cannot open toric_prepare.nml')
  read(lun, nml=toric_prepare_nml)
  close(lun)
  write(*, nml=toric_prepare_nml)
  if (all(arg_inumin_mode /= [character(16) :: 'Maxwell', 'nonMaxwell'])) &
       call stop_run('unknown arg_inumin_mode '//arg_inumin_mode)

  call ps_get_plasma_state(ierr, trim(cur_state_file))
  if (ierr /= 0) call stop_run('cannot read the plasma state '//trim(cur_state_file))

  call ion_species(ions)
  call find_evolved(arg_wave, arg_specs, arg_custom_specs, evolved)
  lh = to_upper(trim(arg_wave)) == 'LH'
  if (.not. lh .and. to_upper(trim(arg_wave)) /= 'IC') call stop_run('TORIC has no waves '//trim(arg_wave))

  ! machine.inp
  !--------------------------------------------------------------------
  if (lh) then
     mxmvac = 63; d_u = 0.005_rspec
     antlen = 12.0_rspec; anzedg = -1.6_rspec
     dist_plaant = 0.5_rspec; dist_plawall = 10.0_rspec
  endif
  open(newunit=lun, file='machine.inp', status='old', iostat=io)
  if (io /= 0) call stop_run('cannot open machine.inp')
  read(lun, nml=qldinp)
  rewind(lun)
  read(lun, nml=toricainp)
  rewind(lun)
  read(lun, nml=equidata)
  rewind(lun)
  read(lun, nml=nonmaxinp, iostat=io)
  if (io > 0) call stop_run('error in the namelist /nonmaxinp/ of machine.inp')     ! io < 0: not there
  close(lun)

  if (force_defaults > 0) then
     nptvac = -1; mxmvac = merge(63, 15, lh); iqtor = 1; icoll = 0; iezvac = 1; ibweld = 1; icosig = 0
     iregax = 1; mastch = 1; ipltht = 0; iclres = 0; bscale = 12
     subsmth = 0; wdelta = -1.0_rspec; ncdf_out = .false.
     intchb = 0; so_thickness = 0.0_rspec
  endif
  if (force_defaults > 1) then     ! works for most cases of minority heating
     nmod = 127; ntt = 256; nelm = 500; pcblock = 4; d_u = 0.01_rspec
     dist_plafars = 0.0_rspec; dist_plaant = 1.0_rspec; dist_plawall = 2.5_rspec
  endif
  if (ntt <= 0 .or. nelm <= 0) call stop_run('NTT and NELM have to be in /toricainp/ of machine.inp')

  ! What follows from the use in the iteration: one run gives solution, plots and coefficients
  !--------------------------------------------------------------------
  toricmode = 'toric'
  isol = 1; iqld = 1; iout = 0; io_ncdf = 1; iwdisk = 1
  igsmhd = 1; idprof = 1; maxmod = 0; iudsym = 0
  inputpath = './'; equil_file = 'equigs.data'; profnt_file = 'equidt.data'
  path = './'; ascii_out = .true.
  num_runs = 1; files_toric = ' '; files_toric(1) = 'toric_sol.cdf'
  pw_nphi = 0.0_rspec; pw_nphi(1) = 1.0_rspec

  ! Wave
  !--------------------------------------------------------------------
  if (lh) then
     wave = 'LH'
     if (.not. allocated(ps%freq_lh)) call stop_run('the plasma state has no LH source')
     freqcy = ps%freq_lh(1)
     pwtot = ps%power_lh(1)
     if (ps%nlhrf_src > 1) write(*,*) 'WARNING: only the first of ', ps%nlhrf_src, ' LH sources is in TORIC'
     if (.not. allocated(ps%rho_lhrf)) then       ! the mesh for the powers, if the EPA made none
        ps%nrho_lhrf = nelm
        call ps_alloc_plasma_state(ierr)
        if (ierr /= 0) call stop_run('cannot allocate the LH profiles of the plasma state')
        ps%rho_lhrf = [(real(i-1,rspec)/(nelm-1), i = 1,nelm)]
        state_changed = .true.
     endif
  else
     wave = 'IC'
     if (.not. allocated(ps%power_ic)) call stop_run('the plasma state has no ICRF source')
     pwtot = ps%power_ic(1)
     if (freqcy <= 0.0_rspec) freqcy = ps%freq_ic(1)
     if (ps%freq_ic(1) > 0.0_rspec .and. abs(freqcy/ps%freq_ic(1) - 1.0_rspec) > 1.0e-3_rspec) &
          write(*,*) 'WARNING: FREQCY of machine.inp is not that of the plasma state: ', freqcy, ps%freq_ic(1)
     ! several nphi need one solution for each, and then a run with toricmode = 'qld_CQL3D'
     if (ps%num_nphi(1) > 1) call stop_run('the plasma state has several toroidal modes, only one is supported')
  endif
  if (freqcy <= 0.0_rspec) call stop_run('the frequency is 0')
  if (pwtot <= 0.0_rspec) call stop_run('the RF power in the plasma state is 0')

  ! Species. TORIC has integer masses and charges
  !--------------------------------------------------------------------
  nspec = size(ions)
  if (nspec > nspmx) call stop_run('too many ion species for TORIC')
  mainsp = 1
  atm = 0.0_rspec; atm(1:nspec) = ions%a
  azi = 0.0_rspec; azi(1:nspec) = ions%z
  toric_to_alla(1:nspec) = ions%alla
  if (ps%zeff(1) /= 0.0_rspec) zeff = ps%zeff(1)

  ! Species with coefficients. With arg_inumin_mode = 'nonMaxwell' their distribution functions come from
  ! CQL3D
  !--------------------------------------------------------------------
  call find_harmonics(evolved, freqcy)
  ispec_dql = -1; ih_dql = -1; ascii_name = ' '; inumin = 0; inumin_e = 0
  do i = 1,size(evolved)
     ispec_dql(i) = evolved(i)%toric
     ih_dql(i) = evolved(i)%harmonic
     ascii_name(i) = coefficient_file(i)
     if (arg_inumin_mode == 'Maxwell') cycle
     if (evolved(i)%source /= src_electron) then
        inumin(evolved(i)%toric) = 1
     elseif (lh) then
        inumin_e = 1
     else
        write(*,*) 'WARNING: electrons are Maxwellian in TORIC with IC waves, also if CQL3D evolves them'
     endif
  enddo
  if (any(inumin > 0) .and. any(evolved%source == src_electron)) then
     ! The mesh of CQL3D goes to the velocity of the electrons then, and the ions are in its first percents.
     ! TORIC needs only this part, see tandem in prepare_cql3d_input.f90
     if (arg_enorm <= 0.0_rspec) call stop_run('electrons and ions together need ENORM in the config file')
     velocity_normalization = 1.0e2_rspec*sqrt(2.0e3_rspec*arg_enorm*ps_xe/ps%m_alla(evolved(1)%alla))
  endif
  cql3d_file = cur_cql_file
  call write_species(evolved, 'evolved_species.dat')

  if (arg_enorm > 0.0_rspec) enorm = arg_enorm
  if (arg_nsurf_fp > 0) then
     npsi_qld = arg_nsurf_fp
     rho_min = arg_rho_fplo
     rho_max = arg_rho_fphi
  endif
  deltapsi = ps%psipol(ps%nrho_eq)     ! Wb/rad

  ! torica.inp
  !--------------------------------------------------------------------
  open(newunit=lun, file='torica.inp', status='replace', delim='quote')
  write(lun, nml=toric_mode)
  write(lun, nml=qldinp)
  write(lun, nml=toricainp)
  write(lun, nml=equidata)
  if (any(inumin > 0) .or. inumin_e > 0) write(lun, nml=nonmaxinp)
  write(lun, nml=ips)
  close(lun)

  call write_profiles

  if (state_changed) then
     call ps_store_plasma_state(ierr, trim(cur_state_file))
     if (ierr /= 0) call stop_run('cannot write the plasma state '//trim(cur_state_file))
  endif
  write(*,*) 'prepare_toric_input: normal end'

contains

  !--------------------------------------------------------------------
  ! equidt.data: densities in cm^-3 and temperatures in keV on the mesh ps%rho, given as sqrt(psi)
  !--------------------------------------------------------------------
  subroutine write_profiles
    integer :: iunit, n, k, iwarn
    real(rspec), allocatable :: zones(:), ne(:), dens(:), temp(:), x_toric(:), psi_eq(:)
    real(rspec), allocatable :: ns_tha(:,:), ts_tha(:,:), v_pars(:,:)

    n = size(ps%rho)
    allocate(ne(n), dens(n), temp(n), x_toric(n), psi_eq(ps%nrho_eq))
    allocate(ns_tha(n-1,ps%nspec_tha), ts_tha(n-1,ps%nspec_tha), v_pars(n-1,ps%nspec_tha))
    zones = centers(ps%rho)

    open(newunit=iunit, file=profnt_file, status='replace')
    write(iunit,'(A10,5i4)') 'PS-state', n, nspec, mainsp, 1, 1
    write(iunit,'(2i4)') (ions(i)%a, ions(i)%z, i = 1,nspec)

    psi_eq = ps%psipol     ! as argument ps%psipol would be taken for a zone centered variable
    call ps_user_1dintrp_vec(ps%rho, ps%rho_eq, psi_eq, x_toric, ierr)
    if (ierr /= 0) call stop_run('cannot interpolate the poloidal flux')
    x_toric = sqrt(x_toric/x_toric(n))
    write(iunit,'(A20)') 'Sqrt(Psi / Psilim)'
    write(iunit,'(5E16.9)') x_toric

    call to_rho(ps%rho, ps%ns(:,0), ne)
    call to_rho(ps%rho, ps%Ts(:,0), temp)
    write(iunit,'(A10)') 'n_e'
    write(iunit,'(5E16.9)') ne*cubic_cm
    write(iunit,'(A10)') 't_e'
    write(iunit,'(5E16.9)') temp

    call ps_tha_fetch(ierr, ps, 1.0e-12_rspec, ns_tha, ts_tha, v_pars, iwarn)
    if (ierr /= 0) call stop_run('cannot get the profiles of the abridged species list')

    do i = 1,nspec
       k = ions(i)%number
       select case (ions(i)%source)
       case (src_thermal)
          call to_rho(ps%rho, ns_tha(:,k), dens)
          call to_rho(ps%rho, ts_tha(:,k), temp)
       case (src_beam)
          call to_rho(ps%rho_nbi, ps%nbeami(:,k), dens)
          call to_rho(ps%rho_nbi, (ps%eperp_beami(:,k) + ps%epll_beami(:,k))/1.5_rspec, temp)
       case (src_minority)
          if (ps%kdens_rfmin == 'fraction') then
             dens = ps%fracmin(k)*ne
             call ps_user_1dintrp_vec(centers(ps%rho_icrf), zones, ps%fracmin(k)*ps%ns(:,0), ps%nmini(:,k), ierr)
             if (ierr /= 0) call stop_run('cannot interpolate the minority density')
             state_changed = .true.
          else
             call to_rho(ps%rho_icrf, ps%nmini(:,k), dens)
          endif
          if (ps%isThermal(k) == 1) then     ! as the first thermal ion
             call to_rho(ps%rho, ts_tha(:,1), temp)
          else
             call to_rho(ps%rho_icrf, (ps%eperp_mini(:,k) + ps%epll_mini(:,k))/1.5_rspec, temp)
          endif
       case (src_fusion)
          call to_rho(ps%rho_fus, ps%nfusi(:,k), dens)
          call to_rho(ps%rho_fus, (ps%eperp_fusi(:,k) + ps%epll_fusi(:,k))/1.5_rspec, temp)
       end select
       write(*,*) 'TORIC species ', i, ' ', ions(i)%name, ' A, Z = ', ions(i)%a, ions(i)%z, &
            ' center: ', dens(1), ' m^-3', temp(1), ' keV'
       write(iunit,'(A4,I2.2)') 'n_i_', i
       write(iunit,'(5E16.9)') dens*cubic_cm
       write(iunit,'(A4,I2.2)') 't_i_', i
       write(iunit,'(5E16.9)') temp
    enddo
    close(iunit)
  end subroutine write_profiles

  !centers of the zones between the points of a mesh
  function centers(rho) result(mid)
    real(rspec), intent(in) :: rho(:)
    real(rspec) :: mid(size(rho)-1)
    mid = 0.5_rspec*(rho(1:size(rho)-1) + rho(2:))
  end function centers

  !values in the zones of a mesh of the plasma state to the points ps%rho
  subroutine to_rho(rho_zones, values, points)
    real(rspec), intent(in) :: rho_zones(:), values(:)
    real(rspec), intent(out) :: points(:)
    call ps_user_1dintrp_vec(ps%rho, centers(rho_zones), values, points, ierr)
    if (ierr /= 0) call stop_run('cannot interpolate a profile of the plasma state')
  end subroutine to_rho

end program prepare_toric_input
