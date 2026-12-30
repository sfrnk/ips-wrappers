! Writes the input file of CQL3D, cqlinput_new, from the template cqlinput and the plasma state.
!
! The template has the numerical settings of the user. This program sets the species and their
! profiles, the time step, the energy and radial meshes, and the source of the RF diffusion. The
! choices come from the config file of the IPS (cql3d_prepare.nml, written by fp_cql3d.py):
!
!   wave      IC, LH, EC
!   rf_code   TORIC   diffusion coefficients in du0u0_input_1, _2, ..
!             AORSA   the same files, not tested
!             GENRAY  rays in genray.nc, for LH and EC
!   specs     species to evolve, see common/evolved_species.f90
!
! Collisions: always colmodl=3. General species collide with the Maxwellian ones, and CQL3D adds a
! Maxwellian copy of each general species itself. So the Maxwellian species written here are only
! those which are not evolved.
!   Do not use colmodl=0 for RF: these simulations have no radial turbulent transport, so nothing
! removes the heat and the bulk of each flux surface heats up without end. With colmodl=3 the bulk
! relaxes to the background Maxwellian, whose temperature is the one that transport sets.
!   To be reconsidered if radial diffusion is ever included properly.
!
! 2007-2019: BobH, PTB, DBB. SF cleaned up 2023, 2026 (one version for all waves and RF codes)

      program prepare_cql3d_input

      ! "output" of the plasma state is also a name in the CQL3D namelists
      use plasma_state_mod, ps_output_local => output
      use swim_global_data_mod, only : rspec
      use strings, only : to_upper
      use evolved_species, only : species, src_electron, src_thermal,
     1 src_beam, src_minority, src_fusion, ion_species, main_ion,
     1 find_evolved, coefficient_file, write_species, stop_run

      ! the CQL3D headers need these types
      implicit integer (i-n), real*8 (a-h,o-z)

      real(rspec), parameter :: twopi = 6.2831853071795862_rspec
      integer, parameter :: nj = 101         ! points of the profiles

      ! CQL3D namelists and their storage
      !----------------------------------------------------------------
      include 'param.h'
      include 'name_decl.h'
      include 'frname_decl.h'
      include 'name.h'
      include 'frname.h'

      ! program variables
      !----------------------------------------------------------------
      type(species), allocatable :: ions(:), evolved(:)
      real(rspec) :: rho_zones(nj+1)
      logical :: electrons_evolve, ions_evolve

      ! /cql3d_prepare_nml/, from fp_cql3d.py
      !----------------------------------------------------------------
      character(256) :: cur_state_file = 'ips-state.nc'
      character(16) :: wave = 'IC'
      character(16) :: rf_code = 'TORIC'
      character(16) :: specs = 'MIN'
      character(256) :: custom_specs = ' '
      character(16) :: restart = 'disabled'
      integer :: nsteps = 0                  ! 0: nstop, dtr of the template
      real(rspec) :: arg_deltat = 0.0_rspec  ! s
      real(rspec) :: arg_enorm = 0.0_rspec   ! keV, 0: as in the template
      real(rspec) :: arg_enorm_e = 0.0_rspec ! electrons, if ions evolve too
      integer :: arg_nsurf_fp = 0            ! 0: lrz, rya of the template
      real(rspec) :: arg_rho_fplo = 0.01_rspec
      real(rspec) :: arg_rho_fphi = 0.95_rspec
      real(rspec) :: pscale(ngena) = 1.0_rspec

      namelist /cql3d_prepare_nml/
     1    cur_state_file, wave, rf_code, specs, custom_specs,
     1    restart, nsteps, arg_deltat, arg_enorm, arg_enorm_e,
     1    arg_nsurf_fp, arg_rho_fplo, arg_rho_fphi, pscale

      open(unit=21, file='cql3d_prepare.nml', status='old', iostat=ios)
      if (ios .ne. 0) call stop_run('cannot open cql3d_prepare.nml')
      read(21, nml=cql3d_prepare_nml)
      close(21)
      write(*, nml=cql3d_prepare_nml)

      ! template
      !----------------------------------------------------------------
      call aindfpa
      call aindflt
      call eqindflt
      call urfindfl
      call frinitl
      ipxy = 0                 ! have no defaults in these files
      jpxy = 0
      open(unit=22, file='cqlinput', status='old', iostat=ios)
      if (ios .ne. 0) call stop_run('cannot open the template cqlinput')
      read(22, nml=setup0, iostat=ios)
      if (ios .ne. 0) call stop_run('cqlinput needs the namelists /setup0/ and /setup/, not two times /setup/')
      read(22, nml=setup)
      read(22, nml=trsetup)
      read(22, nml=sousetup)
      read(22, nml=eqsetup)
      read(22, nml=rfsetup)
      read(22, nml=frsetup)
      close(22)
      if (ipxy .le. 0) ipxy = min(51, iy)          ! the defaults of CQL3D
      if (jpxy .le. 0) jpxy = 2*((min(101, jx+1) - 1)/2) + 1

      ! plasma state and species
      !----------------------------------------------------------------
      call ps_get_plasma_state(ierr, trim(cur_state_file))
      if (ierr .ne. 0) call stop_run('cannot read the plasma state '//trim(cur_state_file))
      call ion_species(ions)
      call find_evolved(wave, specs, custom_specs, evolved)
      electrons_evolve = any(evolved%source .eq. src_electron)
      ions_evolve = any(evolved%source .ne. src_electron)

      ! general settings
      !----------------------------------------------------------------
      nlwritf = 'ncdfdist'
      nlrestrt = 'disabled'
      if (restart .eq. 'enabled') nlrestrt = 'ncdfdist'
      eqdskin = 'eqdsk'
      radcoord = 'sqtorflx'
      if (colmodl .ne. 3) write(*,*) 'WARNING: colmodl = ', colmodl, ' of the template is replaced by 3, see the start of this file'
      colmodl = 3

      if (nsteps .gt. 0) nstop = nsteps
      if (arg_deltat .gt. 0.0_rspec) dtr = arg_deltat

      if (arg_nsurf_fp .gt. 0) then
         if (arg_nsurf_fp .gt. lrza) call stop_run('NSURF_FP is larger than lrza in param.h')
         lrz = arg_nsurf_fp
         lz = lrz
         rya(0) = 0.0_rspec
         do l = 1,lrz
            rya(l) = arg_rho_fplo + (l-1)*(arg_rho_fphi - arg_rho_fplo)/max(lrz-1,1)
         enddo
      endif

      ! One mesh in momentum/mass for all general species. With electrons and ions it has a part for
      ! each: tandem
      if (arg_enorm .gt. 0.0_rspec) enorm = arg_enorm
      if (electrons_evolve .and. ions_evolve) then
         if (arg_enorm_e .le. 0.0_rspec) call stop_run('electrons and ions together need ENORM_E in the '//
     1        'config file, the largest electron energy in keV')
         write(*,*) 'WARNING: electrons and ions together are experimental. The RF code has Maxwellian electrons'
         tandem = 'enabled'
         enormi = enorm
         enorme = arg_enorm_e
         pltlim = 'x'
      else
         tandem = 'disabled'
      endif

      ! uniform mesh for the profiles, and zones around its points
      njene = nj
      ryain(:) = 0.0_rspec
      do l = 1,nj
         ryain(l) = (l-1)/real(nj-1,rspec)
      enddo
      rho_zones(1) = 0.0_rspec
      rho_zones(2:nj) = 0.5_rspec*(ryain(1:nj-1) + ryain(2:nj))
      rho_zones(nj+1) = 1.0_rspec

      call set_rf_source
      call set_species
      call set_profiles

      ! output
      !----------------------------------------------------------------
      call write_species(evolved, 'evolved_species.dat')
      open(unit=64, file='cqlinput_new', delim='apostrophe', status='replace')
      write(64, nml=setup0)
      write(64, nml=setup)
      write(64, nml=trsetup)
      write(64, nml=sousetup)
      write(64, nml=eqsetup)
      write(64, nml=rfsetup)
      write(64, nml=frsetup)
      close(64)
      write(*,*) 'prepare_cql3d_input: normal end'

      contains

      !----------------------------------------------------------------
      ! Where the RF diffusion comes from. The other source is off, whatever the template has
      !----------------------------------------------------------------
      subroutine set_rf_source
      implicit none
      integer :: i

      rdcmod = 'disabled'
      urfmod = 'disabled'
      nrdc = 0
      rdc_netcdf = 'disabled'
      rdcfile(:) = 'notset'
      rdcscale(:) = 1.0_rspec

      select case (to_upper(trim(rf_code)))
      case ('TORIC', 'AORSA')
         if (to_upper(trim(wave)) .eq. 'EC') call stop_run('WAVE = EC needs RF_CODE = GENRAY')
         if (to_upper(trim(rf_code)) .eq. 'AORSA') then
            if (to_upper(trim(wave)) .ne. 'IC') call stop_run('RF_CODE = AORSA is only for WAVE = IC')
            write(*,*) 'WARNING: coefficients of AORSA are not tested'
         endif
         rdcmod = 'format1'
         nrdc = size(evolved)
         do i = 1,nrdc
            rdcfile(i) = coefficient_file(i)
            nrdcspecies(i) = i
            rdcscale(i) = pscale(i)
         enddo
         rdc_netcdf = 'all'         ! <mnemonic>_rdc.<i>.nc, the archive of the coefficients
         pwrscale(:) = 1.0_rspec    ! CQL3D uses it if rdcscale(1) = 1
      case ('GENRAY')
         if (to_upper(trim(wave)) .eq. 'IC') call stop_run('RF_CODE = GENRAY is only for WAVE = LH and EC')
         urfmod = 'enabled'
         rffile(1) = 'genray.nc'
      case ('NONE')                 ! no RF, to get first distribution functions
         write(*,*) 'no RF diffusion'
      case default
         call stop_run('RF_CODE = '//trim(rf_code)//' is unknown. Choices: TORIC, GENRAY, AORSA')
      end select
      end subroutine set_rf_source

      !----------------------------------------------------------------
      ! General species, and the Maxwellian species which are not evolved
      !----------------------------------------------------------------
      subroutine set_species
      implicit none
      integer :: i, imain

      kspeci(:,:) = ' '
      fmass(:) = 0.0_rspec
      bnumb(:) = 0.0_rspec
      enein(:,:) = 0.0_rspec
      ngen = size(evolved)
      nmax = 0
      do i = 1,ngen
         call set(i, evolved(i), 'general')
      enddo

      if (ions_evolve) then
         ! all species of the state, with their densities
         iprozeff = 'disabled'
         do i = 1,size(ions)
            if (.not. any(evolved%alla .eq. ions(i)%alla)) call add(ions(i))
         enddo
         if (.not. electrons_evolve) call add(species(name=ps%alla_name(0), alla=0, source=src_electron))
      else
         ! for electrons only Zeff matters: the main ion, thermal ions of the same charge, and an
         ! impurity which CQL3D adds. Its density follows from Zeff
         iprozeff = 'spline'
         izeff = 'backgrnd'
         imain = main_ion(ions)
         call add(ions(imain))
         do i = 1,size(ions)
            if (i .ne. imain .and. ions(i)%source .eq. src_thermal .and. ions(i)%z .eq. ions(imain)%z) call add(ions(i))
         enddo
      endif

      do i = 1,ngen+nmax
         write(*,*) 'species ', i, ' ', kspeci(1,i), ' ', kspeci(2,i), fmass(i), bnumb(i)
      enddo
      end subroutine set_species

      subroutine add(spec)
      implicit none
      type(species), intent(in) :: spec
      if (nmax .ge. nmaxa) call stop_run('too many Maxwellian species for CQL3D, see nmaxa in param.h')
      nmax = nmax + 1
      call set(ngen + nmax, spec, 'maxwell')
      end subroutine add

      subroutine set(k, spec, kind_of)
      implicit none
      integer, intent(in) :: k
      type(species), intent(in) :: spec
      character(*), intent(in) :: kind_of
      real(rspec), allocatable :: ns_tha(:,:), ts_tha(:,:), v_pars(:,:)
      integer :: iwarn, n

      kspeci(1,k) = spec%name
      kspeci(2,k) = kind_of
      fmass(k) = ps%m_alla(spec%alla)*1.0e3_rspec      ! g
      bnumb(k) = nint(ps%q_alla(spec%alla)/ps_xe)
      select case (spec%source)
      case (src_electron)
         call profile(ps%id_ns(0), enein(1:nj,k), 'n_e')
      case (src_thermal)
         if (ps%sa_index(spec%alla) .gt. 0) then
            call profile(ps%id_ns(ps%sa_index(spec%alla)), enein(1:nj,k), spec%name)
         else                ! several impurities merged into one species
            n = size(ps%rho) - 1
            allocate(ns_tha(n,ps%nspec_tha), ts_tha(n,ps%nspec_tha), v_pars(n,ps%nspec_tha))
            call ps_tha_fetch(ierr, ps, 1.0e-12_rspec, ns_tha, ts_tha, v_pars, iwarn)
            if (ierr .ne. 0) call stop_run('cannot get the density of '//spec%name)
            call ps_user_1dintrp_vec(ryain(1:nj), 0.5_rspec*(ps%rho(1:n)+ps%rho(2:n+1)),
     1           ns_tha(:,spec%number), enein(1:nj,k), ierr)
            if (ierr .ne. 0) call stop_run('cannot interpolate the density of '//spec%name)
         endif
      case (src_beam)
         call profile(ps%id_nbeami(spec%number), enein(1:nj,k), spec%name)
      case (src_minority)
         call profile(ps%id_nmini(spec%number), enein(1:nj,k), spec%name)
      case (src_fusion)
         call profile(ps%id_nfusi(spec%number), enein(1:nj,k), spec%name)
      end select
      end subroutine set

      !----------------------------------------------------------------
      ! Temperatures, Zeff and electric field. CQL3D has one temperature for all ions
      !----------------------------------------------------------------
      subroutine set_profiles
      implicit none
      integer :: i

      iprone = 'spline'
      iprote = 'spline'
      iproti = 'spline'
      enescal = 1.0e-6_rspec          ! to cm^-3
      ennscal = 1.0e-6_rspec
      tescal = 1.0_rspec              ! keV
      tiscal = 1.0_rspec
      zeffscal = 1.0_rspec
      vphiscal = ps%r_axis*1.0e2_rspec      ! rad/s to cm/s

      call profile(ps%id_Ts(0), tein(1:nj), 'T_e')
      i = max(1, ps%sa_index(ions(main_ion(ions))%alla))
      call profile(ps%id_Ts(i), tiin(1:nj), 'T_i')
      call profile(ps%id_Zeff, zeffin(1:nj), 'Zeff')

      if (electrons_evolve) then
         if (minval(zeffin(1:nj)) .lt. 1.0_rspec) call stop_run('Zeff below 1 in the plasma state')
         ! loop voltage to V/cm
         iproelec = 'spline'
         efswtch = 'method1'
         call profile(ps%id_V_loop, elecin(1:nj), 'V_loop')
         elecin(1:nj) = elecin(1:nj)/(twopi*ps%r_axis*1.0e2_rspec)
      endif
      if (.not. ions_evolve .and. nsteps .gt. 0) then     ! plots and f at the last step
         nplot(:) = nsteps
         nplt3d(:) = nsteps
      endif
      if (ions_evolve) cfp_integrals = 'disabled'
      end subroutine set_profiles

      !a profile of the plasma state on the uniform mesh ryain
      subroutine profile(id, values, name)
      implicit none
      integer, intent(in) :: id
      real(rspec), intent(out) :: values(nj)
      character(*), intent(in) :: name

      if (id .eq. 0) call stop_run('the plasma state has no profile '//trim(name))
      call ps_rho_rezone(rho_zones, id, values, ierr, zonesmoo=.true.)
      if (ierr .ne. 0) call stop_run('cannot rezone '//trim(name))
      if (.not. all(abs(values) .lt. 1.0e99_rspec)) call stop_run('not finite: '//trim(name))
      end subroutine profile

      end program prepare_cql3d_input
