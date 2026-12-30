!Writes the input files of TORIC Turbo for lower hybrid waves, torica.inp and equidt.data,
!from the plasma state and machine.inp.
!
!Optional command line arguments:
!  1 current state file              (cur_state.cdf)
!  2 arg_toric_Mode    'toric', the only mode. TORLH needed a second run with 'qldce' for the
!                      quasilinear coefficients, TORIC Turbo writes them with the solution.
!  3 arg_inumin_Mode   'Maxwell' or 'nonMaxwell': electron distribution function of CQL3D from
!                      the file cql3d.nc. TORLH needed the code ImChizz before that.
!  4 arg_isol_Mode     '1' or '0' (character strings)
!  5 arg_enorm         energy at the end of the velocity mesh in keV, as in cqlinput, or 'None'
!  6 arg_npar          n_parallel instead of ANZEDG in machine.inp, or 'None'
!
!JCW 2007, 2008; PTB July 2012, abridged species list; JPL June 2016, lower hybrid version;
!DBB 2017, power from ps%power_lh(1), enorm from the command line

      program prepare_input
      USE plasma_state_mod
!--------------------------------------------------------------------------

    use swim_global_data_mod, only : &
            & rspec, ispec, &                ! int: kind specification for real and integer
            & swim_error                     ! error routine
!            & swim_string_length, &         ! length of strings for names, files, etc.

      implicit none

      integer :: ierr, i, isp, iwarn, irho, toric_to_alla(30) ! PTB
      logical :: lex
      integer :: io
      integer, parameter :: swim_string_length = 256  !for compatibility LAB

      character(len =swim_string_length) :: cur_state_file, cur_geq_file


      real(rspec), dimension(:),allocatable :: psi_poloidal_rho !DBB 6-27-2917
      real(rspec), dimension(:),allocatable :: psi_poloidal_eq !DBB 6-27-2917
      real(rspec), dimension(:),allocatable :: vol_rho !DBB 6-27-2917
      real(rspec), dimension(:),allocatable :: tmp_prof
      real(rspec), dimension(:),allocatable :: vol_int
! PTB begins -
      real(rspec), dimension(:,:),allocatable :: ns_tha
      real(rspec), dimension(:,:),allocatable :: ts_tha
      real(rspec), dimension(:,:),allocatable :: v_pars
      real(rspec), dimension(:),allocatable :: aa_prof
      real(rspec), dimension(:),allocatable :: bb_prof
      real(rspec), dimension(:),allocatable :: x_orig
      real(rspec), dimension(:),allocatable :: x_torlh
      real(rspec) :: tol_zero = 1.0E-12_rspec, dVol, dVol_int, Q_ps, Q_int

! PTB ends


!  Defaults for optional command line args
      character(10):: arg_toric_Mode = 'toric'
      character(10):: arg_inumin_Mode = 'Maxwell'
      character(1):: arg_isol_Mode = '1'
      character(16):: arg_enorm = 'None'
      character(16):: arg_npar = 'None' !sfrnk

      include 'torlh_namelists.h'

! Namelist in torica.inp for transfering data to process output
      namelist /ips/ toric_to_alla
!other variables for output of profiles
    integer :: nprodt, nproeq, kdiff_idens=1, kdiff_itemp=1

!Not used yet
    real(rspec) :: prfin
!I/O units
    integer :: inp_unit, out_unit, iarg
!Other magic numbers
    real(rspec), parameter :: GHz=1.e9_rspec, cubic_cm=1.e-6_rspec
    integer, parameter :: isrc=1 !isrc == 1..nlh_src in plasma state
!
!   PLASMA STATE DATA that will be given to toric via a namelist
!
!--------------------------------------------------------------------------
!JCW we leave this here for future use, but no S_ variables are being used right now
!6 Mar 2007
    !-----------------------------------
    ! Time at beginning and end of time step
    !-----------------------------------
    REAL (KIND = rspec) ::     &
      & S_t0,                  &   ! time at beginning of step [msec]
      & S_t1                       ! time at end of step [msec]

    !-----------------------------------
    ! Basic Geometry
    !-----------------------------------
    REAL (KIND = rspec) ::     &
        S_r_axis,              & ! major radius of magnetic axis [m]
        S_z_axis,              & ! Z of magnetic axis [m]
        S_r0_mach,             & ! Z of machine center [m]
        S_z0_mach,             & ! major radius of machine center [m]
        S_r_min,               & ! major radius of inside of bounding box [m]
        S_r_max,               & ! major radius of outside of bounding box [m]
        S_z_min,               & ! Z of bottom of bounding box [m]
        S_z_max                  ! Z of top of bounding box [m]

    !-----------------------------------
    ! Particle Species
    !-----------------------------------

    INTEGER :: S_nspec       ! number of ion species = nspec_th + nspec_nonMax

    !-----------------------------------
    ! Main (thermal) Plasma Species
    !-----------------------------------m

    integer, parameter :: nrho_max = 220
!   integer, parameter :: n_spec_th_max = 5
    integer, parameter :: n_spec_th_max = 30
!   integer, parameter :: n_spec_max = 7
    integer, parameter :: n_spec_max = 32
    integer, parameter :: n_spec_nm_max = 2



    INTEGER :: S_nspec_th                      ! number of thermal ion species
    character(len = 32) ::  &
        S_s_name(0:n_spec_max)                 ! names of main species, (0:nspec_th)
    REAL (KIND = rspec) :: &
        S_q_s(0:n_spec_th_max),              & ! charge of species s [C], (0:nspec_th)
     &  S_m_s(0:n_spec_th_max)                 ! mass of species s [kg], (0:nspec_th)

    INTEGER :: S_nrho_n          ! number of rho values in thermal species density grid
    REAL (KIND = rspec) :: &
        S_rho_n_grid(nrho_max),            & ! rho values in density grid, (1:nrho_n)
     &  S_n_s(nrho_max, 0:n_spec_th_max),  & ! density profile of species s, (1:nrho_n, 0:nspec_th)
     &  S_q_impurity(nrho_max),            & ! effective impurity charge profile, (1:nrho_n)
     &  S_m_impurity(nrho_max)               ! effective impurity mass profile, (1:nrho_n)

    INTEGER :: S_nrho_T                  ! number of rho values in temperature grid
    REAL (KIND = rspec) :: &
        S_rho_T_grid(nrho_max),       &  ! rho values in temperature grid, (1:nrho_T)
      & S_T_s(nrho_max, 0:n_spec_th_max) ! Temperature profile of species s, (1:nrho_T, 0:nspec_th)

    INTEGER :: S_nrho_v_par      ! number of main rho values in parallel velocity grid
!    REAL (KIND = rspec), ALLOCATABLE :: &
!        PS_rho_v_par_grid(:),   & ! rho values in parallel velocity grid, (1:nrho_v_par)
!      & PS_v_par_s(:, :)        & ! v parallel profile of species s,
                                   ! (1:nrho_v_par, 0:nspec_th)

    !-----------------------------------
    ! Non-Maxwellian Species
    !-----------------------------------

    INTEGER :: S_nspec_nonMax    ! number of non-Maxwellian species
    character(len=32), dimension(n_spec_nm_max ) :: &
        S_nonMax_name         ! names of non-Maxwellian species, (1:nspec_nonMax)

    REAL (KIND = rspec), dimension(n_spec_nm_max ) :: &
        S_q_nonMax_s,       & ! charge of species s [C], (1:nspec_nonMax)
        S_m_nonMaX_s          ! mass of species s [kg], (1:nspec_nonMax)

    INTEGER :: S_ntheta_n        ! number of theta values in 2D density grid

    REAL (KIND = rspec), ALLOCATABLE :: &
        S_n_nonMax2D_s(:, :,:)  ! 2D density profile of non-Maxwellian species s,
                                 ! (1:nrho_n, 1:ntheta_n, 1:nspec_nonMax)

    REAL (KIND = rspec), ALLOCATABLE :: &
        S_n_nonMax_s(:, :)   ! Flux surface average density profile of
                              ! non-Maxwellian species s, (1:nrho_n, 1:nspec_nonMax)

    character(len = swim_string_length) :: &
        S_dist_fun_s         ! distribution function of non-Maxwellian
                              ! species s, (1:nspec_nonMax) N.B. For now a distribution
                              ! function type is a file name


    !-----------------------------------
    ! Magnetics
    !
    ! magnetics: B(x), magnetic field.  Like distribution_fn there is a
    ! user-defined type that contains a file with the data.
    ! AORSA and TORIC get all their magntics data by reading an eqdisk file.
    ! Eventually all the magnetics data will appear separately in the Plasma
    ! state.
    !-----------------------------------

    character(len = swim_string_length) :: S_eqdsk_file   ! eqdisk file

    REAL (KIND = rspec) ::  &
        S_B_axis               ! Field at magnetic axis [T]

    !--------------------------------------------------------------------------
    !
    ! RF Data
    !
    ! Allow multiple RF sources, ICF, ICRH. So RF_frequency, power, etc may
    ! not be a scalar in that case.
    !   Assumption 1: the RF component invocation will
    !       involve a loop over each RF source, each of which can have its own
    !       RF_frequency, etc.  (vs. adding another dimension to the arrays).
    !   Assumption 2 : each source involves invoking another executable.
    !--------------------------------------------------------------------------


    INTEGER :: S_nrf_src         ! number of RF sources
       ! names of rf sources, (1:nrf_src)


    character(len = swim_string_length) :: S_ant_model_src !file name for antenna model
    !---------------------------------------------------------------------------
    ! Note:
    ! Antenna model is currently defined in a file. The PREPARE_CODE_INPUT program
    ! should extract from it the data needed to define the geometry and operation
    ! i.e. phasing or mode number spectrum
    !
    ! For these, see the example namelist attached to the end
    ! of the aorsa.doc file sent by Fred to Swim list.  For now the data in this
    ! file includes:
    !   nphi =toroidal mode number (find another name not conflicting toroidal angle)
    !   antlen = vertical height of antenna [m]
    !   dpsiant0 = radial thickness of antenna in rho
    !   rant = radial location of antenna in major radius [m]
    !   yant = vertical location of antenna center [m]
    !
    !  N.B. In this scheme the toroidal mode number comes in through the antenna model
    !  The antenna geometry should eventually come from one of the standard machine
    !  definition files.
    !
    !---------------------------------------------------------------------------


    ! RF Outputs that go back into the Plasma State.  Profiles are flux surface averages.

    ! N.B. We will want to put in 2D power deposition profiles, but I don't think they
    ! are needed for our initial coupling

    INTEGER ::  &
        S_nrho_prf,    &   ! number rho values for RF power deposition grid
        S_ntheta_prf       ! number of theta values in 2D RF power dep grid

    REAL (KIND = rspec), ALLOCATABLE :: &
        S_rho_prf_grid(:), &        ! rho values in RF power deposition grid, (1:nrho__prf)
        S_prf2D_src_s(:,:,:,:),   & ! 2D Power deposition from each source into each
                                        ! species, (1:nrho__prf, 1:nrf_src, 0:nspec)
        S_prf_src_s(:,:,:)    ! Power deposition profile from each source into each
                              ! species, (1:nrho__prf, 1:nrf_src, 0:nspec)

! Total rf power deposition profile into each species summed over sources, (1:nrho__prf, 0:nspec)
    real(kind = rspec) :: S_prf_total_s(nrho_max,0:n_spec_max)

! # of rho values for RF current drive grid for each species
    integer :: S_nrho_cdrf(n_spec_max)

    REAL (KIND = rspec), ALLOCATABLE :: &
        S_rho_cdrf_grid(:),    & ! rho values in RF current drive grid, (1:nrho__cdrf)
        S_cdrf_src_s(:,:,:),   & ! Driven current profile from each source, in each species
                                 ! (1:nrho__cdrf, 1:nrf_src, 1:nspec_nonMax)
        S_cdrf_total_s(:,:)      ! Total current driven by all sources in each species


    character(len = swim_string_length), dimension(n_spec_nm_max)  :: &
        S_ql_operator          ! quasilinear operator for each non Maxwellian--file name
                               ! species, (1:nspec_nonMax)
    character(len = swim_string_length), dimension(n_spec_nm_max) :: &
        S_distribution_fun     ! distribution function for each non Maxwellian species


    namelist /state/ S_t0, S_t1, S_r_axis, S_z_axis, S_r0_mach, &
       S_z0_mach, S_r_min, S_r_max, S_z_min, S_z_max, &
       S_nspec,S_nspec_th,S_s_name, S_q_s, S_m_s,  &
       S_nrho_n, S_rho_n_grid, S_n_s, S_q_impurity, S_m_impurity, &
       S_nrho_T, S_rho_T_grid , S_T_S !, S_ant_model_src, S_ql_operator, &
       !S_distribution_fun


! END  PLASMA STATE DATA that will be given to torlh via a namelist
! BEGIN executable section
!--------------------------------------------------------------------------------------

      call get_arg_count(iarg)
      SELECT CASE (iarg)
      case(0)
         cur_state_file="cur_state.cdf"
         arg_toric_Mode = "toric"
         arg_inumin_Mode = "Maxwell"
         arg_isol_Mode = "1"

      case(1)
         call get_arg(1,cur_state_file)
         arg_toric_Mode = "toric"
         arg_inumin_Mode = "Maxwell"
         arg_isol_Mode = "1"

      case(5:6)
         call get_arg(1,cur_state_file)
         call get_arg(2,arg_toric_Mode)
         call get_arg(3,arg_inumin_Mode)
         call get_arg(4,arg_isol_Mode)
         call get_arg(5,arg_enorm)
         if (iarg == 6) call get_arg(6,arg_npar)

      case default
         write(0,*) 'Error. Illegal number of arguments.'
         write(0,*) 'prepare torlh usage: '
         write(0,*) 'zero args: uses default state file name'
         write(0,*) 'one arg: current state file name'
         write(0,*) 'five or six args: current state file, arg_toric_Mode, arg_inumin_Mode, ', &
                    'arg_isol_Mode, arg_enorm, arg_npar'
         stop 1

      end select

      if (trim(arg_toric_Mode) /= 'toric') then
         write(0,*) 'prepare_torlh_input_abr: unknown arg_toric_Mode = ', arg_toric_Mode
         stop 1
      end if
      if (trim(arg_inumin_Mode) /= 'Maxwell' .and. trim(arg_inumin_Mode) /= 'nonMaxwell') then
         write(0,*) 'prepare_torlh_input_abr: unknown arg_inumin_Mode = ', arg_inumin_Mode
         stop 1
      end if
      if (arg_isol_Mode /= '0' .and. arg_isol_Mode /= '1') then
         write(0,*) 'prepare_torlh_input_abr: unknown arg_isol_Mode = ', arg_isol_Mode
         stop 1
      end if

      WRITE (*,*) 'using ', trim(cur_state_file), ' as default state.'

      call getlun(inp_unit,ierr)  ;  call getlun(out_unit,ierr)


      call ps_get_plasma_state(ierr,trim(cur_state_file))
      if(ierr .ne. 0) stop 'cannot get plasma state to get profiles '

!     nspec = ps%nspec_th !+1 !torlh includes electrons in species count
! PTB - begins
! Use the abridged species list index count (nspec_alla) that includes:
! Electrons,1 fully stripped light ion, 2 model impurity ions, and up to 3 non-thermal ion species
! (energetic NBI + energetic minority ion + fast fusion alpha)
! TORIC expects the ion species list to include all thermal ions plus the non-thermal species
! PTB - ends
!

! Read in partial namelist with override values such as resolution, or mode

! Flexibility for case specific settings, only include values which you want to
! override the defaults.

! Do not set NSPEC in the machine.inp file if you want to use nspec = ps%nspec_alla + 1 because
! this will override the setting of NSPEC above !!!

      write(*,*) 'Prepare torlh input reading machine.inp'
      open(unit=inp_unit, file='machine.inp', status='old', form='formatted')
      read(inp_unit, nml = qldinp)
      rewind(inp_unit)
      read(inp_unit, nml = toricainp)
      rewind(inp_unit)
      read(inp_unit, nml = equidata)
      rewind(inp_unit)
      read(inp_unit, nml = nonmaxinp, iostat=io)
      if (io > 0) stop 'error in namelist nonmaxinp of machine.inp'   ! io < 0: not there
      close(inp_unit)

! Overwrite freqcy, pwtot, and enorm found in machine.inp

      freqcy = ps%freq_lh(isrc) !Hz
      pwtot =  ps%power_lh(isrc) !watts
      
	  if (trim(arg_enorm) /= 'None') then
		read(arg_enorm,*) enorm
	  end if

      if (trim(arg_npar) /= 'None') then
         read(arg_npar,*) anzedg
         nphi = 0      ! the value of machine.inp belongs to another anzedg
      end if

! These follow from the way the code is used here
      toricmode = 'toric'
      wave = 'LH'
      read(arg_isol_Mode,*) isol
      iqld = 1
      io_ncdf = 1; iwdisk = 1
      inumin_e = 0
      if (trim(arg_inumin_Mode) == 'nonMaxwell') inumin_e = 1
      cql3d_file = 'cql3d.nc'

! Landau damping of the electrons, form of the coefficients as for the absorption in TORIC
      num_runs = 1
      files_toric = ''; files_toric(1) = 'toric_sol.cdf'
      pw_nphi = 0.0_rspec; pw_nphi(1) = 1.0_rspec
      ispec_dql = -1; ispec_dql(1) = 0
      ih_dql = -1; ih_dql(1) = 0
      ascii_name = ''; ascii_name(1) = 'du0u0_input'
      ascii_out = .true.
      deltapsi = ps%psipol(ps%nrho_eq)    ! Wb/rad

      igsmhd = 1; idprof = 1
      equil_file = 'equigs.data'
      profnt_file = 'equidt.data'

!radial profiles generation, these are output to equilequ_file
      s_nrho_n = ps%nrho
      s_nrho_t = ps%nrho
      s_rho_n_grid(1:s_nrho_n) = ps%rho  !grids are the same for both n and T  FIX
      s_rho_t_grid(1:s_nrho_t) = ps%rho

      ! now the species
      ! note that in the plasma state, index 0 is electrons.
      ! Toric has integer normalized units and charges
! PTB - begins
! read ion species charge states and masses from the plasma State
! PTB atm(1:nspec) = NINT(ps%m_s(1:nspec)/ps_mp)
! PTB azi(1:nspec) = NINT(ps%q_s(1:nspec)/ps_xe)
! DBB 9-28-2016 in plasma state Zeff is profile.  If ps%Zeff = 0 use default or value from
! toricainp namelist.  If ps%zeff(1) is not zero use that
      if (ps%zeff(1) .ne. 0.) then
          zeff = ps%zeff(1)
      endif
      atm(1:ps%nspec_tha) = NINT(ps%m_ALLA(1:ps%nspec_tha)/ps_mp)
      azi(1:ps%nspec_tha) = NINT(ps%q_ALLA(1:ps%nspec_tha)/ps_xe)
! JCW create torlh to alla mapping in file:toric_alla_map.txt
!     First nspec_tha entries are just 1:nspec_tha
!     Then add index for non-therma species
      isp = ps%nspec_tha

      toric_to_alla = 0
      toric_to_alla(1:isp)=(/ (i, i=1,isp) /)
      if (allocated(ps%nbeami)) then
         isp = isp + 1
         toric_to_alla(isp)=ps%snbi_to_alla(1)
         atm(isp) = NINT(ps%m_ALLA(ps%snbi_to_alla(1))/ps_mp)
         azi(isp) = NINT(ps%q_ALLA(ps%snbi_to_alla(1))/ps_xe)
      endif

      if (allocated(ps%nmini)) then
         isp = isp + 1
         toric_to_alla(isp)=ps%rfmin_to_alla(1)
         atm(isp) = NINT(ps%m_ALLA(ps%rfmin_to_alla(1))/ps_mp)
         azi(isp) = NINT(ps%q_ALLA(ps%rfmin_to_alla(1))/ps_xe)
      endif

      if (allocated(ps%nfusi)) then
         isp = isp + 1
         toric_to_alla(isp)=ps%sfus_to_alla(1)
         atm(isp) = NINT(ps%m_ALLA(ps%sfus_to_alla(1))/ps_mp)
         azi(isp) = NINT(ps%q_ALLA(ps%sfus_to_alla(1))/ps_xe)
      endif


      nspec = isp
      if (nspec > nspmx) stop 'prepare_torlh_input_abr: too many ion species'
      mainsp = 1
! PTB - ends

!toric doesn't use these right now, but output them in state namelist for
!possible future use
      s_s_name(0:ps%nspec_th) = ps%s_name(0:ps%nspec_th)
      s_m_s(0:ps%nspec_th)    = ps%m_s(0:ps%nspec_th)
      s_q_s(0:ps%nspec_th)    = ps%q_s(0:ps%nspec_th)

      open(unit=out_unit, file='torica.inp',                &
        status = 'unknown', form = 'formatted',delim='quote')

      WRITE (*,*) 'toricmode = ', toricmode
      WRITE (*,*) 'inumin_e = ', inumin_e
      WRITE (*,*) 'isol = ', isol
      WRITE (*,*) 'pwtot = ', pwtot
      WRITE (*,*) 'enorm = ', enorm
      WRITE (*,*) 'npar = ', anzedg

      write(out_unit, nml = toric_mode)
      write(out_unit, nml = qldinp)
      write(out_unit, nml = toricainp)
      write(out_unit, nml = equidata)
      if (inumin_e == 1) write(out_unit, nml = nonmaxinp)
      write(out_unit, nml = ips)

      close(out_unit)


      nprodt = size(ps%rho)
      nproeq = size(ps%rho_eq)

! PTB begins -
      allocate( psi_poloidal_rho(nprodt-1))  !DBB 6-27_2017
      allocate( psi_poloidal_eq(nproeq))  !DBB 6-27_2017
      allocate( vol_rho(nprodt-1))  !DBB 6-27_2017
      allocate( tmp_prof(nprodt))
      allocate( vol_int(nprodt))
      allocate( ns_tha(nprodt-1,ps%nspec_tha))
      allocate( ts_tha(nprodt-1,ps%nspec_tha))
      allocate( v_pars(nprodt-1,ps%nspec_tha))
      allocate( aa_prof(nprodt))
      allocate( bb_prof(nprodt))
      allocate( x_orig (nprodt-1))
      allocate( x_torlh (nprodt))
! PTB ends

      open(unit=out_unit, file=profnt_file,              &
         status = 'unknown', form = 'formatted')
      write(out_unit,'(A10,5i4)') 'PS-state', nprodt, nspec, mainsp, &
                                  kdiff_idens, kdiff_itemp
      do  isp=1,nspec
         write(out_unit,'(2i4)')  atm(isp), azi(isp)
!         write(*,*)  atm(isp), azi(isp)
      end do
! PTB begins
!
! Define mid-cell values from the orginal Plasma State radial grid - "ps%rho" and use this array
! for all interpolations
!
     do irho = 1,nprodt-1
        x_orig(irho) = 0.5 * (ps%rho(irho) + ps%rho(irho+1))
     end do
! PTB end

! TORIC uses only one radial mesh for density and temperature profiles that is
! that is defined in terms of the sqrt (Psi_pol) - normalized
!
! DBB begins: First interpolate psi_poloidal from rho_eq grid to rho grid.  Note, if you
!             try to interpolate ps%psipol with the ps_user_1dintrp_vec routine it will
!              detect that ps%psipol is a zone centered variable and will interpolate it
!              to length nrho-1. So fool it by introducing dummy non-PS varible psi_poloidal_eq

	  psi_poloidal_eq = ps%psipol
      call ps_user_1dintrp_vec(ps%rho, ps%rho_eq, psi_poloidal_eq, x_torlh, ierr )
      x_torlh = sqrt(x_torlh/x_torlh(nprodt))
	  write (*,*) " "
	  write (*,*) "x_torlh = "
	  write (*,*) x_torlh
! DBB ends

!     write(out_unit,'(A10)')  'rho'
!     write(out_unit,'(5E16.9)')  ps%rho !check units

! PTB begins
! Need to actually write out the sqrt (Psi_pol) - normalized
      write(out_unit,'(A20)')  'Sqrt(Psi / Psilim)'
      write(out_unit,'(5E16.9)') x_torlh
! PTB ends

      write(out_unit,'(A10)')  'n_e'
      write(*,*) 'ps%ns(1,0)', ps%ns(1,0)
!
! Interpolate the electron density profile from the Plasma State grid to the Toric grid
! N.B. Toric grid maps directly to rho grid ps%rho, same radii.
         call ps_user_1dintrp_vec(ps%rho, x_orig, ps%ns(:,0), tmp_prof(:),ierr )  !DBB 6-27_2017
         if(ierr .ne. 0) stop 'error interpolating PS electron density profile onto Toric grid'
!
!
         call ps_user_1dintrp_vec(ps%rho, ps%rho_eq, ps%vol(:), vol_int(:),ierr ) !DBB 6-27_2017
         if(ierr .ne. 0) stop 'error interpolating PS volume onto Toric grid'
	  write (*,*) " "
	  write (*,*) "interpolated vol_int = "
	  write (*,*) vol_int

!
! PTB Compare the volume average of the orginal density profile from the Plasma State
! and the volume average of the interpolated profile
!
         Q_ps = 0.0_rspec
         Q_int = 0.0_rspec
         do irho = 1,nprodt-1
            dVol = ps%vol(irho+1) - ps%vol(irho)
            Q_ps = Q_ps + 0.5_rspec * (ps%ns(irho,0) + &
                   ps%ns(irho+1,0)) * dVol
         end do
         do irho = 1,nproeq-1
            dVol_int = vol_int(irho+1) - vol_int(irho)
            Q_int = Q_int +  0.5_rspec * (tmp_prof(irho) + &
                   tmp_prof(irho+1)) * dVol_int
         end do
         Q_ps = Q_ps / ps%vol(nprodt)
         Q_int = Q_int / ps%vol(nprodt)
      write(*,*) '<n_e(m-3)-PS> =',  Q_ps
      write(*,*) '<n_e(m-3)-Interpolated> =', Q_int
      write(out_unit,'(5E16.9)')  tmp_prof*cubic_cm !M^-3 to cm^-3

      write(out_unit,'(A10)')  't_e'
         call ps_user_1dintrp_vec(ps%rho, x_orig, ps%Ts(:,0), tmp_prof(:),ierr ) !DBB 6-27_2017
         if(ierr .ne. 0) stop 'error interpolating PS electron temperature profile onto Torlh grid'
      write(out_unit,'(5E16.9)')  tmp_prof   !keV
	  write (*,*) " "
	  write (*,*) "tmp_prof = "
	  write (*,*) tmp_prof
! PTB - begins
        call ps_tha_fetch (ierr, ps, tol_zero, &
             ns_tha, ts_tha, v_pars, iwarn)
         if(ierr .ne. 0) stop 'error getting the density and temperature data from the abridged species list'
      do isp=1,ps%nspec_tha
         write(out_unit,'(A4,I2.2)')  'n_i_',isp
         call ps_user_1dintrp_vec(ps%rho, x_orig, ns_tha(:,isp), tmp_prof(:),ierr ) !DBB 6-27_2017
         if(ierr .ne. 0) stop 'error interpolating PS ion density profile onto Torlh grid'
         write(out_unit,'(5E16.9)')  tmp_prof*cubic_cm !M^-3 to cm^-3
	     write (*,*) " "
	     write (*,*) "density_prof = "
	     write (*,*) tmp_prof

         write(out_unit,'(A4,I2.2)')  't_i_',isp
         write(*,*) "Thermal ion name, A, Z, dens, temp = "
         write(*,*) trim(ps%alla_name(isp)), atm(isp),azi(isp),ns_tha(1,isp),ts_tha(1,isp)
         call ps_user_1dintrp_vec(ps%rho, x_orig, Ts_tha(:,isp), tmp_prof(:),ierr )  !DBB 6-27_2017
         if(ierr .ne. 0) stop 'error interpolating PS ion temperature profile onto Torlh grid'
         write(out_unit,'(5E16.9)')  tmp_prof !keV
	     write (*,*) " "
	     write (*,*) "temperature_prof = "
	     write (*,*) tmp_prof
      end do
! PTB - ends

! PTB - begins
!
! Move on to the non-thermal ion species - in order of NBI, RF minority, and fusion alphas
!
! (1) Write the neutral beam injection data to the Torlh equidt.data file:
!
! First interpolate the NBI density [nbeami(:,1)] from the NuBeam grid onto the Torlh input data
! grid. Then write it to the equidt.data file.
!
      if(allocated(ps%nbeami)) then
       isp = ps%snbi_to_alla(1)
         write(*,*) "Fast ion name, A, Z = ", trim(ps%alla_name(isp)), &
     &              NINT(ps%m_alla(isp)/ps_mp), NINT(ps%q_alla(isp)/ps_xe)
         call ps_user_1dintrp_vec(ps%rho, ps%rho_nbi, ps%nbeami(:,1), tmp_prof(:),ierr )  !DBB 6-27_2017
         if(ierr .ne. 0) stop 'error interpolating PS NBI density profile onto Torlh grid'
         write(out_unit,'(A4,I2.2)')  'n_i_',isp
         write(out_unit,'(5E16.9)')  tmp_prof*cubic_cm !M^-3 to cm^-3
	     write (*,*) " "
	     write (*,*) "beam density profile = "
	     write (*,*) tmp_prof

!
! Next interpolate the NBI energies [eperp_beami(:,1) and epll_beami(:,1)] from the NuBeam grid
! onto the Torlh input data grid. Then compute the equivalent temperature profile for the NBI and
! write it to the equidt.data file.
!
          call ps_user_1dintrp_vec(ps%rho, ps%rho_nbi, ps%eperp_beami(:,1), &
               aa_prof(:),ierr )  !DBB 6-27_2017
          if(ierr .ne. 0) stop 'error interpolating PS NBI perp. energy profile onto Torlh grid'
          call ps_user_1dintrp_vec(ps%rho, ps%rho_nbi, ps%epll_beami(:,1),  &
               bb_prof(:),ierr )  !DBB 6-27_2017
          if(ierr .ne. 0) stop 'error interpolating PS NBI parallel energy profile onto Torlh grid'
          tmp_prof = 0.667 * (aa_prof + bb_prof)
          write(out_unit,'(A4,I2.2)')  't_i_',isp
          write(out_unit,'(5E16.9)')  tmp_prof !keV
 	      write (*,*) " "
	      write (*,*) "beam temperature profile = "
	      write (*,*) tmp_prof

      endif
!
! (2) Write the rf minority tail data to the Torlh equidt.data file:
!
      if(allocated(ps%nmini)) then
       isp = ps%rfmin_to_alla(1)
         write(*,*) "Fast ion name, A, Z = ", trim(ps%alla_name(isp)), &
     &              NINT(ps%m_alla(isp)/ps_mp), NINT(ps%q_alla(isp)/ps_xe)
!
! First interpolate the electron density [ps%ns(:,0] from the PS grid onto the Torlh input data
! grid. Then write it to the equidt.data file.
!
! If (kdens_rfmin .EQ. 'fraction') then assume PS data is not available for nmini and instead
! compute nmini = fracmin * ne
!
        if (trim(kdens_rfmin) .EQ. 'fraction') then
         call ps_user_1dintrp_vec(x_torlh, ps%rho, ps%ns(:,0), &
               tmp_prof(:),ierr ) !DBB 6-27_2017
         if(ierr .ne. 0) stop 'error interpolating PS electron density profile onto Torlh grid'
         tmp_prof(:) = fracmin * tmp_prof(:)
         write(out_unit,'(A4,I2.2)')  'n_rfmin_',isp
         write(out_unit,'(5E16.9)')  tmp_prof*cubic_cm !M^-3 to cm^-3
 	      write (*,*) " "
	      write (*,*) "rf minority density = "
	      write (*,*) tmp_prof

!
! Next update ps%nmini in the Plasma State with th new minority ion density profile, by mapping
! fracmin * ps%ns(:,0) from the PS grid to the ICRF rho grid:
!
         call ps_user_1dintrp_vec(ps%rho_lhrf,ps%rho, fracmin*ps%ns(:,0), &
               ps%nmini(:,1),ierr ) !DBB 6-27_2017
         if(ierr .ne. 0) stop 'error interpolating new minority desnity profile onto PS grid'
        endif
 	      write (*,*) " "
	      write (*,*) "rf minority density put back into plasma state = "
	      write (*,*) ps%nmini(:,1)

!
! If (kdens_rfmin .EQ. 'data') then assume nmini is available in the PS, read it, and interpolate
! it from the rho-icrf grid onto the Toric radial grid
!
        if (trim(kdens_rfmin) .EQ. 'data') then
         call ps_user_1dintrp_vec(ps%rho, ps%rho_lhrf, ps%nmini(:,1), &
               tmp_prof(:),ierr ) !DBB 6-27_2017
         if(ierr .ne. 0) stop 'error interpolating PS minority density profile onto Toric grid'
         write(out_unit,'(A4,I2.2)')  'n_rfmin_',isp
         write(out_unit,'(5E16.9)')  tmp_prof*cubic_cm !M^-3 to cm^-3
  	      write (*,*) " "
	      write (*,*) "rf minority density interpolated from plasma state = "
	      write (*,*) tmp_prof
       endif
!
! If isThermal=1 then assume the RF minority tail temperature is equal to the bulk ion temperature.
! Set the minority tail temperature equal to the temperature profile of the first bulk ion species
! of the abridged species list, by interpolating that array from the PS grid onto the Torlh input data
! grid, and then writing it to the equidt.data file.
!
         write(out_unit,'(A4,I2.2)')  't_rfmin_',isp
         if (ps%isThermal(1) .eq. 1) then
			 call ps_user_1dintrp_vec(x_torlh, ps%rho, Ts_tha(:,1), &
				   tmp_prof(:),ierr ) !DBB 6-27_2017
			 if(ierr .ne. 0) stop 'error interpolating PS RF minority temperature profile onto Torlh grid'
			 write(out_unit,'(5E16.9)')  tmp_prof !keV
			  write (*,*) " "
			  write (*,*) "rf minority tail temperature interpolated from Ts_tha(:,1) = "
			  write (*,*) tmp_prof
         endif
!
! If isThermal=2 then assume the RF minority tail temperature data is available in the PS. In this
! case just interpolate the ICRF minority energies [eperp_mini(:,1) and epll_mini(:,1)] from the ICRF
! grid (rho_lhrf) onto the Torlh input data grid. Then compute the equivalent temperature profile for
! the RF minority profile. Finally write this array to the equidt.data file.
!
         if (ps%isThermal(1) .eq. 2) then
          call ps_user_1dintrp_vec(ps%rho, ps%rho_lhrf, ps%eperp_mini(:,1), &
               aa_prof(:),ierr )  !DBB 6-27_2017
          if(ierr .ne. 0) stop 'error interpolating PS RF minority perp. energy profile onto Torlh grid'
          call ps_user_1dintrp_vec(ps%rho, ps%rho_lhrf, ps%epll_mini(:,1),  &
               bb_prof(:),ierr )  !DBB 6-27_2017
          if(ierr .ne. 0) stop 'error interpolating PS RF minority parallel energy profile onto Torlh grid'
          tmp_prof = 0.667 * (aa_prof + bb_prof)
          write(out_unit,'(5E16.9)')  tmp_prof !keV
			  write (*,*) " "
			  write (*,*) "rf minority tail temperature interpolated from plasma state = "
			  write (*,*) tmp_prof
         endif
      endif
!
! (3) Write the fast fusion alpha data to the Torlh equidt.data file:
!
! First interpolate the alpha density [nfusi(:,1)] from the fusion grid onto the Torlh input data
! grid. Then write it to the equidt.data file.
!
      if(allocated(ps%nfusi)) then
       isp = ps%sfus_to_alla(1)
         write(*,*) "Fast ion name, A, Z = ", trim(ps%alla_name(isp)), &
     &              NINT(ps%m_alla(isp)/ps_mp), NINT(ps%q_alla(isp)/ps_xe)
         call ps_user_1dintrp_vec(ps%rho, ps%rho_fus, ps%nfusi(:,1), &
               tmp_prof(:),ierr )  !DBB 6-27_2017
         if(ierr .ne. 0) stop 'error interpolating PS fusion alpha density profile onto Torlh grid'
         write(out_unit,'(A4,I2.2)')  'n_i_',isp
         write(out_unit,'(5E16.9)')  tmp_prof*cubic_cm !M^-3 to cm^-3
		  write (*,*) " "
		  write (*,*) "nfusi interpolated from plasma state = "
		  write (*,*) tmp_prof

!
! Next interpolate the alpha energies [eperp_fusi(:,1) and epll_fusi(:,1)] from the fusion grid
! onto the Torlh input data grid. Then compute the equivalent temperature profile for the NBI and
! write it to the equidt.data file.
!
          call ps_user_1dintrp_vec(ps%rho, ps%rho_fus, ps%eperp_fusi(:,1), &
               aa_prof(:),ierr )  !DBB 6-27_2017
          if(ierr .ne. 0) stop 'error interpolating PS fusion alpha perp. energy profile onto Torlh grid'
          call ps_user_1dintrp_vec(ps%rho, ps%rho_fus, ps%epll_fusi(:,1),  &
               bb_prof(:),ierr )
          if(ierr .ne. 0) stop 'error interpolating PS fusion alpha parallel energy profile onto Torlh grid'
          tmp_prof = 0.667 * (aa_prof + bb_prof)
          write(out_unit,'(A4,I2.2)')  't_i_',isp
          write(out_unit,'(5E16.9)')  tmp_prof !keV
		  write (*,*) " "
		  write (*,*) "alpha energy interpolated from plasma state = "
		  write (*,*) tmp_prof

      endif
!
! Update Plasma State with new information - ps%nmini, ps%eperp_mini, ps%epll_mini
!
      CALL ps_store_plasma_state(ierr , trim(cur_state_file))
      if (ierr .ne. 0) stop 'cannot open state in perpare torlh input'

!     end do
! PTB - ends
      deallocate(tmp_prof)
      deallocate(vol_int)
      deallocate(ns_tha)
      deallocate(ts_tha)
      deallocate(v_pars)
      deallocate(aa_prof)
      deallocate(bb_prof)
      deallocate(x_orig)
      deallocate(x_torlh)
      close(out_unit)


   contains

      subroutine zone_check(rho, x_out, x_in)

      ! unravel zone points to boundary points

      REAL(KIND=rspec), intent(in) :: rho(:)  !nrho grid values
      REAL(KIND=rspec), intent(in) :: x_in(:)  !nrho-1 zone values
      REAL(KIND=rspec), intent(out) :: x_out(:)  !nrho boundary values

      integer :: irho,nrho

      nrho=size(x_out)
!assume there is a ghost point x_in(-1)=x_in(1), now we have nrho pts in x_in
!we still have no condition on the wall, so make f''=0 there
       x_out(nrho) = 0.5_rspec*(3.0_rspec * x_in(nrho -1) - x_in(nrho-2))
!midpoints values are average of mesh values:
      do irho = nrho - 1, 1, -1
         x_out(irho) = 2.0_rspec * x_in(irho) - x_out(irho + 1)
      end do

      end subroutine zone_check


    SUBROUTINE ckerr(sbrtn)
      character*(*), intent(in) :: sbrtn

      IF(ierr.NE.0) then
         write(6,*) ' ?plasma_state_test: error in call: '//trim(sbrtn)
         stop
      ENDIF
    END SUBROUTINE ckerr


      SUBROUTINE getlun (ilun,ierr)
!
!-----------------------------------------------------------------------
!
! ****** Return an unused logical unit identifier.
!
!-----------------------------------------------------------------------
!
! ****** Upon successful completion (IERR=0), the first
! ****** unused logical unit number between MINLUN and
! ****** MAXLUN, inclusive, is returned in variable ILUN.
! ****** If all units between these limits are busy,
! ****** IERR=1 is returned.
!
!-----------------------------------------------------------------------
!
      INTEGER, INTENT(OUT) :: ilun, ierr
!
!-----------------------------------------------------------------------
!
! ****** Range of valid units.
!
      INTEGER, PARAMETER :: minlun=30, maxlun=99
      LOGICAL :: busy
!
!-----------------------------------------------------------------------
!
      ierr=0
!
! ****** Find an unused unit number.
!
      DO i=minlun,maxlun
        INQUIRE (unit=i,opened=busy)
        IF (.NOT.busy) THEN
           ilun=i
           RETURN
        END IF
      END DO
!
! ****** Fall through here if all units are busy.
!
      ierr=1
      RETURN

      END subroutine getlun

      end program prepare_input
