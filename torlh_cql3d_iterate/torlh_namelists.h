!------Namelist inputs of TORIC Turbo for lower hybrid waves (WAVE='LH')-------------
! Included by do_torlh_init_abr.f90 and prepare_torlh_input_abr.f90, which both read
! machine.inp. The variables are described in doc/UsersGuide/man_toric of TORIC. Only those
! which matter for lower hybrid waves are listed. An unknown name in machine.inp is an error.
!
! Differences from the namelists of TORLH, for old machine.inp files:
!   /qldceinp/ is /qldinp/, without SUMTRUNC, WNDWTRUNC, PSIMAP, PHIMAP.
!   ANTLEN is the full length of a launcher, twice the value for TORLH.
!   At most 4 launchers. Their phases are given in ANTPHIPOS (radian). TORLH had phases
!   which followed from the field line pitch at each launcher, and did not print them.
!   IBCANT, IDLOUT, IJRF, IPWDIM, ICLPLO, USE_INCORE and INPUTPATH do not exist.

      integer, parameter :: nspmx = 8       ! ion species
      integer, parameter :: max_runs = 50   ! values of nphi

!  /toric_mode/
      character(16):: toricmode='toric'

!  /toricainp/
      character(2) :: wave='LH'
      character(2) :: antpol='SW'     ! slow wave
      integer :: inumin_e=0           ! electrons: 0 Maxwellian, 1 distribution function of CQL3D
      integer :: nmod=255, ntt=512    ! poloidal modes and mesh
      integer :: nelm=540             ! radial elements
      integer :: mxmvac=63            ! poloidal modes in the field of the launcher
      real(rspec) :: freqcy=4.6e9_rspec
      real(rspec) :: anzedg=-1.6_rspec  ! n_parallel at the launcher
      integer :: nphi=0               ! 0: the integer that fits anzedg best
      integer :: nant=1               ! launchers
      real(rspec) :: antlen=12.0_rspec, antlc=1.0_rspec      ! cm
      real(rspec) :: theant(4)=0.0_rspec, antphipos(4)=0.0_rspec
      integer :: icoll=0
      real(rspec) :: enhcol=1.0_rspec
      integer :: iregax=1
      integer :: isol=1
      integer :: mastch=1             ! solver: 1 for one machine, 0 or 2 for several nodes
      integer :: bscale=12, pcblock=4
      logical :: single_factors=.false. ! matrix factors in single precision, needs half of the memory
      integer :: iqld=1               ! quasilinear diffusion coefficients in the same run
      integer :: iout=0, io_ncdf=1, iwdisk=1
      real(rspec) :: zeff=1.0_rspec
      logical :: timing_on=.true.
      character(80) :: scratchpath='./'

!  /qldinp/
      integer :: num_runs=1
      character(80) :: path='./'
      character(80) :: files_toric(max_runs)=''
      real(rspec) :: pw_nphi(max_runs)=0.0_rspec
      integer :: ispec_dql(nspmx)=-1, ih_dql(nspmx)=-1
      character(80) :: ascii_name(nspmx)=''
      integer :: npsi_qld=60, qld_form=1, ibessel=1
      real(rspec) :: d_u=0.005_rspec, rho_min=0.05_rspec, rho_max=0.95_rspec
      real(rspec) :: enorm=1000.0_rspec, wdelta=-1.0_rspec, deltapsi=1.0_rspec, pwtot=1.0_rspec
      logical :: ascii_out=.true., ncdf_out=.false.

!  /nonmaxinp/, optional in machine.inp
      character(255) :: cql3d_file='cql3d.nc'
      real(rspec) :: bmax_by_bmin=2.0_rspec
      integer :: ntheta=64

!  /equidata/
      integer :: igsmhd=1, intchb=0, idprof=1
      integer :: nspec, mainsp
      integer :: atm(nspmx)=0, azi(nspmx)=0
      character(80) :: equil_file='equigs.data', profnt_file='equidt.data'
!  The wall and the vacuum have no effect with WAVE='LH'. These are only read, so that old
!  machine.inp files stay valid.
      real(rspec) :: dist_plawall(4)=10.0_rspec, dist_plafars=0.0_rspec
      real(rspec) :: dist_plaant=0.5_rspec, so_thickness=0.0_rspec

!  /nonthermals/, not written to torica.inp
      real(rspec) :: q_rfmin = 1.0_rspec, qatom_rfmin = 1.0_rspec, &
     &               m_rfmin = 1.0_rspec, fracmin = 0.04_rspec
      integer :: isThermal = 1
      character(24) :: rfmin_name = 'H_min', kdens_rfmin = 'fraction'

      namelist /toric_mode/ toricmode

      namelist /toricainp/ &
     &   wave,   antpol, inumin_e, nmod,  ntt,    nelm,   mxmvac, &
     &   freqcy, anzedg, nphi,   nant,   antlen, antlc,  theant, antphipos, &
     &   icoll,  enhcol, iregax, isol,   mastch, bscale, pcblock, &
     &   single_factors, iqld,   iout,   io_ncdf, iwdisk, zeff, &
     &   timing_on, scratchpath

      namelist /qldinp/ &
     &   num_runs, path, files_toric, pw_nphi, pwtot, &
     &   ispec_dql, ih_dql, ascii_name, npsi_qld, qld_form, ibessel, &
     &   d_u, rho_min, rho_max, enorm, wdelta, deltapsi, ascii_out, ncdf_out

      namelist /nonmaxinp/ cql3d_file, bmax_by_bmin, ntheta

      namelist /equidata/ &
     &   igsmhd, intchb, idprof, nspec, mainsp, atm, azi, so_thickness, &
     &   dist_plafars, dist_plaant, dist_plawall, equil_file, profnt_file

      namelist /nonthermals/ &
     &   fracmin, q_rfmin, qatom_rfmin, m_rfmin, rfmin_name, &
     &   kdens_rfmin, isThermal
