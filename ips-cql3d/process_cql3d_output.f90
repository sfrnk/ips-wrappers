! Writes the powers and currents which CQL3D finds to the plasma state, in W or A for each zone:
!   LH   pelh, curlh      RF power to electrons and driven current, on rho_lhrf
!   IC   pmine, pmini     power from the evolved minority to electrons and ions, on rho_icrf
! For EC, and for IC without an evolved minority, there are only the totals in the log.
!
! SF 2023, 2026 (one version for all waves)

      program process_cql3d_output

      use plasma_state_mod
      use swim_global_data_mod, only : rspec
      use strings, only : to_upper
      use evolved_species, only : species, src_minority, find_evolved, stop_run

      implicit none

      include 'netcdf.inc'

      integer :: ierr, ios, ncid, lrz, nt, ngen, i, l, kmin
      type(species), allocatable :: evolved(:)
      real(rspec), allocatable, dimension(:) :: rya, darea, dvol, rho_cql, amount
      real(rspec), allocatable, dimension(:,:) :: elecfld, sptzrp, rovsc
      real(rspec), allocatable :: curr(:,:,:), powers(:,:,:,:)
      character(8) :: radcoord

      ! /cql3d_process_nml/, from fp_cql3d.py
      !----------------------------------------------------------------
      character(256) :: cur_state_file = 'ips-state.nc'
      character(256) :: cql3d_output_file = 'cql3d.nc'
      character(16) :: wave = 'IC'
      character(16) :: specs = 'MIN'
      character(256) :: custom_specs = ' '

      namelist /cql3d_process_nml/
     &    cur_state_file, cql3d_output_file, wave, specs, custom_specs

      open(unit=21, file='cql3d_process.nml', status='old', iostat=ios)
      if (ios .ne. 0) call stop_run('cannot open cql3d_process.nml')
      read(21, nml=cql3d_process_nml)
      close(21)
      write(*, nml=cql3d_process_nml)

      call ps_get_plasma_state(ierr, trim(cur_state_file))
      if (ierr .ne. 0) call stop_run('cannot read the plasma state '//trim(cur_state_file))
      call find_evolved(wave, specs, custom_specs, evolved)

      ! output of CQL3D
      !----------------------------------------------------------------
      call check(nf_open(trim(cql3d_output_file), nf_nowrite, ncid), trim(cql3d_output_file))
      lrz = dim_size('rdim')
      nt = dim_size('tdim')
      ngen = dim_size('gen_species_dim')
      if (ngen .ne. size(evolved)) call stop_run('CQL3D has another number of general species')

      call check(nf_get_var_text(ncid, var_id('radcoord'), radcoord), 'radcoord')
      if (radcoord .ne. 'sqtorflx') call stop_run('radcoord of CQL3D is not sqtorflx')

      allocate(rya(lrz), darea(lrz), dvol(lrz), amount(lrz))
      allocate(powers(lrz,13,ngen,nt), curr(lrz,ngen,nt))
      call get('rya', rya, size(rya))
      call get('darea', darea, size(darea))
      call get('dvol', dvol, size(dvol))
      call get('powers', powers, size(powers))
      call get('curr', curr, size(curr))

      do i = 1,ngen
         write(*,*) 'RF power (W), current (A) of ', evolved(i)%name,
     &        sum(dvol*powers(:,5,i,nt)), sum(darea*curr(:,i,nt))
      enddo

      ! dvol and darea belong to the zones around the surfaces rya, with
      ! boundaries half way between them. So power density*dvol is the
      ! power in a zone (W), and current density*darea the current (A)
      !----------------------------------------------------------------
      allocate(rho_cql(lrz+1))
      rho_cql(1) = 0.0_rspec
      rho_cql(2:lrz) = 0.5_rspec*(rya(1:lrz-1) + rya(2:lrz))
      rho_cql(lrz+1) = 1.0_rspec

      select case (to_upper(trim(wave)))
      case ('LH')
         if (.not. allocated(ps%rho_lhrf)) call stop_run('the plasma state has no mesh rho_lhrf')
         call to_state('pelh', dvol*powers(:,5,1,nt), ps%rho_lhrf, ps%pelh, .false.)
         ps%pelh_src(:,1) = ps%pelh

         ! The plasma state wants the current without its Ohmic part,
         ! E_par/(neoclassical resistivity). This is only right if the
         ! distribution function is near its steady state with the
         ! electric field: after a short time the Ohmic current of CQL3D is smaller.
         !   elecfld  V/cm. Point l+1 is surface l
         !   sptzrp   Spitzer resistivity in cgs, 1 s = 9e11 ohm cm.
         !            0 if the electric field is off
         !   rovsc    Connor resistivity/Spitzer resistivity
         allocate(elecfld(lrz+1,nt), sptzrp(lrz,nt), rovsc(lrz,nt))
         call get('elecfld', elecfld, size(elecfld))
         call get('sptzrp', sptzrp, size(sptzrp))
         call get('rovsc', rovsc, size(rovsc))
         amount = curr(:,1,nt)*darea
         do l = 1,lrz
            if (rovsc(l,nt)*sptzrp(l,nt) .gt. 0.0_rspec) amount(l) = amount(l)
     &           - elecfld(l+1,nt)/(rovsc(l,nt)*sptzrp(l,nt)*9.0e11_rspec)*darea(l)
         enddo
         call to_state('curlh', amount, ps%rho_lhrf, ps%curlh, .true.)
         ps%curlh_src(:,1) = ps%curlh

      case ('IC')
         kmin = 0
         do i = ngen,1,-1
            if (evolved(i)%source .eq. src_minority) kmin = i
         enddo
         if (kmin .gt. 0) then
            ! The power of the minority goes to electrons (powers 1), to Maxwellian ions (2) and
            ! to other general species (4). Negative where the minority is colder than the others.
            ! If electrons evolve, a part of 4 can belong to them
            call to_state('pmine', -dvol*powers(:,1,kmin,nt), ps%rho_icrf, ps%pmine, .false.)
            call to_state('pmini', -dvol*(powers(:,2,kmin,nt) + powers(:,4,kmin,nt)),
     &           ps%rho_icrf, ps%pmini, .false.)
         endif

      case default
         write(*,*) 'nothing to store in the plasma state for the waves ', trim(wave)
      end select
      ierr = nf_close(ncid)

      call ps_store_plasma_state(ierr, trim(cur_state_file))
      if (ierr .ne. 0) call stop_run('cannot write the plasma state '//trim(cur_state_file))
      write(*,*) 'process_cql3d_output: normal end'

      contains

      ! amounts in the zones of cql3d to amounts in the zones of rho_ps
      subroutine to_state(name, amount, rho_ps, amount_ps, is_current)
      character(*), intent(in) :: name
      real(rspec), intent(in) :: amount(:), rho_ps(:)
      real(rspec), intent(out) :: amount_ps(:)
      logical, intent(in) :: is_current

      ! the smoothing in ps_user_rezone1 never ends with inf or NaN
      if (.not. all(abs(amount) .lt. 1.0e99_rspec)) call stop_run('not finite: '//name)
      call ps_user_rezone1(rho_cql, rho_ps, amount, amount_ps, ierr,
     &     curdens = is_current, nonorm = .true., zonesmoo = .true.)
      if (ierr .ne. 0) call stop_run('cannot rezone '//name)
      write(*,*) name, ' (W or A) in cql3d, in the plasma state: ', sum(amount), sum(amount_ps)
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

      ! a whole variable. netcdf does not know the size of the array
      subroutine get(name, values, n)
      character(*), intent(in) :: name
      integer, intent(in) :: n
      real(rspec), intent(out) :: values(n)
      integer :: ndims, dims(nf_max_var_dims), length, i, total
      call check(nf_inq_varndims(ncid, var_id(name), ndims), name)
      call check(nf_inq_vardimid(ncid, var_id(name), dims), name)
      total = 1
      do i = 1,ndims
         call check(nf_inq_dimlen(ncid, dims(i), length), name)
         total = total*length
      enddo
      if (total .ne. n) call stop_run('unexpected size of '//name//' in the file of CQL3D')
      call check(nf_get_var_double(ncid, var_id(name), values), name)
      end subroutine get

      subroutine check(istatus, what)
      integer, intent(in) :: istatus
      character(*), intent(in) :: what
      if (istatus .ne. nf_noerr) call stop_run('netcdf, '//what//': '//trim(nf_strerror(istatus)))
      end subroutine check

      end program process_cql3d_output
