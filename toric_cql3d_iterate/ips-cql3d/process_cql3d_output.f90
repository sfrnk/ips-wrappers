!SF Cleanup 2023
!
      program process_cql3d_output

      USE PLASMA_STATE_MOD
      USE SWIM_GLOBAL_DATA_MOD, ONLY :  
     & rspec, ispec

      IMPLICIT NONE

      INCLUDE 'netcdf.inc'

      integer, parameter :: swim_string_length=256
      
      !error check integers
      integer ::
     & ierr, istatus

      !netcdf vars
      integer ::
     & ncid, vid,
     & lrz_id, nt_id, ngen_id, ntotal_id, r0dim_id, 
     & lrz, nt, ngen, ntotal, r0dim
      
      real(rspec), allocatable, dimension(:) ::
     & rya, darea, dvol

      real(rspec), allocatable, dimension(:,:,:) ::
     & curr, wperp, wpar

      real(rspec), allocatable, dimension(:,:,:,:) ::
     & powers

      character*8 radcoord
     
      !buffer vars for output to plasma state
      integer ::
     & i 
     
      real(rspec), allocatable, dimension(:)::
     & rho_cql

     
      ! program namelist variables
      !----------------------------------------------------------------

      character (len =swim_string_length) :: cur_state_file = "ips-state.nc"
      CHARACTER(len=16) :: cql3d_specs='MIN+'
      CHARACTER(len=16) :: cql3d_mode='IC'
      CHARACTER(len=swim_string_length) :: cql3d_output_file='cql3d.nc'
      
      ! ---Begin Program Logic----------
      
      ! read program input namelist
      !----------------------------------------------------------------
      namelist /cql3d_process_nml/
     &    cur_state_file, cql3d_specs, cql3d_mode, cql3d_output_file 

      
      OPEN (unit=21, file="cql3d_process.nml", 
     &      status='old',form = 'formatted', iostat=ierr)
      IF (ierr .ne. 0) THEN
         CALL SWIM_error ('open', 'process_cql3d_output.f90',
     &                    'cql3d_process.nml')
         WRITE (*,*) 'process_cql3d_output.f90: Cannot open ',
     &    TRIM('cql3d_process.nml')
         call exit(1)
      END IF
      READ(21,cql3d_process_nml)
      CLOSE (21)
      WRITE (*, cql3d_process_nml)

      !trim inputs
      cur_state_file=trim(cur_state_file)
      cql3d_specs=trim(cql3d_specs)
      cql3d_mode=trim(cql3d_mode)


      ! Open the plasma state
      !----------------------------------------------------------------
      
      CALL ps_get_plasma_state(ierr, cur_state_file)
      if(ierr.ne.0) then
         write(*,*)'process_cql3d_output: ps_get_plasma_state: ierr='
     &                 ,ierr
         stop 2
      end if

      ! Open the cql3d output file and read dims/vars
      !----------------------------------------------------------------
      
      istatus = nf_open(trim(cql3d_output_file),nf_nowrite,ncid)
      write(*,*)'after nf_open ncid=',ncid,'istatus',istatus
      
      !read dimension ids
      istatus = nf_inq_dimid(ncid,'rdim',lrz_id)
      write(*,*)'after ncdid lrz_id',lrz_id,'istatus',istatus

      istatus = nf_inq_dimid(ncid,'tdim',nt_id)
      write(*,*)'after ncdid nt_id',nt_id,'istatus',istatus
      
      istatus = nf_inq_dimid(ncid,'gen_species_dim',ngen_id)
       write(*,*)'after ncdid ngen_id',ngen_id,'istatus',istatus
      
      istatus = nf_inq_dimid(ncid,'species_dim',ntotal_id)
      write(*,*)'after ncdid ntotal_id',ntotal_id,'istatus',istatus
      
      istatus =  nf_inq_dimid(ncid,'r0dim',r0dim_id)
      write(*,*)'proc_cql3d_op:after ncdid r0dim_id',r0dim_id,'istatus',istatus

      !read dimensions
      istatus = nf_inq_dimlen(ncid, lrz_id, lrz)
      write(*,*)'proc_cql3d_op: after ncdinq, # of rad bins= ',lrz,
     &     '  istatus=',istatus

      istatus = nf_inq_dimlen(ncid, nt_id, nt)
      write(*,*)'proc_cql3d_op: after ncdinq, # of t steps = ',nt,
     &     '  istatus=',istatus
      
      istatus = nf_inq_dimlen(ncid, ngen_id, ngen)
      write(*,*)'proc_cql3d_op: after ncdinq, #  gen specs = ', ngen,
     &     '  istatus=',istatus

      istatus = nf_inq_dimlen(ncid, ntotal_id, ntotal)
      write(*,*)'proc_cql3d_op: after ncdinq, #  species total = ',
     &    ntotal, '  istatus=',istatus

      istatus = nf_inq_dimlen(ncid, r0dim_id, r0dim)
      write(*,*)'proc_cql3d_op: after ncdinq, # of rad bins= ',r0dim,
     &     '  istatus=',istatus

      !allocate space for arrays to be read in
      allocate (rya(lrz))  !the radial grid
      allocate (darea(lrz),dvol(lrz))
      allocate (powers(lrz, 13, ngen, nt))
      allocate (wperp(lrz,ngen,nt),wpar(lrz,ngen,nt))
      allocate (curr(lrz,ngen,nt))
      
      istatus = nf_inq_varid(ncid, 'radcoord', vid)
      istatus = nf_get_var_text(ncid, vid, radcoord)
      if (radcoord.ne.'sqtorflx') then
         write(*,*)'STOP: problem with cql3d radial coord type, not sqtorflx'
         stop
      endif

      istatus = nf_inq_varid(ncid, 'rya', vid)
      istatus = nf_get_var_double(ncid, vid, rya)

      istatus = nf_inq_varid(ncid, 'darea', vid)
      istatus = nf_get_var_double(ncid, vid, darea)

      istatus = nf_inq_varid(ncid, 'dvol', vid)
      istatus = nf_get_var_double(ncid, vid, dvol)

      istatus = nf_inq_varid(ncid, 'powers', vid)            
      istatus = nf_get_var_double(ncid, vid, powers)

      istatus = nf_inq_varid(ncid, 'wperp', vid)
      istatus = nf_get_var_double(ncid, vid, wperp)

      istatus = nf_inq_varid(ncid, 'wpar', vid)
      istatus = nf_get_var_double(ncid, vid, wpar)

      istatus = nf_inq_varid(ncid, 'curr', vid)
      istatus = nf_get_var_double(ncid, vid, curr)
      
      ! dvol and darea belong to the zones around the surfaces rya, with
      ! boundaries half way between them. So power density*dvol is the
      ! power in a zone (W), and current density*darea the current (A)
      allocate(rho_cql(lrz+1))
      rho_cql(1) = 0.0_rspec
      do i=1,lrz-1
         rho_cql(i+1) = 0.5_rspec*(rya(i)+rya(i+1))
      enddo
      rho_cql(lrz+1) = 1.0_rspec

      if (cql3d_mode .eq. 'LH') then

         call to_state('pelh', dvol*powers(:,5,1,nt), ps%rho_lhrf,
     &        ps%pelh, .false.)
         call to_state('curlh', darea*curr(:,1,nt), ps%rho_lhrf,
     &        ps%curlh, .true.)

      elseif (cql3d_mode .eq. 'IC') then

         ! The minority is general species 1. Its power goes to
         ! electrons (powers 1), to Maxwellian ions (2) and to other
         ! general species (4), which with MIN+ is a thermal ion.
         ! Negative where the minority is colder than the others.
         ! picrf_abs is the power to all species and comes from toric.
         call to_state('pmine', -dvol*powers(:,1,1,nt), ps%rho_icrf,
     &        ps%pmine, .false.)
         call to_state('pmini',
     &        -dvol*(powers(:,2,1,nt)+powers(:,4,1,nt)), ps%rho_icrf,
     &        ps%pmini, .false.)

         do i=1,ngen
            WRITE(*,*) 'RF power (W) to general species ',i,': ',
     &           sum(dvol*powers(:,5,i,nt))
         enddo

      endif

      call ncclos(ncid,istatus)

      CALL ps_store_plasma_state(ierr, trim(cur_state_file))
      if (ierr .ne. 0) then
         write(*,*) 'process_cql3d_output: cannot write ',
     &        trim(cur_state_file)
         call exit(1)
      endif
      write(*,*) 'process_cql3d_output: stored the plasma state'

      deallocate (rya)
      deallocate (darea)
      deallocate (dvol)
      deallocate (powers)
      deallocate (wperp)
      deallocate (wpar)
      deallocate (curr)
      deallocate (rho_cql)

      contains

      ! amounts in the zones of cql3d to amounts in the zones of rho_ps
      subroutine to_state(name, amount, rho_ps, amount_ps, is_current)
      character(*), intent(in) :: name
      real(rspec), intent(in) :: amount(:), rho_ps(:)
      real(rspec), intent(out) :: amount_ps(:)
      logical, intent(in) :: is_current

      ! the smoothing in ps_user_rezone1 never ends with inf or NaN
      if (.not. all(abs(amount) .lt. 1.0e99_rspec)) then
         write(*,*) 'process_cql3d_output: not finite: ', name
         call exit(1)
      endif
      call ps_user_rezone1(rho_cql, rho_ps, amount, amount_ps, ierr,
     &     curdens = is_current, nonorm = .TRUE., zonesmoo = .TRUE.)
      if (ierr .ne. 0) then
         write(*,*) 'process_cql3d_output: cannot rezone ', name
         call exit(1)
      endif
      write(*,*) name, ' (W or A) in cql3d, in the plasma state: ',
     &     sum(amount), sum(amount_ps)
      end subroutine to_state

      end program process_cql3d_output

