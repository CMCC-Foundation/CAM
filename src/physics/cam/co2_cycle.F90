module co2_cycle

!-------------------------------------------------------------------------------
!
! Purpose:
! Provides distributions of CO2_LND, CO2_OCN, CO2_FF, CO2
! Surface flux from CO2_LND and CO2_OCN can be provided by the flux coupler.
! Surface flux from CO2_FFF and CO2_OCN can be read from a file.
! The files are read with the tracer_data infrastructure (see co2_data_flux),
! in the same way as the aircraft emissions (aircraft_emit).  The data are
! advanced once per physics time step by co2_cycle_adv, called from
! phys_timestep_init.
!
! Author: Jeff Lee, Keith Lindsay
!
!-------------------------------------------------------------------------------

   use shr_kind_mod,    only: r8 => shr_kind_r8, cl => shr_kind_cl
   use co2_data_flux,   only: co2_data_flux_type
   use srf_field_check, only: active_Faoo_fco2_ocn
   use spmd_utils,      only: masterproc
   use cam_logfile,     only: iulog

   implicit none

   private

   ! Public interfaces
   public co2_cycle_readnl              ! read the namelist
   public co2_register                  ! register consituents
   public co2_transport                 ! turn on co2 tracers transport
   public co2_implements_cnst           ! returns true if consituent is implemented by this package
   public co2_init_cnst                 ! initialize mixing ratios if not read from initial file
   public co2_init                      ! initialize (history) variables
   public co2_cycle_adv                 ! advance (read and time interpolate) the co2 flux data
   public co2_time_interp_ocn           ! kept for compatibility: the data are advanced by co2_cycle_adv
   public co2_time_interp_fuel          ! kept for compatibility: the data are advanced by co2_cycle_adv
   public co2_cycle_set_ptend           ! set tendency from aircraft emissions

   ! Public data
   public data_flux_ocn                 ! data read in for co2 flux from ocn
   public data_flux_fuel                ! data read in for co2 flux from fuel

   type(co2_data_flux_type) :: data_flux_ocn
   type(co2_data_flux_type) :: data_flux_fuel

   public c_i                           ! global index for new constituents
   public co2_readFlux_ocn              ! read ocn co2 flux from data file
   public co2_readFlux_fuel             ! read fuel co2 flux from data file

   ! Namelist variables
   logical :: co2_flag              = .false.         ! true => turn on co2 code, namelist variable
   logical :: co2_readFlux_ocn      = .false.         ! true => read ocn      co2 flux from date file, namelist variable
   logical :: co2_readFlux_fuel     = .false.         ! true => read fuel     co2 flux from date file, namelist variable
   logical :: co2_readFlux_aircraft = .false.         ! true => read aircraft co2 flux from date file, namelist variable
   ! Flux files, aircraft-style specifiers:  'variable -> /path/to/file.nc'
   ! A non-blank specifier takes precedence over the co2flux_*_file option, which is
   ! kept for compatibility (the variable name is then 'CO2_flux').
   character(len=cl) :: co2flux_ocn_specifier  = ''       ! co2 flux from ocn:         'var -> file'
   character(len=cl) :: co2flux_fuel_specifier = ''       ! co2 flux from fossil fuel: 'var -> file'
   character(len=cl) :: co2flux_ocn_file  = 'unset'       ! (compatibility) co2 flux file from ocn
   character(len=cl) :: co2flux_fuel_file = 'unset'       ! (compatibility) co2 flux file from fossil fuel
   character(len=cl) :: co2flux_ocn_var   = 'CO2_flux'    ! variable name in the ocn file (from specifier)
   character(len=cl) :: co2flux_fuel_var  = 'CO2_flux'    ! variable name in the fuel file (from specifier)
   ! How the flux files are read by tracer_data:
   !   'SERIAL'   : follow the model date (e.g. historical runs)
   !   'CYCLICAL' : cycle over the records of year co2flux_*_cycle_yr (e.g. piControl)
   character(len=24) :: co2flux_ocn_type       = 'SERIAL'
   integer           :: co2flux_ocn_cycle_yr   = 0     ! required (> 0) for CYCLICAL only
   character(len=24) :: co2flux_fuel_type      = 'SERIAL'
   integer           :: co2flux_fuel_cycle_yr  = 0     ! required (> 0) for CYCLICAL only

   !-------------------------------------------------------------------------------
   ! new constituents
   !-------------------------------------------------------------------------------

   integer, parameter :: ncnst=4                      ! number of constituents implemented

   character(len=7), dimension(ncnst), parameter :: & ! constituent names
      c_names = (/'CO2_OCN', 'CO2_FFF', 'CO2_LND', 'CO2    '/)

   integer :: co2_ocn_glo_ind ! global index of 'CO2_OCN'
   integer :: co2_fff_glo_ind ! global index of 'CO2_FFF'
   integer :: co2_lnd_glo_ind ! global index of 'CO2_LND'
   integer :: co2_glo_ind     ! global index of 'CO2'
   integer :: idx_ac_CO2 = -1      ! pbuf index of aircraft CO2 field
   logical :: local_co2 = .false.  ! .true. if CO2 const. added in this module

   integer, dimension(ncnst) :: c_i                   ! global index

!===============================================================================
contains
!===============================================================================

subroutine co2_cycle_readnl(nlfile)

!-------------------------------------------------------------------------------
! Purpose: Read co2_cycle_nl namelist group.
!-------------------------------------------------------------------------------

   use namelist_utils,  only: find_group_name
   use units,           only: getunit, freeunit
   use spmd_utils,      only: masterproc
   use spmd_utils,      only: mpicom, mstrid=>masterprocid, mpi_logical, mpi_character, mpi_integer
   use cam_logfile,     only: iulog
   use cam_abortutils,  only: endrun
   use chem_surfvals,   only: flbc_list
   use constituents,    only: pcnst

   ! Arguments
   character(len=*), intent(in) :: nlfile  ! filepath for file containing namelist input

   ! Local variables
   integer :: unitn, ierr, m, n
   character(len=256) :: msg
   character(len=*), parameter :: subname = 'co2_cycle_readnl'
   character(len=16)  :: flbc_list_wrk(pcnst) = ''

   namelist /co2_cycle_nl/ co2_flag, co2_readFlux_ocn, co2_readFlux_fuel, co2_readFlux_aircraft, &
                           co2flux_ocn_specifier, co2flux_fuel_specifier,                        &
                           co2flux_ocn_file, co2flux_fuel_file,                                  &
                           co2flux_ocn_type, co2flux_ocn_cycle_yr,                               &
                           co2flux_fuel_type, co2flux_fuel_cycle_yr
   !----------------------------------------------------------------------------

   if (masterproc) then
      unitn = getunit()
      open( unitn, file=trim(nlfile), status='old' )
      call find_group_name(unitn, 'co2_cycle_nl', status=ierr)
      if (ierr == 0) then
         read(unitn, co2_cycle_nl, iostat=ierr)
         if (ierr /= 0) then
            call endrun(subname // ':: ERROR reading namelist')
         end if
      end if
      close(unitn)
      call freeunit(unitn)
   end if

   ! Broadcast namelist variables
   call mpi_bcast(co2_flag,                               1,   mpi_logical,   mstrid, mpicom, ierr)
   if (ierr /= 0) call endrun(subname//": FATAL: mpi_bcast: co2_flag")
   call mpi_bcast(co2_readFlux_ocn,                       1,   mpi_logical,   mstrid, mpicom, ierr)
   if (ierr /= 0) call endrun(subname//": FATAL: mpi_bcast: co2_readFlux_ocn")
   call mpi_bcast(co2_readFlux_fuel,                      1,   mpi_logical,   mstrid, mpicom, ierr)
   if (ierr /= 0) call endrun(subname//": FATAL: mpi_bcast: co2_readFlux_fuel")
   call mpi_bcast(co2_readFlux_aircraft,                  1,   mpi_logical,   mstrid, mpicom, ierr)
   if (ierr /= 0) call endrun(subname//": FATAL: mpi_bcast: co2_readFlux_aircraft")
   call mpi_bcast(co2flux_ocn_specifier,  len(co2flux_ocn_specifier),  mpi_character, mstrid, mpicom, ierr)
   if (ierr /= 0) call endrun(subname//": FATAL: mpi_bcast: co2flux_ocn_specifier")
   call mpi_bcast(co2flux_fuel_specifier, len(co2flux_fuel_specifier), mpi_character, mstrid, mpicom, ierr)
   if (ierr /= 0) call endrun(subname//": FATAL: mpi_bcast: co2flux_fuel_specifier")
   call mpi_bcast(co2flux_ocn_file,   len(co2flux_ocn_file),   mpi_character, mstrid, mpicom, ierr)
   if (ierr /= 0) call endrun(subname//": FATAL: mpi_bcast: co2flux_ocn_file")
   call mpi_bcast(co2flux_fuel_file, len(co2flux_fuel_file),   mpi_character, mstrid, mpicom, ierr)
   if (ierr /= 0) call endrun(subname//": FATAL: mpi_bcast: co2flux_fuel_file")
   call mpi_bcast(co2flux_ocn_type,   len(co2flux_ocn_type),   mpi_character, mstrid, mpicom, ierr)
   if (ierr /= 0) call endrun(subname//": FATAL: mpi_bcast: co2flux_ocn_type")
   call mpi_bcast(co2flux_ocn_cycle_yr,                   1,   mpi_integer,   mstrid, mpicom, ierr)
   if (ierr /= 0) call endrun(subname//": FATAL: mpi_bcast: co2flux_ocn_cycle_yr")
   call mpi_bcast(co2flux_fuel_type,  len(co2flux_fuel_type),  mpi_character, mstrid, mpicom, ierr)
   if (ierr /= 0) call endrun(subname//": FATAL: mpi_bcast: co2flux_fuel_type")
   call mpi_bcast(co2flux_fuel_cycle_yr,                  1,   mpi_integer,   mstrid, mpicom, ierr)
   if (ierr /= 0) call endrun(subname//": FATAL: mpi_bcast: co2flux_fuel_cycle_yr")

   if (.not. co2_flag) return

   ! Aircraft-style specifiers 'variable -> file': they set the file and the variable name
   call parse_flux_specifier('ocn',  co2_readFlux_ocn,  co2flux_ocn_specifier,  co2flux_ocn_file,  co2flux_ocn_var)
   call parse_flux_specifier('fuel', co2_readFlux_fuel, co2flux_fuel_specifier, co2flux_fuel_file, co2flux_fuel_var)

   ! Consistency check of the options used to read the flux files with tracer_data
   if (co2_readFlux_ocn) then
      call check_flux_options('ocn', co2flux_ocn_file, co2flux_ocn_type, co2flux_ocn_cycle_yr)
   end if
   if (co2_readFlux_fuel) then
      call check_flux_options('fuel', co2flux_fuel_file, co2flux_fuel_type, co2flux_fuel_cycle_yr)
   end if

   ! Consistency check
   if (co2_readFlux_ocn .and. active_Faoo_fco2_ocn) then
      msg = subname//': ERROR: reading ocn flux dataset is enabled, but coupler is setting'&
            //' the ocn co2 flux.  Cannot do both.'
      write(iulog,*) trim(msg)
      call endrun(trim(msg))
   end if

   ! remove co2 if listed in flbc_list
   flbc_list_wrk(:) = flbc_list(:)
   flbc_list(:) = ''
   n = 0
   do m = 1, size(flbc_list_wrk)
      if (trim(flbc_list_wrk(m)) == 'CO2') then
          if (masterproc) write(iulog,*) 'co2_cycle_readnl: remove CO2 from flbc_list active forcing'
      else
          n = n + 1
          flbc_list(n) = flbc_list_wrk(m)
      end if
   end do

end subroutine co2_cycle_readnl

!===============================================================================

subroutine co2_register

!-------------------------------------------------------------------------------
! Purpose: register advected constituents
!-------------------------------------------------------------------------------

   use physconst,      only: mwco2, cpair
   use constituents,   only: cnst_get_ind, cnst_add
   use cam_abortutils, only: endrun

   ! Local variables
   real(r8), dimension(ncnst) :: &       
      c_mw,    &! molecular weights
      c_cp,    &! heat capacities
      c_qmin    ! minimum mmr

   integer  :: i

   !----------------------------------------------------------------------------

   if (.not. co2_flag) return

   c_mw   = (/     mwco2,     mwco2,     mwco2,     mwco2 /)
   c_cp   = (/     cpair,     cpair,     cpair,     cpair /)
   c_qmin = (/ 1.e-20_r8, 1.e-20_r8, 1.e-20_r8, 1.e-20_r8 /)

   ! register any new CO2 constiuents as dry tracers, set indices
   ! This logic prevents duplicate CO2 tracers from being created.
   ! If a CO2 tracer already exists do not attempt register one and local_co2
   !   is set to .false. so that other code below (addfld calls,
   !   co2_implements_cnst) does not do anything with that consitituent.
   ! local_co2 = .true. means that the CO2 constituent was created by
   !   and is manged by this module.
   local_co2 = .false.
   do i = 1, ncnst

      call cnst_get_ind(trim(c_names(i)), c_i(i), abort=.false.)
      if (c_i(i) < 0) then
         call cnst_add(trim(c_names(i)), c_mw(i), c_cp(i), c_qmin(i), &
              c_i(i), longname=trim(c_names(i)), mixtype='dry')
         if (trim(c_names(i)) == 'CO2') then
            local_co2 = .true.
         end if
      else if (trim(c_names(i)) /= 'CO2') then
         call endrun('co2_register: '//trim(c_names(i))//' already defined')
      end if

      select case (trim(c_names(i)))
      case ('CO2_OCN')
         co2_ocn_glo_ind = c_i(i)
      case ('CO2_FFF')
         co2_fff_glo_ind = c_i(i)
      case ('CO2_LND')
         co2_lnd_glo_ind = c_i(i)
      case ('CO2')
         co2_glo_ind = c_i(i)
      end select
   end do

end subroutine co2_register

!===============================================================================

function co2_transport()

!-------------------------------------------------------------------------------
! Purpose: return true if this package is active
!-------------------------------------------------------------------------------

   ! Return value
   logical :: co2_transport

   !----------------------------------------------------------------------------

   co2_transport = co2_flag

end function co2_transport

!===============================================================================

function co2_implements_cnst(name)

!-------------------------------------------------------------------------------
! Purpose: return true if specified constituent is implemented by this package
!-------------------------------------------------------------------------------

   ! Return value
   logical :: co2_implements_cnst

   ! Arguments
   character(len=*), intent(in) :: name  ! constituent name

   ! Local variables
   integer :: m

   !----------------------------------------------------------------------------

   co2_implements_cnst = .false.

   if (.not. co2_flag) return

   do m = 1, ncnst
      if (trim(name) == trim(c_names(m))) then
            if ((trim(name) /= 'CO2') .or. local_co2) then
               co2_implements_cnst = .true.
            end if
            return
         return
      end if
   end do

end function co2_implements_cnst

!===============================================================================

subroutine co2_init_cnst(name, latvals, lonvals, mask, q)

!-------------------------------------------------------------------------------
! Purpose:
! Set initial values of CO2_OCN, CO2_FFF, CO2_LND, CO2
! Need to be called from process_inidat in inidat.F90
! (or, initialize co2 in co2_timestep_init)
!-------------------------------------------------------------------------------

   use chem_surfvals,  only: chem_surfvals_get

   ! Arguments
   character(len=*), intent(in)  :: name       ! constituent name
   real(r8),         intent(in)  :: latvals(:) ! lat in degrees (ncol)
   real(r8),         intent(in)  :: lonvals(:) ! lon in degrees (ncol)
   logical,          intent(in)  :: mask(:)    ! Only initialize where .true.
   real(r8),         intent(out) :: q(:,:)     ! kg tracer/kg dry air (gcol, plev)

   ! Local variables
   integer :: k

   !----------------------------------------------------------------------------

   if (.not. co2_flag) return

   do k = 1, size(q, 2)
      select case (name)
      case ('CO2_OCN')
         where(mask)
            q(:, k) = chem_surfvals_get('CO2MMR')
         end where
      case ('CO2_FFF')
         where(mask)
            q(:, k) = chem_surfvals_get('CO2MMR')
         end where
      case ('CO2_LND')
         where(mask)
            q(:, k) = chem_surfvals_get('CO2MMR')
         end where
      case ('CO2')
         where(mask)
            q(:, k) = chem_surfvals_get('CO2MMR')
         end where
      end select
   end do

end subroutine co2_init_cnst

!===============================================================================

subroutine co2_init

!-------------------------------------------------------------------------------
! Purpose: initialize co2,
!          declare history variables,
!          read co2 flux form ocn,  as data_flux_ocn
!          read co2 flux form fuel, as data_flux_fuel
!-------------------------------------------------------------------------------

   use cam_history,    only: addfld, add_default, horiz_only
   use co2_data_flux,  only: co2_data_flux_init
   use constituents,   only: cnst_name, cnst_longname, sflxnam
   use physics_buffer, only: pbuf_get_index

   ! Local variables
   integer :: m, mm

   !----------------------------------------------------------------------------

   if (.not. co2_flag) return

    ! Add constituents and fluxes to history file
   do m = 1, ncnst
      mm = c_i(m)

      call addfld(trim(cnst_name(mm))//'_BOT', horiz_only,  'A', 'kg/kg',   trim(cnst_longname(mm))//', Bottom Layer')
      if (co2_implements_cnst(trim(cnst_name(mm)))) then
         call addfld(trim(cnst_name(mm)),   (/ 'lev' /), 'A', 'kg/kg',   trim(cnst_longname(mm)))
         call addfld(trim(sflxnam(mm)),     horiz_only,  'A', 'kg/m2/s', trim(cnst_name(mm))//' surface flux')
      else
         if (trim(cnst_name(mm)) == 'CO2') then
            call addfld(trim(sflxnam(mm)),     horiz_only,  'A', 'kg/m2/s', trim(cnst_name(mm))//' surface flux')
         end if
      end if

      call add_default(trim(cnst_name(mm)), 1, ' ')
      call add_default(trim(sflxnam(mm)),   1, ' ')

      ! The addfld call for the 'TM*' fields are made by default in the
      ! constituent_burden module.
      call add_default('TM'//trim(cnst_name(mm)), 1, ' ')
   end do

   ! Set up the reading of the flux data with tracer_data.  The first read
   ! and the time interpolation are done by co2_cycle_adv (phys_timestep_init).
   if (co2_readFlux_ocn) then
      call co2_data_flux_init ( co2flux_ocn_file,  co2flux_ocn_var,  'co2flux_ocn',  &
                                co2flux_ocn_type,  co2flux_ocn_cycle_yr,  data_flux_ocn )
   end if

   if (co2_readFlux_fuel) then
      call co2_data_flux_init ( co2flux_fuel_file, co2flux_fuel_var, 'co2flux_fuel', &
                                co2flux_fuel_type, co2flux_fuel_cycle_yr, data_flux_fuel )
   end if

   ! Find and store the aircraft CO2 index
   ! We can ignore the error code, idx_ac_CO2 is unchanged on error
   idx_ac_CO2 = pbuf_get_index('ac_CO2', errcode=mm)

end subroutine co2_init

!===============================================================================

subroutine co2_cycle_adv(state, pbuf2d)

!-------------------------------------------------------------------------------
! Purpose: Read in new data, if necessary, and time interpolate the co2 fluxes
!          from the ocean and from fossil fuel to the current time.
!          Called once per time step from phys_timestep_init (as
!          aircraft_emit_adv), i.e. before the fluxes are used by the
!          atmosphere-coupler import code (data_flux_*%co2flx).
!-------------------------------------------------------------------------------

   use physics_types,  only: physics_state
   use physics_buffer, only: physics_buffer_desc
   use ppgrid,         only: begchunk, endchunk
   use co2_data_flux,  only: co2_data_flux_advance

   ! Arguments
   type(physics_state),       intent(in) :: state(begchunk:endchunk)
   type(physics_buffer_desc), pointer    :: pbuf2d(:,:)

   !----------------------------------------------------------------------------

   if (.not. co2_flag) return

   if (co2_readFlux_ocn) then
      call co2_data_flux_advance ( data_flux_ocn, state, pbuf2d )
   endif

   if (co2_readFlux_fuel) then
      call co2_data_flux_advance ( data_flux_fuel, state, pbuf2d )
   endif

end subroutine co2_cycle_adv

!===============================================================================

subroutine co2_time_interp_ocn

!-------------------------------------------------------------------------------
! Purpose: kept for compatibility with the callers in atm_import_export.
!          The ocean flux data are now read and time interpolated by
!          co2_cycle_adv, called from phys_timestep_init, which is executed
!          before the import of the coupler fields in every time step.
!-------------------------------------------------------------------------------

   return

end subroutine co2_time_interp_ocn

!===============================================================================

subroutine co2_time_interp_fuel

!-------------------------------------------------------------------------------
! Purpose: kept for compatibility with the callers in atm_import_export.
!          The fossil fuel flux data are now read and time interpolated by
!          co2_cycle_adv (see co2_time_interp_ocn).
!-------------------------------------------------------------------------------

   return

end subroutine co2_time_interp_fuel

!===============================================================================

subroutine parse_flux_specifier(name, readflux, specifier, filename, varname)

!-------------------------------------------------------------------------------
! Purpose: decode an aircraft-style specifier  'variable -> /path/to/file.nc'
! into the file name and the variable name.  A blank specifier is ignored (the
! co2flux_*_file option and the variable name 'CO2_flux' are then used).
!-------------------------------------------------------------------------------

   use cam_abortutils, only: endrun

   ! Arguments
   character(len=*), intent(in)    :: name       ! 'ocn' | 'fuel'
   logical,          intent(in)    :: readflux   ! co2_readFlux_ocn | co2_readFlux_fuel
   character(len=*), intent(in)    :: specifier
   character(len=*), intent(inout) :: filename
   character(len=*), intent(inout) :: varname

   ! Local variables
   integer :: i
   character(len=*), parameter :: subname = 'co2_cycle_readnl'
   !----------------------------------------------------------------------------

   if (len_trim(specifier) == 0) return

   if (.not. readflux) then
      call endrun(subname//': ERROR: co2flux_'//trim(name)//'_specifier is set but co2_readFlux_'// &
                  trim(name)//' is .false.')
   end if

   i = index(specifier, '->')
   if (i < 2) then
      call endrun(subname//': ERROR: invalid co2flux_'//trim(name)//'_specifier "'//trim(specifier)// &
                  '" (expected: variable -> file)')
   end if

   varname  = trim(adjustl(specifier(:i-1)))
   filename = trim(adjustl(specifier(i+2:)))

   if (len_trim(varname) == 0 .or. len_trim(filename) == 0) then
      call endrun(subname//': ERROR: invalid co2flux_'//trim(name)//'_specifier "'//trim(specifier)// &
                  '" (expected: variable -> file)')
   end if

   if (masterproc) then
      write(iulog,*) subname//': co2flux_'//trim(name)//'_specifier: variable = ', trim(varname)
      write(iulog,*) subname//': co2flux_'//trim(name)//'_specifier: file     = ', trim(filename)
   end if

end subroutine parse_flux_specifier

!===============================================================================

subroutine check_flux_options(name, filename, data_type, cycle_yr)

!-------------------------------------------------------------------------------
! Purpose: check the namelist options used to read a flux file
!-------------------------------------------------------------------------------

   use cam_abortutils, only: endrun

   ! Arguments
   character(len=*), intent(in) :: name       ! 'ocn' | 'fuel'
   character(len=*), intent(in) :: filename
   character(len=*), intent(in) :: data_type
   integer,          intent(in) :: cycle_yr

   character(len=*), parameter :: subname = 'co2_cycle_readnl'
   !----------------------------------------------------------------------------

   if (len_trim(filename) == 0 .or. trim(filename) == 'unset') then
      call endrun(subname//': ERROR: co2_readFlux_'//trim(name)//' is set but neither co2flux_'// &
                  trim(name)//'_specifier nor co2flux_'//trim(name)//'_file is')
   end if

   select case (trim(data_type))
   case ('SERIAL')
      if (cycle_yr /= 0) then
         call endrun(subname//': ERROR: co2flux_'//trim(name)//'_cycle_yr can be set only for '// &
                     'co2flux_'//trim(name)//'_type = CYCLICAL')
      end if
   case ('CYCLICAL')
      if (cycle_yr <= 0) then
         call endrun(subname//': ERROR: co2flux_'//trim(name)//'_type = CYCLICAL requires '// &
                     'co2flux_'//trim(name)//'_cycle_yr > 0')
      end if
   case default
      call endrun(subname//': ERROR: invalid co2flux_'//trim(name)//'_type '//trim(data_type)// &
                  ' (valid: SERIAL | CYCLICAL)')
   end select

end subroutine check_flux_options

!===============================================================================

subroutine co2_cycle_set_ptend(state, pbuf, ptend)

!-------------------------------------------------------------------------------
! Purpose:
! Set ptend, using aircraft CO2 emissions in ac_CO2 from pbuf
!-------------------------------------------------------------------------------

   use physics_types,  only: physics_state, physics_ptend, physics_ptend_init
   use physics_buffer, only: physics_buffer_desc, pbuf_get_field
   use constituents,   only: pcnst
   use ppgrid,         only: pver
   use physconst,      only: gravit

   ! Arguments
   type(physics_state), intent(in)    :: state
   type(physics_buffer_desc), pointer :: pbuf(:)
   type(physics_ptend), intent(out)   :: ptend     ! indivdual parameterization tendencies

   ! Local variables
   logical :: lq(pcnst)
   integer :: ifld, ncol, k
   real(r8), pointer :: ac_CO2(:,:)

   !----------------------------------------------------------------------------

   if (.not. co2_flag .or. .not. co2_readFlux_aircraft) then
      call physics_ptend_init(ptend, state%psetcols, 'none')
      return
   end if

   ! aircraft fluxes are added to 'CO2_FFF' and 'CO2' tendencies
   lq(:)               = .false.
   lq(co2_fff_glo_ind) = .true.
   lq(co2_glo_ind)     = .true.

   call physics_ptend_init(ptend, state%psetcols, 'co2_cycle_ac', lq=lq)

   if (idx_ac_CO2 > 0) then
      call pbuf_get_field(pbuf, idx_ac_CO2, ac_CO2)

      ! [ac_CO2] = 'kg m-2 s-1'
      ! [ptend%q] = 'kg kg-1 s-1'
      ncol = state%ncol
      do k = 1, pver
         ptend%q(:ncol,k,co2_fff_glo_ind) = gravit * state%rpdeldry(:ncol,k) * ac_CO2(:ncol,k)
         ptend%q(:ncol,k,co2_glo_ind)     = gravit * state%rpdeldry(:ncol,k) * ac_CO2(:ncol,k)
      end do
   end if

end subroutine co2_cycle_set_ptend

!===============================================================================

end module co2_cycle
