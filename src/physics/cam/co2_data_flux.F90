module co2_data_flux

!-------------------------------------------------------------------------------
! Utilities for reading and interpolating CO2 surface fluxes (fossil fuel, ocean)
! from a data file.
!
! The file handling is delegated to the tracer_data infrastructure, in the same
! way as it is done for the aircraft emissions (aircraft_emit) and for the
! surface emissions (mo_srf_emissions):
!
!    trcdata_init    -> open the file, find the variable, set up the time records
!    advance_trcdata -> read new records if needed and interpolate in time
!
! The data are 2-D surface fields, so they are held in the trfld%data array
! (pcols,1,begchunk:endchunk) and not in the physics buffer
! (file%in_pbuf = .false.).  The interpolated flux is also copied to the
! co2flx(pcols,begchunk:endchunk) array, which is the interface used by the
! atmosphere-coupler import code (atm_import_export).
!
! Differences with respect to the previous version of this module:
!   - the time handling is done by tracer_data (linear interpolation in time
!     between the records of the file), instead of the time_coordinate class
!   - data_type = 'SERIAL' (follow the model date) or 'CYCLICAL' (cycle over the
!     records of the year data_cycle_yr) is selected through the namelist
!   - co2_data_flux_advance needs the physics state and the physics buffer
!     (it is called from phys_timestep_init, through co2_cycle_adv)
!   - the file may be on the physics grid (ncol, as for SE) or lat/lon
!-------------------------------------------------------------------------------

   use shr_kind_mod,   only: r8 => shr_kind_r8, cl => shr_kind_cl, cs => shr_kind_cs
   use cam_abortutils, only: endrun
   use cam_logfile,    only: iulog
   use spmd_utils,     only: masterproc
   use tracer_data,    only: trfld, trfile, trcdata_init, advance_trcdata

   implicit none
   private
   save

   ! Public interfaces
   public co2_data_flux_type

   public co2_data_flux_init
   public co2_data_flux_advance

!-------------------------------------------------------------------------------

   type :: co2_data_flux_type
      character(len=cl)    :: filename     = ''        ! netCDF data file
      character(len=cs)    :: varname      = ''        ! variable name in the data file
      character(len=cs)    :: fldname      = ''        ! field name used by tracer_data
      character(len=cs)    :: units        = ''        ! units of the variable in the file
      character(len=24)    :: data_type    = 'SERIAL'  ! 'SERIAL' | 'CYCLICAL'
      integer              :: data_cycle_yr = 0        ! cycle year (CYCLICAL only)
      logical              :: initialized  = .false.
      type(trfld), pointer :: fields(:)    => null()   ! tracer_data field (1 element)
      type(trfile)         :: file                     ! tracer_data file description
      real(r8), pointer    :: co2flx(:,:)  => null()   ! Interpolated output (pcols,begchunk:endchunk)
   end type co2_data_flux_type

!===============================================================================
contains
!===============================================================================

subroutine co2_data_flux_init (input_file, varname, fldname, data_type, data_cycle_yr, xin)

!-------------------------------------------------------------------------------
! Initialize a co2_data_flux_type instance
!   - input_file    : netCDF file with the flux
!   - varname       : name of the flux variable in the file (e.g. 'CO2_flux')
!   - fldname       : name of the field in tracer_data (any unique string)
!   - data_type     : 'SERIAL'   the file is read following the model date
!                     'CYCLICAL' the records of the year data_cycle_yr are cycled
!   - data_cycle_yr : cycle year, required (> 0) for CYCLICAL only
!-------------------------------------------------------------------------------

   use ppgrid,           only: begchunk, endchunk, pcols

   ! Arguments
   character(len=*),          intent(in)    :: input_file
   character(len=*),          intent(in)    :: varname
   character(len=*),          intent(in)    :: fldname
   character(len=*),          intent(in)    :: data_type
   integer,                   intent(in)    :: data_cycle_yr
   type(co2_data_flux_type),  intent(inout) :: xin

   ! Local variables
   character(len=cl) :: specifier(1)
   integer           :: cycle_yr
   integer           :: astat
   character(len=*), parameter :: subname = 'co2_data_flux_init'
   !----------------------------------------------------------------------------

   if (len_trim(input_file) == 0 .or. trim(input_file) == 'unset') then
      call endrun(subname // ': ERROR: no data file specified for field ' // trim(fldname))
   end if

   select case (trim(data_type))
   case ('SERIAL')
      if (data_cycle_yr /= 0) then
         call endrun(subname // ': ERROR: the cycle year can be set only for data type CYCLICAL ('// &
                     trim(fldname)//')')
      end if
      cycle_yr = 0
   case ('CYCLICAL')
      if (data_cycle_yr <= 0) then
         call endrun(subname // ': ERROR: data type CYCLICAL requires a cycle year > 0 ('// &
                     trim(fldname)//')')
      end if
      cycle_yr = data_cycle_yr
   case default
      call endrun(subname // ': ERROR: invalid data type "'//trim(data_type)// &
                  '" (valid: SERIAL | CYCLICAL) for '//trim(fldname))
   end select

   xin%filename      = input_file
   xin%varname       = varname
   xin%fldname       = fldname
   xin%data_type     = data_type
   xin%data_cycle_yr = cycle_yr
   xin%initialized   = .false.

   ! tracer_data field specifier: 'field name:variable name in the file'
   specifier(1) = trim(fldname) // ':' // trim(varname)

   ! The data are surface fields kept in trfld%data, not in the physics buffer.
   ! The fields array is allocated by trcdata_init (specify_fields), so it must
   ! be nullified here.  Linear interpolation in time (file%stepTime = .false.).
   nullify(xin%fields)
   xin%file%stepTime = .false.

   ! in_pbuf must be allocated for every field before the call to trcdata_init.
   ! The number of fields is known (one) from the specifier.
   allocate(xin%file%in_pbuf(1), stat=astat)
   if (astat /= 0) then
      call endrun(subname // ': ERROR: failed to allocate file%in_pbuf')
   end if
   xin%file%in_pbuf(:) = .false.

   call trcdata_init( specifier, trim(input_file), '', '', xin%fields, xin%file, &
                      .false., cycle_yr, 0, 0, trim(data_type) )

   if (.not. associated(xin%fields)) then
      call endrun(subname // ': ERROR: no field found for ' // trim(fldname))
   end if
   if (size(xin%fields) < 1) then
      call endrun(subname // ': ERROR: no field found for ' // trim(fldname))
   end if

   xin%units = xin%fields(1)%units

   allocate( xin%co2flx(pcols,begchunk:endchunk), stat=astat )
   if (astat /= 0) then
      call endrun(subname // ': ERROR: failed to allocate co2flx')
   end if
   xin%co2flx(:,:) = 0.0_r8

   if (masterproc) then
      write(iulog,*) ' '
      write(iulog,*) subname // ': diagnostics'
      write(iulog,*) '  field     = ', trim(fldname)
      write(iulog,*) '  variable  = ', trim(varname)
      write(iulog,*) '  file      = ', trim(input_file)
      write(iulog,*) '  data type = ', trim(data_type)
      if (trim(data_type) == 'CYCLICAL') write(iulog,*) '  cycle year = ', cycle_yr
      write(iulog,*) '  units     = ', trim(xin%units)
      write(iulog,*) ' '
   end if

   ! The first read and interpolation are done by co2_data_flux_advance,
   ! called from phys_timestep_init (as for the aircraft emissions): the
   ! physics state and the physics buffer are needed by advance_trcdata.
   xin%initialized = .true.

end subroutine co2_data_flux_init

!===============================================================================

subroutine co2_data_flux_advance (xin, state, pbuf2d)

!-------------------------------------------------------------------------------
! Advance the contents of a co2_data_flux_type instance
!   including reading new data, if necessary, and time interpolation
!-------------------------------------------------------------------------------

   use physics_types,  only: physics_state
   use physics_buffer, only: physics_buffer_desc
   use ppgrid,         only: begchunk, endchunk, pcols

   ! Arguments
   type(co2_data_flux_type),   intent(inout) :: xin
   type(physics_state),        intent(in)    :: state(begchunk:endchunk)
   type(physics_buffer_desc),  pointer       :: pbuf2d(:,:)

   ! Local variables
   integer :: c, ncol
   character(len=*), parameter :: subname = 'co2_data_flux_advance'
   !----------------------------------------------------------------------------

   if (.not. xin%initialized) then
      call endrun(subname // ': ERROR: ' // trim(xin%fldname) // ' is not initialized')
   end if

   ! read more data if needed and interpolate it to the current model time
   call advance_trcdata( xin%fields, xin%file, state, pbuf2d )

   ! copy the interpolated flux to the output array (file units are kept)
   do c = begchunk, endchunk
      ncol = state(c)%ncol
      xin%co2flx(:ncol,c)    = xin%fields(1)%data(:ncol,1,c)
      xin%co2flx(ncol+1:,c)  = 0.0_r8
   end do

end subroutine co2_data_flux_advance

!===============================================================================

end module co2_data_flux
