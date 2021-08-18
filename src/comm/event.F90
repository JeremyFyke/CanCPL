module event_mod

  implicit none; private

  !> A derived type used to hold details of a data transfer between
  !! two component modules, sent through the coupler
  type, public :: event_t
    character(32) ::        get_model = " "
    character(32) ::        put_model = " "
    character(32) ::          get_var = " "
    character(32) ::          put_var = " "
    character(32) ::    regrid_method = " "
    character(32) ::  regrid_norm_opt = " "
    character(64) ::           action = " "
    integer       ::        freq = -1
    integer       ::         tag = -1
    integer       ::       ncopy = -1
    integer       ::  get_master = -1
    integer       ::  put_master = -1
    integer       ::   regrid_id = -1
    integer       :: alarm_index = -1
    logical       :: is_msg = .false.

    contains

    procedure, private :: copy_event_t
    procedure          :: print => print_event_t
    generic :: assignment (=) => copy_event_t
  end type event_t

  contains

  !> Copy data between 2 event_t data types
  subroutine copy_event_t(to, from)
    class(event_t), intent(inout) :: to   !< The event to copy to
    class(event_t), intent(in   ) :: from !< The event to copy from

    to%get_model       = from%get_model
    to%put_model       = from%put_model
    to%get_var         = from%get_var
    to%put_var         = from%put_var
    to%regrid_method   = from%regrid_method
    to%regrid_norm_opt = from%regrid_norm_opt
    to%action          = from%action
    to%freq            = from%freq
    to%tag             = from%tag
    to%ncopy           = from%ncopy
    to%get_master      = from%get_master
    to%put_master      = from%put_master
    to%regrid_id       = from%regrid_id
    to%alarm_index     = from%alarm_index
    to%is_msg          = from%is_msg

end subroutine copy_event_t


  !> Print data from an event_t data type
  subroutine print_event_t(event)
    class(event_t) :: event
    write(6,'(2a)')  '       get_model = ',trim(event%get_model)
    write(6,'(2a)')  '       put_model = ',trim(event%put_model)
    write(6,'(2a)')  '         get_var = ',trim(event%get_var)
    write(6,'(2a)')  '         get_var = ',trim(event%put_var)
    write(6,'(2a)')  ' regrid_method   = ',trim(event%regrid_method)
    write(6,'(2a)')  ' regrid_norm_opt = ',trim(event%regrid_norm_opt)
    write(6,'(2a)')  '          action = ',trim(event%action)
    write(6,'(a,i8)')'        freq = ',event%freq
    write(6,'(a,i8)')'         tag = ',event%tag
    write(6,'(a,i8)')'       ncopy = ',event%ncopy
    write(6,'(a,i8)')'  get_master = ',event%get_master
    write(6,'(a,i8)')'  put_master = ',event%put_master
    write(6,'(a,i8)')'   regrid_id = ',event%regrid_id
    write(6,'(a,i8)')' alarm_index = ',event%alarm_index
    write(6,'(a,l1)')'      is_msg = ',event%is_msg
    call flush(6)
  end subroutine print_event_t



end module event_mod

