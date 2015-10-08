module tensor_error_handler
   use tensor_parameters_module

   public :: tensor_status_quit
   private

   interface tensor_status_quit
      module procedure tensor_status_quit_std,&
                     & tensor_status_quit_long
   end interface tensor_status_quit

   contains

   subroutine tensor_status_quit_std(msg,stat,rank)
      integer(kind=tensor_standard_int), intent(in) :: stat
      include "error_output.inc"
   end subroutine tensor_status_quit_std
   subroutine tensor_status_quit_long(msg,stat,rank)
      integer(kind=tensor_long_int), intent(in) :: stat
      include "error_output.inc"
   end subroutine tensor_status_quit_long

end module tensor_error_handler
