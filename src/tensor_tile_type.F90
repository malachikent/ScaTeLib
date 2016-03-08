
module tensor_tile_type_module
   use,intrinsic :: iso_c_binding, only:c_ptr,c_null_ptr
   
   use tensor_parameters_module

   !tile structure
   ! -> always compare with the sizeof function
   integer :: tensor_bytes_per_tile = 1344

   type :: tile
      type(c_ptr)                         :: c    =  c_null_ptr
#ifdef VAR_PTR_RESHAPE
      real(tensor_dp),pointer, contiguous :: t(:) => null()  !data in tiles
#else
      real(tensor_dp),pointer             :: t(:) => null()  !data in tiles
#endif
      integer(tensor_int), pointer   :: d(:) => null()  !actual dimension of the tiles
      integer(tensor_long_int)       :: e               !number of elements in current tile
      integer(tensor_standard_int)   :: gt              !global ti nr.
   end type tile


   private

   public :: tile, tensor_bytes_per_tile


   contains

   ! Dummy routine
   subroutine tensor_tile_type_module_dummy()
      implicit none
   end subroutine tensor_tile_type_module_dummy

end module tensor_tile_type_module
