!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
! Author:   Patrick Ettenhuber (pettenhuber@gmail.com)
! Date:     February, 2016
! File:     This file contains a simple example of how to use ScaTeLib
! License : This file is subject to all the licensing conditions under which
!           ScaTeLib is distributed
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

! Compile: where ../../build has to be replaced by your specific build path and
! the arguments in parenthesis are only necessary if you compiled ScaTeLib with
! these, conversely this means that you need to provide every lib you used for
! compiling ScaTeLib when linking this example:

! Compile: gfortran -I../../build/modules  -c example1.F90 -o example1.F90.o
! Link:    gfortran ../../build/src/CMakeFiles/ScaTeLib.dir/tensor_interface.F90.o example1.F90.o -o example1.x  /Users/hubi/PhD/libs/ScaTeLib/build/src/libScaTeLib.a ( -framework Accelerate -fopenmp )

program simple_tensor_use
   use tensor_interface_module
   implicit none
   type(tensor)    :: A,B,C
   integer(kind=8) :: bytes_used


   print *,"Before initialization, bytes_used:   ",bytes_used

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Tensor operations will not work here !
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   !Initialize the tensor intrerface
   call tensor_initialize_interface(tensor_comm_null, mem_ctr = bytes_used)

   ! Here we can use the tensors
   print *,"Before tensor_allocation, bytes_used:",bytes_used

   !please feel free to test any tensor operation here!
   call tensor_init(A,[140,144,124,180],4)

   print *,"After allocation, bytes_used:        ",bytes_used

   ! A tensor_init does \emph{not} zero the tensor due to performance
   ! considerations. If you need it zeroed out you need to call:
   call print_norm(A,"A before zeroing:",print_=.true.)
   call tensor_zero(A)
   call print_norm(A,"A after zeroing: ",print_=.true.)


   call tensor_free(A)
   print *,"After deallocation, bytes_used:      ",bytes_used

   ! Finalize the tensor interface
   call tensor_finalize_interface

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Tensor operations will not work here !
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   print *,"did we count to zero? bytes_used:    ",bytes_used

end program simple_tensor_use
