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
! Link:    gfortran ../../build/src/CMakeFiles/ScaTeLib.dir/tensor_interface.F90.o example1.F90.o -o example1.x  ../../build/src/libScaTeLib.a ( -framework Accelerate -fopenmp )

program simple_tensor_use
   use tensor_interface_module
   use tensor_buffer_handling_module, only: buffer_spec
   implicit none
   type(buffer_spec) :: buf
   type(tensor)    :: A,B,C
   real(tensor_dp), allocatable :: work(:)
   integer(kind=8) :: bytes_used
   integer, parameter :: d1 = 140
   integer, parameter :: d2 = 144
   integer, parameter :: d3 = 124
   integer, parameter :: d4 = 180

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Tensor operations will not work here !
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   !Initialize the tensor intrerface
   call tensor_initialize_interface(tensor_comm_null, mem_ctr = bytes_used)

   !please feel free to test any tensor operation here!
   call tensor_init(A,[d1,d2,d3,d4])
   call tensor_init(B,[d4,d1,d2])
   call tensor_init(C,[d1,d3,d1])

   call tensor_random(A)
   call tensor_random(B)

   call tensor_buffer_spec_init(buf, wrk = work, mem = 1073741824_tensor_long_int )


   ! A simple example for a tensor contraction with scaling of the product
   call tensor_contract(C,'C(epsilon,gamma,alpha) = beta * A(alpha,beta,gamma,delta) B(delta,epsilon,beta)',A,B,beta=2.0D0,buf=buf)

   call tensor_buffer_spec_free(buf)

   call print_norm(C,'Result norm:',print_=.true.)

   call tensor_free(A)
   call tensor_free(B)
   call tensor_free(C)

   ! Finalize the tensor interface
   call tensor_finalize_interface

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Tensor operations will not work here !
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

end program simple_tensor_use
