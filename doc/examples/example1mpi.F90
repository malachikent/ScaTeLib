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

! Compile: mpif90 -I../../build/modules  -c example1.F90 -o example1mpi.F90.o
! Link:    mpif90 ../../build/src/CMakeFiles/ScaTeLib.dir/tensor_interface.F90.o example1mpi.F90.o -o example1mpi.x  /Users/hubi/PhD/libs/ScaTeLib/build/src/libScaTeLib.a ( -framework Accelerate -fopenmp )

program simple_tensor_use
   use mpi
   use tensor_interface_module
   implicit none
   type(tensor)    :: A,B,C
   integer(kind=8) :: bytes_used
   integer, parameter :: mpi32o64bit = 4
   
   !If you have used a 64bit MPI library to compile ScaTeLib use the following line in
   !integer, parameter :: mpi32o64bit = 8
   integer(kind=mpi32o64bit) :: ierr, me, nn



   !Initialize MPI before you Initialize the tensors
   call mpi_init(ierr)
   call mpi_comm_rank(mpi_comm_world,me,ierr)
   call mpi_comm_size(mpi_comm_world,nn,ierr)

   print *,"on rank",me,"of",nn,"Before initialization, bytes_used:   ",bytes_used

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Tensor operations will not work here !
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   !Initialize the tensor intrerface on the world communicator (the communicator
   !can be changed later if necessary)
   call tensor_initialize_interface(mpi_comm_world, mem_ctr = bytes_used)

   print *,"on rank",me,"of",nn,"Before tensor_allocation, bytes_used:",bytes_used

   !Here we need to call ainit since all nodes will call this at the same time
   call tensor_ainit(A,[140,144,124,180],4,atype="TDAR",local=(nn==1),tdims=[2,2,2,2])

   print *,"After allocation, bytes_used:        ",bytes_used

   ! Only print the norm on the master node
   call print_norm(A,"A before zeroing:",print_=(me==0))
   ! A tensor_init does \emph{not} zero the tensor due to performance
   ! considerations. If you need it zeroed out you need to call:
   call tensor_zero(A)
   call print_norm(A,"A after zeroing: ",print_=(me==0))


   call tensor_free(A)
   print *,"on rank",me,"of",nn,"After deallocation, bytes_used:      ",bytes_used

   ! Finalize the tensor interface
   call tensor_finalize_interface

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Tensor operations will not work here !
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!


   !Finalize MPI after you Initialize the tensors
   call mpi_finalize(ierr)

   print *,"on rank",me,"of",nn,"did we count to zero? bytes_used:    ",bytes_used

end program simple_tensor_use
