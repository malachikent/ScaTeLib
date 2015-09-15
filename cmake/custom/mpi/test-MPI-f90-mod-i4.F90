program test_mpi

   use mpi

   implicit none
   integer(kind=4) :: ierr

   call mpi_init(ierr)
   call mpi_finalize(ierr)

end program test_mpi
