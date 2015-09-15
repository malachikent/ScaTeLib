program test_mpi

   use mpi_f08

   implicit none
   integer(kind=8) :: ierr
   type(MPI_Comm)  :: comm

   call mpi_init(ierr)
   call mpi_finalize(ierr)

end program test_mpi
