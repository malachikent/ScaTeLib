      integer(tensor_mpi_kind),intent(in) :: comm
      integer(tensor_mpi_kind),intent(in) :: root
      integer(tensor_mpi_kind) :: rank, ierr, datatype, nMPI
      integer(tensor_long_int) :: n, chunk, first_el, datatype_size
