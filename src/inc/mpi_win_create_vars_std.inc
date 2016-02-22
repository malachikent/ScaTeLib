
       integer(tensor_mpi_kind),intent(inout) :: win,comm
       integer(tensor_mpi_kind) :: datatype
       integer(tensor_mpi_kind)  :: ierr=0
       integer(tensor_mpi_kind)  :: info,s
       integer(MPI_ADDRESS_KIND) :: mpi_size,lb,b
       integer(tensor_long_int)  :: n
