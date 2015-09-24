     integer(kind=tensor_mpi_kind), pointer     :: nnod => null()        ! number of nodes
     integer(kind=tensor_mpi_kind), pointer     :: comm => null()    ! communicator
     integer(kind=tensor_standard_int), pointer :: offset => null() ! use offset in nodes for the distribution of arrays
     integer(kind=tensor_standard_int), pointer :: access_type      ! type of access to the array
     integer(kind=tensor_standard_int), pointer :: addr_p_arr(:) => null()     !address of array in persistent array "p_arr" on each compute node
