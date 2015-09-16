
module tensor_counters_module

   use tensor_mpi_binding_module
   use tensor_parameters_module
   use tensor_type_def_module
   use tensor_error_handler

   !STANDARD MPI MESSAGE LENGTH SET TO ~10MB
   integer(kind=tensor_standard_int) :: TENSOR_MPI_MSG_LEN = 10000000
   
   !> execution time variables
   logical :: lspdm_use_comm_proc
   logical :: tensor_debug_mode           = .false.
   logical :: tensor_always_sync          = .false.
   logical :: tensor_contract_dil_backend = .false.
   logical :: tensor_segment_length_set   = .false.
   integer(kind=tensor_long_int) :: tensor_segment_length = -1
   
   !ALL COUNTERS IN BYTES!!
   !> Max allocated memory
   integer(kind=tensor_long_int) :: tensor_counter_max_hp_mem = 0_tensor_long_int
   integer(kind=tensor_long_int) :: tensor_counter_max_bg_mem = 0_tensor_long_int

   !> Allocated memory of dense array
   integer(kind=tensor_long_int) :: tensor_counter_dense_a_mem     = 0_tensor_long_int
   integer(kind=tensor_long_int) :: tensor_counter_dense_bg_a_mem  = 0_tensor_long_int
   !> Deallocated memory of dense array
   integer(kind=tensor_long_int) :: tensor_counter_dense_f_mem     = 0_tensor_long_int
   integer(kind=tensor_long_int) :: tensor_counter_dense_bg_f_mem  = 0_tensor_long_int
   !> Allocated memory of tiled array
   integer(kind=tensor_long_int) :: tensor_counter_tiled_a_mem     = 0_tensor_long_int
   integer(kind=tensor_long_int) :: tensor_counter_tiled_bg_a_mem  = 0_tensor_long_int
   !> Deallocated memory of tiled array
   integer(kind=tensor_long_int) :: tensor_counter_tiled_f_mem     = 0_tensor_long_int
   integer(kind=tensor_long_int) :: tensor_counter_tiled_bg_f_mem  = 0_tensor_long_int
   !> Allocated auxiliary memory of array
   integer(kind=tensor_long_int) :: tensor_counter_aux_a_mem       = 0_tensor_long_int
   integer(kind=tensor_long_int) :: tensor_counter_aux_bg_a_mem    = 0_tensor_long_int
   !> Deallocated auxiliary memory of array
   integer(kind=tensor_long_int) :: tensor_counter_aux_f_mem       = 0_tensor_long_int
   integer(kind=tensor_long_int) :: tensor_counter_aux_bg_f_mem    = 0_tensor_long_int
   !> Currently allocated memory on node
   integer(kind=tensor_long_int) :: tensor_counter_memory_in_use      = 0_tensor_long_int
   integer(kind=tensor_long_int) :: tensor_counter_memory_in_use_heap = 0_tensor_long_int
   integer(kind=tensor_long_int) :: tensor_counter_memory_in_use_bg   = 0_tensor_long_int

   integer(kind=tensor_long_int), pointer :: tensor_counter_ext_mem => null()


  !Type counter

  !MEMORY COUNTER
  type tensor_counter_type
     integer(kind=tensor_long_int) :: size_ 
     integer(kind=tensor_long_int) :: curr_
     integer(kind=tensor_long_int) :: high_
  end type tensor_counter_type

  !make sure the following types all have the same structure:
  integer(kind=tensor_standard_int), parameter :: tensor_mem_idx_tensor_dp           = 1
  integer(kind=tensor_standard_int), parameter :: tensor_mem_idx_tensor_dp_mpi       = 2
  integer(kind=tensor_standard_int), parameter :: tensor_mem_idx_tensor_standard_int = 3
  integer(kind=tensor_standard_int), parameter :: tensor_mem_idx_tensor_long_int     = 4
  integer(kind=tensor_standard_int), parameter :: tensor_mem_idx_tensor_standard_log = 5
  integer(kind=tensor_standard_int), parameter :: tensor_mem_idx_tensor_long_log     = 6
  integer(kind=tensor_standard_int), parameter :: tensor_mem_idx_character           = 7
  integer(kind=tensor_standard_int), parameter :: tensor_mem_idx_tile                = 8
  integer(kind=tensor_standard_int), parameter :: tensor_mem_idx_tensor              = 9

  !MAKE SURE THIS INDEX CORRESPONDS TO THE HIGHEST COUNTER IN THE LIST ABOVE
  integer(kind=tensor_standard_int), parameter :: tensor_nmem_idx = 9
  type(tensor_counter_type),save :: counters(tensor_nmem_idx)
  type(tensor_counter_type),save :: counters_bg(tensor_nmem_idx)


  !MPI COUNTER
#ifdef VAR_MPI
  type tensor_mpi_stats_type
#ifdef USE_MPI_MOD_F08
     type(MPI_Datatype)            :: d_mpi 
#else
     integer(kind=tensor_mpi_kind) :: d_mpi 
#endif
     integer(kind=tensor_long_int) :: size_ 
     integer(kind=tensor_long_int) :: ncall 
     integer(kind=tensor_long_int) :: bytes 
     real(tensor_dp)               :: time_ 
  end type tensor_mpi_stats_type

  !MPI DATA TYPE INDEX
  integer(kind=tensor_standard_int), parameter :: tensor_mpi_idx_tensor_dp            = 1
  integer(kind=tensor_standard_int), parameter :: tensor_mpi_idx_tensor_sp            = 2
  integer(kind=tensor_standard_int), parameter :: tensor_mpi_idx_tensor_log           = 3
  integer(kind=tensor_standard_int), parameter :: tensor_mpi_idx_tensor_long_int      = 4
  integer(kind=tensor_standard_int), parameter :: tensor_mpi_idx_tensor_standard_int  = 5
  integer(kind=tensor_standard_int), parameter :: tensor_mpi_idx_char                 = 6
  !MPI OPERATION INDEX
  integer(kind=tensor_standard_int), parameter :: tensor_mpi_idx_bcast     = 1
  integer(kind=tensor_standard_int), parameter :: tensor_mpi_idx_reduce    = 2
  integer(kind=tensor_standard_int), parameter :: tensor_mpi_idx_allreduce = 3
  integer(kind=tensor_standard_int), parameter :: tensor_mpi_idx_sendrecv  = 4
  integer(kind=tensor_standard_int), parameter :: tensor_mpi_idx_put       = 5
  integer(kind=tensor_standard_int), parameter :: tensor_mpi_idx_get       = 6
  integer(kind=tensor_standard_int), parameter :: tensor_mpi_idx_acc       = 7
  !MAKE SURE THIS INDEX CORRESPONDS TO THE HIGHEST COUNTER IN THE LISTS ABOVE
  !> this counter is for the identification of the number of different data types
  integer(kind=tensor_standard_int), parameter :: tensor_nmpi_dat = 6
  !> this counter is for the identification of the number of different mpi operations
  integer(kind=tensor_standard_int), parameter :: tensor_nmpi_idx = 7

  type(tensor_mpi_stats_type),save :: tensor_mpi_stats(tensor_nmpi_idx,tensor_nmpi_dat)
#endif


   abstract interface
      !this interface is used for a function pointer to a slave routine without input argument
      subroutine abstract_slave_routine()
      end subroutine abstract_slave_routine

      !This will be used for a function pointer for to a slave routine that takes a communicator as input
      subroutine abstract_slave_routine_comm(comm)
         import
         integer(kind=tensor_mpi_kind), intent(in) :: comm
      end subroutine abstract_slave_routine_comm
   end interface

   !these pointers may on runtime be associated to appropriate routines called
   !from the lspdm_slave routine without being declared at compile time of the
   !lspdm_slave.F90
   procedure(abstract_slave_routine), pointer      :: slave_r => null()
   procedure(abstract_slave_routine_comm), pointer :: slave_c => null()
   
  contains

  subroutine tensor_init_counters()
     implicit none
     call tensor_init_specific_counter(counters,tensor_nmem_idx)
     call tensor_init_specific_counter(counters_bg,tensor_nmem_idx)
#ifdef VAR_MPI
     call tensor_init_mpi_counter(tensor_mpi_stats,tensor_nmpi_idx,tensor_nmpi_dat)
#endif
  end subroutine tensor_init_counters

  subroutine tensor_init_specific_counter(c,l)
     implicit none
     integer(kind=tensor_standard_int), intent(in) :: l
     type(tensor_counter_type) :: c(l)
     integer(kind=tensor_standard_int) :: i
     type(tile)   :: ref_tile
     type(tensor) :: ref_tensor
#ifdef VAR_MPI
     integer(kind=MPI_ADDRESS_KIND) :: sze,lb
     integer(kind=tensor_mpi_kind)  :: ierr
#endif
     do i=1,l

        !DEFINE THE SIZE OF ONE UNIT
        select case(i)
        !ATOMIC TYPES
        case(tensor_mem_idx_tensor_dp)
           c(i)%size_ = tensor_dp
        case(tensor_mem_idx_tensor_dp_mpi)
#ifdef VAR_MPI
           call MPI_TYPE_GET_EXTENT(MPI_DOUBLE_PRECISION,lb,sze,ierr)
           c(i)%size_ = sze
#else
           c(i)%size_ = 0
#endif
        case(tensor_mem_idx_tensor_standard_int)
           c(i)%size_ = tensor_standard_int
        case(tensor_mem_idx_tensor_long_int)
           c(i)%size_ = tensor_long_int
        case(tensor_mem_idx_tensor_standard_log)
           c(i)%size_ = tensor_standard_log
        case(tensor_mem_idx_tensor_long_log)
           c(i)%size_ = tensor_long_log
        case(tensor_mem_idx_character)
           c(i)%size_ = tensor_char_size

        !DERIVED TYPES
        case(tensor_mem_idx_tile)
#ifdef VAR_SIZEOF_DEFINED
           c(i)%size_ = sizeof(ref_tile)
#else
           c(i)%size_ = tensor_bytes_per_tile
#endif
        case(tensor_mem_idx_tensor)
#ifdef VAR_SIZEOF_DEFINED
           c(i)%size_ = sizeof(ref_tensor)
#else
           c(i)%size_ = tensor_bytes_per_tensor
#endif
        case default 
           call tensor_status_quit("ERROR(tensor_init_basix): wrong index in&
           & setting up the memory counters. This is a coding error in&
           & tensor_type_def_module",202)
        end select

        !SET COUNTERS TO 0
        c(i)%curr_ = 0_tensor_long_int
        c(i)%high_ = 0_tensor_long_int

     enddo
  end subroutine tensor_init_specific_counter

  
  subroutine tensor_free_counters()
     implicit none
     integer(kind=tensor_standard_int) :: i

     !write (*,*) "Tensor memory finalization:"
     !write (*,*) "---------------------------"

     do i=1,tensor_nmem_idx

        if (counters(i)%curr_ /= 0) call tensor_status_quit("ERROR(tensor_free_counters): memory counter not zero",332)

        !write (*,'(a)',advance='no') "Currently allocated bytes of type"
        !call write_string_for_type(i)
        !write (*,*) counters(i)%curr_
        !write (*,'(a)',advance='no') "Max       allocated bytes of type"
        !call write_string_for_type(i)
        !write (*,*) counters(i)%high_
        !write (*,*) "--------------------------------------------------------------------------"

     enddo
  end subroutine tensor_free_counters

  subroutine write_string_for_type(i)
     implicit none
     integer(kind=tensor_standard_int) :: i
     !DEFINE THE SIZE OF ONE UNIT
     select case(i)
     !ATOMIC TYPES
     case(tensor_mem_idx_tensor_dp)
        write (*,'(a)',advance='no') " tensor_dp           "
     case(tensor_mem_idx_tensor_dp_mpi)
        write (*,'(a)',advance='no') " tensor_dp_mpi       "
     case(tensor_mem_idx_tensor_standard_int)
        write (*,'(a)',advance='no') " tensor_standard_int "
     case(tensor_mem_idx_tensor_long_int)
        write (*,'(a)',advance='no') " tensor_long_int     "
     case(tensor_mem_idx_tensor_standard_log)
        write (*,'(a)',advance='no') " tensor_standard_log "
     case(tensor_mem_idx_tensor_long_log)
        write (*,'(a)',advance='no') " tensor_long_log     "

     case(tensor_mem_idx_character)
        write (*,'(a)',advance='no') " character           "

     !DERIVED TYPES
     case(tensor_mem_idx_tile)
        write (*,'(a)',advance='no') " tile                "
     case(tensor_mem_idx_tensor)
        write (*,'(a)',advance='no') " tensor              "
     case default 
        call tensor_status_quit("ERROR(tensor_init_basix): wrong index in&
        & setting up the memory counters. This is a coding error in&
        & tensor_type_def_module",202)
     end select
  end subroutine write_string_for_type

  subroutine set_external_mem_ctr(mem_ctr)
     implicit none
     integer(kind=tensor_long_int), target :: mem_ctr
     tensor_counter_ext_mem => mem_ctr
  end subroutine set_external_mem_ctr
  subroutine unset_external_mem_ctr()
     implicit none
     tensor_counter_ext_mem => null()
  end subroutine unset_external_mem_ctr

#ifdef VAR_MPI
  subroutine tensor_init_mpi_counter(c,nmpi_ops,ndata_types)
     implicit none
     integer(kind=tensor_standard_int), intent(in) :: nmpi_ops,ndata_types
     type(tensor_mpi_stats_type) :: c(nmpi_ops,ndata_types)
     integer(kind=tensor_standard_int) :: tensor_mpi_op,data_type
     integer(kind=tensor_long_int)  :: sze
#ifdef USE_MPI_MOD_F08
     type(MPI_Datatype)             :: d
#else
     integer(kind=tensor_mpi_kind)  :: d
#endif

     do data_type = 1,ndata_types
        !DEFINE THE SIZE OF ONE UNIT
        select case(data_type)
        !ATOMIC TYPES
        case(tensor_mpi_idx_tensor_dp)
           sze = tensor_dp
           d   = MPI_DOUBLE_PRECISION
        case(tensor_mpi_idx_tensor_sp)
           sze = tensor_sp
           d   = MPI_REAL
        case(tensor_mpi_idx_tensor_standard_int)
           sze = tensor_standard_int
           d   = MPI_INTEGER4
        case(tensor_mpi_idx_tensor_long_int)
           sze = tensor_long_int
           d   = MPI_INTEGER8
        case(tensor_mpi_idx_tensor_log)
           sze = tensor_log
           d   = MPI_LOGICAL
        case(tensor_mpi_idx_char)
           sze = tensor_char_size 
           d   = MPI_CHARACTER
        case default 
           call tensor_status_quit("ERROR(tensor_init_mpi_counter): wrong index in&
              & setting up the mpi counters. This is a coding error in&
              & tensor_type_def_module",202)
        end select

        do tensor_mpi_op=1,nmpi_ops

           c(tensor_mpi_op,data_type)%d_mpi = d
           c(tensor_mpi_op,data_type)%size_ = sze
           c(tensor_mpi_op,data_type)%ncall = 0_tensor_long_int
           c(tensor_mpi_op,data_type)%bytes = 0_tensor_long_int
           c(tensor_mpi_op,data_type)%time_ = 0.0E0_tensor_dp

     enddo
  enddo
  end subroutine tensor_init_mpi_counter
#endif

  !Set the slave_c routine
  subroutine tensor_set_slave_c(slave_c_inp)
     procedure(abstract_slave_routine_comm) :: slave_c_inp
     slave_c => slave_c_inp
  end subroutine tensor_set_slave_c

end module tensor_counters_module
